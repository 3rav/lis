#!/usr/bin/env python3
"""Bounded synchronous ParILUT-inspired numerical reference.
Original row-normalized implementation, not Ginkgo code or a native LIS mode.
Fixed-point residual sweeps on frozen factors, then deterministic candidate
addition/drop with per-row and global fill limits. No pivot perturbation.
For research matrices only; a safety rejection is not solver nonconvergence.
"""
import json, math, time, argparse
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as la

class Reject(RuntimeError): pass
class Budget:
    def __init__(self,max_ops):self.limit=max_ops;self.used=0
    def add(self,n=1):
        if n>self.limit-self.used:raise Reject('operation budget')
        self.used+=n

def finite(v):
    if not math.isfinite(v):raise Reject('nonfinite arithmetic')
    return v

def factorize(A,fill=2.,row_cap=64,sweeps=6,cycles=3,drop=1e-4,pivot_tol=1e-10,work_limit=30_000_000,candidate_cap=2048,reverse=False,numeric_engine=None):
    if not (1<=fill<=4 and 1<=row_cap<=128 and 1<=sweeps<=32 and 0<=cycles<=8 and 0<=drop<1 and 0<pivot_tol<1 and 1<=work_limit<=100_000_000 and 1<=candidate_cap<=4096):raise ValueError('parameter limit')
    if len(A.shape)!=2 or A.shape[0]!=A.shape[1] or not 1<=A.shape[0]<=8192 or A.nnz>1_000_000:raise Reject('input size limit')
    if np.iscomplexobj(A.data):raise Reject('real factors only')
    A=sp.csr_matrix(A,dtype=float).copy();A.sum_duplicates();A.eliminate_zeros();A.sort_indices();n=A.shape[0]
    if not np.isfinite(A.data).all():raise Reject('nonfinite input')
    scale=np.asarray(abs(A).max(axis=1).toarray()).ravel()
    if np.any(scale<=0) or not np.isfinite(scale).all():raise Reject('zero/nonfinite row')
    rows=[{int(j):finite(float(v/scale[i])) for j,v in zip(A.indices[A.indptr[i]:A.indptr[i+1]],A.data[A.indptr[i]:A.indptr[i+1]])} for i in range(n)]
    if any(abs(r.get(i,0.))<pivot_tol for i,r in enumerate(rows)):raise Reject('unsafe initial diagonal')
    diag=np.array([r[i] for i,r in enumerate(rows)]);L=[{j:finite(v/diag[j]) for j,v in r.items() if j<i} for i,r in enumerate(rows)];U=[{j:v for j,v in r.items() if j>=i} for i,r in enumerate(rows)]
    l0=sum(map(len,L));u0=sum(len(r)-1 for r in U);max_l=int(fill*l0);max_u=int(fill*u0)
    if max_l+max_u+n>2_000_000:raise Reject('factor payload limit')
    if any(len(l)>row_cap or len(u)-1>row_cap for l,u in zip(L,U)):raise Reject('initial row cap')
    budget=Budget(work_limit);history=[];order=list(range(n-1,-1,-1) if reverse else range(n))
    def check(l,u):
        if any(abs(r[i])<pivot_tol or not math.isfinite(r[i]) for i,r in enumerate(u)):raise Reject('unsafe updated diagonal')
        if sum(map(len,l))>max_l or sum(len(r)-1 for r in u)>max_u or any(len(x)>row_cap or len(y)-1>row_cap for x,y in zip(l,u)):raise Reject('factor fill limit')
    def residual(i,l,u,expand):
        # Every product reads old factors only. Bound row dictionary before insertion.
        z={j:v for j,v in rows[i].items() if expand or j in l[i] or j in u[i]}
        if expand:
            for j in (*l[i],*u[i]):z.setdefault(j,0.)
        else:
            for j in (*l[i],*u[i]):z.setdefault(j,0.)
        if len(z)>candidate_cap:raise Reject('candidate row limit')
        for j,v in u[i].items():
            budget.add()
            if expand or j in z:
                if j not in z and len(z)>=candidate_cap:raise Reject('candidate row limit')
                z[j]=finite(z.get(j,0.)-v)
        for k,w in sorted(l[i].items()):
            for j,v in sorted(u[k].items()):
                budget.add()
                if expand or j in z:
                    if j not in z and len(z)>=candidate_cap:raise Reject('candidate row limit')
                    z[j]=finite(z.get(j,0.)-finite(w*v))
        return z
    def step(l,u,expand=False):
        nl=[{} for _ in range(n)];nu=[{} for _ in range(n)];lower=[];upper=[];norm2=0.
        for i in order:
            z=residual(i,l,u,expand)
            if not expand:
                nl[i]={j:finite(l[i][j]+z[j]/u[j][j]) for j in l[i]}
                nu[i]={j:finite(u[i][j]+z[j]) for j in u[i]}
            else:
                # Add using residual, then retain strongest candidate entries.
                # Local deterministic cap first, global threshold second.
                ll=[];uu=[];nu[i][i]=finite(u[i][i]+z[i])
                for j,v in z.items():
                    budget.add()
                    if j<i:
                        value=finite(l[i].get(j,0.)+v/u[j][j]);dest=ll
                    elif j>i:
                        value=finite(u[i].get(j,0.)+v);dest=uu
                    else:continue
                    if abs(value)>drop:dest.append((abs(value),i,j,value))
                lower.extend(sorted(ll,key=lambda x:(-x[0],x[2]))[:row_cap]);upper.extend(sorted(uu,key=lambda x:(-x[0],x[2]))[:row_cap])
            for j in (*l[i],*u[i]):norm2=finite(norm2+finite(z[j]*z[j]))
        if expand:
            for _,i,j,v in sorted(lower,key=lambda x:(-x[0],x[1],x[2]))[:max_l]:nl[i][j]=v
            for _,i,j,v in sorted(upper,key=lambda x:(-x[0],x[1],x[2]))[:max_u]:nu[i][j]=v
        check(nl,nu)
        return nl,nu,math.sqrt(norm2)
    check(L,U)
    for cycle in range(cycles+1):
        if numeric_engine is None:
            for sweep in range(sweeps):
                L,U,r=step(L,U);history.append({'cycle':cycle,'sweep':sweep+1,'pattern_residual_before':r,'nnz_L':n+sum(map(len,L)),'nnz_U':sum(map(len,U))})
        else:
            # Charge the equivalent CPU sparse product visits before the phase.
            # The device driver independently limits binary-search comparisons.
            budget.add(sweeps*sum(len(U[i])+sum(len(U[k]) for k in L[i]) for i in range(n)))
            nl,nu=numeric_engine(rows,L,U,sweeps,pivot_tol)
            if len(nl)!=n or len(nu)!=n or any(set(a)!=set(b) for a,b in zip(L,nl)) or any(set(a)!=set(b) for a,b in zip(U,nu)):
                raise Reject('numeric engine changed frozen pattern')
            if any(not math.isfinite(v) for r in (*nl,*nu) for v in r.values()):raise Reject('numeric engine nonfinite factors')
            check(nl,nu);L,U=nl,nu
            history.append({'cycle':cycle,'sweeps':sweeps,'numeric_engine':'external','nnz_L':n+sum(map(len,L)),'nnz_U':sum(map(len,U))})
        if cycle<cycles:L,U,_=step(L,U,True)
    def csr(rows,lower):
        p=[0];j=[];v=[]
        for i,r in enumerate(rows):
            r=dict(r);r[i]=1. if lower else r[i]
            for k,x in sorted(r.items()):j.append(k);v.append(x)
            p.append(len(j))
        return sp.csr_matrix((v,j,p),shape=(n,n))
    M,N=csr(L,True),csr(U,False)
    return M,N,scale,{'work':budget.used,'fill_limit_strict_L':max_l,'fill_limit_strict_U':max_u,'nnz_L':M.nnz,'nnz_U':N.nnz,'history':history}

def make_matrices():
    rng=np.random.default_rng(42)
    for name,n,asym in [('poisson2d',16,0.),('convection2d',16,.65),('scaled_convection',16,.45),('reaction',16,.15)]:
        e=np.ones(n);t=sp.diags([(-1-asym)*e[:-1],2*e,(-1+asym)*e[:-1]],[-1,0,1]);q=sp.diags([-e[:-1],2*e,-e[:-1]],[-1,0,1]);A=(sp.kron(sp.eye(n),t)+sp.kron(q,sp.eye(n))).tocsr()
        if name=='scaled_convection':D=sp.diags(np.exp(rng.uniform(-1.5,1.5,A.shape[0])));A=(D@A@D).tocsr()
        if name=='reaction':A=(A+sp.diags(rng.uniform(.1,.8,A.shape[0]))).tocsr()
        yield name,A

def selftest():
    checks=0;experiments=[];rng=np.random.default_rng(17)
    # Full dense-pattern diagonally dominant system converges to exact LU.
    D=rng.normal(size=(8,8))*.03;D+=np.diag(np.full(8,2.));L,U,S,d=factorize(sp.csr_matrix(D),fill=1,sweeps=32,cycles=0)
    assert np.linalg.norm(D/S[:,None]-(L@U).toarray())<1e-12;checks+=1
    for name,A in make_matrices():
        b=rng.normal(size=A.shape[0]);bn=np.linalg.norm(b)
        for label,fill,cycles in [('parilu0',1,0),('parilut_fill2',2,3),('parilut_fill3',3,3)]:
            try:
                start=time.perf_counter();L,U,S,d=factorize(A,fill=fill,cycles=cycles);setup=time.perf_counter()-start
                l,u,s,q=factorize(A,fill=fill,cycles=cycles,reverse=True)
                assert np.array_equal(L.indptr,l.indptr) and np.array_equal(L.indices,l.indices) and np.array_equal(L.data,l.data)
                assert np.array_equal(U.indptr,u.indptr) and np.array_equal(U.indices,u.indices) and np.array_equal(U.data,u.data);checks+=2
                assert L.nnz-A.shape[0]<=d['fill_limit_strict_L'] and U.nnz-A.shape[0]<=d['fill_limit_strict_U'];checks+=1
                def apply(v):return la.spsolve_triangular(U,la.spsolve_triangular(L,v/S,lower=True,unit_diagonal=True),lower=False)
                op=la.LinearOperator(A.shape,matvec=lambda y:A@apply(y),dtype=float);its=[];start=time.perf_counter()
                y,info=la.gmres(op,b,restart=80,maxiter=8,rtol=1e-8,atol=0,callback=its.append,callback_type='pr_norm');elapsed=time.perf_counter()-start
                residual=float(np.linalg.norm(b-A@apply(y))/bn);valid=info==0 and math.isfinite(residual) and residual<=1e-8
                experiments.append({'matrix':name,'mode':label,'rows':A.shape[0],'iterations':len(its),'physical_residual':residual,'accepted':valid,'setup_wall_s':setup,'solve_wall_s':elapsed,**{k:v for k,v in d.items() if k!='history'}})
            except Reject as e:experiments.append({'matrix':name,'mode':label,'accepted':False,'reason':str(e)})
    for A,kw in [(sp.csr_matrix([[0.,1.],[1.,2.]]),{}),(sp.csr_matrix([[1.,1.],[1.,1.]]),{}),(sp.csr_matrix([[1.,float('nan')],[0.,1.]]),{}),(sp.csr_matrix([[1.,0.],[0.,0.]]),{}),(sp.csr_matrix(np.ones((4,4))+np.eye(4)),{'row_cap':1}),(sp.csr_matrix(np.eye(4)),{'work_limit':1}),(sp.csr_matrix(np.ones((4,4))+np.eye(4)),{'candidate_cap':1}),(sp.csr_matrix(np.ones((2,3))),{})]:
        try:factorize(A,**kw)
        except Reject:checks+=1
        else:raise AssertionError('unsafe case accepted')
    report={'checks':checks,'experiments':experiments,'physical_gpu':False,'native_lis':False,'scope':'synchronous Python sparse prototype; exact triangular application; not a speed benchmark for Ginkgo/LIS'}
    print(json.dumps({'checks':checks,'accepted':sum(r['accepted'] for r in experiments),'total':len(experiments),'iterations':[(r['matrix'],r['mode'],r.get('iterations'),r['accepted']) for r in experiments]}));return report

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true');p.add_argument('--out',type=Path);a=p.parse_args()
    if not a.self_test:p.error('reference self-test only; import factorize for further bounded research')
    r=selftest()
    if a.out:a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
