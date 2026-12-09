"""Reproducible CPU references and C emulation. No physical GPU claim."""
import argparse, ctypes as C, json, os, sys, tempfile, subprocess
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import scipy.linalg as la
from research import *

ROOT=Path(__file__).resolve().parent
IP=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
DP=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')


def run(v8=None):
    rng=np.random.default_rng(20261209); checks={}; runs=[]
    def ok(name,cond):
        if not cond: raise AssertionError(name)
        checks[name]=checks.get(name,0)+1
    def reject(name,fn):
        try:fn()
        except Reject:ok(name,True)
        else:raise AssertionError(name)
    with tempfile.TemporaryDirectory() as d:
        d=Path(d); src=d/'emulate.c'; so=d/'emulate.so'
        src.write_text('#include <stddef.h>\n#include <math.h>\n#define __kernel\n#define __global\nstatic size_t emulated_gid;\n#define get_global_id(x) emulated_gid\n'+(ROOT/'experimental.cl').read_text()+'\nvoid refresh(int n,int u,int*p,int*j,double*v,int*mp,int*mj,double*out,int*s){for(emulated_gid=0;emulated_gid<(size_t)n;emulated_gid++)isai_refresh(n,u,p,j,v,mp,mj,out,s);}\nvoid spmm(int n,int r,int*p,int*j,double*v,double*x,double*y){for(emulated_gid=0;emulated_gid<(size_t)n*r;emulated_gid++)block_csr_spmm(n,r,p,j,v,x,y);}\n')
        subprocess.run(['gcc','-std=c99','-O2','-fPIC','-shared','-Wall','-Wextra','-Werror','-fsanitize=undefined','-fno-sanitize-recover=all','-ffp-contract=off',str(src),'-lm','-o',str(so)],check=True)
        lib=C.CDLL(str(so)); lib.refresh.argtypes=[C.c_int,C.c_int,IP,IP,DP,IP,IP,DP,IP];lib.spmm.argtypes=[C.c_int,C.c_int,IP,IP,DP,DP,DP]
        lib.refresh.restype=None;lib.spmm.restype=None
        for n in (1,7,32,65):
            for upper in (False,True):
                raw=rng.uniform(-.3,.3,(n,n))*(rng.random((n,n))<.2)
                T=sp.csr_matrix((np.triu(raw,1) if upper else np.tril(raw,-1))+np.diag(rng.uniform(.8,2,n)))
                T1=T.copy();T1.data*=rng.uniform(.98,1.02,T.nnz)
                for cap in (1,4,16,64):
                    M,e,w=inverse(T,upper,cap,.1)
                    ok('v9_row_cap',np.max(np.diff(M.indptr))<=cap)
                    ok('v9_row_defect',np.allclose(e,np.linalg.norm((sp.eye(n)-M@T).toarray(),axis=1),rtol=1e-12,atol=1e-12))
                    for i in range(n):
                        j=M.indices[M.indptr[i]:M.indptr[i+1]]; vals=M.data[M.indptr[i]:M.indptr[i+1]]
                        ok('v9_restricted_solve',np.allclose(vals,np.linalg.solve(T[j,:][:,j].toarray().T,(j==i).astype(float)),atol=1e-12,rtol=1e-12))
                    N,f,_=inverse(T1,upper,cap,pattern=M,original=T,max_defect=10.)
                    ok('v10_pattern',np.array_equal(N.indptr,M.indptr) and np.array_equal(N.indices,M.indices))
                    ok('v10_refresh_defect',np.allclose(f,np.linalg.norm((sp.eye(n)-N@T1).toarray(),axis=1),atol=1e-12))
                    out=np.full(N.nnz,np.nan);status=np.full(n,-1,np.int32)
                    lib.refresh(n,int(upper),T1.indptr,T1.indices,T1.data,N.indptr,N.indices,out,status)
                    ok('v12_refresh_kernel',np.all(status==0) and np.array_equal(out,N.data))
                    bad=T1.copy();bad.data[bad.indptr[0]+np.where(bad.indices[bad.indptr[0]:bad.indptr[1]]==0)[0][0]]=0
                    out.fill(np.nan);status.fill(-1);lib.refresh(n,int(upper),bad.indptr,bad.indices,bad.data,N.indptr,N.indices,out,status)
                    ok('v12_pivot_reject',status[0]!=0 and np.isnan(out[:N.indptr[1]]).all())
                    for precision in ('fp16','fp32'):
                        D,v,ex=pack(N,precision); tol=6e-4 if precision=='fp16' else 1e-7
                        ok('v11_pack',np.max(np.abs(D.data-N.data))<=tol*max(1.,np.max(np.abs(N.data))) and len(ex)==n)
        T=sp.csr_matrix([[1.,0.],[.5,1.]]);M,_,_=inverse(T,False,1)
        reject('v10_changed_structure',lambda:inverse(sp.eye(2),False,1,pattern=M,original=T,max_defect=2.))
        reject('v10_quality_reject',lambda:inverse(T,False,1,pattern=M,original=T,max_defect=.1))
        reject('v9_budget_reject',lambda:inverse(T,False,1,limit=1))
        reject('v9_pivot_reject',lambda:inverse(sp.csr_matrix([[0.,0.],[.5,1.]]),False))
        for name,asym in [('poisson',0.),('convection',.65)]:
            m=12;e=np.ones(m);t=sp.diags([(-1-asym)*e[:-1],2*e,(-1+asym)*e[:-1]],[-1,0,1]);q=sp.diags([-e[:-1],2*e,-e[:-1]],[-1,0,1]); A=(sp.kron(sp.eye(m),t)+sp.kron(q,sp.eye(m))).tocsr();n=A.shape[0]
            ilu=sla.spilu(A.tocsc(),drop_tol=.005,fill_factor=8,permc_spec='NATURAL',diag_pivot_thresh=0.)
            ok('factor_permutations',np.array_equal(ilu.perm_r,np.arange(n)) and np.array_equal(ilu.perm_c,np.arange(n)))
            L,l,_=inverse(ilu.L,False,cap=12,target=.25);U,u,_=inverse(ilu.U,True,cap=24,target=.15)
            b=rng.normal(size=n);b1=rng.normal(size=n); A1=A+sp.eye(n)*.01
            basis=[]
            for mode in ('fp64','fp32','fp16'):
                LL,UU=(L,U) if mode=='fp64' else (pack(L,mode)[0],pack(U,mode)[0])
                apply=lambda v:UU@(LL@v)
                x,r=solve(A,b,apply);runs.append({'matrix':name,'mode':mode,'nnz_L':L.nnz,'nnz_U':U.nnz,**r});ok('v11_physical_solve',r['accepted'])
                if mode=='fp64':basis.append(x)
            x,r=solve(A1,b1,lambda v:U@(L@v),np.column_stack(basis));runs.append({'matrix':name,'mode':'recycle_changed_A',**r});ok('v14_physical_solve',r['accepted'])
            _,r=solve(A1,b1,lambda v:U@(L@v),np.column_stack([basis[0],basis[0]]));ok('v14_rank_reject_fallback',r['accepted'] and r.get('recycle_rejected'))
            for nrhs in (1,4,16,32):
                X=rng.normal(size=(n,nrhs));Y=np.full_like(X,np.nan);lib.spmm(n,nrhs,A.indptr,A.indices,A.data,X,Y)
                ok('v15_block_kernel',np.allclose(Y,block_spmm(A,X),atol=1e-12,rtol=1e-12))
        for n in (5,16,32):
            Q,_=la.qr(rng.normal(size=(n,n))); K=sp.csr_matrix(Q@np.diag(np.linspace(1,3,n))@Q.T)
            for buckling in (False,True):
                d=np.linspace(.5,2,n);d[::3]*=-1 if buckling else 1; B=sp.csr_matrix(Q@np.diag(d)@Q.T)
                lam,X,res=ritz(K,B,np.eye(n),buckling); expect=np.linspace(1,3,n)/d;expect=np.sort(expect[expect>0])
                ok('v15_ritz_eigenvalues',np.allclose(lam,expect,atol=1e-11));ok('v15_ritz_residual',np.max(res)<1e-12)
    # v22 reference qualification: FSAI and truncated triangular series.
    # No native dispatch or hardware performance claim.
    for n in (5,12,24):
        B=rng.normal(size=(n,n)); dense=B@B.T+np.eye(n)
        A=sp.csr_matrix(dense); rhs=rng.normal(size=n)
        G,_=fsai(A,cap=n)
        ok('v22_fsai_full_inverse',np.allclose((G.T@G).toarray(),np.linalg.inv(dense),rtol=1e-10,atol=1e-12))
        for cap in (1,3,5):
            G,_=fsai(A,cap)
            ok('v22_fsai_cap',np.max(np.diff(G.indptr))<=cap)
            ok('v22_fsai_normalization',np.allclose((G@A@G.T).diagonal(),1.,atol=1e-12))
            M=sla.LinearOperator(A.shape,matvec=lambda x:G.T@(G@x))
            x,info=sla.cg(A,rhs,M=M,rtol=1e-10,atol=0.,maxiter=4*n)
            res=float(np.linalg.norm(A@x-rhs)/np.linalg.norm(rhs))
            ok('v22_fsai_cg',info==0 and res<=1e-10)
            runs.append(dict(matrix=f'dense_spd_{n}',mode=f'fsai_cap_{cap}',accepted=True,residual=res))
        for upper in (False,True):
            T=(np.triu(B,1) if upper else np.tril(B,-1))*.05+np.diag(np.linspace(1.,2.,n))
            exact=la.solve_triangular(T,rhs,lower=not upper)
            for degree in (0,1,2,n-1):
                x,_=tns(sp.csr_matrix(T),upper,rhs,degree)
                E=T-np.diag(np.diag(T)); Dinv=np.diag(1./np.diag(T))
                term=Dinv@rhs; y=term.copy()
                for _ in range(degree):
                    term=-Dinv@E@term;y+=term
                ok('v22_tns_series',np.allclose(x,y,rtol=1e-12,atol=1e-12))
                if degree==n-1:ok('v22_tns_nilpotent_exact',np.allclose(x,exact,rtol=1e-12,atol=1e-12))
    reject('v22_fsai_nonsymmetric',lambda:fsai([[2.,1.],[0.,2.]]))
    reject('v22_fsai_local_indefinite',lambda:fsai([[1.,2.],[2.,1.]]))
    reject('v22_fsai_budget',lambda:fsai(sp.eye(3),limit=1))
    reject('v22_tns_invalid_factor',lambda:tns([[1.,2.],[1.,1.]],True,np.ones(2)))
    reject('v22_tns_budget',lambda:tns(sp.eye(3),True,np.ones(3),limit=1))
    reject('v22_tns_degree',lambda:tns(sp.eye(3),True,np.ones(3),degree=65))
    if v8:
        sys.path.insert(0,str(v8));from parilut_reference import factorize,make_matrices
        for name,A in make_matrices():
            L,U,s,d=factorize(A,fill=2,cycles=2)
            ML,_,_=inverse(L,False,cap=16,target=.2);MU,_,_=inverse(U,True,cap=24,target=.2)
            b=rng.normal(size=A.shape[0]);_,r=solve(A,b,lambda v:MU@(ML@(v/s)))
            runs.append({'matrix':name,'mode':'parilut_adaptive_isai','factor_nnz':L.nnz+U.nnz,**r});ok('v13_parilut_composition',r['accepted'])
    return {'checks':checks,'runs':runs,'physical_gpu':False,'native_lis':False,'v13_reference_used':bool(v8),'numpy':np.__version__}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--v8',type=Path);p.add_argument('--out',type=Path);a=p.parse_args();r=run(a.v8);s=json.dumps(r,indent=2,allow_nan=False);print(s)
    if a.out:a.out.write_text(s+'\n')
