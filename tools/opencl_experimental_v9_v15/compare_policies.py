"""Matched synthetic policy diagnostics and reduced-subspace eigen iteration.
Counts are CPU reference work/iterations, not native LIS or GPU speedups.
"""
import argparse,json
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import scipy.linalg as la
from research import inverse,pack,solve,ritz,block_spmm,matrix,Reject
from parilut_reference import make_matrices


def block_iteration(K,B,wanted=3,width=8,shift=0.,buckling=False,tol=1e-8,max_steps=256,seed=1):
    """Small CPU inverse subspace iteration, not LOBPCG. K must be SPD.
    Buckling uses K^-1 B + shift*I with caller-provided spectral shift.
    Stop only on original pencil residual. Return rejected on exhaustion.
    """
    K=matrix(K);B=matrix(B);n=K.shape[0]
    if K.shape!=B.shape or n>1024 or not 1<=wanted<=width<=min(n,32) or not 1<=max_steps<=256 or not 0<tol<1 or not np.isfinite(shift) or shift<0:
        raise Reject('block iteration policy')
    for A in (K,B):
        D=A-A.T
        if D.nnz and np.max(np.abs(D.data))>1e-12*max(1.,np.max(np.abs(A.data))):raise Reject('non-symmetric pencil')
    # This small CPU reference explicitly validates the metric. Do not copy
    # the dense Cholesky step into a large native sparse/GPU solver.
    la.cholesky(K.toarray(),lower=True)
    if not buckling:la.cholesky(B.toarray(),lower=True)
    lu=sla.splu(K.tocsc());Q,_=la.qr(np.random.default_rng(seed).normal(size=(n,width)),mode='economic');lam=np.empty(0);res=np.empty(0)
    for step in range(1,max_steps+1):
        Z=lu.solve(block_spmm(B,Q))+shift*Q
        if not np.isfinite(Z).all():raise Reject('nonfinite block iteration')
        Q,R=la.qr(Z,mode='economic');sv=la.svdvals(R)
        if sv[-1]<=1e-13*sv[0]:raise Reject('rank-deficient iterate')
        try:lam,_,res=ritz(K,B,Q,buckling)
        except Reject as e:
            if buckling and str(e)=='no positive buckling modes':continue
            raise
        if len(lam)>=wanted and np.max(res[:wanted])<=tol:
            return {'accepted':True,'steps':step,'lambda':lam[:wanted].tolist(),'residual':res[:wanted].tolist()}
    return {'accepted':False,'steps':max_steps,'lambda':lam[:wanted].tolist(),'residual':res[:wanted].tolist()}


def diagnostics():
    rng=np.random.default_rng(20261209);policies=[];recycling=[];eigen=[]
    for name,A in make_matrices():
        n=A.shape[0];ilu=sla.spilu(A.tocsc(),drop_tol=.005,fill_factor=8,permc_spec='NATURAL',diag_pivot_thresh=0.)
        if not np.array_equal(ilu.perm_r,np.arange(n)) or not np.array_equal(ilu.perm_c,np.arange(n)):raise Reject('unexpected permutation')
        b=rng.normal(size=n);b1=rng.normal(size=n);basis=[]
        for mode,targets in [('max_fill',(0.,0.)),('adaptive',(.25,.15))]:
            L,l,wl=inverse(ilu.L,False,12,targets[0]);U,u,wu=inverse(ilu.U,True,24,targets[1]);x,r=solve(A,b,lambda v:U@(L@v))
            if not r['accepted']:raise Reject('failed policy solve')
            rec={'matrix':name,'mode':mode,'nnz_L':L.nnz,'nnz_U':U.nnz,'work':wl+wu,'max_row_defect_L':float(max(l)),'max_row_defect_U':float(max(u)),**r}
            if mode=='adaptive':
                L1=ilu.L.tocsr();U1=ilu.U.tocsr();L1.data*=rng.uniform(.99,1.01,L1.nnz);U1.data*=rng.uniform(.99,1.01,U1.nnz)
                RL,rl,rwl=inverse(L1,False,12,pattern=L,original=ilu.L,max_defect=max(.5,max(l)*1.25));RU,ru,rwu=inverse(U1,True,24,pattern=U,original=ilu.U,max_defect=max(.5,max(u)*1.25))
                _,_,bwl=inverse(L1,False,12,targets[0]);_,_,bwu=inverse(U1,True,24,targets[1]);_,fr=solve(A,b,lambda v:RU@(RL@v))
                if not fr['accepted']:raise Reject('failed frozen-refresh solve')
                rec.update({'refresh_work':rwl+rwu,'rebuild_work':bwl+bwu,'refresh_residual':fr['residual'],'refresh_iterations':fr['iterations']})
                # Actual stored payload only, not process memory. Count CSR indices,
                # row pointers and row exponents. Both inverse factors included.
                rec['payload_bytes']={'fp64':sum(M.indptr.nbytes+M.indices.nbytes+M.data.nbytes for M in (L,U))}
                for precision in ('fp32','fp16'):
                    rec['payload_bytes'][precision]=sum(M.indptr.nbytes+M.indices.nbytes+v.nbytes+ex.nbytes for M in (L,U) for _,v,ex in [pack(M,precision)])
                apply=lambda v:U@(L@v);x1,r1=solve(A,b1,apply)
                if not r1['accepted']:raise Reject('failed basis solve')
                A1=A+sp.eye(n)*.01;B=np.column_stack([x,x1])
                for kind,rhs in [('related',.75*b+.25*b1+.02*rng.normal(size=n)),('independent',rng.normal(size=n))]:
                    _,fresh=solve(A1,rhs,apply);_,reuse=solve(A1,rhs,apply,B)
                    if not fresh['accepted'] or not reuse['accepted']:raise Reject('failed recycling comparison')
                    recycling.append({'matrix':name,'rhs':kind,'fresh':fresh,'reuse':reuse})
            policies.append(rec)
    n=64;Q,_=la.qr(rng.normal(size=(n,n)));k=np.linspace(1.,3.,n);K=sp.csr_matrix(Q@np.diag(k)@Q.T)
    for kind in ('frequency','buckling'):
        mu=np.r_[6.,5.,4.,3.,2.8,2.6,2.4,2.2,np.linspace(1.7,.3,n-8)]
        if kind=='buckling':mu[8::2]*=-1.5
        B=sp.csr_matrix(Q@np.diag(k*mu)@Q.T);kw={'buckling':kind=='buckling','shift':3. if kind=='buckling' else 0.}
        r=block_iteration(K,B,**kw);expected=np.sort(1/mu[mu>0])[:3]
        if not r['accepted'] or not np.allclose(r['lambda'],expected,rtol=1e-8,atol=1e-10):raise Reject('wrong reduced-subspace eigenpairs')
        if block_iteration(K,B,max_steps=1,**kw)['accepted']:raise Reject('iteration budget not enforced')
        eigen.append({'kind':kind,'rows':n,'subspace_width':8,'wanted':3,**r})
    return {'policies':policies,'recycling':recycling,'eigen':eigen,'physical_gpu':False,'native_lis':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);a=p.parse_args();r=diagnostics();s=json.dumps(r,indent=2,allow_nan=False);print(s)
    if a.out:a.out.write_text(s+'\n')
