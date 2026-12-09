"""Bounded CPU research for LIS OpenCL v9-v15; not native LIS integration.
Only real, small, canonical CSR matrices. All acceptance uses physical residual.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import scipy.linalg as la


class Reject(RuntimeError):
    pass


class Budget:
    def __init__(self, limit=20_000_000):
        if not isinstance(limit, int) or not 1 <= limit <= 100_000_000:
            raise Reject('invalid work limit')
        self.left = limit

    def take(self, n=1):
        if n > self.left:
            raise Reject('work limit')
        self.left -= n


def matrix(A):
    if np.iscomplexobj(A) or np.iscomplexobj(getattr(A, 'data', None)):
        raise Reject('real only')
    A = sp.csr_matrix(A, dtype=np.float64, copy=True)
    if A.shape[0] != A.shape[1] or not 1 <= A.shape[0] <= 8192 or A.nnz > 1_000_000:
        raise Reject('matrix size')
    A.check_format(full_check=True)
    A.sum_duplicates(); A.sort_indices()
    if not np.isfinite(A.data).all():
        raise Reject('nonfinite matrix')
    return A


def factor(T, upper, budget):
    T = matrix(T)
    budget.take(T.nnz)
    rows = []
    for i in range(T.shape[0]):
        r = dict(zip(T.indices[T.indptr[i]:T.indptr[i+1]], T.data[T.indptr[i]:T.indptr[i+1]]))
        if not r.get(i, 0.) or any((j < i if upper else j > i) for j in r):
            raise Reject('invalid triangular factor')
        rows.append(r)
    return T, rows


def restricted_row(rows, i, pattern, upper, budget):
    # Row of T^{-1}: solve x T = e_i on the selected principal submatrix.
    x = dict.fromkeys(pattern, 0.); x[i] = 1.
    for j in sorted(pattern, reverse=not upper):
        x[j] /= rows[j][j]
        budget.take(len(rows[j]))
        for k, v in rows[j].items():
            if k != j and k in x:
                x[k] -= x[j]*v
    residual = {i: 1.}
    for j, v in x.items():
        budget.take(len(rows[j]))
        for k, a in rows[j].items():
            residual[k] = residual.get(k, 0.)-v*a
    vals = np.array([x[j] for j in sorted(pattern)])
    defect = np.linalg.norm(list(residual.values()))
    if not np.isfinite(vals).all() or not np.isfinite(defect):
        raise Reject('nonfinite inverse row')
    return vals, residual, float(defect)


def inverse(T, upper, cap=16, target=.2, *, pattern=None, original=None,
            max_defect=None, limit=20_000_000):
    """v9: residual-driven row fill. v10: frozen-pattern numeric refresh.
    A refresh requires exact canonical factor structure and a defect bound.
    A rejected refresh returns no result; caller may rebuild or use exact ILU.
    """
    if not isinstance(cap, int) or not 1 <= cap <= 64 or not 0 <= target < 1:
        raise Reject('inverse policy')
    budget = Budget(limit); T, rows = factor(T, upper, budget); n = T.shape[0]
    if pattern is not None:
        if original is None or max_defect is None or not np.isfinite(max_defect) or max_defect < 0:
            raise Reject('refresh requires explicit defect bound and original structure')
        old = matrix(original); pattern = matrix(pattern)
        if old.shape != T.shape or pattern.shape != T.shape or not np.array_equal(old.indptr,T.indptr) or not np.array_equal(old.indices,T.indices):
            raise Reject('factor structure changed')
    p=[0]; j=[]; a=[]; defects=[]
    for i in range(n):
        selected = {i} if pattern is None else set(pattern.indices[pattern.indptr[i]:pattern.indptr[i+1]])
        if i not in selected or len(selected)>cap or any((k<i if upper else k>i) for k in selected):
            raise Reject('invalid inverse pattern')
        while True:
            vals, residual, defect = restricted_row(rows,i,selected,upper,budget)
            if pattern is not None:
                if defect > max_defect:
                    raise Reject('refresh defect bound')
                break
            if defect <= target or len(selected)>=cap:
                break
            choices = [(abs(v),-k) for k,v in residual.items() if k not in selected and v != 0.]
            if not choices: break
            selected.add(-max(choices)[1])
        j.extend(sorted(selected)); a.extend(vals); p.append(len(j)); defects.append(defect)
    M=sp.csr_matrix((a,j,p),shape=T.shape)
    return M, np.asarray(defects), limit-budget.left


def pack(M, precision):
    """v11: per-row power-of-two scaled FP16/FP32 values, FP64 decode.
    Indices remain int32; explicit zeros retained. Not GPU timing evidence.
    """
    M=matrix(M)
    if precision not in ('fp16','fp32'): raise Reject('storage precision')
    dtype=np.float16 if precision=='fp16' else np.float32
    e=np.zeros(M.shape[0],dtype=np.int16); v=np.empty(M.nnz,dtype=dtype)
    for i in range(M.shape[0]):
        s=slice(M.indptr[i],M.indptr[i+1]); a=M.data[s]
        if len(a):
            _, exp=np.frexp(np.max(np.abs(a))); e[i]=exp
            v[s]=np.ldexp(a,-int(exp)).astype(dtype)
    decoded=np.ldexp(v.astype(np.float64),np.repeat(e,np.diff(M.indptr)).astype(int))
    if not np.isfinite(decoded).all(): raise Reject('packed overflow')
    return sp.csr_matrix((decoded,M.indices.copy(),M.indptr.copy()),shape=M.shape),v,e


def solve(A,b,apply,U=None,tol=1e-8):
    """v14 reference: right-preconditioned GMRES, optionally projected recycle.
    Recompute A*U and its QR for every matrix; no stale C cache. Rejected
    augmented trial retries without recycle. Return physical residual, not
    the projected stopping criterion. CPU implementation, not GPU FGCRO-DR.
    """
    A=matrix(A); b=np.asarray(b,dtype=float); n=A.shape[0]
    if b.shape!=(n,) or not np.isfinite(b).all() or not 0<tol<1:
        raise Reject('rhs/tolerance')
    bn=np.linalg.norm(b)
    if not np.isfinite(bn) or bn==0: raise Reject('rhs norm')
    def attempt(U):
        x0=np.zeros(n); V=C=None
        if U is not None:
            U=np.asarray(U,dtype=float)
            if U.ndim!=2 or U.shape[0]!=n or not 1<=U.shape[1]<=min(n,16) or not np.isfinite(U).all():
                raise Reject('invalid recycle basis')
            C,R=la.qr(A@U,mode='economic'); sv=la.svdvals(R)
            if sv[-1]<=1e-12*sv[0] or sv[0]==0: raise Reject('rank-deficient recycle basis')
            V=la.solve_triangular(R,U.T,trans='T').T; x0=V@(C.T@b)
        def projected(y):
            z=apply(y)
            return z if V is None else z-V@(C.T@(A@z))
        rhs=b-A@x0; history=[]
        op=sla.LinearOperator(A.shape,matvec=lambda y:A@projected(y),dtype=float)
        y,info=sla.gmres(op,rhs,restart=min(80,n),maxiter=12,rtol=tol*.1,atol=0,
                         callback=history.append,callback_type='pr_norm')
        x=x0+projected(y); residual=float(np.linalg.norm(b-A@x)/bn)
        return x,{'iterations':len(history),'residual':residual,'accepted':bool(info==0 and np.isfinite(residual) and residual<=tol),'recycled':U is not None}
    if U is not None:
        try:
            x,r=attempt(U)
            if r['accepted']: return x,r
        except Reject:
            pass
        x,r=attempt(None); r['recycle_rejected']=True; return x,r
    return attempt(None)


def block_spmm(A,X,chunk=8):
    """v15 reference: bounded-width block sparse product, no dense A."""
    A=matrix(A); X=np.asarray(X,dtype=float)
    if X.ndim!=2 or X.shape[0]!=A.shape[1] or not 1<=X.shape[1]<=32 or not 1<=chunk<=16 or not np.isfinite(X).all():
        raise Reject('block shape')
    Y=np.concatenate([A@X[:,i:i+chunk] for i in range(0,X.shape[1],chunk)],axis=1)
    if not np.isfinite(Y).all(): raise Reject('nonfinite block product')
    return Y


def ritz(K,B,V,buckling=False):
    """v15 projected generalized Ritz pairs: K SPD; B mass or signed G.
    For buckling solve G x=mu K x, then lambda=1/mu; retain positive mu.
    Return physical residuals of the original pencil for every pair.
    """
    K=matrix(K); B=matrix(B); V=np.asarray(V,dtype=float)
    if K.shape!=B.shape or V.ndim!=2 or V.shape[0]!=K.shape[0] or not 1<=V.shape[1]<=min(K.shape[0],32) or not np.isfinite(V).all():
        raise Reject('pencil shape')
    for A in (K,B):
        D=A-A.T
        if D.nnz and np.max(np.abs(D.data))>1e-12*max(1.,np.max(np.abs(A.data))):
            raise Reject('non-symmetric pencil')
    Q,R=la.qr(V,mode='economic'); sv=la.svdvals(R)
    if sv[-1]<=1e-12*sv[0] or sv[0]==0: raise Reject('rank-deficient subspace')
    KQ=block_spmm(K,Q); BQ=block_spmm(B,Q); k=Q.T@KQ; b=Q.T@BQ
    k=(k+k.T)*.5; b=(b+b.T)*.5
    if buckling:
        mu,W=la.eigh(b,k); keep=mu>1e-12*max(1.,np.max(abs(mu))); lam=1/mu[keep]; W=W[:,keep]
    else: lam,W=la.eigh(k,b)
    order=np.argsort(lam); lam=lam[order]; X=Q@W[:,order]
    if len(lam)==0: raise Reject('no positive buckling modes')
    AX=block_spmm(K,X); BX=block_spmm(B,X)
    res=np.linalg.norm(AX-BX*lam,axis=0)/(np.linalg.norm(AX,axis=0)+abs(lam)*np.linalg.norm(BX,axis=0))
    if not np.isfinite(res).all(): raise Reject('nonfinite eigen residual')
    return lam,X,res

def fsai(A, cap=16, limit=20_000_000):
    """Bounded lower factorized approximate inverse G, M^-1=G.T@G.

    The caller must establish SPD for CG; local Cholesky checks do not
    certify global SPD. Select largest normalized lower neighbors.
    Each restricted principal solve is normalized by sqrt(y_i).
    """
    if not isinstance(cap,int) or not 1<=cap<=64:
        raise Reject('FSAI cap')
    A=matrix(A); n=A.shape[0]; budget=Budget(limit); budget.take(A.nnz)
    D=A-A.T
    if D.nnz and np.any(D.data!=0.):
        raise Reject('FSAI requires symmetric matrix')
    diag=A.diagonal()
    if not np.all(diag>0):
        raise Reject('FSAI nonpositive diagonal')
    p=[0]; j=[]; v=[]
    for i in range(n):
        a,b=A.indptr[i:i+2]
        candidates=[]
        for k,w in zip(A.indices[a:b],A.data[a:b]):
            if k<i and w:
                score=abs(w)/np.sqrt(diag[k])/np.sqrt(diag[i])
                if not np.isfinite(score): raise Reject('FSAI score')
                candidates.append((-score,int(k)))
        budget.take((b-a)*max(1,(int(b-a)).bit_length()))
        cols=sorted([k for _,k in sorted(candidates)[:cap-1]]+[i])
        m=len(cols); budget.take(m*m*m+m*max(1,A.nnz//n))
        local=A[cols,:][:,cols].toarray()
        rhs=np.zeros(m); rhs[-1]=1.
        try:
            y=la.cho_solve(la.cho_factor(local,lower=True),rhs)
        except (la.LinAlgError,ValueError) as exc:
            raise Reject('FSAI local SPD failure') from exc
        if not np.isfinite(y).all() or y[-1]<=0.:
            raise Reject('FSAI invalid restricted row')
        row=y/np.sqrt(y[-1])
        if not np.isfinite(row).all() or row[-1]<=0.:
            raise Reject('FSAI normalization')
        j.extend(cols); v.extend(row); p.append(len(j))
    return sp.csr_matrix((v,j,p),shape=A.shape),limit-budget.left


def tns(T, upper, rhs, degree=2, limit=20_000_000):
    """Truncated triangular Neumann/Jacobi series; no exact triangular solve.

    x_0=D^-1 b; x_{k+1}=D^-1(b-E*x_k), T=D+E.
    Fixed degree keeps the operator linear for a given factor.
    """
    if not isinstance(degree,int) or not 0<=degree<=64:
        raise Reject('TNS degree')
    budget=Budget(limit); T,_=factor(T,upper,budget)
    n=T.shape[0]; rhs=np.asarray(rhs)
    if np.iscomplexobj(rhs) or rhs.shape!=(n,) or not np.isfinite(rhs).all():
        raise Reject('TNS rhs')
    d=T.diagonal(); budget.take(n+degree*(T.nnz+2*n))
    E=T-sp.diags(d,format='csr')
    with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
        x=rhs/d
        for _ in range(degree):
            x=(rhs-E@x)/d
            if not np.isfinite(x).all(): raise Reject('TNS overflow')
    if not np.isfinite(x).all(): raise Reject('TNS overflow')
    return x,limit-budget.left
