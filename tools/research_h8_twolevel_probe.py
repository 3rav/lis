#!/usr/bin/env python3
"""Independent two-level H8 local ILU reference; not LIS MFAMG or GPU.
Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tools/research_h8_twolevel_probe.py.
"""
import argparse
import csv
from itertools import product
import math
from pathlib import Path
from time import perf_counter
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def fixture(side, contrast, penalty):
    signs = np.array(list(product((-1, 1), repeat=3)))[:, ::-1]
    nu = .3
    mu = 1/(2*(1+nu))
    lam = nu/((1+nu)*(1-2*nu))
    D = np.zeros((6,6))
    D[:3,:3] = lam + 2*mu*np.eye(3)
    D[3:,3:] = mu*np.eye(3)
    K = np.zeros((24,24))
    g = 1/math.sqrt(3)
    for xi,eta,zeta in product((-g,g),repeat=3):
        B = np.zeros((6,24))
        for q,(sx,sy,sz) in enumerate(signs):
            dx = sx*(1+sy*eta)*(1+sz*zeta)/4
            dy = sy*(1+sx*xi)*(1+sz*zeta)/4
            dz = sz*(1+sx*xi)*(1+sy*eta)/4
            a = 3*q
            B[0,a]=dx; B[1,a+1]=dy; B[2,a+2]=dz
            B[3,a]=dy; B[3,a+1]=dx; B[4,a+1]=dz; B[4,a+2]=dy
            B[5,a]=dz; B[5,a+2]=dx
        K += B.T@D@B/8
    K = (K+K.T)/2
    nodes = [(x,y,z) for z in range(side) for y in range(side) for x in range(1,side)]
    free = {p:i for i,p in enumerate(nodes)}
    n = 3*len(nodes)
    ii=[]; jj=[]; vv=[]
    for z,y,x in product(range(side-1),repeat=3):
        ids = [free.get((x+(sx+1)//2,y+(sy+1)//2,z+(sz+1)//2),-1) for sx,sy,sz in signs]
        dofs = np.array([3*i+d if i>=0 else -1 for i in ids for d in range(3)])
        mask=dofs>=0; dd=dofs[mask]
        a=K[np.ix_(mask,mask)]*(contrast if x>=(side-1)//2 else 1.)
        ii.extend(np.repeat(dd,len(dd))); jj.extend(np.tile(dd,len(dd))); vv.extend(a.ravel())
    if penalty:
        for i in range(1,side-1):
            a=3*free[(side-1,i,1)]; b=3*free[(side//2,side-1-i,side-2)]
            ii.extend([a,b,a,b]); jj.extend([a,b,b,a]); vv.extend([penalty,penalty,-penalty,-penalty])
    A=sp.coo_matrix((vv,(ii,jj)),shape=(n,n)).tocsr(); A.eliminate_zeros()
    assert np.max(np.abs((A-A.T).data),initial=0)<1e-10 and np.all(A.diagonal()>0)
    x=np.sin(.17*np.arange(n)+.2); b=A@x
    return A,b,np.array(nodes)


def coarse_basis(nodes, d, width):
    # Geometric aggregates independent of ILU partition cuts. Local SVD
    # removes dependent rigid modes on degenerate boundary aggregates.
    tags=(nodes-nodes.min(axis=0))//width
    _,inv=np.unique(tags,axis=0,return_inverse=True)
    rr=[]; cc=[]; vv=[]; nc=0
    for group in range(inv.max()+1):
        ids=np.flatnonzero(inv==group)
        xyz=nodes[ids]-nodes[ids].mean(axis=0)
        R=np.zeros((len(ids),3,6)); R[:,:,:3]=np.eye(3)
        x,y,z=xyz.T
        R[:,1,3]=-z; R[:,2,3]=y; R[:,0,4]=z; R[:,2,4]=-x
        R[:,0,5]=-y; R[:,1,5]=x
        dofs=(3*ids[:,None]+np.arange(3)).ravel()
        U,s,_=np.linalg.svd(R.reshape(-1,6)/d[dofs,None],full_matrices=False)
        rank=np.count_nonzero(s>s[0]*1e-12)
        rr.extend(np.repeat(dofs,rank)); cc.extend(np.tile(np.arange(nc,nc+rank),len(dofs)))
        vv.extend(U[:,:rank].ravel()); nc+=rank
    P=sp.csr_matrix((vv,(rr,cc)),shape=(len(d),nc)); P.eliminate_zeros()
    assert np.max(np.abs((P.T@P-sp.eye(nc)).data),initial=0)<1e-12
    return P


def run(side, output):
    rows=[]
    for name,contrast,penalty in [('uniform',1.,0.),('contrast',1e4,0.),('penalty',1e4,1e4)]:
        A,b,nodes=fixture(side,contrast,penalty); n=A.shape[0]
        d=1/np.sqrt(A.diagonal()); S=sp.diags(d); C=(S@A@S).tocsc()
        # Coarse-first multiplicative correction: z=Q r+B(r-A Q r).
        # Work in scaled coordinates but certify the original physical system.
        t=perf_counter(); P=coarse_basis(nodes,d,3)
        Ac=(P.T@C@P).tocsc(); cf=sla.splu(Ac)
        coarse_setup=perf_counter()-t
        def Q(r): return P@cf.solve(P.T@r)
        for groups in (1,2,4,8,len(nodes)):
            cuts=np.linspace(0,len(nodes),groups+1,dtype=int)*3
            t=perf_counter(); fs=[]
            for l,u in zip(cuts[:-1],cuts[1:]):
                fs.append(sla.spilu(C[l:u,l:u].tocsc(),drop_tol=.005,fill_factor=8,
                                    permc_spec='NATURAL',diag_pivot_thresh=0.))
            setup=perf_counter()-t
            def B(r):
                w=np.empty_like(r)
                for f,l,u in zip(fs,cuts[:-1],cuts[1:]): w[l:u]=f.solve(r[l:u])
                return w
            for policy in ('local','coarse-first'):
                def apply(r):
                    v=d*r
                    if policy=='local': return d*B(v)
                    q=Q(v)
                    return d*(q+B(v-C@q))
                op=sla.LinearOperator((n,n),matvec=lambda y:A@apply(y),dtype=np.float64)
                its=[]; t=perf_counter()
                y,info=sla.gmres(op,b,restart=80,maxiter=240,rtol=1e-8,atol=0.,
                                 callback=lambda r:its.append(r),callback_type='legacy')
                solve=perf_counter()-t
                res=np.linalg.norm(b-A@apply(y))/np.linalg.norm(b)
                row=dict(side=side,fixture=name,rows=n,nnz=A.nnz,partitions=groups,
                         max_rows=int(np.max(np.diff(cuts))),policy=policy,
                         local_factor_nnz=sum(f.L.nnz+f.U.nnz for f in fs),
                         coarse_rows=P.shape[1] if policy!='local' else 0,
                         coarse_factor_nnz=cf.L.nnz+cf.U.nnz if policy!='local' else 0,
                         transfer_nnz=P.nnz if policy!='local' else 0,
                         iterations=len(its),residual=res,info=info,
                         local_setup_s=setup,coarse_setup_s=coarse_setup if policy!='local' else 0.,solve_s=solve)
                rows.append(row)
                print(name,groups,policy,len(its),f'{res:.3g}',info,flush=True)
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    assert len(rows)==30 and all(r['info']==0 and np.isfinite(r['residual']) and r['residual']<=1e-8 for r in rows)
    print('PASS: 30 independent CPU certificates; not LIS MFAMG or hardware evidence')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--side',type=int,choices=(6,8),default=8)
    parser.add_argument('--output',type=Path,default=Path('h8-twolevel.csv'))
    args=parser.parse_args(); run(args.side,args.output)
