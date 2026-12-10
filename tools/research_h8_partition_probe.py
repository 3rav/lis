#!/usr/bin/env python3
"""Independent ViennaCL-inspired subdomain ILU reference, not LIS or GPU.

Optional research dependencies: NumPy and SciPy. Run with
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tools/research_h8_partition_probe.py
The element assembly uses NumPy, so rounding and explicit zero removal may
produce different nnz than test/bench_opencl_h8_study.py. Do not equate
SciPy spilu with LIS ILUTP or compare these CPU times with device profiles.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from time import perf_counter
from itertools import product
import math

side=8
signs=np.array([(x,y,z) for z in (-1,1) for y in (-1,1) for x in (-1,1)])
nu=.3; mu=1/(2*(1+nu)); lam=nu/((1+nu)*(1-2*nu)); D=np.zeros((6,6))
D[:3,:3]=lam; D[:3,:3]+=2*mu*np.eye(3); D[3:,3:]=mu*np.eye(3)
K=np.zeros((24,24))
for xi,eta,zeta in product((-1/math.sqrt(3),1/math.sqrt(3)),repeat=3):
    B=np.zeros((6,24))
    for q,(sx,sy,sz) in enumerate(signs):
        dx=sx*(1+sy*eta)*(1+sz*zeta)/4; dy=sy*(1+sx*xi)*(1+sz*zeta)/4
        dz=sz*(1+sx*xi)*(1+sy*eta)/4; a=3*q
        B[0,a]=dx;B[1,a+1]=dy;B[2,a+2]=dz;B[3,a]=dy;B[3,a+1]=dx
        B[4,a+1]=dz;B[4,a+2]=dy;B[5,a]=dz;B[5,a+2]=dx
    K+=B.T@D@B/8
K=(K+K.T)/2
nodes=[(x,y,z) for z in range(side) for y in range(side) for x in range(1,side)]
free={p:i for i,p in enumerate(nodes)}; n=3*len(nodes)
for name,contrast,penalty in [('uniform',1.,0.),('contrast',1e4,0.),('penalty',1e4,1e4)]:
    ii=[];jj=[];vv=[]
    for z,y,x in product(range(side-1),repeat=3):
        ids=np.array([free.get((x+(sx+1)//2,y+(sy+1)//2,z+(sz+1)//2),-1)
                      for sx,sy,sz in signs])
        dofs=np.array([3*i+d if i>=0 else -1 for i in ids for d in range(3)])
        mask=dofs>=0; dd=dofs[mask]
        a=K[np.ix_(mask,mask)]*(contrast if x>=(side-1)//2 else 1.)
        ii.extend(np.repeat(dd,len(dd)));jj.extend(np.tile(dd,len(dd)));vv.extend(a.ravel())
    if penalty:
        for i in range(1,side-1):
            a=3*free[(side-1,i,1)]; b=3*free[(side//2,side-1-i,side-2)]
            ii.extend([a,b,a,b]);jj.extend([a,b,b,a]);vv.extend([penalty,penalty,-penalty,-penalty])
    A=sp.coo_matrix((vv,(ii,jj)),shape=(n,n)).tocsr()
    A.eliminate_zeros()
    assert np.max(np.abs((A-A.T).data),initial=0)<1e-10
    x=np.sin(.17*np.arange(n)+.2); b=A@x
    d=1/np.sqrt(A.diagonal()); S=sp.diags(d); C=(S@A@S).tocsc()
    print(name,n,A.nnz,flush=True)
    for groups in [1,2,4,8,len(nodes)]:
        # Whole z slabs, or one block per physical node. No cross-block entries.
        cuts=np.linspace(0,len(nodes),groups+1,dtype=int)*3
        t=perf_counter(); fs=[]; nfact=0
        for l,u in zip(cuts[:-1],cuts[1:]):
            f=sla.spilu(C[l:u,l:u].tocsc(),drop_tol=.005,fill_factor=8,
                        permc_spec='NATURAL',diag_pivot_thresh=0.)
            fs.append(f);nfact+=f.L.nnz+f.U.nnz
        setup=perf_counter()-t
        def apply(r):
            v=d*r; w=np.empty_like(v)
            for f,l,u in zip(fs,cuts[:-1],cuts[1:]):w[l:u]=f.solve(v[l:u])
            return d*w
        op=sla.LinearOperator((n,n),matvec=lambda y:A@apply(y),dtype=np.float64)
        its=[];t=perf_counter()
        y,info=sla.gmres(op,b,restart=80,maxiter=240,rtol=1e-8,atol=0.,
                        callback=lambda r:its.append(r),callback_type='legacy')
        rt=perf_counter()-t
        res=np.linalg.norm(b-A@apply(y))/np.linalg.norm(b)
        print(f'  partitions={groups} max_rows={np.max(np.diff(cuts))} factor_nnz={nfact} iterations={len(its)} residual={res:.10g} info={info} setup={setup:.5f} solve={rt:.5f}',flush=True)
