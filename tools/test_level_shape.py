#!/usr/bin/env python3
"""Independent clique-elimination reference for level shape, including isolates."""
import pathlib, subprocess, sys, tempfile
import numpy as np
import scipy.sparse as sp
worker=str(pathlib.Path(sys.argv[1]).resolve());rng=np.random.default_rng(42);cases=0
with tempfile.TemporaryDirectory() as d:
 g=pathlib.Path(d)/'graph';p=pathlib.Path(d)/'perm'
 for n in (1,5,12,24):
  for density in (0.,.12,.4,.8,1.):
   adj=np.triu(rng.random((n,n))<density,1);adj|=adj.T
   csr=sp.csr_matrix(adj)
   np.array([n,csr.nnz,*csr.indptr,*csr.indices],dtype=np.int32).tofile(g)
   for perm in (np.arange(n),rng.permutation(n)):
    perm.astype(np.int32).tofile(p)
    work=adj[np.ix_(perm,perm)].copy();levels=np.zeros(n,dtype=int);lower=0
    for i in range(n):
     neighbors=np.flatnonzero(work[i]);lower+=len(neighbors)
     levels[neighbors]=np.maximum(levels[neighbors],levels[i]+1)
     work[np.ix_(neighbors,neighbors)]=True;np.fill_diagonal(work,False);work[i,:]=False;work[:,i]=False
    w=np.bincount(levels)
    r=subprocess.run([worker,str(g),str(p)],capture_output=True,text=True,check=True,timeout=10)
    actual={k:int(v) for k,v in (s.split('=') for s in r.stdout.split()[1:])}
    expected=dict(n=n,factor_offdiag=2*lower,levels=len(w),max_width=int(w.max()),rows_width_ge4=int(w[w>=4].sum()),rows_width_ge8=int(w[w>=8].sum()))
    assert actual==expected,(n,density,actual,expected)
    cases+=1
 print(f'PASS {cases} independent level-shape checks')
