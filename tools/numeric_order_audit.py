#!/usr/bin/env python3
"""Validate an external permutation using LIS symbolic full LU and original CSR residual."""
import argparse
import pathlib
import subprocess
import tempfile
import numpy as np
import scipy.sparse as sp
from scipy.io import mmread
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('worker');p.add_argument('matrix');p.add_argument('perm');p.add_argument('--binary',action='store_true');p.add_argument('--log',required=True)
a=p.parse_args()
if a.binary:
 with open(a.matrix,'rb') as f:
  n,nz=map(int,np.fromfile(f,np.int32,2)); ptr=np.fromfile(f,np.int32,n+1);idx=np.fromfile(f,np.int32,nz);v=np.fromfile(f,np.float64,nz)
 A=sp.csr_matrix((v,idx,ptr),shape=(n,n))
else:
 A=mmread(a.matrix).tocsr();n=A.shape[0]
A.sum_duplicates();A.sort_indices()
perm=np.fromfile(a.perm,np.int32)
if A.shape!=(n,n) or len(perm)!=n or not np.array_equal(np.sort(perm),np.arange(n)) or not np.isfinite(A.data).all():raise ValueError('invalid matrix or permutation')
truth=0.5+0.1*(np.arange(n)%13);b=A@truth
P=A[perm,:][:,perm].tocsr();P.sort_indices()
with tempfile.TemporaryDirectory() as tmp:
 path=pathlib.Path(tmp)/'matrix.bin'
 with path.open('wb') as f:
  np.array([n,P.nnz],np.int32).tofile(f);P.indptr.astype(np.int32).tofile(f);P.indices.astype(np.int32).tofile(f);P.data.astype(np.float64).tofile(f)
 del P
 with open(a.log,'w') as log:
  r=subprocess.run(['/usr/bin/time','-f','RESOURCE elapsed=%e rss_kib=%M exit=%x',str(pathlib.Path(a.worker).resolve()),str(path)],input=b[perm].astype(np.float64).tobytes(),stdout=subprocess.PIPE,stderr=log,timeout=150)
 if r.returncode or len(r.stdout)!=8*n:raise RuntimeError('LIS solve failed; inspect log')
 x=np.empty(n);x[perm]=np.frombuffer(r.stdout,np.float64)
 res=np.linalg.norm(A@x-b)/np.linalg.norm(b);err=np.linalg.norm(x-truth)/np.linalg.norm(truth)
 print('CERT n=%d residual=%.12g known_error=%.12g'%(n,res,err))
 if not np.isfinite(res) or res>1e-10 or not np.isfinite(err) or err>1e-7:raise RuntimeError('certification failed')
