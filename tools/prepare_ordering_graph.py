#!/usr/bin/env python3
"""Convert a trusted local binary CSR (int32 n,nnz,ptr,index; optional values),
or Matrix Market matrix, to a canonical symmetric structural graph.
Retain stored zero positions; remove only diagonal entries. No private inputs bundled.
"""
import argparse
import numpy as np
import scipy.sparse as sp
from scipy.io import mmread
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('input');p.add_argument('output');p.add_argument('--binary',action='store_true');p.add_argument('--rcm-output')
a=p.parse_args()
if a.binary:
 with open(a.input,'rb') as f:
  n,nz=map(int,np.fromfile(f,dtype=np.int32,count=2)); ptr=np.fromfile(f,np.int32,n+1);idx=np.fromfile(f,np.int32,nz)
 if n<=0 or nz<=0 or len(ptr)!=n+1 or len(idx)!=nz or ptr[0]!=0 or ptr[-1]!=nz or np.any(np.diff(ptr)<0) or np.any(idx<0) or np.any(idx>=n):raise ValueError('bad CSR')
 A=sp.csr_matrix((np.ones(nz,dtype=np.int8),idx,ptr),shape=(n,n))
else:
 A=mmread(a.input).tocsr(); n=A.shape[0]
 if A.shape!=(n,n):raise ValueError('not square')
 A.data=np.ones(A.nnz,dtype=np.int8)
A.sum_duplicates();A.data[:]=1
G=A.maximum(A.T).tocsr();del A
G.setdiag(0);G.eliminate_zeros();G.sort_indices()
if n>=2**31-1 or G.nnz>=2**31-1:raise ValueError('int32 limit')
with open(a.output,'wb') as f:
 np.array([n,G.nnz],dtype=np.int32).tofile(f);G.indptr.astype(np.int32).tofile(f);G.indices.astype(np.int32).tofile(f)
if a.rcm_output:sp.csgraph.reverse_cuthill_mckee(G,symmetric_mode=True).astype(np.int32).tofile(a.rcm_output)
print('n=%d graph_offdiag=%d'%(n,G.nnz))
