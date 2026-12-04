#!/usr/bin/env python3
"""Independent small-graph reference: explicit clique elimination."""
import argparse
import pathlib
import re
import subprocess
import tempfile
import numpy as np
import scipy.sparse as sp
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('audit');p.add_argument('--metis',action='store_true');a=p.parse_args()
worker=str(pathlib.Path(a.audit).resolve());rng=np.random.default_rng(42);cases=0
for n in (5,12,24):
 for density in (.12,.4,.8):
  adj=np.triu(rng.random((n,n))<density,1);adj|=adj.T
  # Include a path so even sparse samples are connected.
  for i in range(n-1):adj[i,i+1]=adj[i+1,i]=True
  G=sp.csr_matrix(adj)
  with tempfile.TemporaryDirectory() as tmp:
   graph=pathlib.Path(tmp)/'g.bin';permfile=pathlib.Path(tmp)/'p.bin'
   with graph.open('wb') as f:
    np.array([n,G.nnz],np.int32).tofile(f);G.indptr.astype(np.int32).tofile(f);G.indices.astype(np.int32).tofile(f)
   counts={}
   for mode in ['natural','rcm','md','native','guarded']+(['nd'] if a.metis else []):
    if mode=='rcm':sp.csgraph.reverse_cuthill_mckee(G,symmetric_mode=True).astype(np.int32).tofile(permfile)
    r=subprocess.run([worker,str(graph),mode,str(n*n),str(permfile)],capture_output=True,text=True,check=True)
    match=re.search(r'status=exact factor_offdiag=(\d+)',r.stdout);assert match,r.stdout
    perm=np.fromfile(permfile,np.int32);assert np.array_equal(np.sort(perm),np.arange(n))
    work=adj.copy();count=0
    for v in perm:
     neighbors=np.flatnonzero(work[v]);count+=len(neighbors)
     work[np.ix_(neighbors,neighbors)]=True;np.fill_diagonal(work,False);work[v,:]=False;work[:,v]=False
    assert 2*count==int(match[1]),(n,mode,count,r.stdout)
    counts[mode]=2*count
    cases+=1
   assert counts['guarded']<=min(counts['md'],counts['native']),counts
   for mode in ('native','guarded'):
    exact=counts[mode]
    r=subprocess.run([worker,str(graph),mode,str(exact)],capture_output=True,text=True,check=True)
    assert f'status=exact factor_offdiag={exact}' in r.stdout,r.stdout
    r=subprocess.run([worker,str(graph),mode,str(exact-1)],capture_output=True,text=True)
    assert r.returncode==1,(mode,r.stdout,r.stderr)
    cases+=2
   r=subprocess.run([worker,str(graph),'natural','2'],capture_output=True,text=True)
   assert r.returncode==1 and 'status=over_cap' in r.stdout
   cases+=1
print(f'PASS {cases} independent symbolic count and cap checks')
