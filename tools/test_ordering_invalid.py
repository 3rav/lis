#!/usr/bin/env python3
"""Reject malformed input without entering the elimination traversal."""
import pathlib, subprocess, sys, tempfile
import numpy as np
worker=str(pathlib.Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as d:
 g=pathlib.Path(d)/'graph'; p=pathlib.Path(d)/'perm'
 def write(n,ptr,idx):
  np.array([n,len(idx),*ptr,*idx],dtype=np.int32).tofile(g)
 def reject(mode='natural',cap='100',extra=()):
  r=subprocess.run([worker,str(g),mode,cap,*extra],capture_output=True,timeout=10)
  assert r.returncode==2,(r.returncode,r.stdout,r.stderr)
 write(3,[0,1,1,1],[1]);reject() # asymmetric
 write(3,[0,1,2,2],[0,0]);reject() # diagonal
 write(3,[0,2,3,3],[1,1,0]);reject() # duplicate
 write(3,[0,1,3,2],[1,0]);reject() # bad pointer
 write(3,[0,1,2,2],[3,0]);reject() # invalid index
 write(3,[0,1,2,2],[1,0]);reject(cap='100junk');reject(cap='-1')
 np.array([0,0,2],dtype=np.int32).tofile(p);reject('rcm',extra=(str(p),))
 write(3,[0,0,0,0],[])
 r=subprocess.run([worker,str(g),'natural','100'],capture_output=True,text=True,check=True)
 assert 'status=exact factor_offdiag=0' in r.stdout
 for mode in ('native','guarded'):
  r=subprocess.run([worker,str(g),mode,'100'],capture_output=True,text=True,check=True)
  assert 'status=exact factor_offdiag=0' in r.stdout
  write(3,[0,1,1,1],[1]);reject(mode)
  write(3,[0,0,0,0],[])
 print('PASS malformed input checks and empty graph for native and guarded modes')
