#!/usr/bin/env python3
"""Pinned LIS e9d86654 cold-solve benchmark v2. Native Windows MSYS2 UCRT64; no installs."""
import argparse, csv, hashlib, io, json, math, os, platform, re, shutil, statistics, subprocess, sys, tempfile, time, zipfile
from pathlib import Path

COMMIT='e9d8665409d26b76ed78383144444caf1692089a'
BUNDLE_SHA='65b1f48b5553088b06059dcbc4ef2ea7a90f12c4ebd115a414601edc48bfd79f'
BRANCH='review/opencl-ccx-cleanup-20261210'
DEVICE=re.compile(r'^LIS OpenCL: device type=(\w+) vendor=(.*?) name=(.*?) driver=(.*)$',re.M)
PROFILES={
 'cg': [('cpu',{}),('csr',{'LIS_OPENCL_SPMV':'scalar'}),('sell',{'LIS_OPENCL_SPMV':'sell'}),('sell-tune',{'LIS_OPENCL_SPMV':'sell-tune'})],
 'fgmres': [('cpu',{}),('exact-ilut',{'LIS_OPENCL_SPMV':'scalar'}),('isai',{'LIS_OPENCL_SPMV':'scalar','LIS_OPENCL_ILU_NATIVE_ISAI':'1'}),('tns-2',{'LIS_OPENCL_SPMV':'scalar','LIS_OPENCL_ILU_TNS_DEGREE':'2'})],
 'fsai': [('cpu',{}),('csr-jacobi',{'LIS_OPENCL_SPMV':'scalar'}),('fsai-3',{'LIS_OPENCL_SPMV':'scalar','LIS_OPENCL_FSAI_CAP':'3'}),('fsai-8',{'LIS_OPENCL_SPMV':'scalar','LIS_OPENCL_FSAI_CAP':'8'})]}
FIELDS='matrix group profile repeat rows nnz iterations status residual independent_residual wall_s lis_s iteration_s precon_s process_s valid actual detail exit_code reason stdout_sha256 stderr_sha256'.split()

def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
 return h.hexdigest()

def is_radeon(log):
 rows=DEVICE.findall(log)
 return bool(rows) and all(t=='GPU' and re.search(r'AMD|Advanced Micro Devices|ATI Technologies',v,re.I) and re.search(r'\b(?:gfx1200|RX\s+9060\s+XT)\b',n,re.I) for t,v,n,d in rows)

def parse(stdout,log,profile,method,precon,tol,rc):
 lines=stdout.splitlines(); starts=[i for i,l in enumerate(lines) if l.startswith('requested,solver,precon,rows,nnz,')]
 if len(starts)!=1: raise ValueError('missing or duplicate benchmark CSV header')
 rows=list(csv.DictReader(io.StringIO('\n'.join(lines[starts[0]:]))))
 if len(rows)!=1: raise ValueError('expected one benchmark CSV row')
 x=rows[0]; cpu=profile=='cpu'; why=[]
 if (x['requested'],x['solver'],x['precon'])!=('cpu' if cpu else 'opencl',method,precon): why.append('wrong requested method')
 row={k:int(x[k]) for k in ('rows','nnz','iterations','status')}
 row.update({k:float(x[k]) for k in ('wall_s','lis_s','iteration_s','precon_s')})
 row.update(residual=float(x['relative_residual']),independent_residual=float(x['independent_relative_residual']))
 numerical=rc==0 and row['status']==0 and row['rows']>0 and row['nnz']>0 and row['iterations']>=0 and all(math.isfinite(row[k]) and 0<=row[k]<=tol for k in ('residual','independent_residual'))
 if not numerical: why.append('solver status or residual failed')
 if not all(math.isfinite(row[k]) and row[k]>=0 for k in ('wall_s','lis_s','iteration_s','precon_s')) or row['wall_s']<=0: why.append('invalid timer')
 cert=re.findall(r'^LIS OpenCL: resident '+method.upper()+r' certified in (\d+) iterations\s*$',log,re.M)
 resident=bool(cert) and is_radeon(log)
 detail='';actual='cpu' if cpu else ('resident-radeon' if resident else 'fallback-or-unconfirmed')
 if cpu:
  if DEVICE.search(log) or cert: why.append('unexpected device in CPU reference')
 else:
  if not resident or len(cert)!=1 or int(cert[0])!=row['iterations']: why.append('missing matching RX 9060 XT resident certificate')
  # Verify the requested algorithm actually ran, not merely a resident alternative.
  if profile=='sell':
   if not re.search(r'SELL launches=[1-9]\d* .*fallback=0 ',log): why.append('explicit SELL not executed without fallback')
  if profile=='sell-tune':
   m=re.findall(r'FP64 SELL tune baseline_s=\S+ selected_s=\S+ choice=([0134]) C=(\d+) sigma=(\d+) candidates=(\d+)',log)
   if len(m)!=1 or int(m[0][3])<1: why.append('missing nonempty SELL tuning evidence')
   else:
    choice,c,sigma,_=m[0]; detail=f'choice={choice} C={c} sigma={sigma}'
    if choice=='4' and not re.search(r'SELL launches=[1-9]\d* .*fallback=0 ',log): why.append('tuner selected SELL but did not execute it without fallback')
  if profile=='exact-ilut' and not re.search(r'ILU schedule .*direct_applies=[1-9]\d* direct_level_launches=[1-9]\d*',log): why.append('no exact triangular factor applications')
  if profile=='isai' and not re.search(r'native ISAI applications=[1-9]\d* spmv_launches=[1-9]\d*',log): why.append('no ISAI applications')
  if profile=='tns-2' and not re.search(r'native TNS degree=2 applications=[1-9]\d* launches=[1-9]\d*',log): why.append('no TNS degree 2 applications')
  if profile.startswith('fsai-') and (not re.search(r'native FSAI selected cap='+profile.split('-')[1]+r' ',log) or not re.search(r'native FSAI applications=[1-9]\d* spmv_launches=[1-9]\d*',log)): why.append('no requested FSAI applications')
  if profile in ('csr','csr-jacobi') and not re.search(r'SpMV launches scalar=[1-9]\d* ',log): why.append('no scalar CSR applications')
 row.update(valid=not why,actual=actual,detail=detail,exit_code=rc,reason='; '.join(why))
 return row

def poisson(d,root):
 # 7-point positive definite Laplacian with Dirichlet boundaries, full CSR-equivalent coordinate form.
 # Nonconstant deterministic exact solution; b=A*x, rather than a single eigenmode or all-ones vector.
 n=d**3; nnz=n+6*d*d*(d-1); mat=root/f'poisson3d-{d}.mtx'; rhs=root/f'poisson3d-{d}-rhs.mtx'
 values=[math.sin(.123*(i+1))+0.27*math.cos(.071*(i+1))+0.1 for i in range(n)]
 with mat.open('w',encoding='ascii',newline='\n') as f,rhs.open('w',encoding='ascii',newline='\n') as b:
  f.write(f'%%MatrixMarket matrix coordinate real general\n{n} {n} {nnz}\n');b.write(f'%%MatrixMarket vector coordinate real general\n{n}\n')
  for i in range(n):
   x=i%d; y=(i//d)%d; z=i//(d*d); nb=[]
   if x: nb.append(i-1)
   if x<d-1: nb.append(i+1)
   if y: nb.append(i-d)
   if y<d-1: nb.append(i+d)
   if z: nb.append(i-d*d)
   if z<d-1: nb.append(i+d*d)
   f.write(''.join(f'{i+1} {j+1} -1\n' if j!=i else f'{i+1} {i+1} 6\n' for j in sorted(nb+[i])))
   b.write(f'{i+1} {6*values[i]-sum(values[j] for j in nb):.17g}\n')
 return mat,rhs,n,nnz

def normalize_rhs(path,dest):
 # LIS expects every index and value, including zeros. Accept conventional
 # Matrix Market real column vectors as well as native LIS vector files.
 with path.open('r',encoding='utf-8-sig') as f:
  banner=f.readline().lower().split()
  if len(banner)!=5 or banner[0]!='%%matrixmarket' or banner[3:]!=['real','general'] or banner[1] not in ('matrix','vector') or banner[2] not in ('coordinate','array'):
   raise ValueError('RHS must be a real general Matrix Market vector or N x 1 matrix')
  lines=(l.split() for l in f if l.strip() and not l.lstrip().startswith('%'))
  dims=next(lines,[]); typ,fmt=banner[1:3]
  if typ=='vector':
   if len(dims)!=1:raise ValueError('LIS vector dimensions must be N')
   n=int(dims[0]); count=n; width=2
  else:
   if len(dims)!=(2 if fmt=='array' else 3) or int(dims[1])!=1:raise ValueError('RHS matrix must have one column')
   n=int(dims[0]);count=n if fmt=='array' else int(dims[2]);width=1 if fmt=='array' else 3
  if not 0<n<=10000000 or not 0<=count<=n:raise ValueError('invalid RHS dimensions or entry count')
  values=[0.0]*n;seen=bytearray(n)
  for k in range(count):
   row=next(lines,[])
   if len(row)!=width:raise ValueError('RHS must have one entry per line')
   i=k if width==1 else int(row[0])-1
   if not 0<=i<n or seen[i] or (width==3 and int(row[1])!=1):raise ValueError('RHS duplicate or invalid index')
   v=float(row[-1])
   if not math.isfinite(v):raise ValueError('nonfinite RHS')
   seen[i]=1;values[i]=v
  if next(lines,None) is not None:raise ValueError('extra RHS entries')
 with dest.open('w',encoding='ascii',newline='\n') as f:
  f.write(f'%%MatrixMarket vector coordinate real general\n{n}\n')
  for i,v in enumerate(values,1):f.write(f'{i} {v:.17g}\n')
 return dest

def summarize(rows,repeats):
 groups={}
 for r in rows: groups.setdefault((r['matrix'],r['group']),{}).setdefault(r['profile'],[]).append(r)
 output=[]
 for (matrix,group),profiles in groups.items():
  cpu=profiles.get('cpu',[])
  for profile,samples in profiles.items():
   if profile=='cpu':continue
   all_samples=cpu+samples
   valid=len(cpu)==len(samples)==repeats and all(r.get('valid') for r in all_samples) and len({(r.get('rows'),r.get('nnz')) for r in all_samples})==1
   info=dict(matrix=matrix,group=group,profile=profile,valid_cpu=sum(bool(r.get('valid')) for r in cpu),valid_gpu=sum(bool(r.get('valid')) for r in samples),repeats=repeats,speedup=None,failures=[f"{r['profile']} #{r['repeat']}: {r.get('reason','invalid')}" for r in all_samples if not r.get('valid')])
   if valid:
    for key in ('wall_s','precon_s','iteration_s','process_s','iterations'):
     for name,ss in (('cpu',cpu),('gpu',samples)): info[f'{name}_{key}_median']=statistics.median(r[key] for r in ss)
    info.update(speedup=info['cpu_wall_s_median']/info['gpu_wall_s_median'],rows=samples[0]['rows'],nnz=samples[0]['nnz'],max_gpu_residual=max(r['independent_residual'] for r in samples),details=sorted({r['detail'] for r in samples if r['detail']}))
   output.append(info)
 return output

def self_test():
 header='requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s,lis_s,iteration_s,precon_s\n'
 out=header+'opencl,cg,jacobi,8,32,0,9,1e-10,1e-10,1.0,0.9,0.7,0.1\n'
 log='LIS OpenCL: device type=GPU vendor=Advanced Micro Devices, Inc. name=gfx1200 driver=3686.0\nLIS OpenCL: resident CG certified in 9 iterations\nLIS OpenCL: SpMV launches scalar=9 group=0 local=0, CSR uploads=1\n'
 assert parse(out,log,'csr','cg','jacobi',1e-8,0)['valid']
 for bad in (log.replace('gfx1200','gfx1036'),log.replace('GPU','CPU'),log.replace('9 iterations','8 iterations'),log.replace('scalar=9','scalar=0'),log.split('LIS OpenCL: resident')[0]): assert not parse(out,bad,'csr','cg','jacobi',1e-8,0)['valid']
 assert not parse(out.replace('1e-10,1e-10','1e-10,1e-3'),log,'csr','cg','jacobi',1e-8,0)['valid']
 assert not parse(out,log,'sell','cg','jacobi',1e-8,0)['valid']
 assert parse(out,log+'LIS OpenCL: SELL launches=9 builds=1 refreshes=0 fallback=0 C=32 sigma=256 slots=32 cache_hits=0\n','sell','cg','jacobi',1e-8,0)['valid']
 assert parse(out.replace('opencl,','cpu,'),'','cpu','cg','jacobi',1e-8,0)['valid']
 with tempfile.TemporaryDirectory() as t:
  m,b,n,nnz=poisson(3,Path(t));assert (n,nnz)==(27,135);assert len(m.read_text().splitlines())==nnz+2;assert len(b.read_text().splitlines())==n+2
  x=[math.sin(.123*(i+1))+.27*math.cos(.071*(i+1))+.1 for i in range(n)]; y=[0.]*n
  for l in m.read_text().splitlines()[2:]:
   i,j,v=l.split();y[int(i)-1]+=float(v)*x[int(j)-1]
  assert max(abs(a-float(b)) for a,b in zip(y,[l.split()[1] for l in b.read_text().splitlines()[2:]]))<1e-14
 assert resolve_threads('auto',False,None)==8
 assert resolve_threads('auto',True,None)==1
 assert resolve_threads('fgmres',False,None)==1
 assert resolve_threads('all',False,None)==1
 assert resolve_threads('cg',False,8)==8
 assert resolve_threads('fgmres',False,1)==1
 for suite,matrix in (('fgmres',False),('all',False),('auto',True)):
  try:resolve_threads(suite,matrix,8)
  except ValueError:pass
  else:raise AssertionError('unsafe parallel ILUT benchmark accepted')
 print('PASS: FGMRES serial ILUT thread policy (9 cases)')
 print('PASS: strict GPU evidence, wrong GPU / CPU / missing certificate / residual / requested profile rejection, synthetic matrix and RHS')

def resolve_threads(suite, has_matrix, requested):
 # This candidate deliberately uses serial host ILUT semantics for the resident
 # exact ILUT, ISAI and TNS paths. A parallel CPU ILUT is a different factor.
 effective=('fgmres' if has_matrix else 'cg') if suite=='auto' else suite
 needs_serial=effective in ('fgmres','all')
 threads=(1 if needs_serial else 8) if requested is None else requested
 if needs_serial and threads!=1:
  raise ValueError('FGMRES/ILUT, ISAI and TNS require --threads 1 in e9d86654; parallel CPU ILUT is a different factor. --jobs may remain 8.')
 return threads

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('bundle',type=Path,nargs='?');p.add_argument('--self-test',action='store_true');p.add_argument('--out',type=Path,default=Path('radeon-performance'));p.add_argument('--matrix',type=Path);p.add_argument('--rhs',default='known');p.add_argument('--sizes',default='24,48,64',help='Poisson cube side lengths, 3..96');p.add_argument('--suite',choices=('auto','cg','fgmres','fsai','all'),default='auto');p.add_argument('--spd',action='store_true',help='declare actual supplied matrix SPD before enabling CG/FSAI');p.add_argument('--device',type=int,default=0);p.add_argument('--threads',type=int,default=None,help='default 1 for FGMRES/all, 8 otherwise; native ILUT requires 1');p.add_argument('--jobs',type=int,default=8);p.add_argument('--repeats',type=int,default=3);p.add_argument('--maxiter',type=int,default=1000);p.add_argument('--tol',type=float,default=1e-8);p.add_argument('--timeout',type=int,default=600,help='seconds per sample');a=p.parse_args()
 if a.self_test:self_test();return 0
 try:a.threads=resolve_threads(a.suite,bool(a.matrix),a.threads)
 except ValueError as e:p.error(str(e))
 if platform.system()!='Windows' or os.environ.get('MSYSTEM','')!='UCRT64':p.error('native MSYS2 UCRT64 required')
 if not a.bundle or not a.bundle.is_file():p.error('bundle ZIP missing')
 if min(a.threads,a.jobs,a.repeats,a.maxiter,a.timeout)<1 or a.device<0 or a.maxiter>1000000 or not math.isfinite(a.tol) or not 0<a.tol<1:p.error('invalid numerical options')
 if a.matrix and not a.matrix.is_file():p.error('matrix file missing')
 if a.rhs!='known' and (not a.matrix or not Path(a.rhs).is_file()):p.error('RHS requires actual matrix and existing file')
 if a.matrix and a.suite in ('cg','fsai','all') and not a.spd:p.error('CG/FSAI requires --spd for supplied matrix')
 try:sizes=[int(s) for s in a.sizes.split(',')];assert sizes and len(set(sizes))==len(sizes) and all(3<=s<=96 for s in sizes)
 except (ValueError,AssertionError):p.error('sizes must be unique integers 3..96')
 suite=('fgmres' if a.matrix else 'cg') if a.suite=='auto' else a.suite
 groups=list(PROFILES) if suite=='all' else [suite]
 out=a.out.resolve()
 if out.exists() or Path(str(out)+'.zip').exists():p.error('use a new output directory name')
 out.mkdir(parents=True); (out/'logs').mkdir(); rows=[]
 env={k:v for k,v in os.environ.items() if not k.startswith(('LIS_','OMP_','POCL_')) and k not in ('TARGET','CC','CFLAGS','CPPFLAGS','CXXFLAGS','LDFLAGS','LIBS','MAKEFLAGS','CONFIG_SITE')}
 env.update(LC_ALL='C',OMP_NUM_THREADS=str(a.threads),OMP_DYNAMIC='FALSE',LIS_OPENCL='0',LIS_OPENCL_DEVICE=str(a.device),LIS_OPENCL_VERBOSE='1',LIS_OPENCL_CG='1',LIS_OPENCL_BICGSTAB='1',LIS_OPENCL_GMRES='1',LIS_OPENCL_PRECISION='fp64',LIS_OPENCL_ADAPTIVE='0',LIS_OPENCL_TRIAL_MAXITER='0',LIS_OPENCL_BENCH_MAXITER=str(a.maxiter),LIS_OPENCL_COMMAND_BUFFER='0')
 summary={'commit':COMMIT,'bundle_sha256':BUNDLE_SHA,'platform':platform.platform(),'mode':'fresh process per sample; includes device init/setup/solve/CPU certification in lis_solve wall time, excludes file input and final independent residual evaluation; process_s includes everything','threads':a.threads,'repeats':a.repeats,'tol':a.tol,'maxiter':a.maxiter,'device':a.device,'settings':{k:v for k,v in env.items() if k.startswith(('LIS_','OMP_'))},'matrices':[],'profiles':{g:PROFILES[g] for g in groups},'comparisons':[],'limitations':['synthetic matrices are not CalculiX workload evidence','precon_s is LIS reported preconditioner timing, not complete GPU initialization/setup','fresh processes do not measure warm context/recycling','GPU speedup omitted when any repeat fails or falls back','driver-level cache may persist across processes']}
 def build(name,cmd,cwd,timeout=1800):
  print('RUN',name,flush=True)
  with (out/'logs'/f'{name}.log').open('wb') as f: r=subprocess.run([str(x) for x in cmd],cwd=cwd,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=timeout)
  if r.returncode:raise RuntimeError(name+' failed; see logs')
  print('PASS',name,flush=True)
 def save():
  with (out/'samples.csv').open('w',newline='',encoding='utf-8') as f:
   w=csv.DictWriter(f,fieldnames=FIELDS);w.writeheader();w.writerows(rows)
  summary['comparisons']=summarize(rows,a.repeats)
  (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8')
 try:
  with tempfile.TemporaryDirectory(prefix='lis-radeon-bench-') as tmp:
   tmp=Path(tmp);bundle=tmp/'candidate.bundle';root=tmp/'lis'
   with zipfile.ZipFile(a.bundle) as z,z.open('candidate.bundle') as f,bundle.open('wb') as dst:shutil.copyfileobj(f,dst)
   if sha(bundle)!=BUNDLE_SHA:raise RuntimeError('bundle hash mismatch')
   build('clone',['git','clone','-c','core.autocrlf=false','--branch',BRANCH,bundle.as_posix(),root.as_posix()],tmp)
   if subprocess.check_output(['git','rev-parse','HEAD'],cwd=root,text=True).strip()!=COMMIT:raise RuntimeError('commit mismatch')
   build('git-integrity',['git','fsck','--full'],root)
   if not re.search(r'^x86_64-.*mingw32\s*$',subprocess.check_output(['gcc','-dumpmachine'],text=True),re.M):raise RuntimeError('wrong GCC target')
   for name,cmd in [('gcc',['gcc','--version']),('clinfo',['clinfo'])]:
    if shutil.which(cmd[0]):build(name,cmd,root,60)
   build('configure',['bash','--noprofile','--norc','-c','exec ./configure CC=gcc --enable-opencl --enable-option-checking=fatal --enable-omp --enable-half --disable-shared --enable-static --disable-fortran --disable-f90 --disable-saamg --disable-mpi --disable-maintainer-mode'],root)
   build('build-library',['bash','--noprofile','--norc','-c',f'exec make -C src -j{a.jobs}'],root)
   binary=root/'test/bench_opencl_native.exe'
   build('compile-benchmark',['gcc','-std=c11','-O2','-fopenmp','-Iinclude','-DHAVE_CONFIG_H','test/bench_opencl_native.c','src/.libs/liblis.a','-lm','-o',binary.as_posix()],root)
   summary['binary_sha256']=sha(binary)
   if a.matrix and a.rhs!='known':
    summary['original_rhs_sha256']=sha(Path(a.rhs)); normalized=normalize_rhs(Path(a.rhs),tmp/'normalized-rhs.mtx')
   else:normalized='known'
   cases=[('ccx',a.matrix.resolve(),normalized,None,None)] if a.matrix else []
   if not a.matrix:
    for d in sizes:
     m,b,n,nnz=poisson(d,tmp);cases.append((f'poisson3d-{d}',m,b,n,nnz))
   for name,m,b,n,nnz in cases:
    summary['matrices'].append(dict(name=name,kind='user supplied (provenance not independently verified)' if a.matrix else 'synthetic 3D Poisson',matrix_sha256=sha(m),rhs_sha256=None if b=='known' else sha(b),rhs_kind='synthetic x=ones' if b=='known' else ('user supplied' if a.matrix else 'deterministic nonconstant exact solution'),expected_rows=n,expected_nnz=nnz))
    for group in groups:
     method,precon=('cg','jacobi') if group=='cg' else ('fgmres','ilut' if group=='fgmres' else 'jacobi')
     profiles=PROFILES[group]
     for repeat in range(1,a.repeats+1):
      # Rotate and reverse order across repetitions, so CPU is not always first.
      offset=(repeat-1)%len(profiles);order=profiles[offset:]+profiles[:offset]
      if repeat%2==0:order=list(reversed(order))
      for profile,settings in order:
       prefix=out/'logs'/f'{name}-{group}-{profile}-{repeat:02d}';stdout=prefix.with_suffix('.csv');stderr=prefix.with_suffix('.log')
       print('RUN',prefix.name,flush=True);start=time.monotonic();rc=None
       r={'matrix':name,'group':group,'profile':profile,'repeat':repeat,'valid':False,'actual':'not confirmed'}
       try:
        with stdout.open('wb') as f,stderr.open('wb') as l:rc=subprocess.run([binary.as_posix(),m.as_posix(),b if b=='known' else b.as_posix(),method,precon,format(a.tol,'.17g')],cwd=root,env=dict(env,**settings,LIS_OPENCL='0' if profile=='cpu' else '1'),stdout=f,stderr=l,timeout=a.timeout).returncode
        r.update(parse(stdout.read_text(errors='replace'),stderr.read_text(errors='replace'),profile,method,precon,a.tol,rc))
        if n is not None and (r['rows'],r['nnz'])!=(n,nnz):r.update(valid=False,reason='unexpected synthetic dimensions')
       except (OSError,ValueError,KeyError,subprocess.TimeoutExpired) as e:r.update(reason=str(e),exit_code=rc)
       r.update(process_s=time.monotonic()-start,stdout_sha256=sha(stdout) if stdout.exists() else None,stderr_sha256=sha(stderr) if stderr.exists() else None)
       # JSON must remain valid even if a failed solver emits NaN/Inf.
       for k,v in list(r.items()):
        if isinstance(v,float) and not math.isfinite(v):r[k]=None
       rows.append(r);save();print(('PASS' if r['valid'] else 'NOT QUALIFIED'),prefix.name,r.get('reason',''),flush=True)
   for r in summary['comparisons']:print(r['matrix'],r['group'],r['profile'],f"{r['speedup']:.3f}x" if r['speedup'] is not None else 'no qualified speedup',flush=True)
   return 0 if all(r['valid'] for r in rows) and rows else 1
 except (OSError,RuntimeError,ValueError,subprocess.SubprocessError,zipfile.BadZipFile,KeyError) as e:summary['fatal']=str(e);print('ERROR',e,file=sys.stderr);return 1
 finally:
  save();archive=shutil.make_archive(str(out),'zip',root_dir=out);print('Evidence:',archive,flush=True)

if __name__=='__main__':sys.exit(main())
