#!/usr/bin/env python3
"""Pinned e9d86654 warm context / ISAI cache benchmark, native MSYS2 UCRT64.
Requires the unchanged benchmark-lis-radeon-ucrt64-v2.py next to this file.
Uses candidate's existing benchmark_opencl_reuse.py, no installs or source edits.
"""
import argparse, hashlib, importlib.util, json, math, os, platform, re, shutil
import statistics, subprocess, sys, tempfile, zipfile
from pathlib import Path

V2_SHA='0110b88965b3fbbb0eeac33b4c48c244ba23ffb4b0a61e5fb8e24edb46536351'
helper=Path(__file__).with_name('benchmark-lis-radeon-ucrt64-v2.py')
if not helper.is_file() or hashlib.sha256(helper.read_bytes()).hexdigest()!=V2_SHA:
    sys.exit('Keep the original benchmark-lis-radeon-ucrt64-v2.py beside this script (SHA-256 '+V2_SHA+')')
spec=importlib.util.spec_from_file_location('cold',helper)
cold=importlib.util.module_from_spec(spec);spec.loader.exec_module(cold)

def check_case(log,rows,count,side,suite,name):
    n=side**3;nnz=n+6*side*side*(side-1)
    if len(rows)!=count or any(int(r['rows'])!=n or int(r['nnz'])!=nnz or not r['valid'] or not all(math.isfinite(float(r[k])) and 0<=float(r[k])<=1e-8 for k in ('relative_residual','independent_relative_residual')) for r in rows):
        raise ValueError('incomplete or incorrect certified sequence')
    if name=='cpu':
        if cold.DEVICE.search(log) or 'resident ' in log or 'context cache hit' in log:raise ValueError('unexpected CPU device evidence')
        return []
    if len(cold.DEVICE.findall(log))!=count or not cold.is_radeon(log):raise ValueError('missing or wrong RX 9060 XT identity')
    expected=count-1 if name in ('cache-1','inverse-cache-0','inverse-cache-1') else 0
    if log.count('LIS OpenCL: context cache hit')!=expected:raise ValueError('unexpected context hits')
    label='CG' if suite=='cg' else 'FGMRES'
    certs=re.findall(r'^LIS OpenCL: resident '+label+r' certified in (\d+) iterations\s*$',log,re.M)
    if [int(v) for v in certs]!=[int(r['iterations']) for r in rows]:raise ValueError('mismatched resident certifications')
    profiles=re.findall(r'^LIS OpenCL: profile status=accepted (.*)$',log,re.M)
    if len(profiles)!=count:raise ValueError('missing accepted profiling records')
    if suite=='cg':
        scalar=re.findall(r'^LIS OpenCL: SpMV launches scalar=([1-9]\d*) group=0 local=\d+, CSR uploads=\d+\s*$',log,re.M)
        if len(scalar)!=count or 'SpMV vector launches=' in log or 'SELL launches=' in log:raise ValueError('expected scalar CSR on every CG solve')
    return [dict((k,float(v)) for k,v in (field.split('=',1) for field in line.split())) for line in profiles]

def self_test():
    row=dict(rows=27,nnz=135,valid=True,relative_residual='1e-9',independent_relative_residual='1e-9',iterations='5')
    part='LIS OpenCL: device type=GPU vendor=AMD name=gfx1200 driver=3686.0\nLIS OpenCL: resident CG certified in 5 iterations\nLIS OpenCL: SpMV launches scalar=5 group=0 local=0, CSR uploads=3\nLIS OpenCL: profile status=accepted total_s=0.1 base_program_s=0.02\n'
    log=part+'LIS OpenCL: context cache hit\n'+part
    assert len(check_case(log,[row,row],2,3,'cg','cache-1'))==2
    for bad in (log.replace('gfx1200','gfx1036'),log.replace('GPU','CPU'),log.replace('context cache hit','context cache stored'),log.replace('scalar=5','scalar=0'),log.replace('in 5 iterations','in 4 iterations'),log.replace('status=accepted','status=rejected')):
        try:check_case(bad,[row,row],2,3,'cg','cache-1')
        except ValueError:pass
        else:raise AssertionError('bad evidence accepted')
    assert check_case('',[row,row],2,3,'cg','cpu')==[]
    print('PASS: warm evidence parser (8 cases)')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('bundle',type=Path,nargs='?');p.add_argument('--self-test',action='store_true');p.add_argument('--suite',choices=('cg','isai'),default='cg');p.add_argument('--sizes');p.add_argument('--device',type=int,default=0);p.add_argument('--threads',type=int);p.add_argument('--jobs',type=int,default=8);p.add_argument('--repeats',type=int,default=5,help='solves per process');p.add_argument('--batches',type=int,default=3,help='independent sequences per size');p.add_argument('--timeout',type=int,default=1200);p.add_argument('--out',type=Path,default=Path('radeon-warm'));a=p.parse_args()
    if a.self_test:self_test();return 0
    if platform.system()!='Windows' or os.environ.get('MSYSTEM')!='UCRT64':p.error('native MSYS2 UCRT64 required')
    if not a.bundle or not a.bundle.is_file():p.error('bundle ZIP missing')
    threads=a.threads if a.threads is not None else (8 if a.suite=='cg' else 1)
    if min(threads,a.jobs,a.batches,a.timeout)<1 or a.device<0 or not 2<=a.repeats<=1000 or (a.suite=='isai' and threads!=1):p.error('invalid options; ISAI needs one host thread')
    try:
        sizes=list(map(int,(a.sizes or ('80,96' if a.suite=='cg' else '24,48')).split(',')))
        if not sizes or len(set(sizes))!=len(sizes) or not all(3<=d<=96 for d in sizes):raise ValueError()
    except ValueError:p.error('sizes must be distinct cube sides 3..96')
    out=a.out.resolve()
    if out.exists() or Path(str(out)+'.zip').exists():p.error('choose a new output directory')
    out.mkdir();(out/'build').mkdir()
    env={k:v for k,v in os.environ.items() if not k.startswith(('LIS_','OMP_','POCL_')) and k not in ('TARGET','CC','CFLAGS','CPPFLAGS','CXXFLAGS','LDFLAGS','LIBS','MAKEFLAGS','CONFIG_SITE')}
    env.update(LC_ALL='C',OMP_DYNAMIC='FALSE',OMP_NUM_THREADS=str(threads),LIS_OPENCL_DEVICE=str(a.device),LIS_OPENCL_COMMAND_BUFFER='0',LIS_OPENCL_BENCH_MAXITER='1000')
    summary=dict(commit=cold.COMMIT,bundle_sha256=cold.BUNDLE_SHA,helper_sha256=V2_SHA,platform=platform.platform(),suite=a.suite,threads=threads,repeats=a.repeats,batches=a.batches,device=a.device,tol=1e-8,mode='same matrix and RHS, zero initial guess, fresh solver per solve; context or ISAI retention only, not evolving matrix or Krylov recycling',runs=[],comparisons=[],errors=[])
    def run(cmd,cwd,log,timeout):
        with log.open('wb') as f:return subprocess.run([str(x) for x in cmd],cwd=cwd,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=timeout).returncode
    def build(name,cmd,cwd):
        print('RUN',name,flush=True)
        if run(cmd,cwd,out/'build'/(name+'.log'),1800):raise RuntimeError(name+' failed')
        print('PASS',name,flush=True)
    try:
        with tempfile.TemporaryDirectory(prefix='lis-radeon-warm-') as tmp:
            tmp=Path(tmp);bundle=tmp/'candidate.bundle';root=tmp/'lis'
            with zipfile.ZipFile(a.bundle) as z,z.open('candidate.bundle') as f,bundle.open('wb') as dst:shutil.copyfileobj(f,dst)
            if cold.sha(bundle)!=cold.BUNDLE_SHA:raise ValueError('bundle hash mismatch')
            build('clone',['git','clone','-c','core.autocrlf=false','--branch',cold.BRANCH,bundle.as_posix(),root.as_posix()],tmp)
            if subprocess.check_output(['git','rev-parse','HEAD'],cwd=root,text=True).strip()!=cold.COMMIT:raise ValueError('commit mismatch')
            build('git-integrity',['git','fsck','--full'],root)
            if not re.search(r'^x86_64-.*mingw32\s*$',subprocess.check_output(['gcc','-dumpmachine'],text=True),re.M):raise ValueError('wrong compiler target')
            for name,cmd in [('gcc',['gcc','--version']),('clinfo',['clinfo'])]:
                if shutil.which(cmd[0]):build(name,cmd,root)
            build('configure',['bash','--noprofile','--norc','-c','exec ./configure CC=gcc --enable-opencl --enable-option-checking=fatal --enable-omp --enable-half --disable-shared --enable-static --disable-fortran --disable-f90 --disable-saamg --disable-mpi --disable-maintainer-mode'],root)
            build('build-library',['bash','--noprofile','--norc','-c',f'exec make -C src -j{a.jobs}'],root)
            binary=root/'test/bench_opencl_native.exe'
            build('compile-benchmark',['gcc','-std=c11','-O2','-fopenmp','-Iinclude','-DHAVE_CONFIG_H','test/bench_opencl_native.c','src/.libs/liblis.a','-lm','-o',binary.as_posix()],root)
            summary['binary_sha256']=cold.sha(binary)
            for side in sizes:
                matrix,rhs,_,_=cold.poisson(side,tmp)
                for batch in range(1,a.batches+1):
                    dest=out/f'poisson3d-{side}-batch-{batch:02d}';log=out/'build'/(dest.name+'.log')
                    names=('cpu','cache-0','cache-1') if a.suite=='cg' else ('cpu','inverse-cache-0','inverse-cache-1')
                    method,precon=('cg','jacobi') if a.suite=='cg' else ('fgmres','ilut')
                    cmd=[sys.executable,'tools/benchmark_opencl_reuse.py',binary.as_posix(),matrix.as_posix(),'--rhs',rhs.as_posix(),'--solver',method,'--precon',precon,'--compare-cpu','--threads',str(threads),'--repeats',str(a.repeats),'--tol','1e-8','--timeout',str(a.timeout),'--out',dest.as_posix()]
                    if a.suite=='isai':cmd+=['--isai-cache']
                    print('RUN',dest.name,flush=True)
                    rec=dict(side=side,batch=batch,matrix_sha256=cold.sha(matrix),rhs_sha256=cold.sha(rhs),valid=False)
                    try:
                        if run(cmd,root,log,3*a.timeout+60):raise ValueError('pinned reuse harness failed; inspect '+dest.name)
                        raw=json.loads((dest/'summary.json').read_text(encoding='utf-8'))
                        if raw['errors'] or set(raw['cases'])!=set(names) or raw['binary_sha256']!=summary['binary_sha256'] or raw['matrix_sha256']!=rec['matrix_sha256'] or raw['rhs_sha256']!=rec['rhs_sha256']:raise ValueError('harness summary mismatch')
                        rec['cases']={}
                        for name in names:
                            case=raw['cases'][name];rows=case['samples'];text=(dest/(name+'.log')).read_text(errors='replace');profile=check_case(text,rows,a.repeats,side,a.suite,name)
                            times=[float(r['wall_s']) for r in rows]
                            if not all(math.isfinite(v) and v>0 for v in times):raise ValueError('invalid time')
                            rec['cases'][name]=dict(cold_s=times[0],warm_median_s=statistics.median(times[1:]),sequence_s=sum(times),wall_s=times,profile=profile,context_hits=case['context_hits'],inverse_hits=case.get('inverse_hits'))
                        rec['valid']=True
                    except (ValueError,KeyError,OSError,subprocess.TimeoutExpired) as e:rec['error']=str(e);summary['errors'].append(dest.name+': '+str(e))
                    summary['runs'].append(rec);print('PASS' if rec['valid'] else 'NOT QUALIFIED',dest.name,flush=True)
                matrix.unlink();rhs.unlink()
                group=[r for r in summary['runs'] if r['side']==side]
                if len(group)==a.batches and all(r['valid'] for r in group):
                    stats={name:{k:statistics.median(r['cases'][name][k] for r in group) for k in ('cold_s','warm_median_s','sequence_s')} for name in names}
                    summary['comparisons'].append(dict(side=side,cases=stats,warm_speedup=stats['cpu']['warm_median_s']/stats[names[-1]]['warm_median_s'],sequence_speedup=stats['cpu']['sequence_s']/stats[names[-1]]['sequence_s']))
        return int(bool(summary['errors']))
    except (OSError,ValueError,RuntimeError,zipfile.BadZipFile,subprocess.SubprocessError) as e:summary['errors'].append(str(e));return 1
    finally:
        summary['file_sha256']={x.relative_to(out).as_posix():cold.sha(x) for x in sorted(out.rglob('*')) if x.is_file()}
        (out/'warm-summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        print('Evidence:',shutil.make_archive(str(out),'zip',root_dir=out),flush=True)

if __name__=='__main__':sys.exit(main())
