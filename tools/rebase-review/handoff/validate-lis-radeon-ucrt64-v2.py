#!/usr/bin/env python3
"""Physical RX 9060 XT qualification of pinned LIS e9d86654, Windows MSYS2 UCRT64. No installs."""
import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

COMMIT = 'e9d8665409d26b76ed78383144444caf1692089a'
BUNDLE_SHA = '65b1f48b5553088b06059dcbc4ef2ea7a90f12c4ebd115a414601edc48bfd79f'
BRANCH = 'review/opencl-ccx-cleanup-20261210'
DEVICE = re.compile(r'^LIS OpenCL: device type=(\w+) vendor=(.*?) name=(.*?) driver=(.*)$', re.M)


def digest(path):
    with open(path, 'rb') as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def amd_gpu(log):
    """Reject CPU, iGPU gfx1036, other AMD GPUs, or missing identity."""
    rows = DEVICE.findall(log)
    return bool(rows) and all(t == 'GPU' and
        bool(re.search(r'\b(?:AMD|Advanced Micro Devices|ATI Technologies)\b',v,re.I)) and
        bool(re.search(r'\b(?:gfx1200|RX\s+9060\s+XT)\b',n,re.I))
        for t,v,n,d in rows)


# The pinned test_opencl_csr.c explicitly tests ordinal pair "0,1" in
# test_multi_runtime and test_recycle_multi. test_opencl_fp32.c does so in
# test_fp32_multi. No solver or other log is allowed to use the iGPU.
MULTI_FIXTURES = {
    ('fp64', 'device-primitives'): 'fp64',
    ('fp64-optimized', 'device-primitives'): 'fp64',
    ('fp64-optimized', 'device-primitives-optimized'): 'fp64',
    ('fp32-mixed', 'primitive-scalar'): 'fp32',
    ('fp32-mixed', 'primitive-group'): 'fp32',
    ('fp32-mixed', 'primitive-tune'): 'fp32',
}
CPU_FIXTURES = {
    ('fp64', 'policy'), ('fp64', 'native-cpu'),
    ('fp64-optimized', 'policy'), ('fp64-optimized', 'native-cpu'),
    ('fp32-mixed', 'cpu'), ('fp32-mixed', 'missing-device'),
    ('recycling-isai', 'serial-cpu-reference'),
}


def suite_evidence(name, report, logs):
    """Check every original case, keeping deliberate two-GPU tests distinct."""
    errors, multi, devices = [], [], set()
    records = report.get('results', report.get('records', report.get('cases', [])))
    if report.get('passed') is not True or report.get('errors') or not records:
        errors.append('original suite did not pass')
    expected = [r['name'] for r in records]
    if len(set(expected)) != len(expected) or set(expected) != set(logs):
        errors.append('missing, duplicate or unaccounted suite logs')
    for r in records:
        case = r['name']; text = logs.get(case, '')
        rows = DEVICE.findall(text); devices.update(rows)
        if r.get('returncode', r.get('exit_code')) != 0 or r.get('passed', True) is not True or r.get('errors'):
            errors.append(case + ': original case did not pass')
        if (name, case) in CPU_FIXTURES:
            if rows or re.search(r'^LIS OpenCL: resident .*certified', text, re.M):
                errors.append(case + ': unexpected GPU evidence in negative/CPU reference')
            continue
        if amd_gpu(text):
            continue
        mode = MULTI_FIXTURES.get((name, case))
        # Exceptions are restricted to the known RDNA4 + integrated Radeon
        # pair, exact primitive fixture names, and actual successful partition
        # witnesses. An unexpected GPU in any other test remains fatal.
        targets = [row for row in rows if amd_gpu('LIS OpenCL: device type=%s vendor=%s name=%s driver=%s' % row)]
        others = [row for row in rows if row not in targets]
        if not mode or not targets or not others or not all(
            t == 'GPU' and n == 'gfx1036' and
            re.search(r'\b(?:AMD|Advanced Micro Devices|ATI Technologies)\b', v, re.I)
            for t, v, n, d in others):
            errors.append(case + ': missing RX 9060 XT or unexpected device')
            continue
        if mode == 'fp64':
            markers = ('PASS: actual two-device CSR row partition and matrix reuse',
                       'PASS: actual multi-device FP64 augmented recycle trial')
            launches = 'LIS OpenCL: multi-device CSR SpMV completed devices=2 '
        else:
            markers = ('PASS: actual two-device FP32 CSR partition and exact cache',)
            launches = 'LIS OpenCL: FP32 multi-device CSR SpMV completed devices=2 '
        if len(others) != len(markers) or any(text.splitlines().count(m) != 1 for m in markers) or text.count(launches) < len(markers):
            errors.append(case + ': second GPU not backed by exact multi-device fixture witnesses')
            continue
        # Each integrated-device initialization must be followed by a
        # two-device operation before the next device initialization.
        for hit in DEVICE.finditer(text):
            if hit.group(3) != 'gfx1036': continue
            following = text[hit.end():]
            next_device = DEVICE.search(following)
            segment = following[:next_device.start()] if next_device else following
            if launches not in segment:
                errors.append(case + ': unaccounted second-GPU initialization')
                break
        multi.append({'case':case,'precision':mode,'witnesses':list(markers),
                      'two_device_operations':text.count(launches)})
    return errors, sorted(devices), multi


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('bundle_zip', type=Path)
    p.add_argument('--out', type=Path, default=Path('radeon-validation'))
    p.add_argument('--device', default='0', help='LIS GPU ordinal, not clinfo platform index')
    p.add_argument('--jobs', type=int, default=min(8, os.cpu_count() or 1))
    p.add_argument('--timeout', type=int, default=1800, help='seconds per step (existing qualification suites contain multiple cases)')
    p.add_argument('--optimized', action='store_true', help='also run optional optimized FP64 paths; not required for baseline')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--build-only', action='store_true', help='build verification only, never qualifies GPU')
    mode.add_argument('--probe-only', action='store_true', help='compile and run only the initial real-GPU SELL smoke test')
    p.add_argument('--matrix', type=Path, help='optional genuine CalculiX Matrix Market matrix')
    p.add_argument('--rhs', default='known', help='Matrix Market RHS; known means synthetic RHS')
    p.add_argument('--solver', choices=['cg','bicgstab','gmres','fgmres'], default='fgmres')
    p.add_argument('--precon', choices=['none','jacobi','ilu','ilut','mfamg'], default='ilut')
    p.add_argument('--tol', type=float, default=1e-8)
    p.add_argument('--threads', type=int, default=1, help='same host thread count for both CPU and GPU benchmark')
    p.add_argument('--repeats', type=int, default=5)
    a = p.parse_args()
    if platform.system() != 'Windows' or os.environ.get('MSYSTEM','').upper() != 'UCRT64':
        p.error('run from MSYS2 UCRT64 with its native Windows Python, not WSL or MSYS Python')
    if not re.fullmatch(r'\d+',a.device) or min(a.jobs,a.timeout,a.threads,a.repeats)<1: p.error('positive jobs/timeout/threads/repeats and numeric GPU ordinal required')
    if not a.bundle_zip.is_file(): p.error('bundle ZIP missing')
    if a.matrix and not a.matrix.is_file(): p.error('matrix missing')
    if a.rhs != 'known' and (not a.matrix or not Path(a.rhs).is_file()): p.error('RHS requires an existing matrix and RHS file')
    out = a.out.resolve(); out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()) or Path(str(out)+'.zip').exists(): p.error('use a new empty output directory and ZIP name')
    env = {k:v for k,v in os.environ.items() if not k.startswith(('LIS_OPENCL','POCL_')) and k not in ('TARGET','CC','CFLAGS','CPPFLAGS','CXXFLAGS','LDFLAGS','LIBS','MAKEFLAGS','CONFIG_SITE')}
    env.update(LC_ALL='C',LIS_OPENCL='1',LIS_OPENCL_CG='1',LIS_OPENCL_BICGSTAB='1',LIS_OPENCL_GMRES='1',LIS_OPENCL_DEVICE=a.device,LIS_OPENCL_VERBOSE='1',LIS_OPENCL_ADAPTIVE='0',LIS_OPENCL_PRECISION='fp64',LIS_OPENCL_TRIAL_MAXITER='0',OMP_NUM_THREADS='1',OMP_DYNAMIC='FALSE')
    summary={'commit':COMMIT,'bundle_sha256':BUNDLE_SHA,'platform':platform.platform(),'device_ordinal':a.device,'build_only':a.build_only,'probe_only':a.probe_only,'target_device':'AMD Radeon RX 9060 XT / gfx1200','probe_pass':False,'cases':[],'gpu_pass':False,'benchmark_requested':bool(a.matrix),'limitations':['Serial RX 9060 XT solver scope; explicit two-device primitive fixtures are separately recorded, not full multi-GPU solver or MPI qualification.','All GPU solver tests require AMD GPU gfx1200/RX 9060 XT; gfx1036 allowed only in named primitive fixtures with actual two-device witnesses.', 'Windows-only test compatibility header for POSIX setenv/unsetenv; no production sources are modified.', 'This hardware runner covers selected tests, not the entire 16-job CI matrix.','Synthetic correctness fixtures do not establish CalculiX application performance.']}
    root = None
    def run(name,cmd,settings=None,gpu=False,checks=(),mandatory=True,cwd=None,timeout=None):
        log = out/(name+'.log'); start=time.monotonic(); rc=None; error=None
        print('RUN',name,flush=True)
        try:
            with log.open('wb') as f:
                rc=subprocess.run([x.as_posix() if isinstance(x,Path) else str(x) for x in cmd],cwd=cwd or root,env=dict(env,**(settings or {})),stdout=f,stderr=subprocess.STDOUT,timeout=timeout or a.timeout).returncode
        except (OSError,subprocess.TimeoutExpired) as e: error=str(e)
        text=log.read_text(errors='replace') if log.exists() else ''
        errors=[] if rc==0 else [f'exit={rc}'+(f' ({error})' if error else '')]
        if gpu and not amd_gpu(text): errors.append('missing RX 9060 XT/gfx1200 diagnostic or unexpected device')
        for pattern,count in checks:
            n=len(re.findall(pattern,text,re.M))
            if (n != count if count is not None else n == 0): errors.append(f'witness {pattern!r}: got {n}, expected {count if count is not None else "at least 1"}')
        rec=dict(name=name,command=list(map(str,cmd)),settings=settings or {},mandatory=mandatory,returncode=rc,elapsed_s=round(time.monotonic()-start,3),errors=errors,passed=not errors,log=log.name,log_sha256=digest(log) if log.exists() else None)
        summary['cases'].append(rec); print(('PASS' if rec['passed'] else 'FAIL'),name,flush=True)
        (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
        return rec['passed'],text
    def must(name,cmd,**kw):
        ok,text=run(name,cmd,**kw)
        if not ok: raise RuntimeError(f'{name} failed; see {name}.log')
        return text
    def suite(name,script,extra=(),mandatory=True):
        path=out/name
        ok,_=run(name,[sys.executable,root/'tools'/script,'--test-dir',root/'test','--device',a.device,'--out',path,'--timeout',min(a.timeout,600),*extra],mandatory=mandatory,timeout=a.timeout*8)
        # Classify each original test separately, not the combined suite log.
        rec=summary['cases'][-1]
        try:
            report=json.loads((path/'summary.json').read_text())
            logs={f.stem:f.read_text(errors='replace') for f in path.glob('*.log')}
            errors,devices,multi=suite_evidence(name,report,logs)
            rec['devices']=devices; rec['intentional_multi_device_fixtures']=multi
            rec['errors'].extend(errors)
        except (OSError,ValueError,KeyError,TypeError) as e:
            rec['errors'].append('suite evidence unreadable: '+str(e))
        rec['passed']=ok and not rec['errors']
        ok=rec['passed']
        print(('PASS' if ok else 'FAIL'), name+' (device evidence)',flush=True)
        (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
        return ok
    try:
        for command in ('git','gcc','make','bash'):
            if not shutil.which(command): raise RuntimeError('missing build tool: '+command)
        with tempfile.TemporaryDirectory(prefix='lis-radeon-') as tmp:
            tmp=Path(tmp); bundle=tmp/'candidate.bundle'
            with zipfile.ZipFile(a.bundle_zip) as z, z.open('candidate.bundle') as src, bundle.open('wb') as dst: shutil.copyfileobj(src,dst)
            if digest(bundle)!=BUNDLE_SHA: raise RuntimeError('bundle SHA256 mismatch')
            root=tmp/'lis'
            must('clone',['git','clone','-c','core.autocrlf=false','--branch',BRANCH,bundle.as_posix(),root.as_posix()],cwd=tmp)
            actual=subprocess.check_output(['git','rev-parse','HEAD'],cwd=root,text=True).strip()
            if actual!=COMMIT: raise RuntimeError('candidate commit mismatch')
            must('git-integrity',['git','fsck','--full'])
            for name,cmd in [('clinfo',['clinfo']),('compiler',['gcc','--version']),('make-version',['make','--version']),('git-version',['git','--version'])]:
                if shutil.which(cmd[0]):run(name,cmd,mandatory=False,timeout=60)
            target=must('compiler-target',['gcc','-dumpmachine'])
            if not re.search(r'^x86_64-.*mingw32\s*$',target,re.M):
                raise RuntimeError('GCC must target native 64-bit Windows (mingw32)')
            # Standalone test needs no generated lis_config.h or built liblis.a.
            # Probe hardware before the longer library build, with strict SELL action evidence.
            csr=root/'test/test_opencl_csr.exe'
            must('compile-probe',['gcc','-std=c11','-O2','-Isrc/matvec/opencl_headers','test/test_opencl_csr.c','-lm','-o',csr.as_posix()])
            if not a.build_only:
                log=must('radeon-probe',[csr,'--sell-only'],gpu=True,checks=[(r'^PASS: actual SELL SpMV, numeric-only refresh, structural rebuild and padding fallback$',1)])
                summary['observed_devices']=sorted(set(DEVICE.findall(log)))
                summary['probe_pass']=True
                if a.probe_only: return 0
            # Use MSYS Bash for the POSIX configure script, but keep native UCRT64 GCC.
            must('configure',['bash','--noprofile','--norc','-c','exec ./configure CC=gcc --enable-opencl --enable-option-checking=fatal --enable-omp --enable-half --disable-shared --enable-static --disable-fortran --disable-f90 --disable-saamg --disable-mpi --disable-maintainer-mode'])
            must('build-library',['bash','--noprofile','--norc','-c',f'exec make -C src -j{a.jobs}'])
            lib=root/'src/.libs/liblis.a'
            if not lib.is_file(): raise RuntimeError('static library missing: src/.libs/liblis.a')
            # Two Linux-first test fixtures call POSIX setenv/unsetenv. Use a
            # test-only forced include that maps these to the native UCRT.
            shim=tmp/'windows-test-env.h'
            shim.write_text("""#ifndef LIS_WINDOWS_TEST_ENV_H
#define LIS_WINDOWS_TEST_ENV_H
#include <stdlib.h>
static inline int lis_test_setenv(const char *name,const char *value,int overwrite) {
    if (!overwrite && getenv(name)) return 0;
    return _putenv_s(name,value) ? -1 : 0;
}
static inline int lis_test_unsetenv(const char *name) {
    return _putenv_s(name,"") ? -1 : 0;
}
#define setenv lis_test_setenv
#define unsetenv lis_test_unsetenv
#endif
""",encoding='ascii')
            shutil.copyfile(shim,out/'windows-test-env.h')
            summary['test_compatibility_header_sha256']=digest(shim)
            # Match CI flags, without LIS_OPENCL_TEST_CPU_DEVICE.
            primitive=['test_opencl_fp32','test_opencl_isai_ls']
            native=['test_opencl_cg','test_opencl_fp32_krylov_native','test_opencl_fp32_precon_native','test_opencl_native_isai','bench_opencl_native','test_opencl_partition']
            for name in primitive+native:
                flags=['gcc','-std=c11','-O2','-Isrc/matvec/opencl_headers']
                if name in native: flags+=['-fopenmp','-Iinclude','-DHAVE_CONFIG_H']
                if name in ('test_opencl_native_isai','test_opencl_isai_ls'): flags+=['-include',shim.as_posix()]
                cmd=flags+[f'test/{name}.c']+(['src/.libs/liblis.a'] if name in native else [])+['-lm','-o',f'test/{name}.exe']
                must('compile-'+name,cmd)
            must('compile-block',['gcc','-std=c11','-O2','-fopenmp','-Iinclude','-DHAVE_CONFIG_H','examples/fea_quickstart/test_block_pcg.c','src/.libs/liblis.a','-lm','-o','test/block-pcg.exe'])
            summary['binary_sha256']={name:digest(root/'test'/(name+'.exe')) for name in ['test_opencl_csr']+primitive+native+['block-pcg']}
            if a.build_only: return 0
            cg=root/'test/test_opencl_cg.exe'; fp=root/'test/test_opencl_fp32_krylov_native.exe'; native_isai=root/'test/test_opencl_native_isai.exe'; block=root/'test/block-pcg.exe'
            run('isai-ls-host',[root/'test/test_opencl_isai_ls.exe'],settings={'LIS_OPENCL':'0'})
            run('partition-host',[root/'test/test_opencl_partition.exe','--host-only'],settings={'LIS_OPENCL':'0'},checks=[(r'^PARTITION_HOST scaled=[01] rhs=4 PASS$',2)])
            suite('fp64','qualify_opencl.py',['--half'])
            if a.optimized:suite('fp64-optimized','qualify_opencl.py',['--half','--optimized'],mandatory=False)
            suite('fp32-mixed','qualify_opencl_fp32.py')
            suite('recycling-isai','qualify_opencl_recycling.py',['--native-isai',native_isai])
            run('sell-fp64',[cg,'--sell','--require-resident'],settings={'LIS_OPENCL_SPMV':'sell','LIS_OPENCL_ADAPTIVE':'0'},gpu=True,checks=[(r'^Resident SELL certifications: 2/2$',1),(r'SELL launches=[1-9]\d* .*fallback=0 ',2)])
            run('sell-tune-fp64',[cg,'--sell','--require-resident'],settings={'LIS_OPENCL_SPMV':'sell-tune'},gpu=True,checks=[(r'^Resident SELL certifications: 2/2$',1),(r'FP64 SELL tune baseline_s=',2)])
            for precision in ('fp32','mixed'):
                for mode in ('sell','sell-tune'):
                    run(f'{mode}-{precision}',[fp,'--sell-require-resident'],settings={'LIS_OPENCL_PRECISION':precision,'LIS_OPENCL_FP32_SPMV':mode},gpu=True,checks=[(r'original residual=.* PASS',8),((r'FP32 SELL tune baseline_s=' if mode=='sell-tune' else r'FP32 SELL launches=[1-9]\d* .*fallback=0 '),8)])
            run('block-cg-pcg',[block],settings={'LIS_OPENCL_BLOCK_SPMM':'1','LIS_OPENCL_BLOCK_CG':'1'},gpu=True,checks=[(r'resident block CG certified rows=8 rhs=2',None),(r'resident block PCG certified rows=8 rhs=2',None),(r'resident block trial rejected; unchanged CPU recovery',None)])
            run('block-fgmres',[block],settings={'LIS_OPENCL_BLOCK_SPMM':'1','LIS_OPENCL_BLOCK_FGMRES':'1'},gpu=True,checks=[(r'^Resident Block FGMRES certifications: 1$',1),(r'^Restarted Block FGMRES certifications: 1$',1),(r'^Diagonal Block FGMRES certifications: 1$',1)])
            for degree in (0,2,4):run(f'tns-{degree}',[cg,'--tns','--require-resident'],settings={'LIS_OPENCL_ADAPTIVE':'0','LIS_OPENCL_ILU_TNS_DEGREE':str(degree)},gpu=True,checks=[(r'TNS solve .*certification=1',6),(fr'native TNS degree={degree} applications=[1-9]\d* launches=[1-9]\d*',6)])
            for cap in (1,3,8):run(f'fsai-{cap}',[cg,'--fsai','--require-resident'],settings={'LIS_OPENCL_ADAPTIVE':'0','LIS_OPENCL_FSAI_CAP':str(cap)},gpu=True,checks=[(r'NATIVE_FSAI .*certification=1',2),(fr'native FSAI selected cap={cap} ',2)])
            recycle_common={'LIS_OPENCL_RECYCLE':'1','LIS_OPENCL_ILU_NATIVE_ISAI':'0','LIS_OPENCL_COMMAND_BUFFER':'0','LIS_OPENCL_RECYCLE_CACHE':'1','LIS_OPENCL_CONTEXT_CACHE':'1'}
            recycle_settings={'tns':dict(recycle_common,LIS_OPENCL_RECYCLE_TNS='1',LIS_OPENCL_ILU_TNS_DEGREE='2',LIS_OPENCL_ILU_BATCH_LEVELS='0'),
                              'fsai':dict(recycle_common,LIS_OPENCL_RECYCLE_FSAI='1',LIS_OPENCL_FSAI_CAP='3',LIS_OPENCL_FSAI_CACHE='1',LIS_OPENCL_FSAI_REFRESH='1',LIS_OPENCL_FSAI_BUILD_THREADS='2')}
            for mode in ('tns','fsai'):
                run('recycle-'+mode,[native_isai,'--recycle-'+mode],settings=recycle_settings[mode],gpu=True,checks=[(r'resident FGCRO-DR certified',8),(r'FGCRO-DR trial rejected',1),(r'^RECYCLE_'+mode.upper()+r' step=\d+ certification=1 ',8)])
            run('adaptive-parilut',[native_isai,'--auto-precon'],settings={'LIS_OPENCL_PRECON_AUTO':'parilut'},gpu=True,checks=[(r'adaptive ParILUT selected=(parilut|exact) ',6),(r'adaptive ParILUT certified selected=(parilut|exact) applications=[1-9]\d*',6)])
            summary['gpu_pass']=all(x['passed'] for x in summary['cases'] if x['mandatory'])
            if a.matrix:
                # Separate performance outcome; never promotes fallback to GPU success.
                rhs=a.rhs if a.rhs=='known' else str(Path(a.rhs).resolve())
                ok,_=run('matrix-benchmark',[sys.executable,root/'tools/benchmark_opencl.py',root/'test/bench_opencl_native.exe',a.matrix.resolve(),rhs,'--solver',a.solver,'--precon',a.precon,'--tol',a.tol,'--repeats',a.repeats,'--threads',a.threads,'--require-gpu','--out',out/'matrix-benchmark'],mandatory=False,timeout=a.timeout*4)
                logs=list((out/'matrix-benchmark').glob('*-opencl.log'))
                if len(logs)!=a.repeats or not all(amd_gpu(log.read_text(errors='replace')) for log in logs):
                    rec=summary['cases'][-1];rec['errors'].append('missing or wrong RX 9060 XT benchmark device evidence');rec['passed']=False;ok=False
                summary['benchmark_pass']=ok
            return 0 if summary['gpu_pass'] and summary.get('benchmark_pass',True) else 1
    except (RuntimeError, OSError, subprocess.SubprocessError, KeyError, zipfile.BadZipFile) as e:
        summary['fatal']=str(e);print('ERROR:',e,file=sys.stderr);return 1
    finally:
        (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
        archive=shutil.make_archive(str(out),'zip',root_dir=out)
        print('Evidence:',archive,'\nGPU probe:', 'PASS' if summary['probe_pass'] else 'NOT QUALIFIED', '\nGPU qualification:', 'PASS' if summary['gpu_pass'] else 'NOT QUALIFIED',flush=True)

if __name__=='__main__':sys.exit(main())
