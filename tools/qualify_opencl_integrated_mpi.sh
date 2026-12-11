#!/usr/bin/env bash
set -euo pipefail
base=9f7ae59da22f6a95644751d8b471a8ef2c0cc654
tree=5accaebc307d28433f2e4951e049e73d912e883f
work=$(pwd -P)
ev=${RUNNER_TEMP:?}/lis-integrated-mpi-evidence
mkdir -p "$ev"
trap 'rc=$?; printf "EXIT=%s\n" "$rc" > "$ev/result.txt"' EXIT
[[ $(uname -s) == Linux && $(id -u) != 0 ]]
[[ $(git cat-file -p HEAD | sed -n 's/^parent //p') == "$base" ]]
[[ $(git cat-file -p "$base" | sed -n '1s/^tree //p') == "$tree" ]]
[[ -z $(git status --porcelain) ]]
git diff --full-index --binary --no-renames "$base" HEAD -- . ':(exclude).github/workflows/opencl-integrated-mpi-qualification.yml' ':(exclude)tools/qualify_opencl_integrated_mpi.sh' > "$ev/combined-before.patch"
printf '%s  %s\n' fcce146b20e6d293d868e8f8bddf54fd31a386fd674f877bf421d1fe0191833d "$ev/combined-before.patch" | sha256sum -c -
git diff "$base" HEAD --check
{ git log -2 --format=fuller; uname -a; mpirun --version; mpicc --showme; gcc --version; } > "$ev/environment.txt"
mpirun --version | grep -qi 'Open MPI'
[[ -f /etc/OpenCL/vendors/pocl.icd ]]
for v in ${!LIS_@}; do unset "$v"; done
unset TARGET CPPFLAGS CFLAGS CXXFLAGS LDFLAGS LIBS
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE POCL_MAX_PTHREAD_COUNT=2
export OCL_ICD_VENDORS=/etc/OpenCL/vendors/pocl.icd
export ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1
flags='-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all'
CC=mpicc CPPFLAGS=-DLIS_OPENCL_TEST_CPU_DEVICE CFLAGS="$flags" LDFLAGS='-fsanitize=address,undefined' \
 ./configure --enable-opencl --enable-option-checking=fatal --enable-mpi --disable-shared --enable-static --disable-fortran --disable-f90 --disable-saamg --disable-maintainer-mode \
 > "$ev/configure.log" 2>&1 || { tail -n 80 "$ev/configure.log"; exit 1; }
make -C src -j2 > "$ev/build.log" 2>&1 || { tail -n 80 "$ev/build.log"; exit 1; }
# Match the upstream sanitized MPI test configuration. No adaptive fault macro.
mpicc -std=c11 $flags -no-pie -Iinclude -DHAVE_CONFIG_H test/test_opencl_mpi.c src/.libs/liblis.a -ldl -lm -o "$work/mpi-fixture" > "$ev/test-compile.log" 2>&1 || { cat "$ev/test-compile.log"; exit 1; }
sha256sum "$work/mpi-fixture" src/.libs/liblis.a > "$ev/binary-hashes.txt"
cat > "$work/rank-env" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
case "${OMPI_COMM_WORLD_RANK:-}" in 0) value=$2;; 1) value=$3;; *) exit 2;; esac
export "$1=$value"
printf 'MPI_RANK_ENV rank=%s %s=%s\n' "$OMPI_COMM_WORLD_RANK" "$1" "$value" >&2
exec "$4" "$5"
EOF
chmod +x "$work/rank-env"
python3 - "$ev" "$work" <<'PY'
import collections,hashlib,json,math,os,re,subprocess,sys
from pathlib import Path
p,w=map(Path,sys.argv[1:]);exe=str(w/'mpi-fixture');wrapper=str(w/'rank-env')
env={k:v for k,v in os.environ.items() if not k.startswith('LIS_')}
env.update(LIS_OPENCL='1',LIS_OPENCL_RECYCLE='1',LIS_OPENCL_MPI_RECYCLE='1',LIS_OPENCL_DEVICE='0',LIS_OPENCL_VERBOSE='1',LIS_OPENCL_PRECISION='fp64')
seq=[(0,0),(1,1),(0,1),(1,2),(0,2),(1,3),(0,3),(1,4)]
tols={'fp64':1e-12,'fp32':1e-5,'mixed':1e-10}
summary={'status':'FAIL','cases':[],'runtime':'PoCL software OpenCL; not physical GPU','sanitizers':'ASan/UBSan, MPI/ICD leak detection disabled'}
def run(name,precision='fp64',overlap='0',cpu=False,inject=None):
    mode='--recycle' if precision=='fp64' else '--recycle-'+precision
    e=dict(env,LIS_OPENCL_PRECISION=precision,LIS_OPENCL_MPI_OVERLAP=overlap,LIS_OPENCL='0' if cpu else '1')
    args=[exe,mode] if inject is None else [wrapper,*inject,exe,mode]
    cmd=['timeout','--kill-after=10s','180s','mpirun','--oversubscribe','-n','2',*args]
    row={'name':name,'precision':precision,'overlap':overlap,'inject':inject,'cpu':cpu,'status':'FAIL','command':cmd,'env':{k:v for k,v in e.items() if k.startswith(('LIS_','OMP_','POCL_','ASAN_','UBSAN_','OCL_'))}}
    summary['cases'].append(row);log=p/(name+'.log');print('RUN',name,flush=True)
    with log.open('wb') as f: r=subprocess.run(cmd,env=e,cwd=w,stdout=f,stderr=subprocess.STDOUT)
    row['exit']=r.returncode;data=log.read_bytes();row['sha256']=hashlib.sha256(data).hexdigest();s=data.decode(errors='replace')
    def need(ok,why):
        if not ok: raise RuntimeError(f'{name}: {why}; see {log}')
    need(r.returncode==0,'nonzero exit, timeout or rank failure')
    need(not re.search(r'ERROR: AddressSanitizer|runtime error:|UndefinedBehaviorSanitizer|LeakSanitizer',s),'sanitizer diagnostic')
    need(s.count('PASS: MPI GCRO-DR/FGCRO-DR recycle sequence')==1,'missing sequence certificate')
    rs=re.findall(r'MPI_RECYCLE_ORACLE step=(\d+) updates=(\d+) residual=(\S+) tol=(\S+)',s)
    need([(int(a),int(b)) for a,b,_,_ in rs]==seq,'wrong independent oracle sequence')
    values=[]
    for _,_,v,t in rs:
        v,t=float(v),float(t);need(t==tols[precision] and math.isfinite(v) and 0<=v<=t,'independent residual failed');values.append(v)
    certs=collections.Counter(re.findall(r'MPI resident (GCRO-DR|FGCRO-DR) certified',s))
    if not cpu and inject is None:
        need(certs=={'GCRO-DR':8,'FGCRO-DR':8},f'wrong resident count {certs}')
    else:
        need(not re.search(r'MPI resident .* certified',s),'unexpected resident certification')
    if inject is not None:
        for rank,value in enumerate(inject[1:]):
            need(f'MPI_RANK_ENV rank={rank} {inject[0]}={value}' in s,'missing rank-local injection')
    row.update(status='PASS',solves=8,max_independent_residual=max(values),resident_rank_certificates=dict(certs));print('PASS',name,flush=True)
try:
    run('cpu-fp64',cpu=True)
    for precision in tols:
        for overlap in ('0','1'):run(f'{precision}-overlap-{overlap}',precision,overlap)
        run(f'{precision}-rank-failure',precision,'1',inject=('LIS_OPENCL_TEST_MPI_FAIL_ITER','0','2'))
    run('mismatched-opt-in',inject=('LIS_OPENCL_MPI_RECYCLE','1','0'))
    run('mismatched-isai',inject=('LIS_OPENCL_ILU_NATIVE_ISAI','1','0'))
    run('mismatched-precision','mixed',inject=('LIS_OPENCL_PRECISION','fp32','mixed'))
    assert len(summary['cases'])==13
    summary['status']='PASS';summary['solves']=104
finally:
    (p/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
PY

git diff --full-index --binary --no-renames "$base" HEAD -- . ':(exclude).github/workflows/opencl-integrated-mpi-qualification.yml' ':(exclude)tools/qualify_opencl_integrated_mpi.sh' > "$ev/combined-after.patch"
cmp "$ev/combined-before.patch" "$ev/combined-after.patch"
git diff --exit-code HEAD --
sha256sum -c "$ev/binary-hashes.txt"
echo 'ALL INTEGRATED MPI RECYCLE TESTS PASS: 13 scenarios, 104 solutions (software OpenCL)'
