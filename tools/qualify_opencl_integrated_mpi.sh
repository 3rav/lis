#!/usr/bin/env bash
# Integrated qualification after the MPI gate; preserve exact pinned Autotools output.
set -euo pipefail
prior=b789936880fc9d24363595b2a177e2534c815b6b
ev=${RUNNER_TEMP:?}/lis-integrated-mpi-evidence
mkdir -p "$ev"
root=$(pwd -P)
opts=(--disable-maintainer-mode --enable-option-checking=fatal --enable-test --enable-omp --disable-shared --enable-static --disable-mpi --disable-fortran --disable-f90 --disable-saamg)
blocked=(ACLOCAL=false AUTOCONF=false AUTOHEADER=false AUTOMAKE=false)
for v in ${!LIS_@}; do unset "$v"; done
unset TARGET CPPFLAGS CFLAGS CXXFLAGS LDFLAGS LIBS
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE POCL_MAX_PTHREAD_COUNT=2
export OCL_ICD_VENDORS=/etc/OpenCL/vendors/pocl.icd
[[ -f "$OCL_ICD_VENDORS" ]]
if [[ ${1:-} == --archive ]]; then
    echo 'STAGE 2: committed exact generated templates, archive and make check'
    sh tools/install_opencl_autotools.sh "$RUNNER_TEMP/lis-autotools" > "$ev/autotools-install.log" 2>&1 || { tail -n 100 "$ev/autotools-install.log"; exit 1; }
    export PATH="$RUNNER_TEMP/lis-autotools/bin:$PATH"
    { autoconf --version; automake --version; } > "$ev/autotools-versions.txt"
    for pass in 1 2; do
        sh tools/regenerate_opencl_autotools.sh > "$ev/regeneration-$pass.log" 2>&1
        rm -rf autom4te.cache
        git status --porcelain=v1 --untracked-files=all > "$ev/regeneration-$pass.status"
        test ! -s "$ev/regeneration-$pass.status"
    done
    echo 'PASS: clean pinned regeneration, repeated twice'
    ./configure --enable-opencl "${opts[@]}" > "$ev/dist-configure.log" 2>&1 || { tail -n 80 "$ev/dist-configure.log"; exit 1; }
    make dist "${blocked[@]}" > "$ev/dist.log" 2>&1 || { tail -n 100 "$ev/dist.log"; exit 1; }
    git diff --exit-code HEAD --
    python3 - "$ev" <<'PY'
import hashlib,subprocess,sys,tarfile
from pathlib import Path
ev=Path(sys.argv[1])
archives=list(Path('.').glob('lis-*.tar.gz'));assert len(archives)==1, archives
tracked=subprocess.check_output(['git','ls-files','-z']).decode().split('\0')
explicit={'config/depcomp','configure-opencl.sh','OPENCL.md','OPENCL_AUDIT_FOLLOWUP.md','tools/calculix_matrixstorage_to_mtx.py','tools/benchmark_spmv_policy.py','tools/benchmark_spmv_tune.py'}
expected={p for p in tracked if p in explicit or (p.startswith(('src/matvec/','test/','tools/','doc/')) and 'opencl' in p.lower() and p!='tools/qualify_opencl_integrated_mpi.sh')}
generated=sorted(p for p in tracked if Path(p).name=='Makefile.in' or p in {'configure','aclocal.m4','include/lis_config.h.in','config/ltmain.sh'})
with tarfile.open(archives[0],'r:gz') as archive:
    members={m.name.split('/',1)[1]:m for m in archive if m.isfile() and '/' in m.name}
    assert not expected-members.keys(),sorted(expected-members.keys())
    with (ev/'generated.sha256').open('w') as manifest:
        for path in generated+['test/Makefile.am','test/check_opencl_extended.sh']:
            original=subprocess.check_output(['git','show','HEAD:'+path])
            assert path in members and archive.extractfile(members[path]).read()==original,path
            print(f'{hashlib.sha256(original).hexdigest()}  {path}',file=manifest)
print(f'PASS: {len(expected)} distributed OpenCL paths; generated templates match committed bytes')
(ev/'archive-name.txt').write_text(str(archives[0])+'\n')
PY
    mkdir "$RUNNER_TEMP/lis-extended-dist"
    tar -xzf "$(cat "$ev/archive-name.txt")" -C "$RUNNER_TEMP/lis-extended-dist" --strip-components=1
    cd "$RUNNER_TEMP/lis-extended-dist"
    CPPFLAGS=-DLIS_OPENCL_TEST_CPU_DEVICE ./configure --enable-opencl "${opts[@]}" > "$ev/archive-configure.log" 2>&1 || { tail -n 80 "$ev/archive-configure.log"; exit 1; }
    make -C src -j2 "${blocked[@]}" > "$ev/archive-build.log" 2>&1 || { tail -n 80 "$ev/archive-build.log"; exit 1; }
    rc=0
    LIS_OPENCL=0 timeout --kill-after=20s 1500s make -j2 check "${blocked[@]}" > "$ev/make-check.log" 2>&1 || rc=$?
    for name in test-suite.log check_opencl_extended.sh.log check_opencl_extended.sh.trs; do
        if [[ -f test/$name ]]; then cp "test/$name" "$ev/$name"; fi
    done
    printf 'make_check_exit=%s\n' "$rc" > "$ev/make-check-status.txt"
    test "$rc" -eq 0 || { tail -n 100 "$ev/make-check.log"; exit 1; }
    grep -Fxq 'PASS: extended OpenCL host/CPU suite: 48 cases' "$ev/check_opencl_extended.sh.log"
    grep -q '^:test-result: PASS' "$ev/check_opencl_extended.sh.trs"
    python3 - "$ev/check_opencl_extended.sh.log" <<'PY'
import re,sys
s=open(sys.argv[1]).read()
assert list(map(int,re.findall(r'^PASS: extended case (\d+)$',s,re.M)))==list(range(1,49))
PY
    echo 'PASS: full make check and all 48 explicit host/CPU cases'
    sha256sum -c "$ev/generated.sha256" > "$ev/archive-generated-verification.txt"
    python3 test/test_opencl_tools.py -v > "$ev/python.log" 2>&1
    grep -q 'Ran 16 tests' "$ev/python.log"
    if readelf -d test/test_opencl_csr test/test_opencl_fp32 test/test_opencl_fp32_krylov_native | grep -i 'NEEDED.*OpenCL'; then exit 1; fi
    export LIS_OPENCL=1 LIS_OPENCL_DEVICE=0 LIS_OPENCL_CG=1 LIS_OPENCL_BICGSTAB=1 LIS_OPENCL_GMRES=1 LIS_OPENCL_VERBOSE=1
    test/test_opencl_csr --sell-only > "$ev/archive-sell.log" 2>&1
    grep -Fq 'PASS: actual SELL SpMV' "$ev/archive-sell.log"
    test/test_opencl_fp32 --require-device > "$ev/archive-fp32.log" 2>&1
    for precision in fp64 fp32 mixed; do
        LIS_OPENCL_PRECISION=$precision test/test_opencl_fp32_krylov_native --require-resident > "$ev/archive-$precision-native.log" 2>&1
    done
    sha256sum -c "$ev/generated.sha256" >> "$ev/archive-generated-verification.txt"
    echo 'ALL INTEGRATED EXTENDED CHECKS PASS: pinned regeneration, archive, make check, 48 host/CPU cases, software OpenCL'
    exit 0
fi
if [[ ${1:-} == --abi ]]; then
    echo 'STAGE 3: ABI and unavailable runtime, independent of archive-stage result'
    base="$RUNNER_TEMP/lis-abi-sources"
    mkdir "$base"
    git archive HEAD > "$base/source.tar"
    newtree() { mkdir "$base/$1"; tar -xf "$base/source.tar" -C "$base/$1"; cd "$base/$1"; }
    for kind in longlong longdouble complex; do
        newtree "reject-$kind"
        rc=0
        ./configure --enable-opencl --enable-"$kind" "${opts[@]}" > "$ev/abi-reject-$kind.log" 2>&1 || rc=$?
        test "$rc" -ne 0
        grep -Fq 'OpenCL currently requires a real double, 32-bit index build' "$ev/abi-reject-$kind.log"
        echo "PASS: OpenCL rejects $kind ABI"
    done
    for kind in default longlong longdouble complex; do
        newtree "cpu-$kind"
        extra=()
        if [[ $kind != default ]]; then extra+=(--enable-"$kind"); fi
        ./configure --disable-opencl "${opts[@]}" "${extra[@]}" > "$ev/abi-cpu-$kind-configure.log" 2>&1 || { tail -n 80 "$ev/abi-cpu-$kind-configure.log"; exit 1; }
        case "$kind" in
          longlong) grep -Fxq '#define _LONG__LONG 1' include/lis_config.h ;;
          longdouble) grep -Fxq '#define _LONG__DOUBLE 1' include/lis_config.h ;;
          complex) grep -Eq '^#define (USE_COMPLEX|_COMPLEX) 1$' include/lis_config.h ;;
        esac
        if grep -Eq '^#define LIS_ENABLE_OPENCL 1$' include/lis_config.h; then exit 1; fi
        make -C src -j2 "${blocked[@]}" > "$ev/abi-cpu-$kind-build.log" 2>&1 || { tail -n 80 "$ev/abi-cpu-$kind-build.log"; exit 1; }
        make -C test testabi "${blocked[@]}" > "$ev/abi-cpu-$kind-test-build.log" 2>&1
        LIS_OPENCL=1 test/testabi > "$ev/abi-cpu-$kind-test.log" 2>&1
        grep -Fxq 'LIS_ABI_INFO=PASS' "$ev/abi-cpu-$kind-test.log"
        if readelf -d test/testabi | grep -i 'NEEDED.*OpenCL'; then exit 1; fi
        if [[ $kind == default ]]; then
            cc -std=c11 -O2 -fopenmp -Iinclude -DHAVE_CONFIG_H test/test_opencl_cg.c src/.libs/liblis.a -lm -o cpu-native
            LIS_OPENCL=0 ./cpu-native > "$ev/cpu-only-native.log" 2>&1
            grep -Fq 'PASS: native solver correctness (CPU fallback allowed)' "$ev/cpu-only-native.log"
            LIS_OPENCL=1 ./cpu-native --recycle > "$ev/cpu-only-recycle.log" 2>&1
            if readelf -d cpu-native | grep -i 'NEEDED.*OpenCL'; then exit 1; fi
        fi
        echo "PASS: CPU-only $kind ABI"
    done
    newtree no-runtime
    ./configure --enable-opencl "${opts[@]}" > "$ev/no-runtime-configure.log" 2>&1
    make -C src -j2 "${blocked[@]}" > "$ev/no-runtime-build.log" 2>&1 || { tail -n 80 "$ev/no-runtime-build.log"; exit 1; }
    cc -std=c11 -O2 -fopenmp -Iinclude -DHAVE_CONFIG_H test/test_opencl_cg.c src/.libs/liblis.a -ldl -lm -o native
    cc -std=c11 -O2 -Isrc/matvec/opencl_headers test/test_opencl_csr.c -ldl -lm -o csr
    cc -std=c11 -O2 -fopenmp -Iinclude -DHAVE_CONFIG_H test/bench_opencl_native.c src/.libs/liblis.a -ldl -lm -o bench
    if readelf -d native csr bench | grep -i 'NEEDED.*OpenCL'; then exit 1; fi
    cc -M -Isrc/matvec/opencl_headers test/test_opencl_csr.c > "$ev/bundled-header-deps.txt"
    grep -Fq 'opencl_headers/CL/cl.h' "$ev/bundled-header-deps.txt"
    if grep -Eq '/usr/(local/)?include/CL/' "$ev/bundled-header-deps.txt"; then exit 1; fi
    cc -std=c11 -O1 -g -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie -Isrc/matvec/opencl_headers test/test_opencl_csr.c -ldl -lm -o csr-san
    ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 ./csr-san --policy-only > "$ev/host-sanitizers.log" 2>&1
    grep -Fq 'combined inverse, recycling, tuning, adaptive decision and SELL idle budget' "$ev/host-sanitizers.log"
    python3 tools/build_opencl_spirv.py "$base/kernels.cl" --source-only > "$ev/kernel-export.log" 2>&1
    for lang in CL1.2 CL2.0 CL3.0; do
        clang -x cl -cl-std="$lang" -Xclang -finclude-default-header -fsyntax-only -Werror "$base/kernels.cl" > "$ev/kernel-$lang.log" 2>&1
    done
    mkdir "$base/empty-icd"
    export OCL_ICD_VENDORS="$base/empty-icd"
    export LIS_OPENCL=1 LIS_OPENCL_CG=1 LIS_OPENCL_BICGSTAB=1 LIS_OPENCL_GMRES=1 LIS_OPENCL_VERBOSE=1
    rc=0; ./csr > "$ev/no-runtime-csr.log" 2>&1 || rc=$?
    test "$rc" -eq 77
    ./native > "$ev/no-runtime-native.log" 2>&1
    grep -Fq 'PASS: native solver correctness (CPU fallback allowed)' "$ev/no-runtime-native.log"
    rc=0; ./native --require-resident > "$ev/no-runtime-strict.log" 2>&1 || rc=$?
    test "$rc" -ne 0
    if grep -Eq 'resident .* certified' "$ev/no-runtime-native.log" "$ev/no-runtime-strict.log"; then exit 1; fi
    echo 'PASS: no direct OpenCL linkage; bundled headers; empty-ICD CPU recovery; strict rejection; host sanitizers'
    # Native benchmark input/output smoke, using repository public test matrix and RHS.
    # This is not a physical GPU performance measurement or a private CCX replay.
    LIS_OPENCL=0 ./bench test/testmat0.mtx test/testvec0.mtx fgmres ilut 1e-8 > "$ev/benchmark-cpu-smoke.csv" 2> "$ev/benchmark-cpu-smoke.log"
    python3 - "$ev/benchmark-cpu-smoke.csv" <<'PY'
import csv,math,sys
from pathlib import Path
lines=Path(sys.argv[1]).read_text().splitlines()
header='requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s,lis_s,iteration_s,precon_s'
indices=[i for i,line in enumerate(lines) if line==header]
assert len(indices)==1, indices
i=indices[0]
assert len(lines[i+1:])==1, lines[i+1:]
rows=list(csv.DictReader(lines[i:i+2]))
assert len(rows)==1
r=rows[0]
assert (r['requested'],r['solver'],r['precon'])==('cpu','fgmres','ilut')
assert (int(r['rows']),int(r['nnz']),int(r['status']))==(100,460,0)
assert int(r['iterations'])>0
for field in ('relative_residual','independent_relative_residual'):
    value=float(r[field]);assert math.isfinite(value) and 0<=value<=1e-8,(field,value)
print('PASS: public benchmark CSV and independent residual')
PY
    echo 'ALL INTEGRATED ABI CHECKS PASS'
    exit 0
fi
trap 'rc=$?; printf "EXIT=%s\n" "$rc" > "$ev/result.txt"' EXIT
[[ $(uname -s) == Linux && $(id -u) != 0 ]]
[[ $(git cat-file -p HEAD | sed -n 's/^parent //p') == "$prior" ]]
[[ -z $(git status --porcelain) ]]
[[ $(git hash-object Makefile.in) == 96d6ca18c151f89e57586dff8e96511f5bd89b7a ]]
[[ $(git hash-object test/Makefile.am) == 1277aa34aa3a06888aab6b16189083c04d309016 ]]
[[ $(git hash-object test/Makefile.in) == 5a1a45a771b7133ac45d89b533c180eaeeb6f3ce ]]
[[ $(git hash-object test/check_opencl_extended.sh) == 2238ad697fe9955354a0b5687a2096df71c4be8a ]]
[[ -x test/check_opencl_extended.sh ]]
git log -2 --format=fuller > "$ev/qualification-head.txt"
# ABI runs independently even if archive tests fail. Separate shell processes
# preserve errexit inside each phase. Archive and ABI logs are both retained.
arc=0; abi=0
bash "$root/tools/qualify_opencl_integrated_mpi.sh" --archive || arc=$?
cd "$root"
bash "$root/tools/qualify_opencl_integrated_mpi.sh" --abi || abi=$?
printf 'archive_exit=%s\nabi_exit=%s\n' "$arc" "$abi" > "$ev/phase-status.txt"
test "$arc" -eq 0 && test "$abi" -eq 0
