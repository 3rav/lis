#!/usr/bin/env bash
# Stage 2 of the integration qualification. Stage 1 (MPI) remains at 3edf6cae.
# The workflow entrypoint and evidence directory are reused; no MPI rerun is claimed.
set -euo pipefail
prior=122c53a239dbe2dc8fad929559d9bf43f93e12f9
ev=${RUNNER_TEMP:?}/lis-integrated-mpi-evidence
mkdir -p "$ev"
trap 'rc=$?; printf "EXIT=%s\n" "$rc" > "$ev/result.txt"' EXIT
[[ $(uname -s) == Linux && $(id -u) != 0 ]]
[[ $(git cat-file -p HEAD | sed -n 's/^parent //p') == "$prior" ]]
[[ $(git diff --name-only "$prior" HEAD) == tools/qualify_opencl_integrated_mpi.sh ]]
[[ -z $(git status --porcelain) ]]
[[ $(git hash-object test/Makefile.am) == a5bd4b13ba4b5337d8872a00be91a04783bba033 ]]
git log -2 --format=fuller > "$ev/qualification-head.txt"
echo 'STAGE 2: proposed make check registration, pinned regeneration and archive validation'
# Disposable CI checkout only. Preserve the exact candidate patch for review;
# do not commit generated files from an Actions runner.
python3 - <<'PY'
from pathlib import Path
p=Path('test/Makefile.am')
s=p.read_text()
def replace(a,b):
    global s
    assert s.count(a)==1, a
    s=s.replace(a,b)
replace('if ENABLE_OOM_TESTS\ncheck_PROGRAMS = ',
        'check_PROGRAMS =\nif ENABLE_OOM_TESTS\ncheck_PROGRAMS += ')
anchor='  test_opencl_fp32_precon_native_SOURCES = test_opencl_fp32_precon_native.c\n'
replace(anchor,anchor+'''  # Host and CPU regression modes only; strict GPU/MPI tests are separate.
  check_PROGRAMS += test_opencl_block_pencil test_opencl_isai_ls test_opencl_native_precon \\
                    test_opencl_partition test_opencl_recycle_precon test_opencl_recycle_composite \\
                    test_opencl_adaptive
  test_opencl_block_pencil_SOURCES = test_opencl_block_pencil.c
  test_opencl_isai_ls_SOURCES = test_opencl_isai_ls.c
  test_opencl_isai_ls_CPPFLAGS = $(AM_CPPFLAGS) -I$(top_srcdir)/src/matvec/opencl_headers
  test_opencl_isai_ls_LDADD =
  test_opencl_native_precon_SOURCES = test_opencl_native_precon.c
  test_opencl_partition_SOURCES = test_opencl_partition.c
  test_opencl_partition_CPPFLAGS = $(AM_CPPFLAGS) -I$(top_srcdir)/src/matvec/opencl_headers
  test_opencl_recycle_precon_SOURCES = test_opencl_recycle_precon.c
  test_opencl_recycle_composite_SOURCES = test_opencl_recycle_composite.c
  test_opencl_adaptive_SOURCES = test_opencl_adaptive.c
  TESTS += check_opencl_extended.sh
  TESTS_ENVIRONMENT += EXEEXT=$(EXEEXT)
  EXTRA_DIST += check_opencl_extended.sh
''')
p.write_text(s)
q=Path('test/check_opencl_extended.sh')
assert not q.exists()
q.write_text(r'''#!/bin/sh
# Deterministic host and CPU reference checks, independent of user GPU policy.
set -eu
for name in $(env | sed -n 's/^\(LIS_[A-Za-z0-9_]*\)=.*/\1/p'); do
    unset "$name"
done
export LIS_OPENCL=0 LIS_OPENCL_ADAPTIVE=0 LIS_OPENCL_GMRES=1 LIS_OPENCL_TRIAL_MAXITER=0
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
e=${EXEEXT:-}
count=0
run() {
    printf 'RUN: %s\n' "$*"
    "$@"
    count=$((count+1))
    printf 'PASS: extended case %s\n' "$count"
}
run "./test_opencl_csr$e" --policy-only
for mode in block-spmm pencil pencil-iterative; do
    run "./test_opencl_block_pencil$e" --"$mode"
done
run "./test_opencl_isai_ls$e"
run "./test_opencl_partition$e" --host-only
for mode in isai tns parilut fsai cache refresh auto-refresh fsai-cache fsai-refresh; do
    run "./test_opencl_native_precon$e" --"$mode" --cpu
done
for bs in 3 6; do
    for spec in block-jacobi: block-jacobi-local:-local block-lu:-lu block-ilu0:-ilu0; do
        run env LIS_OPENCL_PRECON_AUTO="block$bs${spec#*:}" "./test_opencl_native_precon$e" --"${spec%:*}" --cpu
    done
done
for mode in quality cache revalidate grid grid-reject isai parilut isai-cache parilut-cache execution-key multi-cache multi-cost fsai fsai-cache; do
    run "./test_opencl_adaptive$e" --"$mode"
done
export LIS_MFAMG_SPARSE_TERMINAL=1 LIS_MFAMG_SPARSE_TERMINAL_PASSES=8
for mode in recycle recycle-factors recycle-cache recycle-mfamg recycle-fp32 recycle-mixed; do
    run "./test_opencl_cg$e" --"$mode"
done
for mode in isai tns fsai; do
    run "./test_opencl_recycle_precon$e" --"$mode"
done
for mode in ordinary recycle; do
    run "./test_opencl_recycle_composite$e" --"$mode"
done
test "$count" -eq 48
printf 'PASS: extended OpenCL host/CPU suite: %s cases\n' "$count"
''')
q.chmod(0o755)
PY
git add -N test/check_opencl_extended.sh
sh -n test/check_opencl_extended.sh
git diff --check
git diff --binary --full-index HEAD > "$ev/proposed-registration.patch"
sh tools/install_opencl_autotools.sh "$RUNNER_TEMP/lis-autotools" > "$ev/autotools-install.log" 2>&1 || { tail -n 100 "$ev/autotools-install.log"; exit 1; }
export PATH="$RUNNER_TEMP/lis-autotools/bin:$PATH"
{ autoconf --version; automake --version; } > "$ev/autotools-versions.txt"
rc=0
sh tools/regenerate_opencl_autotools.sh > "$ev/regeneration.log" 2>&1 || rc=$?
rm -rf autom4te.cache
git status --porcelain=v1 --untracked-files=all > "$ev/regeneration.status"
git diff --binary --full-index HEAD > "$ev/candidate.patch"
git diff --stat HEAD > "$ev/candidate.stat"
cat "$ev/candidate.stat"
test "$rc" -eq 0 || { tail -n 100 "$ev/regeneration.log"; exit 1; }
# Automake 1.18.1 emits trailing spaces on empty assignments and dependency rules.
# Preserve generated bytes. Keep all other whitespace checks active.
git diff --check -- . ':(exclude)Makefile.in' ':(exclude)test/Makefile.in'
git -c core.whitespace=-blank-at-eol diff --check -- Makefile.in test/Makefile.in
python3 - <<'PY'
import re, subprocess
generated_diff=subprocess.check_output(['git','diff','HEAD','--','Makefile.in','test/Makefile.in'],text=True)
for line in generated_diff.splitlines():
    if line.startswith('+') and not line.startswith('+++') and line.rstrip(' \t')!=line:
        assert re.fullmatch(r'\+@ENABLE_MPI_FALSE@@ENABLE_OPENCL_TRUE@test_opencl_isai_ls_LDADD = |\+test_opencl_(?:adaptive|block_pencil|isai_ls|native_precon|partition|recycle_composite|recycle_precon)\$\(EXEEXT\): .*\$\(EXTRA_test_opencl_\w+_DEPENDENCIES\) ',line), ('unexpected generated whitespace',line)
assert subprocess.check_output(['git','hash-object','Makefile.in'],text=True).strip()=='96d6ca18c151f89e57586dff8e96511f5bd89b7a'
paths=set(subprocess.check_output(['git','diff','--name-only','HEAD'],text=True).splitlines())
expected={'Makefile.in','test/Makefile.am','test/Makefile.in','test/check_opencl_extended.sh'}
assert paths==expected, ('unexpected regeneration changes', paths, expected)
assert not subprocess.check_output(['git','ls-files','--others','--exclude-standard'])
PY
sha256sum "$ev/candidate.patch" > "$ev/candidate.sha256"
echo 'PASS: pinned regeneration; expected registration files and verified root template line wrap'
# Require idempotent regeneration before proceeding.
sh tools/regenerate_opencl_autotools.sh > "$ev/regeneration-repeat.log" 2>&1
rm -rf autom4te.cache
git diff --binary --full-index HEAD > "$ev/candidate-repeat.patch"
cmp "$ev/candidate.patch" "$ev/candidate-repeat.patch"
echo 'PASS: repeat pinned regeneration byte-identical'
for v in ${!LIS_@}; do unset "$v"; done
unset TARGET CPPFLAGS CFLAGS CXXFLAGS LDFLAGS LIBS
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE POCL_MAX_PTHREAD_COUNT=2
export OCL_ICD_VENDORS=/etc/OpenCL/vendors/pocl.icd
[[ -f "$OCL_ICD_VENDORS" ]]
opts=(--disable-maintainer-mode --enable-opencl --enable-option-checking=fatal --enable-test --enable-omp --disable-shared --disable-mpi --disable-fortran --disable-f90 --disable-saamg)
blocked=(ACLOCAL=false AUTOCONF=false AUTOHEADER=false AUTOMAKE=false)
./configure "${opts[@]}" > "$ev/dist-configure.log" 2>&1 || { tail -n 80 "$ev/dist-configure.log"; exit 1; }
make dist "${blocked[@]}" > "$ev/dist.log" 2>&1 || { tail -n 100 "$ev/dist.log"; exit 1; }
git diff --binary --full-index HEAD > "$ev/candidate-after-dist.patch"
cmp "$ev/candidate.patch" "$ev/candidate-after-dist.patch"
python3 - "$ev" <<'PY'
import hashlib,subprocess,sys,tarfile
from pathlib import Path
ev=Path(sys.argv[1])
archives=list(Path('.').glob('lis-*.tar.gz'))
assert len(archives)==1, archives
tracked=subprocess.check_output(['git','ls-files','-z']).decode().split('\0')
explicit={'config/depcomp','configure-opencl.sh','OPENCL.md','OPENCL_AUDIT_FOLLOWUP.md','tools/calculix_matrixstorage_to_mtx.py','tools/benchmark_spmv_policy.py','tools/benchmark_spmv_tune.py'}
# The qualification-only CI entrypoint is not a distributable library tool.
expected={p for p in tracked if p in explicit or (p.startswith(('src/matvec/','test/','tools/','doc/')) and 'opencl' in p.lower() and p!='tools/qualify_opencl_integrated_mpi.sh')}
generated=sorted(p for p in tracked if Path(p).name=='Makefile.in' or p in {'configure','aclocal.m4','include/lis_config.h.in','config/ltmain.sh'})
with tarfile.open(archives[0],'r:gz') as archive:
    members={m.name.split('/',1)[1]:m for m in archive if m.isfile() and '/' in m.name}
    assert not expected-members.keys(), sorted(expected-members.keys())
    with (ev/'generated.sha256').open('w') as manifest:
        for path in generated+['test/Makefile.am','test/check_opencl_extended.sh']:
            original=Path(path).read_bytes()
            assert path in members and archive.extractfile(members[path]).read()==original,path
            print(f'{hashlib.sha256(original).hexdigest()}  {path}',file=manifest)
print(f'PASS: {len(expected)} distributed OpenCL paths; generated templates match candidate')
(ev/'archive-name.txt').write_text(str(archives[0])+'\n')
PY
mkdir "$RUNNER_TEMP/lis-extended-dist"
tar -xzf "$(cat "$ev/archive-name.txt")" -C "$RUNNER_TEMP/lis-extended-dist" --strip-components=1
cd "$RUNNER_TEMP/lis-extended-dist"
CPPFLAGS=-DLIS_OPENCL_TEST_CPU_DEVICE ./configure "${opts[@]}" > "$ev/archive-configure.log" 2>&1 || { tail -n 80 "$ev/archive-configure.log"; exit 1; }
make -C src -j2 "${blocked[@]}" > "$ev/archive-build.log" 2>&1 || { tail -n 80 "$ev/archive-build.log"; exit 1; }
# Full default make check, including the new explicit CPU-only test wrapper.
# Preserve failures separately from the already passed MPI gate.
rc=0
LIS_OPENCL=0 timeout --kill-after=20s 1500s make -j2 check "${blocked[@]}" > "$ev/make-check.log" 2>&1 || rc=$?
for name in test-suite.log check_opencl_extended.log check_opencl_extended.trs; do
    if [[ -f test/$name ]]; then cp "test/$name" "$ev/$name"; fi
done
printf 'make_check_exit=%s\n' "$rc" > "$ev/make-check-status.txt"
test "$rc" -eq 0 || { tail -n 120 "$ev/make-check.log"; exit 1; }
grep -Fxq 'PASS: extended OpenCL host/CPU suite: 48 cases' "$ev/check_opencl_extended.log"
grep -q '^:test-result: PASS' "$ev/check_opencl_extended.trs"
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
