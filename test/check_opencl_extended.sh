#!/bin/sh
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
