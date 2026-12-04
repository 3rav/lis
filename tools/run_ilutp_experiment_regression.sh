#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
build=$(realpath "${1:?configured static LIS build required}")
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CC:-gcc}" -O2 -DNDEBUG -fopenmp -I"$build/include" -I"$build" \
    "$root/test/testilutp_symbolic.c" "$build/src/.libs/liblis.a" \
    -Wl,--wrap=lis_precon_create -Wl,--wrap=lis_precon_update_ilut_frozen \
    -lm -o "$tmp/sequence-audit"
export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for mode in default level fp32 both; do
    export OMP_NUM_THREADS=1 LIS_EXPERIMENT_ILUTP_LEVEL_REFRESH=0 LIS_EXPERIMENT_ILUTP_FP32_REUSE=0
    case "$mode" in
      level) export OMP_NUM_THREADS=4 LIS_EXPERIMENT_ILUTP_LEVEL_REFRESH=1 ;;
      fp32) export LIS_EXPERIMENT_ILUTP_FP32_REUSE=1 ;;
      both) export OMP_NUM_THREADS=4 LIS_EXPERIMENT_ILUTP_LEVEL_REFRESH=1 LIS_EXPERIMENT_ILUTP_FP32_REUSE=1 ;;
    esac
    printf '\nMODE=%s\n' "$mode"
    "$tmp/sequence-audit"
done
