#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
build=$(realpath "${1:?configured static LIS build required}")
shift
(( $# == 6 ))
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CC:-gcc}" -O2 -DNDEBUG -fopenmp -I"$build/include" -I"$build" \
    "$here/lis_native_refresh_audit.c" "$build/src/.libs/liblis.a" \
    -Wl,--wrap=lis_precon_create -Wl,--wrap=lis_precon_update_ilut_frozen \
    -lm -o "$tmp/refresh-audit"
export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for mode in fp64 level fp32 both; do
    export LIS_EXPERIMENT_ILUTP_LEVEL_REFRESH=0 LIS_EXPERIMENT_ILUTP_FP32_REUSE=0
    case "$mode" in
      level) export LIS_EXPERIMENT_ILUTP_LEVEL_REFRESH=1 ;;
      fp32) export LIS_EXPERIMENT_ILUTP_FP32_REUSE=1 ;;
      both) export LIS_EXPERIMENT_ILUTP_LEVEL_REFRESH=1 LIS_EXPERIMENT_ILUTP_FP32_REUSE=1 ;;
    esac
    printf '\nMODE=%s\n' "$mode"
    /usr/bin/time -f 'RESOURCE rss_kib=%M wall=%e exit=%x' "$tmp/refresh-audit" "$@"
done
