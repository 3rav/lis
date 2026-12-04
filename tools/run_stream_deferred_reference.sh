#!/usr/bin/env bash
# Inputs are supplied by the caller. Never download or commit private data.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
build=$(realpath "${1:?LIS build directory required}")
shift
mode=${1:?refresh, hybrid, deferred or compact required required}
shift
[[ "$mode" == refresh || "$mode" == hybrid || "$mode" == deferred || "$mode" == compact ]]
(( $# >= 3 && $# % 3 == 0 ))
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
gcc -O2 -DNDEBUG -fopenmp -I"$build/include" -I"$build" \
  "$here/lis_stream_deferred_reference.c" "$build/src/.libs/liblis.a" \
  -Wl,--wrap=lis_precon_create -Wl,--wrap=lis_precon_update_ilut_frozen \
  -lm -o "$tmp/stream_deferred"
/usr/bin/time -f 'RESOURCE rss_kib=%M wall=%e exit=%x' \
  timeout --kill-after=5 "${STREAM_UNION_TIMEOUT:-240}" "$tmp/stream_deferred" "$mode" "$@"
