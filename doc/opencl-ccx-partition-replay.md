# Physical AMD replay: final partition composite qualification

The experimental branch qualifies FGMRES + MFAMG + fixed-weight partitioned
ISAI LS on synthetic H8 with PoCL. This is **not** a physical AMD performance
certificate. Keep the existing default solver and upstream PRs unchanged.

## Build and run locally

Use a clean checkout of this branch, without the CI-only CPU-device macro:

```sh
git checkout feature/opencl-ccx-diagnostics
git rev-parse HEAD
sh configure-opencl.sh --enable-omp --enable-half --disable-shared
make -C src -j2
cc -std=c11 -O2 -fopenmp -Iinclude -DHAVE_CONFIG_H \
  test/bench_opencl_native.c src/.libs/liblis.a -ldl -lm -o /tmp/ccx-native
python3 tools/replay_ccx_partition.py --bench /tmp/ccx-native \
  --matrix /private/A.mtx --rhs /private/b.mtx \
  --basis /private/mechanical_modes.mtx --revision "$(git rev-parse HEAD)" \
  --output /private/ccx-replay-01 --repeats 3
```

The target is the original 60,265-row, 3,629,759-entry expanded CSR
system, original RHS, actual equation-ordered mechanical interpolation
basis, restart 120, budget 500, tolerance 1e-8. Do not substitute another
Newton snapshot, manufacture RHS, infer displacement ordering from the
matrix, or generate arbitrary modes. Matrix Market basis must have exactly
the matrix row count, with columns representing the actual restricted modes.
The existing benchmark validates and normalizes columns. The symmetric
matrixstorage converter does not provide RHS or basis.

The default four profiles measure native ILUTP, native MFAMG with 8
disjoint local factors, partitioned priority LS FP64, and global priority
LS FP64. Optional repeated `--profile` selects specific controls, e.g.
`gpu-d8-full`, `gpu-d8-priority-fp32`, `cpu-global`.
Use `--device` for the existing ordinal selection if necessary. The
script requires actual GPU/AMD device diagnostics, original-system residual
<=1e-8, resident trace, factor applications and two factor SpMVs per
direction. A successful CPU fallback, setup refusal, timeout, or iteration
budget failure is **not** a GPU certificate. It saves results even when a
profile fails. Exit 0 means every requested repeat qualified; exit 1
means at least one did not. Compare only complete certified profiles.

Report includes local SHA-256 hashes of matrix, RHS, basis and binary,
source revision supplied by operator, platform, raw logs, per-run timings
and medians. Output directory must not already exist. No uploads are
performed. Share only sanitized report/logs if allowed by data policy.
The previous CPU ILUTP 8.391 s/269 directions is historical; remeasure
on the same machine and compare wall time, not just device trial time.
The 200M per-factor ISAI construction limit and other existing guards
remain in force: a large matrix may legitimately be rejected.
Do not raise limits or enable cache/recycling blindly. Physical replay
is a separate qualification from the synthetic CI, not a guaranteed speedup.
