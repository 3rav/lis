# Experimental symbolic ILUTP numerical refresh and resident FP32 storage

This branch is experimental. It does not change installed options, public structure sizes, or default solver behavior. It is not a request for upstream merge. Only use the environment switches on a dedicated, real-double, int32, non-MPI CSR run with symbolic complete-fill ILUTP, exact minimum-degree ordering, and frozen-pattern reuse. No pivot recovery, general MPI support, or production resource guarantee is implied.

## Level-scheduled numerical refresh

Set `LIS_EXPERIMENT_ILUTP_LEVEL_REFRESH=1` and configure OpenMP. The numeric row kernel reads only completed strict-lower dependency rows. The experiment computes dependency levels from L, groups rows by level, and uses private scratch for each worker. It executes narrow levels serially and parallelizes wider levels. Errors invalidate the factors. The schedule is rebuilt on every numeric refresh; initial symbolic factor creation, triangular substitution, and minimum-degree ordering remain serial. A speedup is not guaranteed.

## Resident FP32

Set `LIS_EXPERIMENT_ILUTP_FP32_REUSE=1`. The attached reuse state owns FP32 L/U coefficient arrays. FP64 factorization, diagonal reciprocal storage, and substitution arithmetic remain unchanged. After numeric creation/refresh, coefficients are packed and FP64 row values are released. On refresh the old factors are invalidated, the packed rows released and fresh FP64 rows allocated, then packed again. Non-finite or out-of-range coefficients fail. Rounding may increase the iteration count and residual. No global memory bound or peak RSS reduction is claimed.

This is NOT compatible with unrestricted direct reads of internal FP64 factor arrays while FP32 is active. The diagnostic access path in the existing regression was adapted to read the active representation; default FP64 numerical tests retain their existing checks. A future production design needs a complete audit of internal/external factor inspection, precision/configuration contracts, allocator fault injection, sanitizer/MPI/complex/extended-precision checks, and an explicit per-solver option rather than process-global experiment switches.

## Reproduce the library regression

Configure and build static LIS with real double/int32/non-MPI and OpenMP. Run from repository root:

```bash
bash tools/run_ilutp_experiment_regression.sh /path/to/lis-build
```

All four configurations of the existing symbolic ILUTP regression were exercised locally on a 2.1.26 source build containing these exact affected files. Their upstream develop base file hashes were checked. A complete build of the exact branch and comprehensive CI remain outstanding. Private engineering matrices, paths, DOF data, checksums and private model results are not part of this branch.
