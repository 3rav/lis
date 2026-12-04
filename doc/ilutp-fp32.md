# Optional FP32 ILUTP storage

Select `-p ilut -ilutp 2` to build an ordinary column-pivoted ILUTP
factorization in double precision, then store the strictly triangular
L and U coefficients in IEEE binary32. The inverse diagonal, original
index pattern, scaling and permutations remain unchanged. Forward and
transpose triangular substitutions accumulate in double precision.

Example:

```text
-i fgmres -p ilut -ilutp 2 -ilutp_threshold 0.5 -ilut_drop 0.02 -ilut_rate 1.1 -scale none -omp_num_threads 1 -tol 1e-10
```

The existing modes `-ilutp 0` (disabled) and `-ilutp 1` (normal
FP64 factors) are unchanged. Mode changes participate in the existing
sequence-preconditioner configuration comparison. Unlike legacy mode 1,
mode 2 is explicitly rejected with a preconditioner other than ILUT
rather than silently ignored.

After successful conversion, the original numerical L/U rows are
freed, not retained as a fallback. The factor coefficient payload is
4 bytes rather than 8 bytes per stored strictly triangular entry,
apart from a sentinel for an empty factor. Index arrays, row tables,
inverse diagonal and work vectors are additional storage. Setup
temporarily needs both representations; peak memory is not halved.
No speedup or convergence equivalence is guaranteed for ill-conditioned
systems. Out-of-range and nonfinite coefficients fail with a solver error and a
message suggesting mode 1. Tiny off-diagonal entries may round to zero;
the inverse diagonal remains FP64 and must be finite and nonzero.
The FP32 apply checks the final rescaled output for nonfinite values
and reports breakdown; legacy FP64 apply behavior is unchanged.

The initial implementation supports non-MPI, real-double CSR and
one active OpenMP thread at setup and apply, ordinary incomplete and full-fill ILUTP,
including RCM and row/column scaling. RAS, additive Schwarz, hybrid and MFAMG composite modes are not
supported in FP32 mode. See the experimental symbolic extension below. Extended-precision vector applications are
rejected. The preconditioner structure grows by two pointers; rebuild
LIS and dependent applications together.

The native regression checks the actual released FP64 rows, both
triangular action directions, the sequence cache mode switch and
physical residual on an incomplete factor. Numerical changes for ordinary (non-symbolic) FP32 in a
sequence under AUTO policy rebuild the FP32 factor, including the
FROZEN_PATTERN refresh policy. Manual bounded-age reuse remains unchanged. Range tests cover off-diagonal underflow and overflow.

## Experimental symbolic FP32 numerical refresh

For real-double int32 non-MPI CSR, use `-ilutp 2 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1 -scale none` and FROZEN_PATTERN refresh. The initial symbolic setup still computes and packs FP64 factors. Subsequent fixed-pattern updates write directly into the official packed FP32 arrays, with FP64 scratch and diagonal reciprocals; no full FP64 L/U numerical arrays are allocated on refresh. The algorithm uses previously rounded U and L coefficients and is NOT equivalent to FP64 factorization followed by packing. Rounding may cause breakdown or poor convergence. A failed refresh invalidates the factors; destroy/rebuild using the existing recovery path. No new public ABI. This experiment uses a serial refresh kernel, not the separate cached level-scheduling experiment. Certify the residual of the original system. No general speedup or peak RSS reduction is claimed.
