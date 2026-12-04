# Experimental direct FP32 symbolic cold start

This research branch is based on PR #288, not the combined parallel
experiment. With `-DLIS_ILUTP_EXPERIMENTAL_DIRECT_FP32` in CFLAGS,
`-ilutp 2 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1
-ilutp_md 2 -ilutp_reuse 0 -scale none` selects direct packed FP32
symbolic LU. Use FGMRES and independently certify the original FP64
residual. No new public fields/options or dependencies. Without the
compile flag the existing incompatibility remains.

Index rows are constructed normally, but full FP64 numeric L/U rows
are never allocated. The numeric pass writes directly into the two
existing packed float arrays. Dense work and inverse pivots stay FP64;
the rounded L multiplier and prior rounded U rows determine subsequent
updates. This is a different numerical algorithm, not FP64 factorization
followed by packing. Range overflow, nonfinite results and zero pivots
are rejected. Rounding small coefficients to zero is permitted. Existing
packed ordinary and adjoint apply routines use FP64 arithmetic.
No fixed-pattern refresh, parallel numeric pass or parallel triangular
apply in this branch. No pivoting or dropping. Entry cap is unchanged.

At historical Frequency fill 531.65M, int32+FP32 payload alone is
about 3.96 GiB, still leaving effectively no room in a 4 GiB process.
With 25% reserve the FP32 payload cap is 402653184 entries; approximately
24.3% further fill reduction is required versus historical METIS 4.
A successful synthetic experiment is not a guarantee of feasibility or
stability for Frequency, Contact or Buckling. No private FEA inputs.
