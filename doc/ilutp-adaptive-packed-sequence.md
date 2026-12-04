# Adaptive packed sequence AUTO (research)

Enable LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_PACKED_SEQUENCE with
PACKED_REFRESH, DIRECT_FP32 and BOUNDED_PATTERN. The existing
LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP policy accepts the
explicit bounded packed configuration: -ilutp 2 -ilutp_full 0
-ilutp_symbolic 2 -ilutp_reuse 1, positive cap and MD mode 1/2/3.
All existing AUTO, FGMRES, real-double local CSR, no scaling,
positive max age and tolerance restrictions remain. No ABI change.

The existing sequence implementation owns all decisions: unchanged
generation reuses factors; changed values may use a bounded stale
probe, monitored by the existing FGMRES pilot. At age limit or failed
certification of a stale probe, attempt an eager frozen refresh.
Failed refresh destroys old state and attempts a fresh build.
The final original-operator residual is independently certified.
There is at most one recovery solve after the stale attempt. An
unsuccessful solve with refreshed factors is reported, not silently
retried indefinitely; this revision does not add a separate rebuild
on numerical nonconvergence after successful refresh.
Callers must mark matrix generations accurately. No concurrent
refresh/apply on the same solver. Existing FP64 path unchanged.

Tests reuse the diagonal pilot with FP32, compare policy transitions,
and exercise nonempty tridiagonal packed factors, age-triggered
in-place refresh, zero-pivot failure/rebuild cleanup, recovery after
restoring input, unsupported configuration and zero RHS certification.
The prior packed refresh, structural and memory tests remain.
No timing claim, TSan or actual Frequency/FEA qualification.
