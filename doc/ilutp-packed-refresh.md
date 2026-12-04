# Frozen packed FP32 numeric refresh (research)

Enable LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH with DIRECT_FP32 and
BOUNDED_PATTERN. Explicitly use -ilutp 2 -ilutp_symbolic 2
-ilutp_full 0 -ilutp_reuse 1, an explicit positive cap and MD mode
1, 2 or 3 (mode 3 additionally requires its earlier flags).
The existing lis_precon_update_ilut_frozen API now supports this
opt-in configuration. Complete FP32 and non-symbolic FP32 remain
unsupported for refresh; no public ABI change. Adaptive sequence
policy is not extended; this qualifies explicit updates only.

The attached private session snapshots the original CSR indices and
row pointers and retains the ordering mode. Every refresh invalidates
the factors before checking exact CSR equality, configuration,
finite values and entry cap. Then it loads the original CSR in factor
coordinates via perm/inv, and updates existing packed float buffers
and FP64 reciprocal diagonal in place using the same masked numeric
kernel as cold construction. No new full-sized coefficient arrays,
ordering, symbolic fill ranking or pattern construction. Numeric-aware
ranking is frozen even when values change. Existing triangular plan
is retained, if built; numeric parallel plan is rebuilt per refresh.
Optional parallel scratch OOM falls back before writes. Other failure
leaves factors invalid and requires destruction/rebuild. Ordinary and
adjoint applies must reject invalid state. Not safe to concurrently
refresh/apply the same preconditioner.

The CSR snapshot, inverse permutation, offsets and private work use
additional memory. Not a whole-process RSS bound. CI compares
three binary-scaled refreshes against fresh rebuilds (same ranking
under power-of-two scaling), checks nonuniform changes against
one-thread frozen refresh and forced parallel scratch fallback,
tests structure mismatch, NaN, zero pivot, cap and configuration
failure, and certifies original FP64 residuals. 36 independent
timing processes with 108 refreshed solves on anisotropic grids,
MD modes 2/3 and 1/2/4 threads. Reference rebuilds coexist with
refreshed factors in these tests, so peak RSS is not a one-factor
production estimate. No private FEA, TSan or adaptive sequence
qualification.
