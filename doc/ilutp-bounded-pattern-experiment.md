# Experimental bounded symbolic incomplete LU

Separate branch based on PR #288. Enable only with
`-DLIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN` in CFLAGS. Select explicitly:

```text
-i fgmres -p ilut -ilutp 1 -ilutp_full 0 -ilutp_threshold 0
-ilutp_symbolic 2 -ilutp_md 2 -ilutp_reuse 0 -scale none
-ilutp_full_limit 1000000
```

This is **incomplete** LU, not complete-fill ILUTP. The new symbolic
mode is experimental and rejected without the compile flag. Full=1,
numeric reuse, FP32 and zero/automatic cap are deliberately unsupported.
The original symbolic=1 path retains its complete-fill semantics.

The cap counts combined off-diagonal L/U entries, not bytes or peak
RSS. Reject if the original off-diagonal pattern alone exceeds it.
Each original edge is mandatory. Full elimination reach is traversed
with O(n) scratch but never retained in full: sort each lower row,
allocate a uniform share of the remaining lower-entry quota, and keep
the highest-index optional reach entries up to that quota. Form U by
transposing the retained L pattern. Unused quota is not redistributed;
there is no guarantee of using the entire cap or of best convergence.
Ordering still evaluates complete fill with an independent INT32_MAX
limit, so ordering itself can reject or consume substantial time/memory.
This is not a bound on all setup memory or symbolic computation.

Numeric elimination masks updates to the retained positions to avoid
stale workspace outside the incomplete pattern. Arithmetic and factors
are FP64, no pivoting or numeric drop tolerance. Zero/nonfinite pivots
and nonfinite coefficients reject. FGMRES residual against the original
operator must be independently checked; success on diagonally dominant
synthetic tests does not establish stability on Frequency or other FEA.

The CI sweeps caps of 1, 4 and 16 times the original off-diagonal count,
plus a generous 20M cap, measures setup/solve/iterations/peak RSS in
separate processes and validates exact input retention, transposed
patterns, one-entry-below-input rejection and exact equivalence with
complete LU where no entries are removed. Direct FP32 and parallel
refresh remain separate experiments; no changes to open upstream PRs.
