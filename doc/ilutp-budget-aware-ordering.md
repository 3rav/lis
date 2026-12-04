# Budget-aware incomplete ordering (research)

Enable LIS_ILUTP_EXPERIMENTAL_BUDGET_ORDER together with BOUNDED_PATTERN
and FAST_REACH (all flags have the LIS_ILUTP_EXPERIMENTAL_ prefix).
Select -ilutp_md 3 with -ilutp_symbolic 2 -ilutp_full 0,
an explicit positive entry cap, and reuse disabled. Mode 3 is rejected
for complete LU; modes 1 and 2 retain their existing semantics.
Mode 3 compares natural ordering with raw native nested dissection,
not with exact MD. There is no complete-fill count or minimum-degree
guard in this path. This does not inherit the full-fill quality
guarantee of mode 2.

For each candidate, construct a permuted lower-only input CSR, evaluate
the exact same per-row quota as the numeric preconditioner using fast
reach, and accumulate retained upper row counts and L dependency
depth. The score is (fill + sum_j nnz(U_j)^2, levels, fill), minimized
lexicographically, natural on ties. The squared count is the number
of potential inner updates before numerical zeros or masks suppress
writes. This is a structural arithmetic proxy, not a time or
convergence prediction. All original edges must fit the cap.
Temporary storage is O(n+input nnz); numeric factors are not allocated
while comparing candidates. Allocation failure in optional scoring
or raw ND construction keeps natural; malformed inputs are rejected.

The external tuner supports --ordering budget for mode 3 or --ordering
all for modes 3, 2 and 1 (the existing both remains 2 and 1).
Increase --max-trials to cover the expanded set. Benchmark mode 3
against modes 1 and 2, using independently certified original
residuals, time and peak RSS. CI uses 36 small numerical score checks
per configuration, then 54 independent processes on Poisson 20^3 and
30^3, three budgets, three order policies, three repetitions and one
thread. 18 benchmark mode-3 scores are verified against actual factors.
Nine thread-aware tuner probes exercise mode 3. No FEA result, no
global optimality, no guarantee of better convergence or speed.
