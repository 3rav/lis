# Numeric-aware bounded fill selection (research)

Enable LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL with BOUNDED_PATTERN and
FAST_REACH. This branch also enables ADAPTIVE_FILL, so comparisons use
the same waterline quota policy. No runtime option or public ABI change.
For each row, retain all mandatory input lower entries and obtain at
most twice its optional quota from the original descending-index
structural reach. Rank the optional candidates by the maximum over
common original neighbors k preceding j of the two normalized path
products |a_ik|/s_i * |a_kj|/s_k and |a_jk|/s_j * |a_ki|/s_k,
where s_i is max absolute coefficient of row i (1 for an all-zero
row). Choose larger score first; ties retain descending index.
The normalization avoids overflow and accounts for nonsymmetric
values. It is a two-hop coupling proxy, NOT an actual Schur complement,
pivot estimate or numerical dropping scheme. Long-path candidates
outside the pool can be missed. If the quota covers the full row,
the pattern is unchanged. The retained count is unchanged for a
fixed permutation and quota. Mode 3 uses the same ranking in candidate
scoring, but its selected ordering can change. Therefore equality of
fill between mode-3 builds is not guaranteed if uniform capacities
differ by ordering; both retain the same hard cap.

Additional temporary memory O(n) for row scaling and rank entries.
Scoring uses sorted-row intersection and binary searches for reverse
edges; it may be expensive for dense rows. It is freed before the
numeric pass. Nonfinite input or allocation failure rejects rather
than silently changing ranking; optional mode-3 scoring failure can
still keep natural order. The original FP64 operator is never modified.
Test the specific stronger-path selection, permutation mapping and
zero/full quota; keep exact structural, packed and mode-3 regressions.
Compare index and numeric ranking builds on the same runner, using
adaptive quota in both: 96 independent processes across two grids,
two operators (Poisson and anisotropic nonsymmetric diffusion), two
ordering policies, two budgets, two rankings and three repetitions.
Measure fill, iterations, setup/solve and process RSS. These are
synthetic tests; no Frequency convergence or speed claims.
