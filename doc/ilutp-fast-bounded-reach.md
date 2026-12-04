# Exact fast bounded symbolic reach (research)

Enable LIS_ILUTP_EXPERIMENTAL_FAST_REACH with the bounded-pattern flag.
The old bounded pattern (uniform per-row optional quota, largest-index
optional entries, all original entries mandatory) is unchanged. The
new algorithm constructs the symmetric elimination tree using
ancestor compression, then decomposes it into heavy chains. Each input
lower neighbor contributes a path to the current row. Merge the path
intervals on each chain, use a max heap to enumerate descending
indices, and stop after the optional quota is met. A zero quota
requires only copying the mandatory lower entries; when the entire
extra budget is zero, no tree or chain plan is needed.

Memory is O(n) additional for the temporary plan (seven LIS_INT arrays
plus two temporary arrays at construction). Each lower input path
crosses O(log n) light edges. Only retained optional entries and
mandatory entries above the cutoff are popped; merging intervals
prevents repeated enumeration. The heap and final sort still have a
cost for generous quotas. No universal acceleration or global memory
guarantee. Allocation failure before writes reverts to the original
reach traversal. All temporary plan storage is freed before the
numeric pass. Complete symbolic mode is unchanged.

LIS_ILUTP_EXPERIMENTAL_REACH_TRACE logs REACH_PHASE, including validation,
symbolic allocation, construction of both L/U index patterns and
optional planning. It excludes the external ordering step and numeric
factorization. Guarded ND still evaluates full symbolic fill and MD;
this experiment does not accelerate or bypass that ordering guard.
Actual Frequency data remain local.

Tests compare all retained rows to independently computed dense clique
fill on 1920 small graphs and seven quotas, compare large natural grid
row fingerprints and traversal counts, and inject nine allocation
failures. A serial CI job also builds two library variants with/without
the flag and compares integrated factor fingerprints (not a formal
bitwise proof, but checks all stored indices, values, permutation and
diagonal) for 16 combinations. The OpenMP and sanitizer jobs retain the
packed-solve and tuner qualification. Standalone timings use CPU clock
and one run per case, not a production benchmark.
