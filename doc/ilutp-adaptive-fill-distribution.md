# Adaptive fill distribution (research)

Enable LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL with the existing bounded
pattern and fast reach flags. This changes only bounded symbolic mode
in that build; complete LU and builds without the extra flag are unchanged.
No runtime option or public ABI field is added. Both structural ordering
score (mode 3) and actual factor construction use the same distribution.

For row i let c_i be the full-reach optional capacity (all full lower
entries minus mandatory original lower positions). Count it from merged
heavy-chain interval lengths, without enumerating each full entry.
Given B optional lower entries, set target = min(B, sum(c_i)).
Find the largest integer waterline h with sum(min(c_i,h)) <= target.
Allocate min(c_i,h) to each row, then one more entry to eligible rows
in ascending elimination-index order until target is exhausted.
The existing highest-index optional entry selection is unchanged.
Every input edge remains mandatory. Combined L/U count is exactly
2*(mandatory lower + target); an odd cap may leave one entry unused.
The policy is max-min fair by structural capacity, not numerical
importance. It may add expensive fill or worsen convergence.

The count pass uses the existing O(n) heavy-chain workspace plus an
n-entry quota array. Waterline search costs O(n log n), independent
of number of optional entries. The plan is freed before the numeric
pass. Nonzero adaptive budget requires the plan: allocation failure
returns OOM rather than silently changing the selected pattern. Mode 3
optional score failures still use the existing natural-order fallback.
Zero extra budget builds no tree, as before.

Tests independently compute explicit clique fill, then distribute by
one-entry-per-row round robin and compare quotas and exact retained
rows (1920 graphs x 7 budgets, 651840 row checks). The existing reach,
packed equivalence, score and residual tests remain. The OpenMP job
builds both adaptive and uniform libraries, runs 72 independent
processes in alternating policy order on the same runner (Poisson
20^3 and 30^3, guarded ND and mode 3, 1x/4x/16x, three repetitions,
one requested thread), and restores adaptive build for the tuner.
Compare actual fill, setup, solve, iterations and peak RSS. No claim
of numerical quality, speed or private Frequency feasibility until
measured; the budget is an entry limit, not a process memory guarantee.
