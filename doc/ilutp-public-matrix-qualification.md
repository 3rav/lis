# Public sparse matrix qualification

This is a research cold-start sweep on five public SuiteSparse Matrix
Collection matrices. Metadata and published download routes are in
tools/public_matrix_manifest.json. Matrices are not committed.
Download availability is not assumed: failed download, unexpected
archive member or input dimensions are explicit failures. Each report
records SHA-256 of archive and extracted matrix. The original matrix
is not shifted, scaled or symmetrized. The worker sorts CSR column/value
pairs and requires structural symmetry. Explicit zero and singular
cases are not silently regularized.

Compare two builds (index ranking and numeric ranking, both adaptive
fill), two precisions, Guarded ND and budget-aware ordering, caps
1x/4x/16x input off-diagonal entries, and requested 1/4 OpenMP threads.
Two independent repetitions per configuration, 48 trials per build
and matrix (up to 480 total). Each trial uses 2 GiB RLIMIT_AS,
75% factor payload allowance, 45 s timeout, FGMRES restart 50,
500 iterations, relative original residual <= 1e-10.
Manufactured RHS only; known-solution forward error is recorded, not
used as universal acceptance for ill-conditioned or singular input.
A candidate is certified only if both repetitions satisfy worker
status, independently checked residual and memory limits. The
fastest certified candidate is selected by median setup + solve.
No convergence is a valid outcome; abnormal process exit, download
or inspect failures are harness failures. JSON is checkpointed.
Cross-ranking timings run on separate hosted runners; comparisons
of time between rankings are exploratory, not controlled speedups.
No guarantee of memory bound outside each worker, actual FEA or
actual RHS, and no new public sequence benchmark yet. Existing
synthetic sequence AUTO qualification is a separate workflow.
