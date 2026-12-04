# Parallel initial numeric factorization experiment

Combined experimental branch based on PR #287 and PR #288. This is
not an upstream PR. Define `LIS_ILUTP_EXPERIMENTAL_PARALLEL_INITIAL`
in CFLAGS to enable the experimental first numeric pass when
`-ilutp_reuse 2` is selected, OpenMP is available and 2–64 threads are
requested. Without the compile flag the initial pass remains serial.
No new public option, structure field, dependency or default change.

The complete L/U pattern and permutation are built serially first.
The existing #287 dependency scheduler then operates on already
permuted CSR with the same row kernel and no second permutation.
A temporary plan is freed on success or error; the refresh session
retains its own schedule (no transfer/caching of the initial plan yet).
Optional schedule/scratch allocation failure falls back before any
numeric writes; a numerical failure is propagated and partial factors
are destroyed. The existing 64 MiB parallel scratch budget applies.
No claim of parallel symbolic construction, triangular solve, or
end-to-end acceleration is made.

Define `LIS_ILUTP_EXPERIMENTAL_INITIAL_TRACE` for lab-only phase timings.
The test compares fresh serial and experimental factors, checks
original residual and known solution error, injects a parallel scratch
failure, and checks zero pivot cleanup on disconnected dense blocks
and a 12^3 seven-point grid for both MD and guarded ND. CI also runs
the existing ND and refresh regression tests. Measurements are
in-process smoke timings, not independent benchmark repetitions.
Real private FEA data are not included. Frequency remains constrained
by factor memory.
