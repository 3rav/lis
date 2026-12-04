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
A completed dependency plan is optionally transferred to the owning
preconditioner; its original CSR snapshot is attached after the original
matrix is restored. Refresh can reuse that plan without rebuilding levels.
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

## Adaptive initial scheduling (second experiment)

The initial-only scheduler estimates each row's work from its factor
entries, input row length and the sum of U-row lengths for dependencies.
It chooses a team size by estimated saved work, bounds it by available
processors and scratch capacity, and groups unprofitable levels into
serial runs. Static scheduling is used for balanced levels; dynamic
single-row tasks are used only for highly skewed ones. Each group has
its own error slot so the implicit OpenMP barrier suffices; no extra
barrier is required before checking the error. The #287 refresh kernel
is unchanged. These fixed heuristics are not calibrated timing models.

`INITIAL_PLAN` reports requested/selected/actual team size and estimated
work, and `INITIAL_PLAN_HANDOFF` reports successful schedule transfer.
Serial fallback before numerical writes and partial-factor cleanup on
numeric error are unchanged. No ThreadSanitizer qualification claimed.

## Independent-process benchmark

`test/bench_ilutp_parallel_initial.c` generates 64 dense 160-row blocks,
7-point 16^3 and 20^3 grids (24^3 is also accepted). The workflow runs
three independent processes per model, ordering, reuse mode and
requested thread count (1, 2, 4, 8). One preconditioner is retained for
three certified solves; log setup, first numeric pass, refresh and solve
means, fill, team selection and process peak RSS via GNU time. The
explicit factor-entry cap is 12 million for all variants. No private FEA
data are used. The shared CI runner is suitable for exploratory timings,
not a stable machine or a universal performance claim.


## Adaptive numeric refresh (third experiment)

Define `LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_REFRESH` together with the
initial-factorization flag to use the same work-aware scheduler for
refresh. The original CSR row length is evaluated through the stored
permutation; cached per-level work summaries belong to the same
fixed-pattern session as the level schedule. A handoff carries both
summaries and levels. A value-only update cannot invalidate these
structural estimates. Scratch and group error buffers remain per call;
optional allocation failures still fall back before writes. The original
refresh scheduler remains available when this extra flag is omitted.

## Experimental parallel triangular substitution

Define `LIS_ILUTP_EXPERIMENTAL_PARALLEL_SOLVE` with the initial flag.
Only ordinary (non-adjoint) application of valid symbolic complete-fill
factors in reuse mode 2 is eligible. Forward gather uses L dependency
levels; backward gather uses the same levels in reverse because U's
pattern is the structural transpose of L. Row arithmetic is unchanged.
Each group has a single implicit barrier; narrow/unprofitable groups
run on one worker. Per-level triangular work summaries and the selected
team are cached in the private session; optional allocation failure,
nested parallel context or insufficient work retains the serial path.
Adjoint substitution, symbolic construction, and permutation/scaling
remain serial. No new public API or option. The cost thresholds remain
experimental and may not improve end-to-end solve time.

## Extended qualification

The third experiment repeats the independent-process benchmark for
blocks and 20^3, 24^3 and 30^3 seven-point grids: 192 processes with
three certified solves each. Use the same explicit 20 million entry
cap in every case (a fill cap, not a byte memory cap). On the first
factorization each process compares ordinary and adjoint application
with the serial result on identical factors, and reports mean warmed
ordinary apply time for 12 repetitions per path. The earlier 12M cap
would reject the previously audited 30^3 MD ordering (12,161,234
entries). The expanded cap is intentional and affects only this lab
benchmark. The workflow enables all three experimental flags. Refresh
allocation fallback and cached-cost reuse are separately checked.
