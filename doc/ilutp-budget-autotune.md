# Local budget tuner for bounded symbolic LU + direct FP32

This is a research utility based on the separately qualified combined
branch, not a new library API or an upstream PR. No new library code.
Compile the experimental library and a local trial worker:

```sh
CFLAGS="-O2 -g -DLIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN -DLIS_ILUTP_EXPERIMENTAL_DIRECT_FP32" ./configure --disable-mpi --disable-fortran --disable-f90 --disable-shared
make -j2
gcc -O2 -Iinclude -Wall -Wextra -Werror tools/ilutp_budget_worker.c src/.libs/liblis.a -lm -o budget-worker
python3 tools/ilutp_budget_tune.py Frequency.mtx --worker ./budget-worker \
  --memory-gib 4 --factor-fraction .75 --output Frequency-tune.json
```

With a real RHS file add `--rhs rhs.mtx`. Without it the worker
manufactures a known solution and RHS using the original matrix.
This is a numerical probe, not certification for other RHS. A positive
nonzero RHS norm is required. Input CSR rows are sorted by column while preserving column/value
pairs. Duplicate positions, structurally asymmetric patterns and
nonfinite entries are rejected; no silent symmetrization. Only local
real-double int32 CSR and no numeric reuse. The input reader supports
LIS-supported matrix/vector formats; Matrix Market is used in CI.

Independent processes examine a finite grid of caps (default 1x,4x,16x
input off-diagonal entries), MD/ND and FP32/FP64. Each cap is clipped
by the factor payload allowance, using 8 or 12 bytes per entry.
Optional --include-max includes the maximum payload cap (may be costly).
Candidates run low-cap first, FP32 then FP64, ND then MD. Duplicate
candidates are removed. --max-trials and per-trial --timeout limit work.
No binary search: convergence and time are not monotone in fill.

Linux RLIMIT_AS limits each worker's virtual address space; it is
not an RSS or cgroup guarantee, can reject an otherwise feasible
allocation, and is incompatible with ASan's large virtual mappings.
GNU time records process peak RSS; a trial is rejected if the
measurement is missing or above budget. The driver itself consumes
additional memory. Keep headroom for the OS, other processes, CSR,
Krylov vectors, and allocator overhead. On a constrained system use
a smaller ceiling than the entire system/cgroup budget. No guarantee
against system OOM or against setup ordering cost.

Only a successful worker with independently checked relative original
FP64 residual <= tolerance, finite measurements and valid factor cap
is eligible. Choose the lowest setup + expected_solves*solve cost
among measured eligible trials, then lower RSS, then lower cap.
The expected-solves objective assumes repeated solves of the same
operator with the same preconditioner, not numeric refresh. The
measurements are single trials; repeat locally to assess noise.
The known solution error is recorded as a diagnostic, not a universal
acceptance threshold for ill-conditioned matrices. Output contains
a recommended option string, not a saved solution/factorization.
The solver must be rerun and independently certified for actual RHS.
All files stay local; do not upload private FEA inputs or reports
without permission. No Frequency result is claimed.
