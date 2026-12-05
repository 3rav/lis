# Experimental cold-start work gate

This branch is not a PR. It retains the qualified initial scheduler
and adds an initial-only gate under LIS_ILUTP_INITIAL_WORK_GATE.
Before allocating parallel scratch, build the existing level schedule
and estimate each row's work from A, L, U lengths and the sum of U row
lengths for its L dependencies. Only levels that would be workshared
by the existing width policy contribute to the idealized benefit.
Select the serial numeric kernel unless the idealized savings are
at least 10% of total proxy work and 8192*threads. The requested team
is unchanged except for existing CPU/scratch limits. Thresholds are
heuristics; no performance guarantee. No change to refresh.
The profile scan adds measurement overhead, so timings from the
instrumented build are diagnostic rather than production speedups.

CI exports a static worker and checks both gate outcomes and factor
fingerprints on synthetic cases. The original small-block test on
the non-gated PR intentionally expects scratch allocation and is
not the gate regression. Private matrices are never uploaded.

This integration branch is based on upstream develop 929e9aa38fff787108f96ee38994af0a54f27274, after PR 288 merged. It compares MD and guarded native ND separately. Factor fingerprints must match within each ordering, not across orderings. The library uses the upstream guarded selector (which may choose MD or a fill-free ordering); md=2 does not guarantee raw ND. The local worker supports both md=1 and md=2, with actual RHS or manufactured RHS. No private data is part of the CI.
