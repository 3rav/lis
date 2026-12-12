# FEA embedding integration branch (experimental)

This branch combines fork-local draft PRs #215 through #223 against the exact upstream LIS 2.1.27 master commit, and adds a managed split-storage session. The individual PRs remain the review units; this branch is a combined integration target.

## Minimal split-storage call path

```c
LIS_SPLIT_AUTO_SESSION s = NULL;
LIS_SOLVER solver = NULL;
char options[] = "-i gmres -p jacobi -scale none -tol 1e-10";
LIS_INT rc = lis_split_auto_session_create(&s);
if (!rc) rc = lis_split_auto_session_get_solver(s, &solver);
if (!rc) rc = lis_solver_set_option(options, solver);
if (!rc) rc = lis_split_auto_session_bind_i32(
    s, n, nnz, ptr, index, 1, diag, lower, upper);
if (!rc) rc = lis_split_auto_session_solve(s, rhs, rhs, n);
/* On a numeric update with the same pattern: */
if (!rc) rc = lis_split_auto_session_update(s, diag, lower, upper);
lis_split_auto_session_destroy(s);
```

All external matrix values remain borrowed; the session owns topology, view, matrix, solver and work vectors. Rebind on sparsity/numbering changes; use update for numeric changes even when pointers remain equal. Use the i64 variant for 64-bit application indices. No concurrent use. For the solver options and numerical restrictions, consult the existing AUTO session documentation. Rollback drops solver state only, not the physical matrix state. The optional workspace limit covers two owned work vectors, not total LIS RAM.

The initial scope is non-MPI real-double default precision, unscaled array solves. The combined patch does not add a general CSR/CSC/COO descriptor, arbitrary-precision or distributed support, a global memory allocator budget, autonomous solver tuning, or new indefinite/non-symmetric spectral algorithms. The existing profile selector work in upstream PR #323 is intentionally not duplicated. Rigid-body metadata generates interpolation modes, not a physical constraint/MPC model.

## Regression scope

Run the existing configured test suite, particularly testmatrixautosession, testsplitviewreal64, testsplitviewi64, testgesolvepair, testmatrixgeneration, testnullspacecandidates and testabi. Validate actual CCX workloads separately (linear static, nonlinear contact, implicit dynamics, frequency, buckling, multi-RHS, both index widths, allocation errors). No successful full integration run is asserted by this draft.
