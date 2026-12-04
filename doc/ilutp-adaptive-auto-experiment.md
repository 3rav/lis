# Experimental adaptive AUTO symbolic ILUTP

This independent experiment adds a refresh policy constant, without changing structure sizes.

Use AUTO FGMRES, full symbolic MD ILUTP in FP64, real-double int32 non-MPI unscaled CSR, with default convergence and no callbacks or nullspace projection:

```c
lis_solver_set_sequence_policy(s, LIS_SEQUENCE_POLICY_AUTO);
lis_solver_set_sequence_precon_refresh_policy(s, LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP);
lis_solver_set_sequence_precon_max_age(s, 3);
```

Check return codes. Set the normal ILUTP symbolic/full/MD/reuse options and ordinary FGMRES tolerance and iteration budget. A compatible changed numerical generation may retain factors for up to max_age solves; the factor-generation snapshot remains that of the last numeric refresh. The pilot compares residuals at iterations 4 and 8, stopping at 8 if reduction is inadequate. A progressing attempt may continue up to the ordinary maximum iterations. The original physical residual is independently certified. On retryable numerical failure with stale factors, force one eager frozen-pattern refresh (or the existing rebuild if refresh fails), retry from zero, and certify again. No additional recovery loop. Hard API errors are not retried. Structure/configuration changes take the ordinary rebuild path.

The age limit is not a wall-clock budget. Rejected pilot work is included in total cost. No reuse across changed structure, no FP32, no MPI, no custom convergence, no general solver compatibility claim. The test uses an intentionally tiny synthetic sequence and a one-iteration budget to exercise the in-place retry; it is not a performance benchmark. Full application validation and review of configuration transitions are required before upstream submission.
