# Advanced FEA workflows — P1 foundation

This experimental application-side driver is a separate layer above LIS.
It does not change library ABI, default solver options, or dependencies.
It requires the native affine and structural reuse APIs from #295–297.
Until those PRs merge, build on the integrated development branch only.

## Design

Inspired by PETSc's persistent KSP context and explicit preconditioner
reuse, Belos' solver manager/recycling approach, and composable stopping
criteria in Ginkgo, each preset describes operator, Krylov method,
preconditioner and reuse policy separately. This first layer exposes
`--describe`, `--reuse fresh|PROFILE_DEFAULT`, `--size` and
`--maxiter`. The latter bounds each native attempt, not total work,
wall time or memory; sequence policy can retry. No automatic SPD
classification or arbitrary option passthrough is implemented.

| Profile | Discrete workflow | Default reuse |
|---|---|---|
| thermal-transient | Backward Euler, variable dt, K+M/dt | affine CSR + Jacobi numeric refresh |
| dynamic-newmark | Average acceleration (beta=1/4, gamma=1/2), variable dt, K+a0*M+a1*C | affine CSR + Jacobi numeric refresh |
| nonlinear-inexact | Cubic internal force, exact tangent, safeguarded forcing rule and backtracking | Jacobi numeric refresh |
| contact-adaptive | Unilateral penalty between two nonadjacent equations, active edge enters/leaves CSR | bounded structural reuse |
| multi-load-recycle | Four related loads on one fixed operator | FGCRO-DR recycle state |

All models are deterministic, small manufactured discrete fixtures.
The time integration examples use known linear/quadratic trajectories and
evaluate discrete equilibrium independently from affine CSR. The Newton
and penalty-contact cases evaluate the nonlinear internal force directly,
reassemble/update its derivative, and verify outer equilibrium and state
error, not merely a manufactured linear RHS. This is not a production
FE assembler, contact implementation, or nonlinear convergence policy.
The forcing rule is a simple safeguarded residual-ratio heuristic, not
a reproduction of the Eisenstat–Walker algorithm.

`--reuse fresh` resets the native sequence before every linear solve,
providing a cold comparison with the same operator and method.
Reported sequence rebuild/attempt counts are LIS diagnostics for the
most recent sequence call (structural retry may involve another call).
The iterations column is the final native solve iteration count, not
the sum across all retries. Wall time includes the solve and independent
linear certificate; time and Newton examples additionally include
matrix update and state/load construction (and line search for Newton).
Do not compare them as equivalent kernel timings. No speedup is claimed.

## Build and run

```sh
./configure --enable-test --disable-mpi --disable-fortran --disable-f90 --disable-saamg
make -j2
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra -Werror examples/fea_quickstart/fea_advanced.c src/liblis.la -lm -o examples/fea_quickstart/fea_advanced
examples/fea_quickstart/fea_advanced --describe
examples/fea_quickstart/fea_advanced dynamic-newmark --size 128
examples/fea_quickstart/fea_advanced contact-adaptive --reuse fresh
python3 examples/fea_quickstart/test_advanced.py
```

Exit 0 = success, 10 = numerical failure, 2 = invalid input or hard
API failure, 77 = unsupported scalar/index/MPI configuration.
Initial scope: non-MPI, real-double, int32 CSR.

## References and next steps

- PETSc KSP context and separate operator/preconditioner:
  https://petsc.org/release/manualpages/KSP/KSPSetOperators/
- PETSc preconditioner reuse:
  https://petsc.org/release/manualpages/KSP/KSPSetReusePreconditioner/
- PETSc inexact Newton forcing (reference concept):
  https://petsc.org/release/manualpages/SNES/SNESKSPSetUseEW/
- Trilinos Belos: https://trilinos.github.io/belos.html
- Ginkgo stopping criteria: https://ginkgo-project.github.io/ginkgo-generated-documentation/doc/main/namespacegko_1_1stop.html

Next: explicit geometry/grouped elasticity, scaled robust fallback, adaptive
AMG and block multi-load workflows, process-level memory/time policy,
and real FE matrix sequences. Compare with PETSc/hypre/Belos on identical
operators, RHS and tolerances in a separate validation layer. No
external solver comparison has yet been performed.
