# FEA iterative reference roadmap

This is a collection of small experimental reference drivers and regression
tests for upstream LIS. It changes no solver ABI, built-in option, production
kernel or dependency. It is not a request to merge a large new solver stack.

Base: upstream master commit 94e5f09331e0a1fa622f775b101566b14fb66543.
The two original KKT stages are in the preceding branches. Review later
commits separately rather than submitting the cumulative branch as one PR.

| Stage | Reference scope | Main remaining production work |
|---|---|---|
| KKT diagonal | USERDEF SPD diagonal Schur approximation | Generic split metadata, robust constraint Schur |
| KKT triangular | Lower triangular apply and true transpose | Generic split metadata, scalable primal solve |
| Adaptive MFAMG | Bounded stale-age reuse, true residual, one fresh retry | Cost model, contact benchmarks, native policy |
| Balanced deflation | Rank-one SPD action and coarse recovery | Multivector coarse space and solver integration |
| Block CG | Two RHS, block matvec, rank-loss scalar fallback | General block size, preconditioning, robust locking; Block FGMRES |
| Mixed precision ILUTP | Independent FP32 L/U snapshot, FP64 pivot/scale/arithmetic | Integrate storage lifecycle, free FP64 factors, FGMRES and memory benchmarks |
| LOPCG + MFAMG | Single vector, standard symmetric problem, local Ritz solve | True block/generalized LOBPCG, locking and MPI |
| Singularity diagnostics | Weak graph components, zero rows, certified candidate modes | General candidate construction, application DOF mapping |

## Build and verification

In a real-double, non-MPI LIS checkout:

```sh
./configure
make -j2
make -C test testcondense_lis testilutp
OMP_NUM_THREADS=1 ./test/testcondense_lis
OMP_NUM_THREADS=1 ./test/testilutp
make check
```

The additions use existing tests and require no new workflow or generated
build files. The KKT and new reference drivers run in the default
`testcondense_lis` profile; FP32 snapshot checks run within the existing
ILUTP regression. Do not equate reference test success with realistic
3D contact performance.

The following independent NumPy mathematical checks were run locally
(algorithm/formula replicas, NOT compiled LIS or the actual C regression):

* KKT forward/transpose triangular equations: maximum norm defect
  8.88e-16 for the two manufactured systems, each with inertia (4,2,0).
* Balanced deflation on the manufactured 246-DOF matrix before and after
  a diagonal shift: exact coarse recovery to displayed precision;
  symmetry defect 8.88e-16; positive tested quadratic form.
* Two-RHS block CG on that same matrix: 12 block steps with relative
  residuals 2.95e-11 and 3.13e-11; dependent RHS triggered rank fallback.
* Independent column-pivoted LU with FP32 L/U and FP64 diagonal, scaling
  and substitutions: 16 forward/transpose cases, maximum solution error
  3.48e-8. This does not test the actual native ILUTP factor creation.
* Single-vector locally optimal recurrence with an ideal inverse
  preconditioner (NOT native MFAMG): six steps, eigenvalue
  0.009056154853830805, residual 4.97e-11.
* Diagnostic matrix: two zero eigenvalues, three graph components and
  one exact zero row.

Native compilation, test execution and CI are **not verified** here.
In particular, actual MFAMG convergence and refresh behavior, the
native factor layout and integration, and all alternative build
configurations require CI before upstream review.

## Limitations

The adaptive driver sets the age cap only once, retries with a fresh
preconditioner if the true residual or iteration budget fails, and
returns an error when the second solve fails. Its output is scratch
until success; the application must not commit failed iterates.
The balanced preconditioner assumes SPD A and positive D and is tested
as an operator, not registered as a CG method. Block CG accepts only
two RHS and falls back on rank loss; there is no block FGMRES here.
FP32 storage is a reference snapshot, not an actual lower-memory
production factor; the native double factor is still present in the
test. LOPCG is the block-size-one special case, not a general LOBPCG
implementation; it uses the standard mass metric I. Diagnostic modes
are only the certified subset of application-supplied candidates, not
a proof of complete nullity or a replacement for FEA model checking.
