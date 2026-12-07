# Optional PETSc / Belos comparison

This separate qualification branch is **not part of the advanced profile
PR**. It uses three independent binaries built from the same deterministic
2D scalar diffusion/reaction CSR fixture. Each solves four related RHS;
one case keeps the matrix fixed and the other changes its diagonal.
Zero initial guesses, real double, one thread, Jacobi right preconditioning,
restart 30, requested relative tolerance 1e-10, max iterations 1000.
Every returned solution is independently checked against the shared physical
CSR and manufactured truth (relative residual <=1e-8, relative forward
error <=1e-6).

FGMRES: LIS FGMRES, PETSc KSPFGMRES, Belos BlockGmresSolMgr with block size
1 and Flexible Gmres=true. Fresh destroys/resets solver state; retained
keeps the context and refreshes diagonal values if needed.
Belos uses an explicit diagonal inverse Epetra matrix as right preconditioner;
PETSc uses PCJACOBI, LIS uses native Jacobi. They need not have identical
orthogonalization, restart accounting or residual stopping tests.

Fixed-operator recycling comparison: LIS FGCRO-DR vs Belos GCRO-DR, requested
recycle dimension 6. These are related but distinct algorithms; PETSc FGMRES
is a nonrecycled reference. No direct comparison of algorithmic equivalence
or universal superiority is claimed.

The workflow uses distribution-packaged PETSc and Trilinos on one Ubuntu
runner. Actual package versions, machine, compiler, per-process elapsed
times and raw per-step CSV are retained. Run order is randomized with a
fixed seed and each configuration is repeated three times. Per-process wall
includes library startup/teardown (especially MPI initialization in PETSc);
per-step timings omit initial fixture construction and some initial matrix
setup. Iterations are reported by each library and may differ in convention.
This is a small synthetic cross-check, not an actual FE matrix suite or
a performance regression threshold. Later work should use real Q1 elasticity,
public stiffness matrices, actual Newton histories, AMG and Schur methods.
