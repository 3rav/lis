# Optional Q1 elasticity AMG comparison

The common Q1 exporter assembles exactly the same constrained elasticity
fixture for all methods, permutes it into node-major CSR, and writes
the same matrix, RHS, truth and orthonormal rigid-body candidates.
The SHA256 of each input is recorded. 2D sides 24,72 and 3D sides 8,15,
one process/thread, three randomized repetitions. FGMRES restart 30,
requested relative tolerance 1e-10 and max iterations 1000, with
independent residual <=1e-8 and forward error <=1e-4.

- LIS grouped MFAMG (target 4) and native scalar MFAMG.
- PETSc GAMG with explicit near nullspace and matrix block size.
- PETSc PCHYPRE BoomerAMG with nodal coarsening 1 and vector interpolation
  variant 2, one cycle, zero internal tolerance. Both are needed to pass
  the near-nullspace candidates to hypre.
- Tpetra MueLu, explicit nullspace and number of equations, coarse max
  size 32, Belos flexible block GMRES with one RHS.

Each uses its own AMG hierarchy/smoothing policy. Setup excludes matrix
input/conversion and mode construction; solve excludes the independent
certification; RSS is process high-water mark including backend storage.
Iteration conventions and defaults may differ. No universal speedup or
mesh independence claim. All failed runs are retained and fail CI.
No external dependency is added to LIS.

References:
https://petsc.org/release/manualpages/PC/PCHYPRE/
https://muelu.github.io/pages/user_api.html
