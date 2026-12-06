# FEA quickstart (experimental, application-side)
 
These opt-in examples use existing develop APIs without modifying the
installed library, public ABI, default solver settings or build system.
They are intended for real-double non-MPI CSR problems. Start with one
OpenMP thread. They are not a contact algorithm or a Newton solver.

## Build and regression

From the repository root, after configuring and building LIS:

```sh
cc -std=c99 -O2 -Wall -Wextra -Werror examples/fea_quickstart/test_rbm.c -lm -o /tmp/test_rbm
/tmp/test_rbm
./libtool --mode=link gcc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra \
  examples/fea_quickstart/fea_bench.c src/liblis.la -lm -o examples/fea_quickstart/fea_bench
```

See the adjacent reference driver for configuration and sanitizer flags.

## Profiles

| Name | Algorithm | Assumptions |
|---|---|---|
| spd | CG / Jacobi | SPD, positive diagonal |
| general | FGMRES / Jacobi | Nonsingular, usable diagonal |
| ilutp | FGMRES / column-pivoted ILUT | Real serial CSR; limited fill |
| elasticity | FGMRES / MFAMG | Geometry map; suitable AMG problem |
| balanced | CG / balanced Jacobi near-nullspace | SPD and positive coarse energies |
| sequence | FGMRES / adaptive MFAMG | Geometry; first solve only in this benchmark |
| contact-penalty | FGMRES / MFAMG+ILUTP | Geometry; experimental composite |

Profiles are starting points, not automatic classification or a guarantee
of convergence. The benchmark never assumes SPD just from Matrix Market
symmetry metadata. The user must choose the appropriate profile. There is
no automatic fallback; all API failures and failed certificates produce
a nonzero exit code. The sequence profile configures the native policy
but exercises only cold setup here; use the existing FEA iterative
reference and native sequence regression for changing operators.

## Translational rigid body modes

The independent helper fea_rbm_build constructs an orthonormal basis
from coordinates and explicit equation mappings: 3 possible modes in
2D and 6 in 3D. It centers/scales the coordinates, performs two-pass
modified Gram-Schmidt and removes rank-dependent candidates. It rejects
duplicate or out-of-range equation indices and nonfinite coordinates.
The output is a near-nullspace/interpolation candidate basis, **not**
a verified exact nullspace. A free disconnected body may require
additional component-wise modes. Eliminating constrained DOFs by
omitting rows is suitable for simple Dirichlet constraints, not
general MPC transformations. Shell/beam rotational DOFs require a
different physical basis; multiplier/unmapped equations receive zero.

Geometry file, whitespace-separated, with zero-based equation numbers.
The first line gives dimension and node count. Each remaining line has
dim coordinates followed by dim equation indices. Use -1 for eliminated
DOFs. For a two-node planar model with four equations:

```text
2 2
0 0 0 1
1 0 2 3
```

The benchmark copies the candidates into LIS vectors and calls either
the MFAMG interpolation setter or the balanced near-nullspace setter,
not both. The native setters own copies, so temporary vectors are freed.
To integrate the helper into an application, use the same procedure
with your own coordinates and DOF map.

## Performance baseline

Use extracted Matrix Market files from the
[SuiteSparse Matrix Collection](https://sparse.tamu.edu/). Start with
smaller models, then af_shell3, audikw_1, ldoor and af_shell10 if memory
permits. These public matrices need not include compatible node/DOF
maps; do not invent geometry from matrix indices. Compare general and
ilutp without geometry; add spd only for confirmed SPD cases. The
geometry-dependent profiles require a genuine matching map.

```sh
OMP_NUM_THREADS=1 /usr/bin/time -v \
  examples/fea_quickstart/fea_bench /path/to/ldoor.mtx general > general.csv
OMP_NUM_THREADS=1 /usr/bin/time -v \
  examples/fea_quickstart/fea_bench /path/to/ldoor.mtx ilutp > ilutp.csv
```

Run each profile in a separate process, repeat at least three times,
record the exact LIS SHA, compiler, hardware and thread count. Use
an external timeout and memory limit for unknown matrices; the
program does not impose a factor-memory budget. GNU time reports peak
RSS including matrix loading, basis construction and the process.
The CSV reports wall time around solve (includes preconditioner setup),
LIS internal timing components, iterations, independent relative
residual, and relative error against a manufactured nonconstant
solution. Only success with finite residual <= 1e-8 is certified.
Relative forward error is informative, not a certificate for singular
or ill-conditioned problems. No real-matrix timings are claimed here.

Next steps: real Newton matrix sequences with the same sparsity
pattern, measured setup reuse, separate physical residual and
application-side equilibrium checks, then MPI/Fortran coverage.
