# Arc-length continuation

The new `fea_arc_length` example is an application-side nonlinear
continuation driver, not a new installed LIS nonlinear solver API.
Its reference concepts are PETSc [SNESNEWTONAL](https://petsc.org/release/manualpages/SNES/SNESNEWTONAL/)
and Trilinos [NOX/LOCA](https://trilinos.github.io/nox_and_loca.html).
The implementation is independent: a bordered predictor and Newton
corrector on the full augmented system, not a reproduction of their code.

Equilibrium is F(u,lambda)=f_int(u)-lambda*p=0. The spherical constraint
is ||Delta u||^2/n + alpha^2 Delta lambda^2 = ds^2. The plane alternative
is <t,Delta z>_W=ds (pseudo-arclength), with the same weighted metric.
A tangent predictor is obtained by solving the bordered system with a
previous oriented direction as its last row, then normalized. The
corrector solves [K,-p; g_u,g_lambda] [delta u;delta lambda] = [-F;-g].
This is generally nonsymmetric, so it uses FGMRES without a preconditioner
in the small fixture. It does not invert K separately; a regular bordered
system can pass a simple fold even at a singular structural tangent.
No claim of regularity at bifurcation or general singular points.

Two reference models are selectable with `--model`:
- `softening`: one spring (u0-u0^3) and positive coupling springs to all
  other unknowns. The exact uniform branch is lambda=u0-u0^3; its
  maximum is u0=1/sqrt(3), lambda=2/(3*sqrt(3)).
- `shallow-truss`: two pin-jointed elastic bars, half-span a=1,
  initial rise h=0.5, EA=10 each, guided vertical apex and auxiliary
  positive coupling springs. With y=h-u, L=sqrt(a^2+y^2),
  L0=sqrt(a^2+h^2), the resisting load is
  2 EA y (1/L-1/L0), with consistent tangent
  2 EA (1/L0-a^2/L^3). This geometry-nonlinear model has two folds and
  an inverted branch. It is not a full unconstrained truss or mesh assembler.
  The first fold is at y=sqrt((a^2 L0)^(2/3)-a^2).

The explicit force law defines the residual and tangent; the uniform
analytic equilibrium curve provides an independent test oracle (the
Python regression evaluates the formulas separately). The exact-fold
initial condition is used only for its dedicated regression; ordinary
continuation starts from zero and does not use analytical branch points. Step acceptance independently checks equilibrium,
constraint and orientation. Failed corrections are discarded, and the step
is halved up to a minimum; hard API errors stop. The next step is increased
or reduced by correction count. Linear iteration totals include rejected
corrector attempts; the per-call maximum is not a global budget.
Predictor failure stops because shrinking ds cannot repair that linear system.
The driver does not implement branch switching, material history rollback,
mesh assembly, follower-load tangents, Riks-specific sign controls or
production geometric instability detection.

Build:
```sh
./libtool --tag=CC --mode=link cc -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra -Werror examples/fea_quickstart/fea_arc_length.c src/liblis.la -lm -o examples/fea_quickstart/fea_arc_length
examples/fea_quickstart/fea_arc_length arc-length --constraint spherical --steps 18
examples/fea_quickstart/fea_arc_length arc-length --constraint plane --start-fold --steps 4
examples/fea_quickstart/fea_arc_length arc-length --model shallow-truss --steps 24 --ds 0.06 --max-ds 0.08
python3 examples/fea_quickstart/test_arc_length.py
```
Only accepted points are written to CSV; rejected steps and completion are
reported on stderr. Exit 0=accepted requested steps, 10=numerical failure,
2=invalid argument/hard API failure, 77=unsupported configuration.

## Larger assembled arrays and a bordered preconditioner

The separate scalable qualification branch adds `truss-array` and
`truss-array-imperfect`. Each guided apex belongs to its own two elastic
bars; positive vertical springs link leaves to the master apex. Axial EA
and reference loads vary together, so the perfect array has the same
uniform analytical equilibrium branch. The imperfect array varies initial
rise by 0.015 sin(0.37 i); its response is nonuniform, with no supplied
analytic branch. Its independent certificate sums the actual bar axial
forces projected vertically plus coupling forces, and a central directional
finite difference checks the consistent assembled tangent including the
load column. The model still has guided apex DOFs and an arrowhead graph,
not an unconstrained truss network or shell FE model.

With `--precon arrowhead` the solver uses native block FGMRES with one RHS
and a user preconditioner callback. Only leaf diagonal pivots are
eliminated; a 2x2 Schur system retains the master and load-factor unknowns.
This is an exact factorization for the fixture's graph, not a general
Schur preconditioner or production sparse direct solver. It remains valid
at a simple fold when the leaf pivots and bordered Schur determinant
are nonzero. A small/invalid pivot is a numerical failure, not silently
regularized. The `none` array baseline uses the same block FGMRES API
without a callback. Large arrays accept 4..32768 guided apex DOFs;
the augmented system has n+1 DOFs and 5n-1 stored CSR entries. Old
single-cell fixtures retain their 512-DOF cap. In the imperfect case
`branch_error` is not an analytic certificate; inspect element_residual,
tangent_fd and the physical/constraint certificates instead.

The additional CSV columns report the callback, explicit linear calls,
callback applications, setup-only time, finite-difference tangent error,
element residual, extremal displacements, DOFs and stored nnz. Wall time
includes the extra independent certificate. Exact-fold start is not
defined for the imperfect model. Example:

```sh
fea_arc_length arc-length --model truss-array --precon arrowhead \
  --start-fold --size 8192 --steps 4 --ds 0.04 --max-ds 0.06
fea_arc_length arc-length --model truss-array-imperfect --precon arrowhead \
  --size 256 --steps 24 --ds 0.06 --max-ds 0.08
```

For array models the master equation is divided by n in both the tangent
and the linear RHS. This equivalent left scaling avoids loss of precision
from cancellation of O(n) master coefficients at the fold. The independent
linear certificate and tangent directional check use that same row scaling;
nonlinear equilibrium and the independently assembled axial-force certificate
remain on the unscaled physical equations. Master sums use long-double
accumulation. The array Krylov request is 5e-11 rather than 1e-12 to avoid exhausting
iterations at floating-point stagnation; the independent linear certificate
remains <=1e-10 and all nonlinear acceptance tolerances remain unchanged.

### Non-arrowhead network

`truss-array-network` adds actual nearest-neighbor springs between
successive leaf apexes of the imperfect array. Each edge contributes
a full symmetric local stiffness [[k,-k],[-k,k]], changing the graph
to 7n-5 entries. The preconditioner discards these edges and their
complete diagonal contributions; it is now an approximation rather
than an exact factorization of the augmented operator. Tests compare
against the identical unpreconditioned block FGMRES path, check
finite-difference tangents and element equilibrium, and traverse both
folds on the 8193-DOF network. The mesh remains a deliberately
constructed guided-apex network, not an arbitrary unstructured FE model.
