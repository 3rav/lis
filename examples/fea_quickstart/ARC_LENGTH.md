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
