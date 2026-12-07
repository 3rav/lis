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

The test model has one softening spring (u0-u0^3) and positive coupling
springs to all other unknowns. The exact branch is uniform displacement
and lambda=u0-u0^3; its maximum occurs at u0=1/sqrt(3),
lambda=2/(3*sqrt(3)). The analytic expression is used only for the test
oracle and the explicit exact-fold initial-condition regression, not to
compute continuation steps. Step acceptance independently checks equilibrium,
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
python3 examples/fea_quickstart/test_arc_length.py
```
Only accepted points are written to CSV; rejected steps and completion are
reported on stderr. Exit 0=accepted requested steps, 10=numerical failure,
2=invalid argument/hard API failure, 77=unsupported configuration.
