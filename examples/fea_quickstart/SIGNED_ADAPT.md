# Experimental adaptive signed SPAI direction scheduling

Stacked on the independent alternating SPAI example. Register the optional
`sgncaadapt` preconditioner (10 characters, within LIS_PRECONNAME_MAX).
The existing signedca and sgncaspai paths and native FGCRO-DR Arnoldi and
harmonic extraction remain unchanged.

On the first nonzero application take CA. Record its independently recomputed
local signed residual ratio rho_CA. A subsequent SPAI trial is admitted only
if it passes the existing finite predicted residual decrease test and
rho_SPAI <= min(0.3,max(1e-4,2*rho_CA)). The CA observation and SPAI candidate
come from different Arnoldi input vectors: this is a heuristic local quality
proxy, not a comparison of both candidates on the same vector, a bound on
outer convergence, or a wall-time guarantee. The floor and factor 2 are
experimental choices, not contact-calibrated. At most three consecutive
nonzero accepted SPAI directions are permitted before a fresh CA observation.
After a rejected SPAI trial, take CA and then two more nonzero CA-only
applications. Zero input does not advance this adaptive policy. Update the
policy only on successful publication; rejected trial work is counted.
Failed SPAI setup continues to use CA. No public API or default changes.

This is still one separately selected flexible column per outer step, not
simultaneous multi-column Arnoldi or independently lifted physical-space
SPAI. No new private inputs. Full multi-direction enrichment is separate work.

## Qualification

The portable scheduling regression passed strict C99 and ASan/UBSan locally:
51,200 deterministic pseudorandom decisions (46,909 CA, 4,291 SPAI,
15,559 rejected trials followed by CA), plus exact boundary, nonfinite,
streak and cooldown checks. These are policy decisions, not Krylov solves.

The native benchmark compares none, signedca, sgncaspai, and sgncaadapt on
the same original symmetric indefinite matrix and fresh signed reduction in
every run. Models: 256-row chain, 4096-row chain with additional +/-64 cross
couplings, and 8192-row chain. Three repetitions per mode with rotated order,
36 runs, restart 24, maximum 600 iterations, tolerance 1e-12. Verify status
and original physical residual <1e-8 after lift. Report CA cycles, SPAI
trials/accepts, inner signed products, and total elapsed LIS wall time from
fresh reduction and workspace allocation through setup, solve, lift,
certification and cleanup. Also record reduction/setup/solve/certification
times and per-mode medians. Original fixture generation and process-level
registration are excluded. No speed threshold; CI is a noisy single-host
measurement, not an end-to-end FEM simulation. Inner product counts exclude
outer and hierarchy products.

Local standalone construction of all three benchmark fixtures succeeded
using the signed reduction, normal and SPAI kernels; retained rows 90, 3936
and 2868; H nnz 400, 68804 and 12900; SPAI setup passed on each. This is a construction result. Prior native CI completed all 36 solves;
adaptive scheduling accepted 0 of 21 SPAI trials, reproduced signedca
iteration counts (5/8/5), and was slower in median total elapsed time on
all three fixtures. Retain as a negative-result experimental comparison,
not a recommended default. Combined refactored native CI is required.
No real contact result.
