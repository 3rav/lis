# Contact extensions: integration and qualification

All paths are experimental and opt-in. The application-side examples preserve
physical A,b and require independent original-system residual certification.
For an initial review, prioritize Gram/AV congruence, signed Schur reduction,
normal-operator CA-MFAMG with native FGCRO-DR, and continuous MINRES. The terminal
SPAI correction is a separate conditional library experiment; alternating,
adaptive and joint SPAI examples are retained for comparison, not defaults.

The shared private CSR validator distinguishes sorted general CSR, exact
symmetric storage, and exact value symmetry allowing missing zero entries.
The examples use the same row/nonzero limits, except that the shared SPAI
kernel retains its stricter setup memory budget. No symmetry is imposed by
silently changing input. The private shared SPAI implementation uses local
allocation hooks and descriptive names. The fitting, admission and residual
minimization arithmetic is unchanged. The MINRES continuation caches the
immutable transform fingerprint but still checks all borrowed CSR/RHS bytes.

The only change to public LIS structure layout in the full patch is the pair
of appended per-solver terminal SPAI policy/snapshot fields. Existing member
offsets and option/parameter IDs are preserved, but sizeof(LIS_SOLVER_STRUCT)
changes: rebuild the library and clients with matching headers. The focused
application-only patch does not change library structures or solver dispatch.

Previous native CI results were obtained on individual branches before this
refactoring; they do not prove combined-patch CI or real-contact convergence.
Portable and native regression definitions live in fea-quickstart.yml.
Require complete native CI for the new integration, then benchmark original
contact data privately. Do not publish private matrices or claim a speedup
from a single small synthetic solve.
