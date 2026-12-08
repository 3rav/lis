# OpenCL audit follow-up

This follow-up addresses the static audit of the optimization branch through cbe76b5. All changes remain optional or preserve the baseline behavior. Independent CPU certification, FP64, and OpenCL 1.2 compatibility remain required.

- A1/A2: optional source is built separately and lazily. Preparation failure in optional Krylov fusions permits baseline fallback only before an enqueue attempt. After an attempted enqueue the transactional rejection rule remains in force.
- A3/A4: experimental `LIS_OPENCL_ILU_BATCH_LEVELS=hybrid` and `LIS_OPENCL_SPMV=vector` add alternatives. The existing automatic SpMV policy is unchanged until device measurements justify a change.
- A5: fused SpMV/DOT remains opt-in; the poisson3Db regression is not resolved by changing defaults.
- A6: prune unpromising tuning candidates and reuse a choice within the same state and matrix upload, not across unrelated solves.
- A7: benchmark timeout output is retained; report ILU scheduling before iteration. `LIS_OPENCL_TRIAL_MAX_SECONDS` is an optional cooperative time budget, not a way to interrupt a blocked driver call.
- A8: retain optional MFAMG smoothing fusion. Stage 9c thermal1 measured 5.114 s to 4.812 s (5.91% reduction).
- A9: the thermal1 hierarchy failure (status 5) also occurs on CPU. Existing sparse terminal mode allowed completion in stages 9b/9c; this is an approximate terminal strategy, not an OpenCL-only fix.
- A10/A11: shared GMRES restart limit and distinct internal ILU chunk name; existing environment variable names remain compatible.

Host compilation, kernel syntax checks, CPU emulation and mock tests are not physical GPU validation. The new alternatives need hardware correctness and performance measurements. The audit's additional optimization hypotheses remain open research items; no vendor-specific policy or automatic performance improvement is claimed.

## Follow-up on build dependencies and discovery

The OpenCL-enabled matvec libtool object explicitly depends on the internal
OpenCL headers and bundled API headers, even when Automake dependency tracking
is disabled. Regenerate the build files (the existing configure-opencl.sh does
this). Missing runtime or unsuccessful device discovery disables only the
current OpenCL state and releases its loader reference. Independent device
slots and new solve scopes still probe normally; there is no process-wide or
persistent negative cache. The existing CPU fallback and certification rules
are unchanged. No performance benefit across separate solves is claimed.
