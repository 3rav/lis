# Experimental sparse terminal SPAI correction for CA-MFAMG

This opt-in experiment extends the existing sparse terminal fallback (#238),
not the ordinary dense/star terminal paths. It builds a fixed-pattern local
sparse approximate inverse `M` with up to 8 entries per column, by normalized
small least-squares problems with a ridge. The mean squared Frobenius defect
of `S M - I` must be at most 0.25 before activating the correction.

After the existing terminal smoothing passes, form `r=b-Sx`, `d=M r`,
`h=S d`, and try `x_trial=x+(r^T h)/(h^T h) d`. Recompute the actual terminal
residual, and accept only a finite candidate reducing its squared norm by more
than 1e-4 relatively. The correction is nonlinear and is limited to flexible
FGMRES in this first draft. It costs up to three terminal SpMV and one SPAI
application; local progress does not guarantee improvement of the full solve.

Opt-in at preconditioner setup (default off):

```sh
export LIS_MFAMG_TERMINAL_SPAI=1
```

Supported only for real FP64 int32, non-MPI/non-OpenCL builds, local unsplit
sorted finite CSR, half precision off, CA-MFAMG and FGMRES. Unsupported setups
and failed memory/quality admission retain the ordinary terminal smoother.
Tracked LIS allocation is used in the native translation unit; the additional
64 MiB conservative heap payload estimate excludes allocator/runtime overhead.
The correction uses per-context scratch and cannot be called concurrently on
one context. The standalone module is serial for deterministic quality reduction.
A stale factor must not survive numeric hierarchy refresh; the existing sparse
terminal and contact-aware refresh exclusions are retained and explicitly guarded.
No change to the original A/b or public structures, solver defaults, or build
dependencies. No automatic activation.

## Validation and limitations

The standalone stage-101 module regression was rerun for this draft (16
allocation failure positions, 64 accepted corrections, 192 transactional
rollbacks, malformed CSR and budget/quality rejection) and passed ASan/UBSan
with leak detection. The native regression uses a public 1152-equation
stalled CA hierarchy; it checks activation, aliasing and independent original
residual. It is included in CI but has not been run on the current upstream
locally.

Historical stage-101 local LIS experiments on this fixture had 29 FGMRES
iterations without and 20 with terminal SPAI (both original residual <1e-8).
The 16384-equation fixture showed equal outer iteration counts, despite an
improved single preconditioner apply. These are historical synthetic results,
not current upstream measurements or proof of a runtime speedup. The sparse
terminal hook was inactive in the earlier real contact05 hierarchy; the
separate signed Schur SPAI experiment is a different mechanism and is not
claimed as a result of this patch. Larger independent operators, native CI,
full-library fault injection and physical contact qualification are pending.
