# Cross-branch overlap audit — 2026-12-09

Scope: read-only inventory of 496 branch names and 112 open fork PRs (paginated GitHub API), followed by targeted inspection of source, documentation and CI status. This is not exhaustive semantic review of every historical branch. No private FEA inputs or logs are included. Results inform the experimental ISAI branch; do not modify other branches or upstream PRs.

## Pinned sources and ownership boundaries

| Area | Inspected source (commit) | Decision |
|---|---|---|
| OpenCL upstream foundation | [PR #305](https://github.com/anishida/lis/pull/305), [42b30fb](https://github.com/3rav/lis/tree/42b30fb1a8d374557e303523e85b0a0880c8805c) | Current head is open and unmerged, not the experimental branch's original base. Reconcile/replay a minimal ISAI diff on a separate integration branch after review; never merge rewritten histories blindly. |
| Resident recycling | [stage 6 implementation](https://github.com/3rav/lis/tree/a0f562f47f4269c1e2404c99ccf5eddb66b55b06), [qualification](https://github.com/3rav/lis/tree/931eec5cac9efc980b5f9f29725c6f442b7485ea) | Stop independent GCRO-DR/FGCRO-DR development. Reuse native dispatch, dynamic harmonic Ritz selection, basis certification, exact recycle cache and serial/MPI/multi-device paths. |
| Block solvers | [native APIs and contract](https://github.com/3rav/lis/blob/b99cd279d918c0a3a2dc1aa601f25b114d2f92ca/doc/block-fgmres.md), fork PRs [#210](https://github.com/3rav/lis/pull/210), [#212](https://github.com/3rav/lis/pull/212) | Do not implement new CPU block Krylov solver. Investigate qualified CSR block SpMM through existing lis_matvec_block, preserving USER callback and scalar fallback. |
| Symbolic ILUTP and sequence policy | [existing symbolic docs](https://github.com/3rav/lis/blob/42b30fb1a8d374557e303523e85b0a0880c8805c/doc/ilutp-symbolic.md) | Reuse frozen pattern, numeric refresh, structural union and adaptive AUTO infrastructure as applicable; distinguish complete-fill ILUTP from ISAI applied to incomplete factors. |
| Cached packed numerical refresh | [cached plan](https://github.com/3rav/lis/blob/19071a880f7d3d73f9d487f1c8b2f869a1964e71/doc/ilutp-cached-packed-refresh.md) | Existing CPU packed schedule/level and team cache; not an inverse CSR cache. Reuse factor lifecycle contracts instead of making another ILUTP refresh scheduler. |
| Parallel initial symbolic factorization | [initial levels implementation](https://github.com/3rav/lis/blob/63bc7fd3b054667468fe85740da65ee7a1116459/src/precon/lis_precon_ilutp.inc) | Compare against this existing approach before integrating experimental ParILUT. They are different algorithms; do not claim initial level scheduling is ParILUT. |
| MFAMG | [adaptive sequence implementation](https://github.com/3rav/lis/blob/38d92ef038f7b44aa3b6a5396fca256a7b4d66e8/src/solver/lis_solver.c), fork PRs [#203](https://github.com/3rav/lis/pull/203), [#188](https://github.com/3rav/lis/pull/188) | Reuse existing age/retry/hierarchy policy and interpolation-basis APIs. No new hierarchy framework. |
| Frequency/Buckling and RBM | [reference tools](https://github.com/3rav/lis/blob/d3191950df3c906dc0e3b5fad29a3a49226e09cc/doc/fea-eigen-rbm-reference.md) | Reuse eigen/geometry audit tools. Geometry audit does not construct RBMs or infer MPCs/coordinate transforms. Require verified equation/geometry mapping before physical basis construction. |
| OpenCL ISAI | [our tested experimental state](https://github.com/3rav/lis/tree/588c25a8b4ba71838414241829eb62ccd59b3163) | Keep as incremental, opt-in preconditioner application research. Native FP64 resident FGMRES, vector and packed inverse storage tested on PoCL CPU. Cache/parallel builder/refresh are not yet native in this branch. |

## Direct overlap evidence

- The entire `src/matvec/lis_opencl_ilu.h` blob is identical (`f6bb75667b3f9727a33673a2c7132a24a22d9ad2`) at current #305 (42b30fb), stage 6 qualification (931eec5) and earlier performance branch (1e779c68c37f56bcd2ef358f932cfebccafceaf9). It implements exact triangular scheduling, not ISAI or ParILUT. Our corresponding blob (6bb804a80b94e6a842f85d8894e2c557f4c8c839) includes native ISAI. This establishes differentiation in the inspected implementations, not absence of other implementations across all branches.
- Stage 6 source has actual native `lis_opencl_try_gcrodr` and `lis_opencl_try_fgcrodr` dispatch and `lis_opencl_recycle_cache`. Its `lis_opencl_recycle_setup_ilu` currently admits only plain scalar unpermuted FP64 ILU/ILUT, and calls the existing packed setup. Reduced-precision and MPI recycle paths restrict supported preconditioners. The cache holds C/Z/W, not inverse CSR. Do not silently let an ISAI env option change fixed GCRO-DR semantics: its domain/physical companion certificate must match the actual applied operator. Start interoperability with flexible FGCRO-DR under supported factor constraints, certify original residual and companion invariants, then consider fixed GCRO-DR only with appropriate mathematical checks.
- Current #305 already contains `lis_matvec_block` with USER block callback and scalar compatibility fallback. There is a genuine missing fused CSR block dispatch here; reuse its API rather than adding a second block API. Full device-resident block Krylov is a further distinct task, not implied by a SpMM kernel.
- Base divergence: current #305 42b30fb vs original 0c69609c829fa924585cc06177752c5f0a7d490f reports ahead 9 / behind 52, merge base 3fb08b52937b195887047086acbe1881fc630c8c. Experimental branch is 14 commits ahead of original base before this audit. Preserve all historical evidence; do not force-push or rebase a shared branch without coordination.

## Observed CI (not physical GPU evidence)

- Current #305: 11 successful push workflows, including OpenCL native validation [48255566594](https://github.com/3rav/lis/actions/runs/48255566594), distribution [48255566640](https://github.com/3rav/lis/actions/runs/48255566640), FP32 foundation [48255566881](https://github.com/3rav/lis/actions/runs/48255566881).
- Stage 6 implementation head: four successful push workflows including [native validation 48238204926](https://github.com/3rav/lis/actions/runs/48238204926). Qualification-only head has no returned push runs. Physical qualification runner exists but its presence is not a physical GPU result.
- Experimental ISAI actual-source packing regression [48260668681](https://github.com/3rav/lis/actions/runs/48260668681): completed successfully.

## Revised work queue

1. Compare exact source versions and establish a minimal reviewed ISAI port onto the current #305 foundation in isolation. Keep existing PR branches untouched. Do not copy the full historic backend.
2. Native ISAI inverse CSR cache: reuse exclusive context ownership and exact factor content validation, borrow the stage 6 cache lifecycle pattern; do not duplicate C/Z/W recycling. Account for all keys and packed formats, invalidation, failure/eviction and combined memory. Qualify against existing sequence policies.
3. Native deterministic parallel inverse-row construction and bounded numeric refresh of ISAI, with real unchanged/changed-value sequences and setup/application timings. These optimize inverse preparation, not native ILUTP symbolic numeric refresh.
4. Only then integrate ISAI into existing flexible recycling path on a separate combined experimental branch. Preserve independent physical certification. Do not build another FGCRO-DR engine.
5. Connect fused block CSR SpMM to existing block operator API with eligibility, alias and failure regression tests. Use existing eigen and RBM tools; no new CPU eigensolver project.
6. Treat ParILUT as an optional research comparison, lower priority until native parallel symbolic/packed ILUTP and exact/ISAI baselines have real contact measurements. Avoid two overlapping production factorization projects.

All new paths opt-in. No speedup or physical GPU qualification inferred from source inspection, PoCL CPU tests or historical synthetic measurements.
