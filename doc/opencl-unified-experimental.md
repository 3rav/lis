# Unified experimental OpenCL integration — 2026-12-09

## Provenance and scope

Current foundation: 42b30fb1a8d374557e303523e85b0a0880c8805c (upstream PR #305, not merged).
The original ISAI and recycling bases have the identical Git tree `7e13fda30262b78de2b539d9c1530f8d9b77aac3`.
Source snapshots: ISAI `8847f5f5656af5f52d3aa886be57f8b1582de16f` (15 commits, 29 paths); recycling and hardware qualification tool `931eec5cac9efc980b5f9f29725c6f442b7485ea` (19 commits, 18 paths). The original branches and all historical reports remain intact.

The port copies changed Git blobs, with three overlapping source files reconciled by replaying the ISAI insertion against the recycling snapshot after verifying its reconstruction against the original base. The existing native solver, cache and reference implementations are retained. The experimental branch does not imply qualification of the combined tree. The five existing focused OpenCL workflows also target this branch.

## Safety boundary

Standalone native ISAI retains its existing FP64 resident FGMRES/ILUT opt-in restrictions. Native GCRO-DR and FGCRO-DR retain their existing exact-factor, identity/Jacobi and supported MFAMG restrictions. A nonzero or invalid LIS_OPENCL_ILU_NATIVE_ISAI value rejects the native recycling dispatch, including via the collective MPI eligibility vote. The CPU solver remains available. This prevents a shared ILU uploader from silently changing the operator used by fixed GCRO-DR, or introducing unqualified flexible ISAI recycling. No combined ISAI/recycling performance or correctness claim is made.

Historical CI reports describe their original commits only. The new combined commit must pass the native, ISAI, reference, FP32 and distribution workflows. PoCL is a CPU OpenCL runtime; physical GPU and multi-GPU hardware qualification, full solve speedup, and combined ISAI/recycling remain open. No private FEA inputs are used.

## Next gates

1. Confirm combined CI, including isolated native ISAI, native recycling, rejection with both flags enabled and mixed-rank MPI rejection.
2. Recover earlier inverse-cache and parallel-row prototypes if available; implement exact-key cache, deterministic row construction and bounded numeric refresh incrementally using the existing ownership contracts.
3. Qualify flexible recycling with ISAI first. Preserve historical physical Z and independent residual and basis certification. Fixed GCRO-DR remains excluded until its actual preconditioner relation is established.
4. Reuse existing block API and eigen/reference tools; no second recycling or block solver engine.

## Integration CI observation

On the first integration commit `99e741a68129be7f7c20dba3f04850bb2cec34e0`, [distribution run 48267419238](https://github.com/3rav/lis/actions/runs/48267419238) passed regeneration but failed archive completeness in job 148176283500. Its assertion listed 25 missing experimental documents, reports, tools and the native ISAI test. Both `Makefile.am` and its checked-in `Makefile.in` now list those exact 25 paths; the strict distribution assertion is unchanged. The archive build and runtime steps on that first run were skipped, not passed. The generated list layout was checked with Automake 1.17 on a minimal local fixture; full regeneration and distribution validation must run on the follow-up commit.

### Follow-up observations (commit-scoped)

The initial combined source commit `99e741a68129be7f7c20dba3f04850bb2cec34e0` passed:

- [OpenCL native validation](https://github.com/3rav/lis/actions/runs/48267418908): CPU-only, no-SDK, PoCL runtime and MPI jobs passed; optional offline SPIR-V job skipped. The new serial ISAI/recycling rejection (job 148176283390) and mixed-rank MPI rejection (job 148176283125) steps passed.
- [Experimental native ISAI](https://github.com/3rav/lis/actions/runs/48267418946): native job 148176282559 passed, including vector/packed matrix and invalid policy steps.
- [Experimental OpenCL references](https://github.com/3rav/lis/actions/runs/48267418867): reference job 148176282357 passed.
- [OpenCL FP32 foundation](https://github.com/3rav/lis/actions/runs/48267418877): FP32, FP64 regression and MPI FP32 jobs passed.

On manifest commit `74ce7e739b493193e131e2c8ab592cc5d9f11d00`, [distribution run 48267773393](https://github.com/3rav/lis/actions/runs/48267773393) passed archive creation and the complete tracked OpenCL file assertion. Regeneration job 148177475090 failed because Automake 1.18.1 propagated the new comment above the consolidated EXTRA_DIST assignment in Makefile.in. This follow-up reproduces that exact generated blob (4693bc8828c31f723e394423421565e30a73404e) from the CI diff, without altering the manifest or loosening a gate. At observation time the archive build/runtime checks and remaining workflows were not yet fully completed. No result here implies physical GPU qualification.

## v16 — opt-in exact ISAI inverse cache

`LIS_OPENCL_ISAI_CACHE=1` uses the existing exclusive idle context (requires context cache support/enabled; serial FP64 native ISAI only). The key contains dimension, both caps, target, storage, lanes, reciprocal diagonal and the ordered count/index/value bytes of both native factors. The operator matrix and RHS are not key inputs: the inverse depends only on the factors; the physical residual is independently certified on every solve. Outer permutation and scaling buffers are rebuilt and validated each solve. No hash or borrowed factor address is used. Cache hits move immutable inverse CSR and packed scale buffers, not kernels, queues, workspace or solver state; the builder and inverse uploads are skipped. A miss or disabled cache releases old buffers. Only a completed accepted solve that actually applied ISAI can publish the inverse. Failed setup, rejected trial, queue failure, incompatible policy, context eviction or memory limit cannot publish it. The host key plus retained inverse payload is capped at 64 MiB (not total host/device memory); the same idle entry does not retain both recycling and inverse payloads. Allocation failure of the optional key leaves ordinary ISAI available. No ABI or default change. The new CI sequence checks independent residuals, exact reuse across independent matrix/solver objects, changed factors, storage/lanes, failed trial, and disabled cache. Hardware speedup is unmeasured; timing and parallel builder remain separate work.

### v16 CI evidence

[Native ISAI run 48269454811](https://github.com/3rav/lis/actions/runs/48269454811), job 148183238105, passed the existing resident, packing and invalid-policy tests and the new 12-solve cache sequence on PoCL CPU. The observed sequence contained five hits (one rejected trial), six misses, fourteen inverse factor builds, ten accepted cache candidates, eleven resident certifications and one independently certified CPU fallback. The largest independent residual in the cache sequence was 3.2454458258912641e-9. Native validation, FP32 foundation, archive and other completed workflows on v16 also passed at observation time. No physical GPU qualification or solve-time gain is inferred.

## v17 — deterministic parallel ISAI row preparation

`LIS_OPENCL_ISAI_BUILD_THREADS=1..16` opts into OpenMP row-level parallelism; default 1. Builds without OpenMP use one worker. This changes neither the serial native ILUT factorization policy nor the public API/ABI. Each worker owns scratch and computes the same restricted row arithmetic and tie breaks as the serial builder. Workers write independent fixed-capacity slots in the already allocated CSR output; successful results are compacted in row order, without another full output allocation. Per-worker scratch is charged to the conservative 256 MiB setup budget. Shared atomic work charges keep performed coefficient visits within the existing aggregate per-factor cap; a failed charge cannot proceed, and partial output is never uploaded. The actual worker count is logged. Thread count is intentionally not an inverse cache key because it must not alter values or row ordering. The reference test compares serial and 2/4-thread CSR row pointers, indices, floating-point coefficient bits and work counts with duplicate/unsorted rows and invalid/budget cases. Native PoCL tests require actual worker counts and independent residual certification. No speedup is claimed pending measured benchmarks.

### v17 CI evidence

All eight push workflows on `7272b48b2536a31acb6d12d4223ba690e2580410` passed. [Reference run 48270270978](https://github.com/3rav/lis/actions/runs/48270270978), job 148186043585, reported 2,160 dense restricted-row comparisons, 4,320 bitwise serial/parallel row comparisons with identical work counts, 18 parallel rejection comparisons (including budget cases), maximum coefficient error 1.1102230246251565e-16. [Native ISAI run 48270270561](https://github.com/3rav/lis/actions/runs/48270270561), job 148186041587, certified 24 additional resident solves on PoCL CPU with actual two/four worker teams (48 factor builds), maximum independent residual 8.568812161623727e-9. No timing advantage was measured.

## v18 — opt-in frozen-pattern numeric refresh

`LIS_OPENCL_ISAI_REFRESH=1` is used together with the exact inverse cache. `LIS_OPENCL_ISAI_REFRESH_MAX_PCT=0..100` (default 50) bounds the uncompressed inverse-row defect against the current factor. Exact numeric hits take precedence. On a numeric miss, an exact comparison of dimension, policy, native factor row counts and ordered indices is required before reading the cached inverse CSR pattern back to the host. The same row arithmetic now supports a fixed pattern; it validates all columns, diagonal membership, ordering, cap, work and finite values. Both new numerical buffers (and packed scales when applicable) must succeed before the old immutable pointer/index buffers are transferred; the old numeric key is discarded and a new exact key is captured. If any row exceeds the defect limit or any refresh step fails, the ordinary adaptive builder is tried, charging work already consumed by the failed refresh against the same per-factor limit. The setup memory check also includes the retained old payload/key. A changed structure or policy bypasses refresh. No stale inverse is applied. All trials still require independent physical residual certification; the pre-packing row defect is not a bound for the full quantized preconditioner. This is host numeric refresh with device pattern reuse, not a fully device-resident refresh kernel. Existing ISAI and cache defaults are unchanged. New tests compare actual native frozen-row arithmetic against dense references and run a matched native sequence with FP64/FP32/FP16 storage on software OpenCL. Physical acceleration remains unqualified.

### v18 initial CI and refresh policy hardening

[Native run 48271182025](https://github.com/3rav/lis/actions/runs/48271182025), job 148189174576, passed all 18 new resident solves (six per storage format) with independent maximum residual 4.859123171242477e-9, including one successful refresh, two exact hits and one deliberate defect rejection/rebuild per format. In the 64-row sequence the counted builder work was 10,301 + 3,338 = 13,639 visits for a fresh adaptive pair; successful refresh used 3,298 + 2,024 = 5,322 (61.0% fewer charged visits, not a timing or full-solver comparison). The failed lower refresh consumed 707 visits, and the next lower builder reported 11,008 including those visits, preserving the aggregate bound. [Reference run 48271182014](https://github.com/3rav/lis/actions/runs/48271182014), job 148189174355, passed 34 dense frozen-row comparisons, 68 serial/parallel bitwise refresh comparisons, six malformed/defect rejections and four refresh budget rejections. All results are PoCL CPU or host arithmetic, not physical GPU qualification.

A follow-up distinguishes inverse patterns produced by adaptive construction from frozen refresh. The exact numerical key alone cannot express the requested refresh policy: if refresh is disabled or its defect threshold tightened, an earlier refreshed pattern must not silently survive through an exact hit. Retain the origin and applied threshold with the idle snapshot; conservatively revalidate/rebuild when the new policy is tighter. The expanded ten-solve sequence exercises both unchanged-factor policy transitions for every storage format, in addition to changed-value rejection and changed dimension. The CI gate remains strict; no default path changes.
