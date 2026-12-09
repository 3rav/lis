# LIS OpenCL / FEA — development handoff

Updated 2026-12-09. Start here after a chat limit. This branch is a documentation checkpoint, NOT a source-development base or upstream release.

## Canonical sources and rules

- Fork: [3rav/lis](https://github.com/3rav/lis); upstream: [anishida/lis:develop](https://github.com/anishida/lis/tree/develop).
- Qualified integration: [feature/opencl-unified-v38b-sell-integration](https://github.com/3rav/lis/tree/feature/opencl-unified-v38b-sell-integration), exact tested SHA 83852bd6b0eb88de172c2b83a5142cf0c5773f78 (7/7 workflows).
- [Full v16–v38b technical documentation](https://github.com/3rav/lis/blob/83852bd6b0eb88de172c2b83a5142cf0c5773f78/doc/opencl-unified-experimental.md).
- [v9–v15 reference history](https://github.com/3rav/lis/blob/83852bd6b0eb88de172c2b83a5142cf0c5773f78/tools/opencl_experimental_v9_v15/README.md).
- [Overlap audit](https://github.com/3rav/lis/blob/8847f5f5656af5f52d3aa886be57f8b1582de16f/doc/opencl-experimental-overlap-audit-20261209.md).
- Upstream #305 is merged; develop observed at 71ed9ca337f4e50dd14cf43ab2862d53fa293df1. Older documentation refers to its historical unmerged state.
- Recheck branch heads, upstream PRs, reviews and CI before implementation. Do not duplicate existing algorithms, force-push, merge to master/develop or modify open PR branches without verified reason. Use small independent ports, exact cache keys, bounded resources, transactional publication and independent original-system CSR residual certification. Do not loosen test gates. Keep private CalculiX matrices local.

## Upstream PRs (snapshot, not live status)

| PR | Head | Tested SHA | Fork CI | Upstream checks |
|---|---|---|---|---|
| [#306 FEA profiles](https://github.com/anishida/lis/pull/306) | upstream/fea-dynamic-contrast-profiles | fb6cf3c6222e448f184240efffb5bc681cd76680 | 3 jobs pass | 11/11 pass, draft |
| [#307 SELL FP64](https://github.com/anishida/lis/pull/307) | upstream/sell-fp64-opt-in | 4535185c76a7201a26ba5d746e40769743256e66 | 5 workflows pass | 27 pass, 25 pending, draft |
| [#308 Block SpMM](https://github.com/anishida/lis/pull/308) | upstream/opencl-block-spmm-opt-in | cb51c204a6de8d20279ce84379230de15feb1564 | 4 workflows pass | 15 pass, 63 pending, draft |

No failing checks at observation. GitHub connector previously returned HTTP 403 opening upstream PRs; owner opened these three manually. Verify actual PR before claiming opened. #306 may be marked Ready for review; do not merge. Next independent candidate native TNS (v31); isolate existing FP64 FGMRES/ILUT fixed-degree path without ISAI/FSAI/recycling. Subsequent resident Block CG/PCG depends on #308. Then native ISAI, cache/refresh, native FSAI, cache/refresh, recycling and qualified combinations, BF16 ISAI and weighted multi-device partition. Recheck accepted changes before each port.

## v15–v40

| Stage | Scope | Status |
|---|---|---|
| v15 | Reference block SpMM, Ritz frequency/buckling | research validated |
| v16 | Exact ISAI inverse cache | qualified |
| v17 | Deterministic OpenMP ISAI builder | qualified |
| v18 | Frozen-pattern ISAI host numeric refresh | qualified |
| v19 | FP64 device ISAI numeric refresh | qualified |
| v20 | ISAI + flexible recycling, joint cache | qualified |
| v21 | Bounded ISAI drift/age refresh screen | basic policy qualified |
| v22 | FSAI/TNS CPU references | validated |
| v23 | Native staged block CSR SpMM | PR #308 |
| v24 | Solve-local staged block workspace | qualified |
| v25 | Native full-space frequency/buckling projection | projection only |
| v26 | Fixed-pattern ParILU0 device phase | bounded prototype |
| v27 | Weighted FP64/FP32 nonzero partition | host tests; physical multi-GPU open |
| v28 | BF16 inverse coefficient storage | qualified |
| v29 | Cold/warm sequence advisory | tool, not runtime controller |
| v30 | Hardware qualification and exported RHS tools | tools ready, physical GPU untested |
| v31 | Native TNS | qualified; upstream port next |
| v32 | Native FSAI | qualified |
| v33 | TNS/FSAI controlled benchmark and MPI guard | qualified |
| v34 | Parallel deterministic FSAI builder | qualified |
| v35 | Exact FSAI cache | qualified |
| v36 | Frozen-pattern host FSAI refresh | qualified |
| v37a | TNS + FGCRO-DR | qualified |
| v37b | Adaptive ParILUT | separate prototype; n <= 256; 4/4 workflows |
| v38a | FSAI + FGCRO-DR | qualified, canonical CSR fixture fix |
| v38b | Resident Block CG / fixed diagonal PCG | qualified; transactional |
| v38c (proposed) | Resident Block FGMRES | open |
| v39 | Iterative frequency/buckling | open; reuse existing eigen APIs |
| v40 | Automatic preconditioner selector | open; measured evidence, conservative fallback |

## Additional original work and outstanding tasks

- FEA profile audit: mass-dominant SPD effective tangents can favor Jacobi/SSOR; contrast/penalty cases can have small residual and substantial forward error. Four aliases in #306: contrast-robust, dynamic-implicit, dynamic-implicit-jacobi, dynamic-implicit-sequence. No new solver algorithms.
- SELL FP64 (#307): deterministic CSR conversion, C=16/32/64, sigma default 256, original row order, map for numeric refresh, 50% padding cap, 128 MiB additional payload estimate, preparation fallback, enqueue failure rejects trial. 54 refresh comparisons, certified CG/FGMRES, no default change. Refresh is solve-local; cross-solve reuse NOT implemented.
- Old branch opencl/sell-c-sigma-experimental-20261209 had a separate session API. Do NOT port it; extend existing exclusive idle context instead.
- Next SELL stages: exact-key cross-solve mirror retention and numeric refresh; joint memory accounting with inverse/recycle caches; FP32 and mixed precision; measured CSR/SELL autotuning, adaptive C/sigma; block SELL for verified 3/6 DOF and multiple RHS; MPI/multi-GPU; optional ISAI/FSAI application only if measured benefits. GPU FEA profiles only after qualified combinations.
- [Adaptive ParILUT](https://github.com/3rav/lis/tree/feature/opencl-parilut-adaptive-prototype), tested 47b0fe2997085591fc031ae6f5eacba9b32dda8c; scalable sparse candidate selection needed. Do not use dense prototype for production.
- [Resident block branch](https://github.com/3rav/lis/tree/feature/opencl-resident-block-primitives), tested 385415b3c275df6b126ac2fa6fba259c076bd854; Gram/AXPY and CG/PCG included in integration. Fixed positive diagonal, transactional candidate, existing scalar recovery. Full resident FGMRES still open.

## Evidence and limits

Integrated 7/7: [native](https://github.com/3rav/lis/actions/runs/48303830647), [FP32](https://github.com/3rav/lis/actions/runs/48303830495), [distribution](https://github.com/3rav/lis/actions/runs/48303830507), [inverse/recycling](https://github.com/3rav/lis/actions/runs/48303830561), [FEA P1](https://github.com/3rav/lis/actions/runs/48303830423), [multiphysics](https://github.com/3rav/lis/actions/runs/48303830453), [arc-length](https://github.com/3rav/lis/actions/runs/48303830481).
- SELL independent residuals 4.39e-13 CG, 4.36e-13 FGMRES, 13/14 kernel launches, no fallback on fixtures.
- FSAI recycling: 8 resident, 1 CPU recovery, max resident residual 8.42e-11; fix at 91cb226f887aa4b5b52255c5c68b8785ea7e7b4a.
- Resident CG/PCG: 8-row fixture CG 6 steps, Jacobi PCG 1, grouped PCG 2; coupled SPD 4 steps, no scalar recovery. Rank-deficient trial rejected without publishing.
- PoCL CPU validates actual OpenCL execution, NOT hardware GPU speed. Optional offline SPIR-V may be skipped. Physical GPU, large real CalculiX matrices, full Newton/dynamics sequences and memory/timing remain unqualified.
- Benchmark total solve/setup/transfers/preconditioner/residual/forward error/peak memory; use existing tools/qualify_opencl_recycling.py and tools/benchmark_opencl_reuse.py. Keep private datasets local.

## Resume prompt (Polish)

Kontynuuj rozwój mojego forka 3rav/lis. Najpierw odczytaj aktualny DEVELOPMENT_HANDOFF.md z gałęzi project-handoff, stan PR #306–308 oraz wszystkie późniejsze aktualizacje. Nie duplikuj istniejących algorytmów. Bazuj na ostatnim zakwalifikowanym wspólnym backendzie. Wydzielaj małe niezależne PR-y do anishida/lis:develop, zachowuj domyślne ścieżki i testy. Rozwijaj resident Block FGMRES, persistent SELL, v39, skalowalny ParILUT, v40. Raportuj konkretne commity, CI oraz ograniczenia; aktualizuj plik przekazania po każdym etapie.

## Subsequent checkpoint: independent native TNS PR candidate

2026-12-09: created [upstream/opencl-native-tns-opt-in](https://github.com/3rav/lis/tree/upstream/opencl-native-tns-opt-in) directly from upstream develop 71ed9ca337f4e50dd14cf43ab2862d53fa293df1. Core commit e035f116fcdbb702c772fabe16aaf007eebe8f76; test/docs commit 1191d7f03bb09b8bab5919adcc9be91f7ee3549b. 9 files, +241/-5. [CI 48307587166](https://github.com/3rav/lis/actions/runs/48307587166) observed status: in_progress; recheck before ready-for-review. Tests require direct polynomial/alias degrees 0–4, 18 resident FGMRES solves at degrees 0/2/4, ordered/GMRES and invalid degree rejection. Port includes MPI collective eligibility guard, no ISAI/FSAI/recycling dependencies or ABI/default change. Upstream PR creation attempted as draft and returned 403; not opened. Owner can use [compare/form](https://github.com/anishida/lis/compare/develop...3rav:upstream/opencl-native-tns-opt-in?expand=1). Before submission/ready, inspect actual CI logs and resolve any failures. Then continue v38c and persistent SELL from the qualified integration branch, not the documentation branch.

## Subsequent checkpoint: upstream PR #309 and native ISAI candidate

2026-12-09: [#309 Native TNS](https://github.com/anishida/lis/pull/309) is open as draft, head 1191d7f03bb09b8bab5919adcc9be91f7ee3549b. Fork native workflow 48307587166 completed successfully (optional SPIR-V may be skipped). Upstream snapshot: #306 11/11 pass, #307 52/52 pass, #308 78/78 pass, #309 15/44 pass with 29 pending and no failures. Recheck live before ready-for-review; no merges.

New independent candidate: [upstream/opencl-native-isai-fp64](https://github.com/3rav/lis/tree/upstream/opencl-native-isai-fp64), based directly on upstream develop 71ed9ca337f4e50dd14cf43ab2862d53fa293df1. Core commit c681a2f46e9b2b6bf1b32940088209884a6f016c, tests/docs d00d19e80921c908d8b93cb8f4fefb1bd502b8c5 (8 files, +333/-11). Port reuses the already tested scalar native ISAI from 683b730baba4805468bb0b9705a970e747f027f1; no new kernel, cache, storage formats, recycling or default/ABI change. FGMRES/ILUT, real serial FP64, adaptive host inverse rows with L/U cap 12/24 (1..64), target defect 20% (0..100), 256 MiB estimated additional payload, bounded per-factor work. Preserve permutations/scaling; reject unsupported packed factors, command buffer, MPI/mixed solver paths and unsupported storage/lane settings. Strict tests: full inverse and cap=1 host rows, malformed triangular rejection, 12 resident FGMRES solutions and 24 invalid-policy CPU fallbacks. CI snapshot: OpenCL native validation (48309131728): in_progress. Candidate NOT yet ready-for-review until fresh branch CI passes. Upstream PR form: https://github.com/anishida/lis/compare/develop...3rav:upstream/opencl-native-isai-fp64?expand=1 . Connector has previously returned 403 when opening upstream PRs; owner may open manually. Resident Block CG/PCG upstream port remains dependent on #308 merge; do not stack on open PR unless explicitly requested. Main research work continues from qualified integration baseline.

## Subsequent checkpoint: upstream PR #310 and native FSAI candidate

2026-12-09: [#310 Native ISAI](https://github.com/anishida/lis/pull/310) is open as draft, head d00d19e80921c908d8b93cb8f4fefb1bd502b8c5. Fork [CI 48309131728](https://github.com/3rav/lis/actions/runs/48309131728) completed successfully, 4 mandatory jobs pass (optional offline SPIR-V skipped). Logs: host inverse row/cap/rejection tests pass; 12/12 resident FGMRES, max independent relative residual 8.568812161623727e-9; CI enforces 24 invalid-policy CPU fallbacks. At observation upstream #306 11/11, #307 52/52, #308 78/78, #309 44/44 pass; #310 4/44 pass and 40 pending, no failures. All are drafts; recheck current review/CI before changing them.

New independent candidate [upstream/opencl-native-fsai-fp64](https://github.com/3rav/lis/tree/upstream/opencl-native-fsai-fp64), exact base upstream develop 71ed9ca337f4e50dd14cf43ab2862d53fa293df1. Core 1a0186e9625fb9962d5e0116948d3f742d112e90; tests/docs b04afbc5b2797dd5fd8a02860bfa44ed5016af95 (9 files, +404/-6). Selective port from the qualified integration: serial host normalized restricted-row Cholesky FSAI, G and G^T as existing scalar CSR SpMV on device; strict canonical sorted exactly symmetric finite CSR with positive diagonal, local SPD checks (not a global SPD certificate); cap 1..32, estimated additional payload 256 MiB, 200M charged construction operations. Explicit LIS_OPENCL_FSAI_CAP with serial FP64 FGMRES/-p jacobi and adaptive disabled; unsupported or failed trials use CPU. No parallel builder, cross-solve inverse cache, frozen refresh, recycling or default/ABI change. Separate FSAI work/memory constants avoid dependency on ISAI. Tests require direct normalization/product/alias at caps 1/3/5, full-pattern inverse, asymmetric/noncanonical/local non-SPD rejection; 6 resident FGMRES at caps 1/3/8 and 10 rejected-policy/CSR CPU solves. Current fresh CI: Advanced FEA workflows P1 (48310460146): in_progress; OpenCL native validation (48310459941): in_progress; FEA arc-length continuation (48310459924): in_progress; Advanced FEA multiphysics (48310460061): in_progress. Not yet qualified until CI completes. Owner can use https://github.com/anishida/lis/compare/develop...3rav:upstream/opencl-native-fsai-fp64?expand=1 ; upstream PR creation previously returned 403. Do not claim opened until verified. Next: recheck FSAI CI, then independently prepare resident recycling if minimal dependencies permit; resident Block CG/PCG requires #308; parallel builders and inverse cache follow native base ports. Shared headers mean independently based PRs may require conflict resolution after upstream merges; recheck, do not modify pending heads unnecessarily.

## Subsequent checkpoint: upstream PR #311 and resident recycling candidate

2026-12-09: [#311 Native FSAI](https://github.com/anishida/lis/pull/311) opened as draft, head b04afbc5b2797dd5fd8a02860bfa44ed5016af95. All 4 fork workflows passed (native 48310459941, FEA P1 48310460146, multiphysics 48310460061, arc-length 48310459924). Actual logs confirm 6/6 resident FGMRES, max original-system residual 4.272805785341722e-11, direct caps 1/3/5 normalization/product/alias PASS, and 10 required CPU recovery cases. Upstream snapshot: #306 11/11, #307 52/52, #308 78/78, #309 44/44, #310 44/44 passed; #311 44 queued/running, no failures. All drafts. Recheck live. No merges or changes to pending branches.

New independent candidate [upstream/opencl-native-recycle-fp64](https://github.com/3rav/lis/tree/upstream/opencl-native-recycle-fp64), exact commit 90442dc8c13720342fb9acd5fb4d56af422c45af, directly based on upstream develop 71ed9ca337f4e50dd14cf43ab2862d53fa293df1 (8 files, +1283/-14). Extracted original stage-6 changes from 609e933024293882378cf2559039bb7c33ceb2bd through bcc359206cbaa38c0d48baaeb7527e859d8bf6cb; all source/test diff hunks applied with full context, no conflict or new recurrence. Scope: explicit serial real FP64/int32 CSR GCRO-DR and FGCRO-DR, identity/fixed Jacobi, existing native transport/quality policy, device augmented Arnoldi and dynamic harmonic Ritz selection, independently certified physical residual and recycle-image/orthogonality snapshot. Distinct U/ZU/C and W/Z/C retained; no reapplication of new preconditioner to historical flexible Z. Host-owned basis only, no persistent device basis allocation, ILU/ILUT, MFAMG, ISAI/FSAI, MPI, multi-device or mixed precision. Existing default non-recycling and CPU paths preserved. New CI requires 4 GCRO-DR and 6 FGCRO-DR resident solves; disabled OpenCL and one-iteration budget must complete native recovery without resident certification. Direct tests include fixed seed, augmented correction, dynamic restart and harmonic selector. Fresh CI: Advanced FEA workflows P1 (48311745836): in_progress; Advanced FEA multiphysics (48311745585): in_progress; OpenCL native validation (48311745896): in_progress; FEA arc-length continuation (48311745689): in_progress. [PR form](https://github.com/anishida/lis/compare/develop...3rav:upstream/opencl-native-recycle-fp64?expand=1). Not opened or ready until verified; owner may open draft; connector previously returned 403. Recheck logs, not just workflow conclusion. Next: dependent ports (Block CG/PCG after #308, parallel builders/cache after native ISAI/FSAI merges), or independent weighted partition after overlap check. Continue main research on the qualified integration branch; do not confuse upstream ports with v38c/v39/v40 completion.

## Subsequent checkpoint: upstream PR #312 and weighted FP64 partition candidate

2026-12-09: [#312 resident recycling](https://github.com/anishida/lis/pull/312) opened as draft, head 90442dc8c13720342fb9acd5fb4d56af422c45af. All 4 fork workflows passed (native 48311745896, FEA P1 48311745836, multiphysics 48311745585, arc-length 48311745689). Actual kernel-runtime log confirms 4/4 GCRO-DR and 6/6 FGCRO-DR resident certifications, identity/Jacobi, certified residual <=1e-12, 20 CPU recovery solves across disabled OpenCL and one-iteration budget, including native transport/rejection checks. Upstream snapshot: #306 11/11, #307 52/52, #308 78/78, #309 44/44, #310 44/44, #311 44/44 pass (273 total); #312 61 queued/running, no failures. All drafts; recheck live before ready-for-review.

New independent v27a candidate [upstream/opencl-weighted-fp64-partition](https://github.com/3rav/lis/tree/upstream/opencl-weighted-fp64-partition), SHA fac07175165ed7a0c94a0f6013e735ba86a06f36, directly based on upstream develop 71ed9ca337f4e50dd14cf43ab2862d53fa293df1 (7 files, +130/-47). Audit confirmed upstream already has weighted FP32, not FP64; share its existing cumulative-nnz algorithm and retain compatibility wrappers rather than duplicate it. Add optional LIS_OPENCL_FP64_MULTI_WEIGHTS=3,1 or auto (compute units x clock metadata, not measured throughput), positive weights 1..1000000, contiguous rows, nearest cumulative nnz boundary, at least one row/device, reject empty nnz slices, equal-row default. Solve-local weights, original staged SpMV/reuse/error handling. No public API/ABI changes, distributed MPI, resident multi-device solver, dynamic timing-based rebalance or CPU/GPU cooperation. Additional input guards and tests for skewed rows, ties, INT_MAX scale, invalid counts/weights and empty slices; actual two-device test checks 8/2 nnz split with 3,1 and unchanged repeated CSR upload counts when second compatible device exists. Native and FP32 regression workflows enabled. Fresh CI: Advanced FEA multiphysics (48312970221): in_progress; OpenCL FP32 foundation (48312969903): in_progress; Advanced FEA workflows P1 (48312969926): in_progress; FEA arc-length continuation (48312969939): in_progress; OpenCL native validation (48312969941): in_progress. Physical GPU qualification is still open; tests may skip two-device execution. Owner may open draft via https://github.com/anishida/lis/compare/develop...3rav:upstream/opencl-weighted-fp64-partition?expand=1 ; connector previously returned 403, no PR opened automatically. Next independent research or PR work: avoid stacking on pending PRs; prioritize actual reviews/merge conflicts, resident Block CG/PCG after #308, parallel builders/cache after #310/#311; resident Block FGMRES and persistent SELL on qualified integration remain open. No modifications to existing PRs or master/develop.
