# OpenCL stage 6: persistent recycling (experimental)

Base: PR #305, commit 609e933024293882378cf2559039bb7c33ceb2bd. No changes to the existing PR branches.

## Scope and implementation order

1. FP64 device-resident recycle projection: implement and test the paired residual/solution update on device. This branch starts here; it does not yet expose a GCRO-DR GPU solver.
2. Integrate transactional trial state into the serial, real CSR GCRO-DR path (identity/Jacobi first). Keep the original CPU solver, options, callbacks and fallback semantics. Do not silently substitute GMRES for GCRO-DR.
3. Preserve unrotated Arnoldi coefficients for harmonic Ritz extraction on the host. Build and validate candidate U, ZU and C before publishing any recycle state.
4. Bind persistent buffers to the solver and OpenCL context lifetime. Refresh C = A*ZU on changed matrix values or preconditioner; invalidate on incompatible dimensions, pattern, device, or configuration. Keep existing KEEP/REFRESH/REJECT semantics.
5. Extend the certified path to FGCRO-DR using its actual flexible preconditioned basis. Audit error propagation, restart, intra-solve updates and sequence reset.
6. Only after serial FP64 correctness, qualify FP32/mixed precision and MPI; then evaluate GPU preconditioners and large application matrices.

## Acceptance gates

- Existing CPU regressions unchanged (including USER callback error tests).
- Device-only projection test and independent true residual certification.
- Repeated related solves, changed numeric CSR values, changed pattern, restart/keep dimension changes, rank deficiency, non-finite inputs, zero RHS, nonzero initial guess, failures and cleanup.
- Strict GPU-required tests must distinguish a GPU-certified solve from CPU fallback; no performance claim without measured hardware results.
- Keep this experimental branch separate until its CI and hardware qualification are complete.

The initial projection primitive assumes an orthonormal C, with C = A*ZU, and takes caller-owned trial buffers. It cannot safely commit partial results on a runtime error. No public API or solver dispatch is changed in this first commit.

## Second increment

The device Arnoldi projection now accumulates the recycle coupling column B across two MGS passes. A separate device correction applies -ZU*(B*y) to a trial solution. The non-axis device test reconstructs A*z from the projected column and verifies the corrected direction against an independently specified diagonal operator. These primitives are not yet connected to solver dispatch or persistent ownership.

## Third increment: fixed-seed augmented FP64 trial

The existing resident GMRES implementation now has a private augmented entry point. It uploads physical solution-space seed vectors, recomputes C=A*ZU for the current CSR values, reorthogonalizes both spaces together, projects the residual at each restart, accumulates B, applies the augmented correction and commits x only after independent host residual certification. The zero-recycle entry point retains its existing interface. The device regression covers two related operators, identity/Jacobi, nonzero initial guess, an exact recycle-only correction, a rank-deficient or nonfinite seed and insufficient iteration budget. This is a fixed-space precursor, not yet GCRO-DR/FGCRO-DR: harmonic Ritz extraction, dynamic updates, native dispatch and persistent ownership remain open.

## Fourth increment: harmonic Ritz pencil and bounded selector

Device reductions form the full physical flexible-search pencil G,F, including recycle coupling B and the unrotated Arnoldi coefficients. The new private CPU selector uses the existing bounded LIS real Schur solver and inverse iteration, selects small-magnitude harmonic Ritz values, checks projected eigenvector residuals and preserves real representations of conjugate pairs. Tests cover a nontrivial flexible pencil, smallest harmonic eigenvalue, conjugate pair and rejection of singular/nonfinite inputs. The selector and device pencil are separate testable primitives; the restart loop does not yet invoke them and no native GCRO-DR/FGCRO-DR dispatch or persistent ownership is claimed.

## Fifth increment: dynamic device restart path

The private augmented FP64 trial now optionally saves raw Hessenberg columns, builds the physical harmonic pencil and calls a bounded coefficient selector. New physical directions are reconstructed entirely on device, their images recomputed, and the pair jointly reorthogonalized. Rank-deficient candidates retain the old basis; device errors reject the speculative solve. The test drives construction at a restart with a deterministic selector and verifies convergence and transactional rollback. The standalone test isolates device mechanics from the independently tested LIS dense selector. Native dispatch, inter-solve ownership and actual selector end-to-end testing remain pending.

## Sixth increment: opt-in native GCRO-DR (serial FP64, identity)

The private solve is now connected to native GCRO-DR when LIS_OPENCL=1 and LIS_OPENCL_RECYCLE=1, with no preconditioner and supported real serial CSR options. The native KEEP/REFRESH/REJECT assessment is retained on CPU. The full dynamic harmonic recurrence executes on the device; after independent residual and recycle-image/orthogonality certification, the host-owned native U/ZU/C state is committed together with x. Rejected trials fall back with the original iterate and native recycle state. The sequence regression requires actual resident certifications across two related matrices and checks CPU fallback and reuse. GCRO-DR with nonidentity preconditioners, FGCRO-DR, permanent device buffers, FP32/mixed and distributed paths are not enabled by this increment.

## Dynamic regression tolerance correction

CI exposed a failure in the dynamic standalone test. The independent diagonal reference yields relative residual about 9.37e-13 with maximum absolute solution error about 1.53e-12. The previous uniform component threshold of 1e-12 was stricter than the 1e-12 relative residual contract for a RHS of norm 2. The test now independently recomputes the true residual and checks the corresponding diagonal component error bound; the solver certification threshold is unchanged. Diagnostics distinguish a rejected trial from a component-bound failure.

## Seventh increment: fixed Jacobi GCRO-DR

The serial FP64 opt-in path now supports fixed Jacobi as well as identity. For GCRO-DR the harmonic pencil is constructed in the domain of A*M^-1: old physical directions are mapped back through M on device, and new Arnoldi directions use V rather than Z. Reconstruction in physical space still uses ZU and Z; the host snapshot validates finite U= M*ZU and independently certifies C=A*ZU before publishing all three bases. Native cross-solve refresh continues to own quality policy. The strict sequence test covers a nontrivial nonsymmetric tridiagonal matrix with changing diagonal, verifies U/ZU/C relations, and exercises the existing CPU fallback. The flexible physical pencil remains separate; no FGCRO-DR dispatch or device-persistent cross-solve ownership is enabled.

## Eighth increment: opt-in native FGCRO-DR

For real serial FP64 CSR, identity or Jacobi and explicit intra-solve recycling, the native flexible core now tries a device-resident dynamic solve. The W companion follows exactly the same coefficient combinations, orthogonalization and normalization as physical Z and image C. Old Z and W are transported separately; no new preconditioner is applied to historical Z. All three are read back transactionally, with independent C=A*Z and orthogonality checks. Native cross-system policy remains in control. Unsupported options (including projected relative normalization, tracing and disabled updates) retain the CPU path. Strict sequence tests cover both preconditioners and verify native lifecycle and basis invariants. No claim is made for changing preconditioners within a single device solve, ILU/ILUT, persistent device allocations, FP32 or MPI.

## FGCRO-DR sequence regression correction

The first integration CI reported four successful resident FGCRO-DR solves (identity/Jacobi) but failed the sequence expectation. Inspection of the native policy shows that a different matrix object must reject the old basis; only an unchanged object and structure generation with updated values is eligible for transport. The test now exercises an in-place diagonal update with lis_matrix_mark_values_changed, then a different matrix object and explicitly checks the policy rejection. The numerical certification and native policy have not been relaxed. CI is needed to verify the corrected sequence.

## Ninth increment: ordinary FP64 ILU/ILUT for both recycling methods

Reuse the established OpenCL triangular setup and apply for plain scalar, unpermuted FP64 ILU and ILUT with one native CPU thread. GCRO-DR carries the domain U as an explicit third device basis, constructs the pencil using [U,V] and combines [ZU,Z] independently; it reapplies the same device factors before snapshot publication to verify ZU=M^-1 U. FGCRO-DR carries its historical W companion without applying a new preconditioner to Z. Independent host residual and image/orthogonality certification are unchanged. Strict sequence tests use a nonsymmetric 4x4 grid and a numerical matrix update, with CPU-only and rejected-trial checks. Packed, permuted and parallel triangular factors, MFAMG, and changing the preconditioner during one solve remain outside this increment.

## Tenth increment: optional exact device-resident recycle cache

LIS_OPENCL_RECYCLE_CACHE=1 extends the exclusive idle-context cache with certified C/Z/W buffers. The key compares exact CSR structure and values and the actual host-owned physical/companion vectors, never pointer identities or hashes. Device/context ownership remains exclusive and memory is bounded by an approximate combined 128 MiB cap; the buffers are released on eviction, failed initialization or finalization. A value change deliberately misses and rebuilds C. A strict four-solve FGCRO-DR sequence witnesses two unchanged-operator hits and a changed-value miss. This is a one-entry opportunistic cache, not a guarantee of persistence for every solver or device. It is not enabled by default and does not change CPU recycle semantics.

## Eleventh increment: supported MFAMG V-cycle recycling

Both recycling solvers can opt into the existing serial MFAMG exporter and device V-cycle, retaining the native CPU fallback for grouped or unsupported hierarchies. GCRO-DR preserves and checks its fixed-preconditioner domain relation; FGCRO-DR carries the actual Z vectors. The strict sequence covers scalar and contiguous-block smoothers with an explicit constant AMG basis, numerical matrix updates, independent residual/image validation, CPU-only execution and failed-trial rollback. Any MFAMG coarse failure during the final fixed-domain check rejects the candidate. This is limited to already exportable hierarchies; grouped/CA-MFAMG and distributed MFAMG are not enabled.

## Twelfth increment: serial FP32 and mixed-precision recycling

The typed binary32 inner solver now supports augmented projection, two-pass Arnoldi, physical/domain harmonic pencils and dynamic W/Z/C basis construction. The host FP64 outer loop accepts one FP32 correction or up to eight mixed corrections using the original matrix and residual, with a shared iteration budget. A final independent FP64 basis rebuild/check produces native U/ZU/C or W/Z/C; fixed GCRO-DR remaps U with the original Jacobi, while flexible historical Z is never reconstructed from W. Native dispatch is restricted to serial identity/Jacobi and explicit precision selection. Strict tests cover both solvers and preconditioners over changed values. Packed or other preconditioners, device-persistent FP32 recycle vectors, MPI and multi-device paths are not enabled in this increment.

## Thirteenth increment: collective MPI FP64 recycling

With LIS_OPENCL_RECYCLE=1 and LIS_OPENCL_MPI_RECYCLE=1 the real int32 MPI CSR path supports identity/Jacobi, global projections and Arnoldi, and dynamic paired recycle construction. Halo exchange uses the existing host-staged adapter. Rank zero selects harmonic Ritz coefficients and broadcasts the decision; every local device failure is voted before subsequent collectives. Final independent CPU certification checks the true distributed residual and global image/orthogonality relations before publishing either x or native recycle state. Strict two-rank tests cover both solvers/preconditioners, value changes, blocking/overlapped halos and rank-local failure/mismatched opt-in. MPI FP32/mixed, MPI device-persistent basis buffers and physical multi-GPU scaling are not qualified by this increment.

## Fourteenth increment: host-staged multi-device FP32/mixed recycling

The serial FP32/mixed augmented solver can select LIS_OPENCL_DEVICES=0,1 (or another valid list of distinct device ordinals). The existing partitioned SpMV adapter is used for Krylov and recycle image applications; each selected device owns its CSR row slice, input is replicated via host staging, and the primary context owns vector recurrences. This is not peer-to-peer or fully distributed vector storage. Any parse, allocation or device failure discards the entire speculative solve; the original FP64 operator and basis certificate remain mandatory. CI exercises invalid/duplicate and unavailable ordinal rejection, including strict resident-witness rejection. Successful multi-device execution requires at least two eligible OpenCL devices; use `LIS_OPENCL=1 LIS_OPENCL_RECYCLE=1 LIS_OPENCL_PRECISION=mixed LIS_OPENCL_DEVICES=0,1 ./test_opencl_cg --recycle-mixed --require-resident` with the native test binary (similarly fp32). Physical multi-GPU testing, FP64 multi-device recurrences and MPI FP32/mixed recycling remain unqualified.

## Fifteenth increment: host-staged multi-device FP64 recycling

The FP64 augmented trial now accepts a solve-local matrix operator, used for the initial residual, every Arnoldi SpMV, recycle image preparation/reconstruction, and restarted residual. Native GCRO-DR/FGCRO-DR with identity/Jacobi attach the existing FP64 partition adapter when LIS_OPENCL_DEVICES selects multiple devices. The primary context retains vector recurrences; devices own contiguous row slices with host-staged input/output. Full CSR upload into the primary context is avoided for this path; the single-device exact recycle cache is not used for a custom operator. Independent CPU residual and basis certification remain mandatory. Tests cover invalid device rejection and rollback, and conditionally execute a successful partitioned solve if a second eligible FP64 device is present. For physical validation use LIS_OPENCL=1 LIS_OPENCL_RECYCLE=1 LIS_OPENCL_PRECISION=fp64 LIS_OPENCL_DEVICES=0,1 with the native test binary's --recycle --require-resident arguments. No physical multi-GPU performance claim; MPI FP32/mixed and fully distributed multi-device vectors remain open.

## Sixteenth increment: collective MPI FP32/mixed recycling

The distributed binary32 inner solve now includes global recycle projections, augmented Arnoldi, harmonic coefficient selection on rank zero, and paired W/Z/C reconstruction. Z has halo capacity and local device operations are voted before the next collective. The private rounded basis survives successive mixed corrections; final host FP64 global orthogonalization and an independent original-operator check certify the native basis and true residual before publishing x or recycle state. Fixed GCRO-DR rebuilds physical Z from U using original Jacobi; flexible historical Z is preserved. Native dispatch requires matching precision, method and recycle dimensions on all ranks and identity/Jacobi; MPI_FLOAT halo and FP64 certification reuse existing adapters. The test matrix spans both ranks, changes values, and checks strict resident log counts for both solvers and precision modes, rank-local failure and mismatched precision fallback. MPI local multi-device FP32 SpMV can use the existing adapter; successful physical GPU runs and scaling are still required. No claim is made for FP32 nonidentity/Jacobi preconditioners or persistent distributed device bases.

## Physical qualification (separate qualification branch)

Build the real-GPU serial and MPI native test binaries from the same source revision (without LIS_OPENCL_TEST_CPU_DEVICE). Run `python3 tools/qualify_opencl_recycling.py --self-test` to check evidence handling, then `python3 tools/qualify_opencl_recycling.py --test-dir /path/to/serial/test --mpi-test-dir /path/to/mpi/test --devices 0,1 --out /path/to/empty-results`. Omit optional MPI or multi-device arguments only if that capability is unavailable; the JSON explicitly lists untested scopes. For two ranks sharing one physical GPU use `--mpi-device 0`; this does not prove distinct-GPU MPI scaling. The runner requires native numerical tests and actual per-method/per-rank certification, physical GPU diagnostics, multi-device partitions and cache hits where requested. Raw logs, exit codes, hashes and requested settings are retained. The runner is a qualification gate, not a performance benchmark, and no physical hardware result is asserted here.
