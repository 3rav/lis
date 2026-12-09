# Experimental research checkpoints v9-v15

Pinned base: 0c69609c829fa924585cc06177752c5f0a7d490f (PR #305). This is an isolated research branch. No existing LIS production source, API, defaults or upstream pull requests are changed. No private FEM inputs are included.

## Scope and evidence

- v9: residual-driven inverse-row pattern expansion with independent L/U policies and bounded row cap/work. A row can reach its cap before satisfying the target; its defect is reported, not silently certified.
- v10: frozen-pattern numeric refresh. Exact canonical factor structure comparison and explicit inverse-row defect bound. Failure returns no result.
- v11: scaled FP32/FP16 storage reference, FP64 decode; no native GPU packed SpMV implementation yet. On two synthetic systems the three storage modes used identical iteration counts (22 and 17); all six physical residuals passed.
- v12: independent-row OpenCL numeric refresh kernel for an already selected pattern. C emulation, not real GPU execution. Host integration, prevalidation, memory bounds and complete status checking are mandatory before native use.
- v13: composition of the earlier v8 CPU ParILUT reference with adaptive ISAI. Four synthetic linear solves passed. Native factorization registration, GPU pattern creation and integration remain open.
- v14: CPU reference for projected right-preconditioned GMRES with a supplied recycling basis. Recompute A*U and QR after matrix changes. Reject rank-deficient or failed augmented trials and retry without recycling. Not a complete GPU FGCRO-DR solver; no speedup claimed.
- v15: row-major block sparse multiplication kernel, C emulation, generalized Ritz projection for frequency and positive buckling eigenvalues. Tests use full small subspaces, not a complete LOBPCG or shift-invert eigensolver.

The local suite executed 1,136 checks, 12 recorded linear solutions (all physical relative residuals <= 1e-8, max 8.482416130220999e-10), two additional rank-deficient recycle fallback solves, and six small full-subspace eigenvalue comparisons with relative pencil residual below 1e-12. The C emulation was compiled with GCC, UBSan, warnings-as-errors and contraction disabled. The two OpenCL kernels passed Clang syntax checking under OpenCL C 1.2, 2.0 and 3.0. No native LIS compilation, real GPU certification or end-to-end performance claim is made here.

## Reproduce

Python 3 with NumPy 2.3.5 and SciPy 1.17.0, GCC, Clang. Use a disposable Linux environment:
```sh
cd tools/opencl_experimental_v9_v15
for v in CL1.2 CL2.0 CL3.0; do clang -x cl -cl-std=$v -fsyntax-only experimental.cl || exit 1; done
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python test_research.py --out reproduced.json
```

The optional v13 composition uses the byte-identical v8 ParILUT reference now included in this directory:
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python test_research.py --v8 . --out reproduced-all.json
```
Original v8 ZIP SHA256 (provenance): 72f110d33cd88fc0f142ad390b8a0f0abbf556784f7c6f809bb9b3b981213402.
The recorded results.json includes this optional composition. The no-v8 run does not include those four checks/solves. Do not equate synthetic correctness with qualified OpenCL acceleration.

## Next qualification gate

First qualify the existing v8 experimental patch on the physical machine. Integrate and certify the newer stages incrementally, starting with bounded adaptive/frozen ISAI. Do not enable any new path by default or claim a performance benefit until a same-input, full-solver comparison passes independent residual certification. This environment has no OpenCL platform and cannot resolve github.com via Git; the GitHub connector can save and verify commits but cannot execute the physical GPU benchmarks.

## Additional standalone device primitives

`device_ops.cl` adds packed FP16/FP32 inverse SpMV (FP64 accumulation, portable binary16 decode), tiled four-column block SpMM, and three independent launches for recycling projection. `device_check.py` exercises these and the frozen-pattern refresh with a C emulation or explicit actual OpenCL device. The local C emulation passed 89 comparisons including binary16 subnormal/large-exponent cases. Maximum projection consistency error was 2.0095036745715333e-14. OpenCL C syntax checked at 1.2, 2.0 and 3.0. These are primitives, not native LIS integration. Local actual device enumeration returned -1001; no physical GPU result.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python device_check.py --out device-emulation.json
# Physical device, no CPU substitution:
python device_check.py --device 0 --out device-physical.json
# Explicitly labelled software runtime diagnostic (not a GPU pass):
python device_check.py --device 0 --allow-cpu --out device-software.json
```

The driver is an isolated synthetic test harness, not a general untrusted-input OpenCL API.

## Matched policy and reduced-subspace experiments

`compare_policies.py --out policy-results.json` reproduces the local CPU diagnostics, using the same L/U caps (12/24) and RHS in each pair. A target-driven pattern uses 52.4–80.3% fewer stored inverse entries than the same greedy method with target zero, at the expense of more GMRES iterations in all four matrices. Frozen-pattern refresh of synthetically perturbed factors (unchanged structure, original A for final solve) uses 54.2–84.0% fewer counted coefficient visits than rebuilding. All eight policy and four frozen-refresh solves passed physical residual certification; the scaled factor can still exceed the target row defect at its cap. Stored payload (CSR pointers, indices, values and optional row exponents) is reported separately from RAM/VRAM.

Recycling with a two-vector solution basis after A+0.01I improved iteration count in only one of eight matched comparisons, tied two, and worsened five. It must not be automatically enabled on this evidence. The reduced-subspace inverse iteration recovered three lowest positive eigenvalues for each of two synthetic 64-row pencils in an eight-dimensional subspace: frequency 22 iterations (max original-pencil residual 4.461174082823349e-9); signed buckling 44 iterations (9.91493425140461e-9). One-step budget tests rejected both. This is a small CPU reference using sparse LU for inverse action and dense metric validation, not native LOBPCG or a GPU eigensolver.

The experimental CI workflow is restricted to this branch, uses PoCL explicitly for CPU runtime diagnostics, and never counts those as physical GPU qualification.

## Persistent ISAI operator and complete solves

`solve_device.py` combines the existing kernels into A*M_U*M_L, using host SciPy right-preconditioned GMRES and independent FP64 physical residual. A and both inverses are allocated once per matrix/precision and reused for three RHS (two independent random vectors and a sign reversal). FP64/FP32/FP16 refer to inverse storage; the matrix, vector arithmetic and accumulation are FP64. No silent CPU fallback. A deliberate single-iteration exhaustion must be rejected. Local C emulation passed 27 complete solves and 27 extra checks; maximum relative residual 8.316980778392402e-10. This is not a resident Krylov solver or native LIS integration. The OpenCL test additionally verifies application-level transfer accounting and resource-stack cleanup. Timings are diagnostics only.

```sh
python solve_device.py --out solve-emulation.json
python solve_device.py --device 0 --out solve-physical.json
python solve_device.py --device 0 --allow-cpu --out solve-software.json
```

## Native resident FP64 ISAI integration (experimental)

This branch adds a separate opt-in native path, `LIS_OPENCL_ILU_NATIVE_ISAI=1`, for serial real FP64 FGMRES+ILUT, adaptive policy off, command buffers off and unpacked native factors. It is not the v8 ranked/cache builder. It uses residual-driven restricted row solves, independent L/U caps (12/24 by default), a common target row defect percentage (20), per-factor bounded work and a 256 MiB extra payload ceiling. The selected path does not allocate exact triangular schedules or exact factor buffers. It retains native ILUT permutations/scaling, and reuses the existing FP64 CSR scalar kernel and resident FGMRES physical residual certification. The inverse is solve-scoped; no cache or mixed storage in this path yet.

The separate branch-scoped native workflow builds LIS with the existing test-only CPU device selection, runs the unchanged default resident regression, then 12 independent physical residual/certification checks with and without native permutations/scaling and 12 invalid-policy CPU fallback checks. PoCL is explicitly software OpenCL, not physical GPU qualification. See actual CI outcome before relying on this path.

### First native qualification result

The native integration commit 683b730baba4805468bb0b9705a970e747f027f1 built successfully in [CI run 48257800456](https://github.com/3rav/lis/actions/runs/48257800456). Existing resident defaults: 23/23 certified. Native adaptive ISAI: 12/12 certified on PoCL CPU, maximum independent relative residual 8.568812161623727e-9, 169 preconditioner applications and 338 SpMV launches; no exact factor uploads. Invalid L cap 65: 12/12 correct native CPU fallback solutions, zero resident certifications. The small synthetic examples required 13–15 ISAI iterations versus four native CPU exact ILUT iterations. No runtime speedup or physical GPU qualification is inferred. Parsed evidence: `doc/opencl-experimental-native-isai-ci.json`.

`test_native_rows.py` extracts and compiles the actual C row-builder section with GCC/UBSan and checks restricted dense reference solves, duplicates/unsorted indices, cap and target, bad inputs and reduced-work-budget rejection. Local result: 2,160 restricted row comparisons, 2,160 target/cap checks, 70 full-inverse checks, eight invalid-input, eight parser and one work-budget check. Maximum absolute error 1.1102230246251565e-16. Source-section digest is included in `native-rows-local.json`. This is a standalone host arithmetic regression, separate from the native PoCL solver qualification.

### Native vector and packed inverse storage

Experimental opt-in settings: `LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=fp64|fp32|fp16` (default fp64), `LIS_OPENCL_ILU_NATIVE_ISAI_LANES=1|2|4|8|16|32|64` (default 1). Default fp64/1 retains scalar CSR. Other combinations use a dedicated optional vector kernel with FP64 accumulation, independent from A SpMV geometry. Per-row powers of two scale compact coefficients; existing integer IEEE decoders avoid requiring native half arithmetic. Nonfinite decoded values or zero packed diagonal reject the setup. All requested lane geometries must fit kernel/device limits; no implicit change of format or lane count. Extra payload bounded as before, with scale storage included. The native CI tests all nine combinations of fp64/fp32/fp16 and 1/4/16 lanes, plus invalid policy fallback. This is separate from changing the precision of FGMRES or the native ILUT factors. No GPU timing claim.

Native packed/vector integration passed [CI run 48260165882](https://github.com/3rav/lis/actions/runs/48260165882) at 6762347c866060d3baabdf78a47ec36e31a17e33: 23/23 existing resident cases, 12 baseline ISAI plus 108 format/lane combinations, all certified; 36 invalid-policy CPU fallbacks. Each of the nine combinations has 169 total iterations across its 12 cases (13–15 per solve). Maximum independent residual 8.577550901586188e-9. Total 1690 applications, 3380 inverse SpMV launches. Actual inverse CSR payload including exponent buffers reduced 26.28–26.95% for FP32 and 41.52–42.33% for FP16 relative to scalar FP64 in the four small matrices. Full parsed results: `doc/opencl-experimental-native-isai-packed-ci.json`. This is PoCL CPU execution, not a physical GPU performance qualification.

The independent packing regression `test_native_pack.py` extracts and compiles the actual host helpers with GCC/UBSan. Local mirrored-helper checks: 162,882 binary16 encodings including adjacent rounding boundaries, 400 packed array/exponent comparisons over wide row scales, 12 invalid payload/diagonal cases. Exact bit agreement with NumPy. The actual-source CI check is added separately.
