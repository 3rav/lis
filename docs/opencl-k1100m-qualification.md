# OpenCL GPU qualification and continuation checkpoint — 2026-12-09

## Resume here (read this first)

**Physical GPU qualification CLOSED for the current scope.** The final explicit FP32 tune-cache mutation regression passed on Quadro K1100M with all cache flags enabled. No further workstation tests required in this phase; matched untuned multi-threaded benchmarks and real FEA performance studies are optional future work. See the final section.

This is the consolidated checkpoint of the PR306–313 review, integration and physical Windows GPU qualification. Continue on **opencl-upstream-pr306-313-integration** in fork **3rav/lis**. Do not merge to master/develop or change default solver/backend policy without explicit approval. The latest code revision with a successful physical mixed-precision tune-cache benchmark is **b35ff258ab4ec55cbc206ca96f0f7266137db654** (new binary SHA256 below); the preceding full qualification used 4353555f590e70fecf956a3e34fa02415dc7ccf5. This report is documentation only.

**Next action:** investigate the FEA mass-dominated AMG CI failures. Tuned results are now recorded below: 42/42 GPU runs certified, but the tuned bundle was slower than the previous untuned one-thread experiment. Do not equate PoCL success with physical GPU success or assume FP32 tolerance equals FP64.

## Provenance and environment

- Physical GPU: NVIDIA Quadro K1100M, driver 426.78, OpenCL API 1.2, kernel compiler CL1.2, real FP64 support. Second GPU: Intel HD Graphics 4600, driver 20.19.15.5058, verified FP32 two-device test. FP64 second compatible device absent in the reported test.
- Windows 11 build 22631, MSYS2 UCRT64 / MinGW, Python 3.14.10 (MINGW GCC UCRT 16.2.0). Static LIS build, OpenMP enabled; benchmarks below use OMP_NUM_THREADS=1 unless stated otherwise.
- Integration commit fa7164db6844b3bb3d256b9b09b3ec91695236ae (eight review branches, 31 files, ten CI workflows passed). Follow-up code checkpoint e2f62e6811f41fe5f8e68a336710d2f2766d2b21 (12 more commits, further regression and safety tests).
- Original benchmark binary SHA256: 10ed5807f3c079a9426a0d31d3dbcc27a14ad0655c49c141e02ad15f368c5617. After FSAI fix: aa43e14323bae88963b4d44ab9f452eae13aee3958f4130330b96a80d2367c45.
- Poisson128 original SHA256: 0abe0350cfbba4ad8afdd5a8328b30d8a47b32f6af6db3dc3d6744923ea4d491; sorted: 3d06c8fe94911e59844649bd5f853473762a32b215ee8ea075b41e7ab6122398.
- Poisson256 sorted SHA256: a1fe2864b383ecc7e33740b5145c463c87ebc612f48606b5414a0e2c902763dd; Poisson1024 sorted: 32af57616d8e49b8d1417fae31802997deb482b90c501ccd2793065276db54cd.
- Source evidence: user-provided terminal output and gpu-summary.txt, benchmark-summary.txt, gpu-diagnostics.txt, fsai-sorted-summary.txt, FSAI rebuild/test terminal output, reuse-summary.txt, scaling-summary.txt. This checkpoint preserves aggregate results and key diagnostic counters, not a byte-for-byte archive of raw logs or private workstation paths. Original raw logs, samples.csv and JSON summaries remain on the test workstation. No independent rerun on another physical GPU.

## Review and integration history

PR numbers refer to the reviewed upstream changes, not necessarily PR objects in this fork. All eight feature branches had their own CI passes before integration. 27 fixes on feature branches; 12 follow-ups on integration; one further FSAI fix on integration (40 fix commits total, plus integration commit). Original feature branches were not modified by the integration follow-ups.

| Review | Feature branch (upstream/) | Last original branch head | Status / remaining |
|---|---|---|---|
| 306 | fea-dynamic-contrast-profiles | 1ad8b06ff5fafe494ef591d5d5bf4f923a5203a2 | Docs and alias cleanup; stronger 2D contrast fixture passed; mass AMG tests still fail. |
| 307 | sell-fp64-opt-in | b8f47d7a43f1ff9fb179e3dd58a8e81b898f11f6 | Distribution check, invalid env diagnostics, device tests; SELL physical PASS, no speed benefit on regular Poisson. |
| 308 | opencl-block-spmm-opt-in | 8ccbaca1a58bd883ad5ba839654ca048b36aa189 | Sentinel rollback, alias/NaN/Inf/width/memory rejection, public GPU path; throughput benchmark pending. |
| 309 | opencl-native-tns-opt-in | 4f6f521d487bd51eed174b23b3e2dbb1e1cbc9e2 | Eligibility, partial allocation cleanup/retry, exact degree CI; physical TNS PASS. |
| 310 | opencl-native-isai-fp64 | b5db95c6e00d32b6f6f940684f698d220942c949 | Guards, cleanup/retry, exact verbose CI; physical ISAI PASS. |
| 311 | opencl-native-fsai-fp64 | 978528ea310c4b47cad6d80d3f3511218bf26dc3 | Work/space bounds, negative tests; unsorted CSR defect found and fixed on integration. |
| 312 | opencl-native-recycle-fp64 | 3f25144bbf9438da0ff69365b5af54096fb643fc | 1 GiB conservative device workspace admission, detached candidate admission, grow/shrink/rollback regression, physical recycle PASS; larger/rank/pencil cases and leak validation pending. |
| 313 | opencl-weighted-fp64-partition | 1187d9396245d56fa75486144f40f742e2c0287a | Mock weight and empty-slice recovery; actual FP64 multi-GPU remains unqualified. |

Combined code enforces mutually exclusive native TNS/ISAI/FSAI policy for eligible FGMRES, tests incompatible command/adaptive modes and CPU fallback. ASan/UBSan tests run on CI with detect_leaks=0, so no leak-free claim. All experimental features remain opt-in. The initial mistaken manual root Makefile.in depcomp addition was reverted; source archive explicitly verifies config/depcomp. No master/develop merge.

## Physical functional tests (e2f62e6)

Environment:
```bash
export OMP_NUM_THREADS=1 LIS_OPENCL=1 LIS_OPENCL_DEVICE=0
export LIS_OPENCL_VERBOSE=1 LIS_OPENCL_MIN_VERSION=auto
export LIS_OPENCL_CG=1 LIS_OPENCL_BICGSTAB=1 LIS_OPENCL_GMRES=1
set -o pipefail
./test/test_opencl_csr.exe 2>&1 | tee gpu-csr.log
./test/test_opencl_cg.exe --require-resident 2>&1 | tee gpu-solvers.log
```

Baseline resident FP64: 20/20 (CG 2, BiCGSTAB 6, GMRES 6, FGMRES 6). No fallback among those certified cases. CSR, DOT/NRM2, fused operations, ILU FP64/packed FP32, MFAMG primitives, CGS2, SELL refresh and structural rebuild, injected event rollback, irregular CSR and dynamic recycle grow/shrink/reject/recover passed. Command buffer and subgroup paths skipped as unavailable; portable alternatives verified. FP64 multi-device skipped.

| Feature | Observed result |
|---|---|
| SELL | 2 resident certifications; launches 13/14, builds=1, fallback=0, C=32 sigma=256 slots=384 |
| Block SpMM | widths 2/3/5/8/32, empty rows and rollback PASS; public path completed rows=7 rhs=5 tile=4, alias CPU fallback PASS |
| TNS | degrees 0,2,4,8,16: 6 positive certifications each (30/30), 2 expected negative cases each; unit allocation retry PASS |
| ISAI | 12/12 certified on 64/100 rows, scaled and unscaled, 3 RHS; 13–15 iterations, max residual 8.57e-9 |
| FSAI | cap 1/3/8: 2 positive certifications each (6/6), 2 expected negatives each; iterations 14/15, 7/8, 7/8 (24/64 rows) |
| GCRO-DR | 4 resident certifications |
| FGCRO-DR | 6 resident certifications; all 4 GCRO/FGCRO identity/Jacobi sequences PASS |
| FP32 and mixed | primitive, reductions, mixed corrections, FP64 certification, triangular/MFAMG, packed FP16 and actual NVIDIA+Intel FP32 partition PASS |

80 positive resident solver certifications in this functional summary (20 baseline + 2 SELL + 30 TNS + 12 ISAI + 6 FSAI + 10 recycle); 16 expected TNS/FSAI negative certifications, not solver failures. FP32 primitive tests and SpMM not included in the 80.

```bash
LIS_OPENCL_SPMV=sell LIS_OPENCL_ADAPTIVE=0 ./test/test_opencl_cg.exe --sell --require-resident
./test/test_opencl_csr.exe --spmm-only
LIS_OPENCL_BLOCK_SPMM=1 ./test/test_opencl_cg.exe --block-spmm
./test/test_opencl_csr.exe --tns-only
for degree in 0 2 4 8 16; do
  LIS_OPENCL_ADAPTIVE=0 LIS_OPENCL_ILU_TNS_DEGREE=$degree ./test/test_opencl_cg.exe --tns --require-resident
done
LIS_OPENCL_ADAPTIVE=0 LIS_OPENCL_ILU_NATIVE_ISAI=1 ./test/test_opencl_cg.exe --isai --require-resident
./test/test_opencl_csr.exe --fsai-only
for cap in 1 3 8; do
  LIS_OPENCL_ADAPTIVE=0 LIS_OPENCL_FSAI_CAP=$cap ./test/test_opencl_cg.exe --fsai --require-resident
done
LIS_OPENCL_RECYCLE=1 ./test/test_opencl_cg.exe --recycle --require-resident
./test/test_opencl_fp32.exe --require-device
```

## Initial benchmark: shifted 2D Poisson, 16,384 rows / 81,408 NNZ

Matrix is the 5-point stencil with diagonal 4.1 and off-diagonal -1, known x=ones, b=A*x, tolerance 1e-8, FP64, three separate-process repeats, one CPU thread, adaptive=0. Median wall_s in milliseconds. Speedup = CPU/GPU (greater than one favors GPU). Certified execution required; fallback is not GPU performance.

| Case | CPU ms | GPU ms | CPU/GPU |
|---|---:|---:|---:|
| CG CSR | 23 | 188 | 0.1223 |
| CG SELL | 24 | 212 | 0.1132 |
| FGMRES Jacobi | 120 | 453 | 0.2649 |
| FGMRES ILUT exact | 31 | 493 | 0.0629 |
| TNS 0 | 33 | 489 | 0.0675 |
| TNS 2 | 29 | 276 | 0.1051 |
| TNS 4 | 29 | 232 | 0.1250 |
| TNS 8 | 29 | 217 | 0.1336 |
| TNS 16 | 30 | 233 | 0.1288 |
| ISAI | 29 | 313 | 0.0927 |
| FSAI 1/3/8 (original unsorted input) | ~115–117 | INVALID | none |

| Preconditioner | Iterations | Preconditioner kernel launches | Independent residual |
|---|---:|---:|---:|
| ILUT exact | 13 | 13208 (508 L + 508 U levels) | 2.9544863e-9 |
| TNS 8 | 14 | 252 | 4.5442639e-9 |
| ISAI | 33 | 66 | 6.1177575e-9 |

TNS8: 2.27x faster than GPU exact ILUT, 52.4x fewer preconditioner launches. ISAI 1.58x faster than GPU exact ILUT. No CPU speedup on this size. SELL slower on regular stencil; test irregular real matrices later.

## FSAI defect, diagnosis and fix

All 9 original benchmark FSAI requests (cap=1,3,8, three each) rejected at setup, then CPU fallback correctly solved in 85 iterations, residual 8.904533028e-9. Root cause: Matrix Market import preserves row entry order; original generator writes diagonal first, violating strict canonical CSR. Sorting the input file alone made all 9 certified GPU runs pass with unchanged binary.

| Sorted input, old binary | CPU Jacobi ms | GPU FSAI ms | Iterations | G nnz | FSAI launches |
|---|---:|---:|---:|---:|---:|
| cap=1 | 117 | 554 | 85 | 16384 | 170 |
| cap=3 | 117 | 323 | 44 | 48896 | 88 |
| cap=8 | 119 | 319 | 44 | 48896 | 88 |

Fix commit **4353555f590e70fecf956a3e34fa02415dc7ccf5**: private heapsort of index/value arrays only if row disorder is detected; input validation, strict duplicate rejection, exact symmetry and local SPD checks remain. Same 256 MiB / 200M operation budgets include private copies and sort work; authoritative CSR untouched. Diagnostics sorted_copy=0/1 and rejection reason. Files: src/matvec/lis_opencl_ilu.h, test/test_opencl_csr.c, OPENCL.md.

Physical verification on new binary: MinGW recompile PASS; unit test confirms sorted_copy=1, unchanged input, duplicate/asymmetry/local-SPD rejection, allocation failure and retry. Original unsorted Poisson128 FSAI cap=3 now 3/3 accepted, CPU median 122 ms, GPU 356 ms, speedup 0.3426966, errors empty. Compared to old sorted 323 ms, cannot attribute entire 33 ms difference to sorting (different runs and binary). Final large-case iteration count not included in submitted post-fix summary; do not claim it was measured as 44 without raw samples.

## Context and resource reuse — Poisson128, fixed binary

CG/Jacobi, 7 solves per process (one cold + six warm), one CPU thread. Warm median wall times in ms. CPU uses native CPU reference solver at the requested tolerance, not necessarily single-precision CPU arithmetic.

| Precision | Tol | CPU warm | GPU cold cache-on | GPU warm cache-off | GPU warm cache-on | Cache gain | CPU/GPU warm | Iter GPU | Residual GPU |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| FP64 | 1e-8 | 26.5 | 199 | 132.5 | 77.5 | 1.710 | 0.342 | 83 | 9.53358e-9 |
| FP32 | 1e-5 | 21 | 230 | 112.5 | 46.5 | 2.419 | 0.452 | 56 | 4.86673e-6 |
| Mixed | 1e-8 | 26.5 | 195 | 137 | 71.5 | 1.916 | 0.371 | 85 | 7.45819e-9 |

42/42 GPU solves certified, errors empty. 6/6 context hits for each precision. FP32/mixed each 6 solves with zero CSR uploads and zero work allocations. FP64 zero such solves; context reuse alone works. Distinguish reuse from numerical factor/recycle caches. Cold samples in different processes may include driver/compiler warmup noise.

## Scaling — fixed binary, CG/Jacobi, 5 solves per process

Source: scaling-summary.txt, nine cases, each five CPU + five GPU cache-off + five GPU cache-on. All nine errors arrays empty: 90 GPU and 45 CPU valid runs. Warm median excludes first solve; one CPU thread; no tune. Time in seconds. FP32 tolerance 1e-5, FP64/mixed 1e-8. Cache-off and cache-on timings are separate processes.

| Grid | N | Precision | CPU cold | CPU warm | GPU cold cache-off | GPU warm cache-off | GPU cold cache-on | GPU warm cache-on | CPU/GPU warm | CPU/GPU cold |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 65536 | FP32 | .051 | .0505 | .223 | .1615 | .204 | .084 | .60119 | .25000 |
| 256 | 65536 | FP64 | .072 | .075 | .664 | .207 | .249 | .140 | .53571 | .28916 |
| 256 | 65536 | mixed | .065 | .070 | .264 | .1805 | .233 | .115 | .60870 | .27897 |
| 512 | 262144 | FP32 | .189 | .188 | .416 | .277 | .338 | .205 | .91707 | .55917 |
| 512 | 262144 | FP64 | .291 | .299 | .615 | .467 | .559 | .407 | .73464 | .52057 |
| 512 | 262144 | mixed | .295 | .305 | .541 | .382 | .435 | .304 | 1.00329 | .67816 |
| 1024 | 1048576 | FP32 | .847 | .8505 | 1.250 | .7925 | .914 | .6945 | 1.22462 | .92670 |
| 1024 | 1048576 | FP64 | 1.395 | 1.3845 | 1.945 | 1.503 | 1.632 | 1.4235 | .97260 | .85478 |
| 1024 | 1048576 | mixed | 1.348 | 1.319 | 1.615 | 1.155 | 1.257 | 1.0465 | 1.26039 | 1.07239 |

NNZ: 326656 / 1308672 / 5238784 respectively. For 1024, iterations GPU/CPU: FP32 54/51, FP64 82/82, mixed 83/82. Independent residuals GPU: 5.27740195679215e-6, 9.676083288101e-9, 8.788844001082e-9 respectively. Four context hits for cached cases; FP32/mixed four zero-upload and zero-work-allocation solves; FP64 none.

Key result: mixed at 1,048,576 rows has 1.260x warm and 1.072x cold CPU-to-GPU speedup, 26.5% shorter GPU warm time than FP64 GPU at equal tolerance. FP32 warm speedup 1.225x, but lower accuracy. Mixed at 262k is essentially parity, not a significant win (0.3%). These are shifted synthetic SPD matrices with x=ones, not representative proof for all FEA matrices, other RHS, heterogeneous devices, or multi-threaded CPUs. Do not hard-code a universal 262k threshold.

## Reproduce / resume on MSYS2 UCRT64

Existing checkout: pull only when ready; the checkpoint is docs-only. If using a fresh checkout, use the actual project configure options in OPENCL.md / configure-opencl.sh; do not use test-only PoCL device macros for physical GPU. Current checkout built successfully with:
```bash
git pull --ff-only origin opencl-upstream-pr306-313-integration
git rev-parse HEAD
make -C src -j4
rm -f test/test_opencl_csr.exe test/bench_opencl_native.exe
make -C test -j4 test_opencl_csr.exe bench_opencl_native.exe
export OMP_NUM_THREADS=1 LIS_OPENCL=1 LIS_OPENCL_DEVICE=0
export LIS_OPENCL_VERBOSE=1 LIS_OPENCL_MIN_VERSION=auto
export LIS_OPENCL_CG=1 LIS_OPENCL_BICGSTAB=1 LIS_OPENCL_GMRES=1
```

Generate canonical sorted matrices (existing Poisson128 original is unsorted; use that original for FSAI regression):
```bash
python - <<'PY'
for m in (128, 256, 512, 1024):
    n = m*m
    nnz = n + 4*m*(m-1)
    with open(f"poisson{m}-canonical.mtx", "w") as f:
        f.write("%%MatrixMarket matrix coordinate real general\n")
        f.write(f"{n} {n} {nnz}\n")
        for i in range(n):
            entries = [(i, 4.1)]
            if i%m: entries.append((i-1, -1))
            if i%m<m-1: entries.append((i+1, -1))
            if i>=m: entries.append((i-m, -1))
            if i<n-m: entries.append((i+m, -1))
            for j,v in sorted(entries):
                f.write(f"{i+1} {j+1} {v}\n")
    print(m,n,nnz)
PY
```
For historical naming, the sorted 256/512/1024 files are poisson256.mtx, poisson512.mtx, poisson1024.mtx. Keep original poisson128.mtx. Check hashes before comparing.

Example original benchmark and FSAI regression:
```bash
LIS_OPENCL_ADAPTIVE=0 LIS_OPENCL_ILU_TNS_DEGREE=8 \
python tools/benchmark_opencl.py ./test/bench_opencl_native.exe poisson128.mtx known \
  --solver fgmres --precon ilut --precision fp64 --tol 1e-8 --require-gpu \
  --repeats 3 --threads 1 --out "tns8-$(date +%Y%m%d-%H%M%S)"
./test/test_opencl_csr.exe --fsai-only
LIS_OPENCL_ADAPTIVE=0 LIS_OPENCL_FSAI_CAP=3 \
python tools/benchmark_opencl.py ./test/bench_opencl_native.exe poisson128.mtx known \
  --solver fgmres --precon jacobi --precision fp64 --tol 1e-8 --require-gpu \
  --repeats 3 --threads 1 --out "fsai-fixed-$(date +%Y%m%d-%H%M%S)"
```

**Completed tuned benchmark (historical reproduction command):**
```bash
RUN=tuning-k1100-$(date +%Y%m%d-%H%M%S)
for threads in 1 2 4; do
  python tools/benchmark_opencl_reuse.py ./test/bench_opencl_native.exe poisson1024.mtx \
    --solver cg --precon jacobi --precision mixed --tol 1e-8 \
    --repeats 7 --threads "$threads" --compare-cpu --tune \
    --out "$RUN/mixed-tuned-$threads"
done
find "$RUN" -name summary.json -print -exec cat {} \; > tuning-summary.txt
git rev-parse HEAD >> tuning-summary.txt
```
For fair tuning isolation, also run the same 1/2/4-thread grid without --tune with the same repeat count (new output directories). Record CPU model, physical cores, power/thermal conditions if possible. Save raw JSON, logs and samples; inspect actual selected SpMV mode and certification. Do not treat 1/2/4 threads as GPU-only changes; host work may vary too.

## Open issues / priority queue

1. **FEA quickstart CI failure:** at 4353555, run [48374009202](https://github.com/3rav/lis/actions/runs/48374009202), serial job 148553687251, step Full generic FEA profile regression. test_mass_dominated_contract fails for spd-amg and sequence-amg (2304x2304, 6816 NNZ, exit 1 != 0); test_contrast_2d_contract passes. Investigate actual benchmark error, do not delete assertions or silently narrow the test. Independent of GPU FSAI.
2. Tuning-summary.txt received and summarized below. Collect a paired no-tune reference with the same repeat count and 1/2/4 threads; inspect raw GPU logs for actual FP32 SpMV mode and isolate tuning from fused SpMV. Determine whether performance crossover is still present.
3. FP64 CSR/work-buffer reuse: confirm profile counters and ownership, invalidation, structure/value mutation, per-solve lifetime and bounded memory before implementation. Use existing FP32 cache designs as reference, not blindly copy. Preserve CPU fallback and physical residual certification.
4. Mixed/FP32: profile transfers, reductions, host synchronization; compare NVIDIA vs Intel separately and FP32/mixed multi-device weight policies with actual certification. No FP64 multi-device claim.
5. Real FEA matrices (irregular rows, contrast, elasticity, transient sequences), distinct RHS and values, total/setup/application/iteration time, independent residual, peak memory. TNS degree sweep, ISAI caps, FSAI caps, SELL and block SpMM throughput. Consider automatic policy only after evidence on multiple sizes/devices; keep existing defaults.
6. Recycle robustness: larger/rank-deficient/pencil boundary and restart limits, rollback/recovery, CPU/GPU metadata consistency, leak checking (ASan CI leak detection currently disabled), no universal VRAM proof from estimate.

## CI checkpoint (checked 2026-12-09, exact code commit 4353555)

| Workflow | Status at checkpoint | Run |
|---|---|---:|
| OpenCL native validation | success | 48374009169 |
| OpenCL FP32 foundation | success | 48374009116 |
| OpenCL Autotools and source archive | success | 48374009387 |
| FEA source distribution | success | 48374009093 |
| Advanced FEA workflows P1 | success | 48374009125 |
| Advanced FEA multiphysics | success | 48374009009 |
| FEA arc-length continuation | success | 48374008981 |
| FEA quickstart | failure (AMG cases above) | 48374009202 |
| LIS extended regressions | in progress when checked | 48374009107 |

[Integration Actions](https://github.com/3rav/lis/actions?query=branch%3Aopencl-upstream-pr306-313-integration). Recheck run state when resuming; documentation commit is not a new qualified binary. Keep this checkpoint updated after each significant benchmark/fix.

## Tuning and threaded CPU — received 2026-12-09

Source: tuning-summary.txt / tuning-summary(1).txt, run tuning-k1100-20261209-193643. Same qualified binary SHA256 aa43e14323bae88963b4d44ab9f452eae13aee3958f4130330b96a80d2367c45 and Poisson1024 SHA256 32af57616d8e49b8d1417fae31802997deb482b90c501ccd2793065276db54cd. CG/Jacobi, mixed precision, tolerance 1e-8, seven solves per case (one cold + six warm), 1/2/4 threads. All 42 GPU and 21 CPU runs valid, all errors arrays empty. GPU 83 iterations, independent residual approximately 8.788844001e-9; CPU 82 iterations. All times seconds.

| Threads | CPU cold | CPU warm | GPU cold cache-off | GPU warm cache-off | GPU cold cache-on | GPU warm cache-on | Cache gain | CPU/GPU warm | CPU/GPU cold |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.451 | 1.501 | 2.065 | 1.5905 | 1.702 | 1.4795 | 1.0750 | 1.01453 | 0.85253 |
| 2 | 1.181 | 1.314 | 2.045 | 1.5790 | 1.682 | 1.4695 | 1.0745 | 0.89418 | 0.70214 |
| 4 | 1.162 | 1.2045 | 2.065 | 1.5840 | 1.704 | 1.4890 | 1.0638 | 0.80893 | 0.68192 |

Each cache-on case had 6 context hits, 6 zero-CSR-upload solves, 6 zero-work-allocation solves; reported tune_hits=0 for all 18 warm solves. Prior untuned one-thread mixed result: CPU 1.319 s warm, GPU 1.0465 s warm, 1.26039x CPU/GPU. New one-thread tuned GPU is 41.4% slower than that earlier GPU measurement; CPU baseline also changed, so this is not a controlled tuning-only comparison. Current tuned GPU is essentially tied with one CPU thread and slower than 2/4 threads. Do not infer the untuned GPU would necessarily lose to 4 CPU threads.

Source inspection: tools/benchmark_opencl_reuse.py sets LIS_OPENCL_CG_SPMV_TUNE=1, LIS_OPENCL_FP32_SPMV=tune and defaults LIS_OPENCL_CG_FUSED_SPMV=1 when --tune is passed. It counts tune_hits only from the string "CG SpMV tune reused selected=" (FP64-oriented diagnostic). Thus zero is not proof of FP32/mixed tuning-cache failure; actual selected mode and cache behavior require raw logs. The tuned bundle (including fused option) was slower; no attribution to a single kernel yet. Keep untuned defaults unchanged.

### Next measurements (no rebuild)

```bash
RUN=untuned-k1100-$(date +%Y%m%d-%H%M%S)
unset LIS_OPENCL_CG_FUSED_SPMV
for threads in 1 2 4; do
    python tools/benchmark_opencl_reuse.py \
      ./test/bench_opencl_native.exe poisson1024.mtx \
      --solver cg --precon jacobi --precision mixed --tol 1e-8 \
      --repeats 7 --threads "$threads" --compare-cpu \
      --out "$RUN/mixed-untuned-$threads"
done
find "$RUN" -name summary.json -print -exec cat {} \; > untuned-summary.txt
# Preserve the actual stderr diagnostics; summaries alone cannot identify mode.
for name in mixed-tuned-1 mixed-tuned-2 mixed-tuned-4; do
    for cache in cache-0 cache-1; do
        f="tuning-k1100-20261209-193643/$name/$cache.log"
        echo "===== $f ====="
        grep -Ei 'tune|spmv|cache|profile|fused|certif|device type' "$f"
    done
done > tuning-diagnostics.txt
```

Upload untuned-summary.txt and tuning-diagnostics.txt. Then use paired/interleaved repeat measurements and controlled env flags to isolate the tuning and fused settings; verify actual runtime mode before changing code. No new solver code change in this checkpoint.

## Raw tuning diagnostics and follow-up fix

Source: tuning-diagnostics.txt. 42 fresh FP32 autotunes, all 42 selected scalar, 42 resident mixed CG certifications (83 iterations); 18/18 warm context hits nevertheless retuned. Median of the logged three-launch timing batches: scalar 0.01657045 s, group 0.298934 s (18.04x). Code confirms each solve creates a fresh spmv_choice and the idle FP32 cache did not retain the measured choice. The three timed launches plus warmups explain a substantial part of the observed overhead; no claim that they explain every millisecond. New follow-up implementation stores only a measured choice with the exact retained CSR and existing device/program cache, invalidates on any upload/resize, checks group width on restore, respects LIS_OPENCL_TUNE_CACHE, updates benchmark diagnostic counting and extends idle-cache regression tests. No default policy change. This follow-up code is NOT yet physically qualified; 4353555 remains the last physically tested revision. Run `LIS_OPENCL_FP32_SPMV=tune ./test/test_opencl_fp32.exe --require-device` after rebuild, then repeat --tune benchmark. Expect one fresh tuning measurement and six reuse messages per cache-on seven-solve process, seven fresh measurements with cache disabled, independent residual certification. Also collect the outstanding untuned 1/2/4-thread baseline. CI pending on new code.

## FP32 tuning-cache follow-up — physical benchmark received 2026-12-09

Code revision b35ff258ab4ec55cbc206ca96f0f7266137db654, new benchmark binary SHA256 b5e1eafa5ef3ae396b0c42dd96b30b770c5ab0374e00fc1cfe2948f69cd1f2f9. Source: uploaded gpu-tune-fixed.log and summary.json. Same Poisson1024 SHA256 32af57616d8e49b8d1417fae31802997deb482b90c501ccd2793065276db54cd; mixed CG/Jacobi, tol 1e-8, OMP_NUM_THREADS=1, --tune, seven solves per process. All 14 GPU and 7 CPU samples valid, errors empty. GPU 83 iterations, independent residual 8.7888440010818067e-9; CPU 82 iterations, independent residual 9.6760827084313213e-9.

| Case | Cold s | Warm median s | Context hits | Tune hits | Zero CSR upload solves | Zero work allocation solves |
|---|---:|---:|---:|---:|---:|---:|
| GPU cache-off | 2.034 | 1.5685 | 0 | 0 | 0 | 0 |
| GPU cache-on | 1.690 | 1.040 | 6 | 6 | 6 | 6 |
| CPU | 1.282 | 1.2675 | 0 | 0 | 0 | 0 |

Warm cache gain 1.50817x; CPU/GPU warm speedup 1.21875x; cold speedup 0.75858x. Versus old tuned 1-thread GPU warm 1.4795 s: 29.7% shorter time, 1.423x faster. Prior untuned GPU 1.0465 s: effectively parity (0.6% difference, separate experiments). Cold tuning still incurs overhead, do not enable tuning by default. Six measured reuse hits directly establish that the cross-solve tuning cache works on physical GPU for unchanged CSR.

Physical standalone FP32 log has nine PASS lines (primitive/reduction, mixed transactional certification, MFAMG, two-device FP32, mutations/overflow); no FAIL line. However it does not contain either "PASS: FP32 tuning cache exact CSR reuse and value/index/row invalidation" or the existing "PASS: exclusive FP32 idle context and exact cross-solve CSR cache". Do not claim this dedicated regression ran. Check cache environment, build flags and executable provenance; explicitly set context/CSR/work/tune cache env flags, rebuild the test object if needed, require the marker. CI OpenCL FP32 foundation run 48378012130 succeeded (FP32, MPI FP32, FP64 regression jobs); OpenCL native 48378011953 succeeded; seven workflows green, FEA quickstart 48378011995 failed, extended regression 48378011961 still running when checked. The CI log has existing idle-context PASS markers but the new tuning-specific PASS marker was not found in inspected output. Add a dedicated CI invocation and require its marker if needed, including tune-cache disabled case.

Next physical commands:
```bash
export LIS_OPENCL_CONTEXT_CACHE=1 LIS_OPENCL_FP32_CSR_CACHE=1
export LIS_OPENCL_FP32_WORK_CACHE=1 LIS_OPENCL_TUNE_CACHE=1
set -o pipefail
LIS_OPENCL_FP32_SPMV=tune LIS_OPENCL_VERBOSE=1 \
  ./test/test_opencl_fp32.exe --require-device 2>&1 | tee gpu-tune-cache-regression.log
grep -F 'PASS: FP32 tuning cache exact CSR reuse and value/index/row invalidation' gpu-tune-cache-regression.log
```
If marker absent, inspect env and compile configuration before claiming mutation coverage. The matched untuned 1/2/4-thread baseline remains outstanding (see preceding commands). FEA/AMG CI failure is independent and remains priority. Documentation only in this checkpoint.

## Final physical regression — PASS (2026-12-09)

The user reran `test_opencl_fp32.exe --require-device` with LIS_OPENCL_CONTEXT_CACHE=1, LIS_OPENCL_FP32_CSR_CACHE=1, LIS_OPENCL_FP32_WORK_CACHE=1, LIS_OPENCL_TUNE_CACHE=1, LIS_OPENCL_FP32_SPMV=tune and verbose diagnostics. All 11 final PASS markers were present, including `PASS: FP32 tuning cache exact CSR reuse and value/index/row invalidation` and `PASS: exclusive FP32 idle context and exact cross-solve CSR cache`. Actual group choice was reused and retuning occurred after mutations; mixed certification, transactional rejection and actual NVIDIA+Intel FP32 partition passed. This closes the missing hardware regression from the preceding section. No FAIL marker in submitted log. Physical qualification for the present scope is complete; no further user-side tests required. Latest physically qualified code b35ff258ab4ec55cbc206ca96f0f7266137db654 (as previously reported; this final log does not independently print git SHA). Next development task: investigate FEA/AMG CI failure without requiring workstation benchmarks. Optional performance experiments and unavailable FP64 multi-device paths remain outside the completed qualification scope. Documentation-only update.

## FEA/AMG CI diagnosis and regression repair (after physical qualification)

Investigated FEA quickstart run 48374009202, serial job 148553687251: both mass-dominated AMG profiles fail at setup with LIS_ERR_NOT_IMPLEMENTED (API return 5), `MFAMG HIERARCHY STALLED: levels=2 terminal_n=2304 dense_limit=8 sparse_terminal=disabled`. The existing deliberate dense terminal guard prevents an oversized dense coarse factor. This is not a Krylov convergence failure and is unrelated to OpenCL. The previously added test incorrectly assumed every SPD operator coarsens. Updated `examples/fea_quickstart/test_profiles.py` to explicitly assert the disabled-policy rejection (exit 1 and diagnostic) and exercise the existing serial sparse-terminal opt-in with eight passes for both spd-amg and sequence-amg. Positive cases still require certified status, rank 1, relative residual <=1e-8 and forward error <1e-6 for every step. README explains policy and limitations. No solver code or default changed. New CI verification pending; do not mark fixed until both positive and negative contracts pass. If sparse-terminal sequence fails, investigate the actual new log rather than dropping the checks. Physical GPU qualification remains closed.

## Upstream PR readiness checkpoint — 2026-12-09

Priority explicitly set by project owner: bring our eight open upstream PRs 306–313 to Ready for review before new optimization work. PR314 (caioc2) is independent, experimental, paused; never merge it into the qualified branch or into these PRs. Experimental fork branch `experimental/pr314-ilutras-integration` at ed3b47b9e0599806068cea0b0aa18e2f93b741a3 is not production-qualified.

FEA/AMG regression repair at integration 7f3afc0a8effbc910801697b1a9a9d11e4044874 passed all five triggered workflows, including FEA quickstart 48379500583. Physical qualification remains closed.

Actual upstream repository: anishida/lis; all eight PRs authored by 3rav, head repository 3rav/lis, base develop at 71ed9ca337f4e50dd14cf43ab2862d53fa293df1. All open and mergeable at inspection. No submitted reviews or inline review threads returned by GitHub at inspection; earlier Claude review notes are separate. Targeted integration backports applied to original head branches (not a merge of the integration branch). Latest intended HEADs:

| PR | HEAD | Backport | Status at checkpoint |
|---|---|---|---|
| [306](https://github.com/anishida/lis/pull/306) | 90fe56975662771d600643749fafbdbe93754270 | Shared options, 2D contrast, mass AMG rejection and explicit sparse terminal | Ready already; both fork workflows PASS |
| [307](https://github.com/anishida/lis/pull/307) | b8f47d7a43f1ff9fb179e3dd58a8e81b898f11f6 | Existing SELL fixes unchanged | Draft; 3 fork workflows PASS |
| [308](https://github.com/anishida/lis/pull/308) | 4648b8cb9355d076ac62ba899c80d0355033c102 | Inf/payload limit rejection and retry | Draft; native workflow PASS |
| [309](https://github.com/anishida/lis/pull/309) | 2cfbb7801dd83cea0dc40c14e940bfc25b14b939 | Partial TNS cleanup and injection retry | Draft; native PASS, other workflows pending |
| [310](https://github.com/anishida/lis/pull/310) | 5a83f1947a3d113f15bd4035dc362fde3a3a9141 | ISAI cleanup and direct allocation retry regression | Draft; new CI pending |
| [311](https://github.com/anishida/lis/pull/311) | a8ce28444f53a3f47ae99dc8de037fbb6d9144ba | Private CSR sorting, duplicate rejection, bounded work, partial allocation retry | Draft; new CI pending |
| [312](https://github.com/anishida/lis/pull/312) | dfa57d3bc7feaceea0217919ad6f758b60a4e964 | Resize/rollback test, early detached candidate admission | Draft; new CI pending |
| [313](https://github.com/anishida/lis/pull/313) | 20eb01755f00630148e8b3f2ab86bdc0957afd7e | Auto metadata saturation/failure, empty slice retry | Draft; new CI pending |

Attempted upstream Ready transitions for 307 and 308 through the connected GitHub action; both returned UNKNOWN / Action failed, and subsequent upstream metadata still reported draft=true. Exact permission cause unconfirmed. Owner can use Ready for review on the actual upstream PR pages. Do not claim a status transition unless verified. 306 already ready. First 307 and 308, then 309/310/311/313/312 after exact latest-head CI checks; review residual limitations honestly. Do not require more local GPU tests for current scope. FP64 two-device physical qualification remains unavailable; no performance claim for it. No master/develop changes, no merge, no external review submission.

## Final Ready-for-review checkpoint — 2026-12-09

Verified directly against anishida/lis: all eight PRs #306–313 are open, draft=false, mergeable=true, with updated descriptions and the same HEADs listed in the preceding checkpoint. All 24 latest-head fork workflows completed successfully (306: 2, 307: 3, 308: 1, 309: 4, 310: 1, 311: 4, 312: 4, 313: 5). Optional offline SPIR-V jobs were skipped according to configuration. This is Ready for review, not maintainer approval or merge. Physical GPU qualification remains as documented, including the unavailable second FP64 device. No additional workstation testing needed for this scope. Next priority: address actual maintainer feedback and merge conflicts if they arise, preserve independent PR scope, avoid unrelated changes. PR314 remains paused on its separate experimental branch.
