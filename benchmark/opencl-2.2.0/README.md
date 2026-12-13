# LIS 2.2.0 OpenCL benchmarks — 2026-12-13

Exact release: `1a100e3ec70c2f1c143352891cd0c2905cfd2159`.

These archives contain test harnesses, logs, CSV results and reproduction notes. No private input matrices or RHS files are included. Software OpenCL (PoCL 6.0 on CPU), not physical GPU qualification. Real CalculiX contact case: 60,265 equations; 3,621,407 CSR entries. Timings are individual observations, not statistically controlled hardware comparisons.

- [Initial benchmark](LIS_2.2.0_OpenCL_benchmark.zip): 49 files; SHA-256 `b07c6a543f241f36035fb49fcd145fdd1bb5f061de1a67ef108e3be47e14ad7a`.
- [Follow-up benchmark](LIS_2.2.0_OpenCL_followup.zip): 11 files; SHA-256 `3c1529669aab8ed0ff66c995d4835ddf9b04eaa1b0d7ce1184db30c45657378a`.

Observed FP64 ILU batching reduced kernel launches from 974,882 to 15,249 and PoCL solve time from 15.52 s to 7.61 s, with the same 17 iterations and relative residual ~3.22e-9. Follow-up context caching reduced FP64 time from 7.18 s to 5.55 s; mixed precision from 9.93 s to 7.57 s. CPU fallback correctly rejected insufficiently accurate FP32 trials.

Public software validation: https://github.com/3rav/lis/actions/runs/49112871243

Private inputs are deliberately not published; reproducing the real-data cases requires local access to them. Some scripts use paths from the original test environment and require adaptation.
