# ViennaCL as a research reference for LIS/OpenCL

ViennaCL is an independent MIT-licensed C++ library with OpenCL, CUDA and OpenMP backends. It is an additional design and benchmark reference, not a dependency, and no ViennaCL source is copied into LIS. The existing public LIS API, C implementation and independent physical residual certification remain authoritative.

## Relevant ideas and how they differ from our implementation

| Reference | Direction in LIS |
| --- | --- |
| [Parallel ILU](https://viennacl.sourceforge.net/viennacl-benchmarks-ilu.html), Chow–Patel static-pattern fine-grained ILU/IC | Compare the existing experimental ParILUT/TNS/ISAI paths on identical sparse patterns. Study block-local or level-scheduled correction, not blind cap growth. The ViennaCL benchmark is Poisson/BiCGStab, not contact FGMRES. |
| [Algebraic multigrid](https://viennacl.sourceforge.net/viennacl-benchmarks-amg.html), aggregation and smoothed aggregation | Compare setup cost, level sizes, sparsity and certified time-to-solution of the existing MFAMG hierarchy and explicit mechanical modes. Do not equate scalar aggregation with multivector MFAMG. |
| [Pipelined iterative solvers](https://viennacl.sourceforge.net/viennacl-benchmarks-pipelined.html), [Rupp et al., arXiv:1410.4054](https://arxiv.org/abs/1410.4054) | Measure actual reduction reads and kernel launches; retain original FP64 residual checks. Existing paired reduction reduced reads but was slower in a PoCL study. A new pipelined FGMRES recurrence would require separate mathematical and numerical qualification. |
| [Mixed-precision CG implementation](https://github.com/viennacl/viennacl-dev/blob/dc552a8d4bba2bb028a346dc611deea0c67e3eed/viennacl/linalg/mixed_precision_cg.hpp) | ViennaCL uses low-precision inner CG steps and high-precision residual recomputation. Our first narrower experiment uses FP64 construction and arithmetic but stores only the approximate inverse factor values in scaled FP32. It is not a port of CG or an assumption of SPD for contact systems. |
| [ViennaCL project, TU Wien](https://www.iue.tuwien.ac.at/viennacl) and [SIAM paper, DOI 10.1137/15M1026419](https://doi.org/10.1137/15M1026419) | Use reproducible hardware/backend-specific comparisons and separate numerical correctness from physical GPU timing. |

## Mixed-storage experiment

Use explicit LIS_OPENCL_ISAI_LS=1 or 2, LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=fp32 and LIS_OPENCL_PRECISION=fp64. LS still builds FP64 coefficients and checks the native row defect before packing. The existing row-scaled FP32 representation rejects nonfinite reconstructed coefficients and zero diagonal entries. The kernel decodes and accumulates in FP64. GMRES/FGMRES vectors and original CSR certificate stay FP64. The first combinations under qualification are standalone residual correction with LS and fixed-weight MFAMG+ISAI LS; composite adaptive correction remains FP64. FP16/BF16 LS, cache and numeric refresh remain excluded. All defaults are unchanged.

Compare the same cap, factor pattern/work, restart, matrix, RHS, tolerance and basis. Record factor payload bytes including indices, row pointers and row scales; a 50% reduction in value width does not mean a 50% reduction in full storage or runtime. Record actual device trial acceptance separately from CPU fallback. New tests include independent host packing checks, rejected zero-diagonal cases, normal and sanitizer builds, successful PoCL solves and forced budget rejection. Physical AMD verification is still needed.

No published ViennaCL throughput number is a measured LIS speedup. If a separate ViennaCL runtime comparison is later added, pin its source version, use its own build and license notices, distinguish available algorithms/precision policies, and compare the same independently verified original-system residual. This document records architectural inspiration only.
