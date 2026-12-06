# LIS FEA — independent review packet

Pinned base: anishida/lis develop, `2b4a1a16c4eb6833ccbd8995e0c9f667b4ea65e1`. All four diffs are independent against that exact base; the first three are the new grouped core PRs. PR #294 is an existing examples-only PR. The diffs include every changed text file (core code, API headers, docs, CI and tests), reconstructed from the GitHub compare patches and checked for addition/deletion counts. Do not apply all three simultaneously without resolving shared-file context conflicts.

| Diff | Head commit | Files | Changes | Scope |
|---|---|---:|---|---|
| 01-csr-operators.diff | `2a71e9507851ee8869c2cb1b43470639cd67cd23` | 9 | +590 / -0 | Split import and affine CSR |
| 02-solver-robustness.diff | `a96c04daf8f76067d585530f78d990fa17f8db83` | 8 | +880 / -0 | Structural reuse, Ruiz and fallback |
| 03-vector-mfamg.diff | `e756c0e19d2cd8fc84a1d6bb9755306789395b01` | 8 | +997 / -57 | Vector aggregation, variable-width smoothing, Q1 benchmarks |
| 04-fea-quickstart-294.diff | `3624b277b622d07f878030896d62792cff47c72e` | 11 | +1961 / -0 | Existing PR #294; examples only |

## Prompt for independent Claude review

Act as a skeptical senior C/HPC numerical-library maintainer. Review each of the three core patches against the pinned upstream, and review the optional #294 patch separately. Do not assume the previous implementation or CI results prove correctness. Identify actionable bugs, race conditions, memory/ownership problems, ABI/API issues, integer overflow and error-path defects, numerical convergence and stability problems, performance risks, unsupported build configurations and inadequate test coverage. Distinguish proven bugs from hypotheses. Cite patch filename, source file/function and relevant lines or hunk. Classify issues as BLOCKER / HIGH / MEDIUM / LOW, explain the failure mechanism, propose a minimal fix and a regression. Finish with per-PR merge readiness and any suggested regrouping. Do not invent benchmark results. Ask for upstream context if needed. No ILDLᵀ is in scope.

Specific checks:
- PR 1: split CSR lifetime, external/cached storage, symmetric mirroring, exact pattern checks, generation overflow, affine union and transactional refresh.
- PR 2: stale snapshot ownership and age, hard vs numerical failures, physical residual, Ruiz scaling extremes/SPD, fallback budget, native ILUTP thread restrictions. Verify that combined APIs have no inconsistent helper or error semantics.
- PR 3: arbitrary noncontiguous groups, variable-width packed LU/pivots, zero-rank QR blocks, coarse group propagation, block singular fallback, OpenMP disjointness and cleanup, compatibility with existing scalar/fixed-block/FP16 paths, actual convergence and benchmark fairness.
- PR #294: feature gating when core APIs are absent, all 26 base and 7 optional profiles, CSV and numerical certificates.

## Validation references (not a substitute for review)
- 01-csr-operators: https://github.com/3rav/lis/actions/runs/47706763990
- 02-solver-robustness: https://github.com/3rav/lis/actions/runs/47706810615
- 03-vector-mfamg: https://github.com/3rav/lis/actions/runs/47706854447
- 04-fea-quickstart-294: https://github.com/3rav/lis/actions/runs/47705888150
- Vector Q1 2D/3D: https://github.com/3rav/lis/actions/runs/47706082128
- Scalar-grouped comparison: https://github.com/3rav/lis/actions/runs/47706263441
- Large benchmarks: https://github.com/3rav/lis/actions/runs/47706308994
- Combined vector benchmark: https://github.com/3rav/lis/actions/runs/47706854457

The previous implementation tests were primarily non-MPI, real-double, int32. Passing CI is not evidence of full configuration or scalability coverage. The core PRs have not yet been opened upstream because the integration lacks permission.
