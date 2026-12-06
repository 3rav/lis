# LIS FEA — second review packet

Pinned upstream: `2b4a1a16c4eb6833ccbd8995e0c9f667b4ea65e1`. Three grouped core PRs, plus existing #294. Full diffs are independent against the pinned base. Delta diffs in changes-since-v1/ are relative to the exact previous review heads, not to upstream. Do not apply all full diffs sequentially without resolving their shared-file contexts.

| PR | v1 head | v2 head | CI |
|---|---|---|---|
| 01-csr-operators | `2a71e9507851ee8869c2cb1b43470639cd67cd23` | `4f968533d4abd4ddd464eeb13cdf1dedc66c6066` | https://github.com/3rav/lis/actions/runs/47709203327 |
| 02-solver-robustness | `a96c04daf8f76067d585530f78d990fa17f8db83` | `5ba75cf77f0e3a5441a2ec19ea98df7b06208af3` | https://github.com/3rav/lis/actions/runs/47709526906 |
| 03-vector-mfamg | `e756c0e19d2cd8fc84a1d6bb9755306789395b01` | `6b8ae2ca61519b866ee20f7ddd7cf54e18e1587c` | https://github.com/3rav/lis/actions/runs/47708998369 |
| 04-fea-quickstart-294 | `3624b277b622d07f878030896d62792cff47c72e` | `0da7cf121af02ea2b1cab86db7e1a9d62499bb39` | https://github.com/3rav/lis/actions/runs/47709118583 |

## Review follow-up

Re-review both HIGH findings first. Ruiz now checks native API and solver status separately and certifies MAXITER/BREAKDOWN candidates, preserving x on rejected certification. Ruiz and fallback use the same physical-residual helper. Private ILUTP solves are configured for one thread before any attempt; structural reuse validates the effective thread count, requires the caller to choose one thread for ILUTP, and retains the native separate API/numerical status contract (it is not a transactional output-only API). All three wrappers validate default vector precision and disjoint matrix/vector storage.

PR 1 rejects exhausted generations, alias ranges and invalid CSR state before numeric refresh. Threshold tests exercise actual OpenMP paths. PR 3 rejects grouped numeric refresh and stored CA partitions, checks basis dimension, fixes packed factor coefficient bytes, diagnoses zero diagonals, tests mixed widths 1/2/3/16, target 8, isolated zero-rank group and singular block fallback. Benchmark-only grouped-scalar and grouped use identical hierarchy and modes in the same binary. #294 independently discovers declared API features and tests the exact advertised profile set; strict integration requires all seven optional profiles. Fork-specific branch filters were removed from the proposed workflows.

## Intentional limits / deferred items

- Keep three core PRs as requested. Solver code stays in the CSR translation unit to reuse private validation/copy routines; architectural move is not included in this iteration.
- Structural reuse retains native sequence status/approximation semantics; this is explicitly documented rather than silently changing the API contract.
- Grouped MFAMG is non-MPI, real-double/int32 CSR, nonzero diagonal; zero-diagonal saddle/contact support would need a separate method/validation, not just ignoring edges.
- Affine operand lifetime is caller-managed. No throughput claim, full memory accounting, TSAN, or exhaustive unsupported-build coverage.
- No ILDL^T. No upstream merge or new PR opened automatically (permissions).

## Benchmark evidence

benchmark-v2-10k.csv contains measured records from the current grouped scalar/block comparison on the same binary and runner (https://github.com/3rav/lis/actions/runs/47708998358). benchmark-v1-large.csv contains measurements from the earlier large benchmark on the previous fork benchmark branch (https://github.com/3rav/lis/actions/runs/47706308994). The older scalar-grouped reference was built separately on the same runner. These are single-run results, not statistically robust speedup claims; check stage/status and timeouts. RSS is process-wide. The CSV rows were extracted from Actions logs, not fabricated. Full integrated review run: https://github.com/3rav/lis/actions/runs/47709532564. Earlier combined quickstart verified all seven advertised optional profiles in serial/OpenMP: https://github.com/3rav/lis/actions/runs/47709392441.

## Prompt

Review the changes since v1 first, then the full diffs where needed. For each prior issue state CLOSED / PARTIAL / OPEN, cite source functions, distinguish proven bugs from hypotheses, and propose minimal regressions for remaining HIGH/BLOCKER findings. Specifically check MAXITER acceptance vs actual certificate, ILUTP thread scopes and error paths, numerical overflow/underflow, overlap checks, ownership, zero-rank/variable-width block paths, numeric refresh rejection, and the correctness of feature discovery and CI. Give per-PR merge readiness. Do not infer completion of a running CI or claim universal performance from the benchmark.
