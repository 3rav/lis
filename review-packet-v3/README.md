# LIS FEA — final review V3

PR #294 was merged into upstream develop (commit 0da7cf121af02ea2b1cab86db7e1a9d62499bb39); the three remaining core PRs are independently based on this exact revision. Previous V2 branches are retained, but V3 replaces them for upstream review. Merge in order CSR, robust solves, then vector MFAMG; after each merge resolve overlapping header/CSR/test additions against current develop. The final AMG PR enables strict seven-profile quickstart coverage on develop. On standalone branches and PRs, coverage remains subset-aware.

| PR | V3 head | Core CI | Quickstart subset CI |
|---|---|---|---|
| 01-csr-operators | `241a4de4d3d00c2cadbf11dbe9273a235b1cd9af` | https://github.com/3rav/lis/actions/runs/47752839811 | https://github.com/3rav/lis/actions/runs/47752839859 |
| 02-solver-robustness | `e3276d53f7d2a9b5925ceac5e7a0b697431a3db3` | https://github.com/3rav/lis/actions/runs/47752768943 | https://github.com/3rav/lis/actions/runs/47752769038 |
| 03-vector-mfamg | `2f12d4761ce2eb66eb6b74e9283cf3a7c72c977f` | https://github.com/3rav/lis/actions/runs/47752678153 | https://github.com/3rav/lis/actions/runs/47752678424 |
Combined strict integration: https://github.com/3rav/lis/actions/runs/47752921057

Full patches apply to the pinned merged upstream base. The changes-since-v2/ patches for the core regressions apply to the respective V2 heads, restricted to changed test and workflow files to exclude the independently merged #294 content. The separate quickstart-strict-after-core.diff applies to the merged upstream base, not the old V2 head. It is already included in full 03; do not apply it twice.

Changes:
- CSR: distinct interleaved operand patterns with 65,536 and 98,304 entries; full 131,072-entry union checked against independent formula, serial vs parallel, after operand values and signed weights change.
- Solver: fallback and structural reuse reject overlapping ranges and nondefault b/x precision; test zero RHS, unmodified caller storage on rejection and zero residual. No new solve algorithm.
- AMG: stored CA partition with CA disabled, rejected basis dimensions 1/17, zero diagonal before grouped setup, null output and sanitizer coverage. Existing no-coarsening guards confirmed in the hierarchy code; no new algorithm.
- Quickstart: set FEA_NEXT_REQUIRE_ALL=1 on develop after final core PR merges; feature branches/PRs continue to detect and compile subsets. No fourth PR.
- V2 review closed both HIGH issues. Architectural relocation, changed reuse semantics, TSAN, lifetime management, broader MPI/complex/int64, saddle-point support and scaling claims remain out of scope. No ILDL^T.

Review request: focus only on the remaining V2 observations, confirm tests exercise intended branches and strict CI is not silently skipping profiles. Check actual run conclusions at the linked CI pages. Do not equate historical benchmark measurements with V3 validation.
