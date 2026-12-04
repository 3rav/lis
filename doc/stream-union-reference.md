# Experimental streaming CSR structural union reference

This application-side experiment does not add a public API, modify LIS algorithms or include any datasets. It is not a production contact solver.

Given an ordered sequence of matrices and right-hand sides with an identical DOF mapping, the driver reads only the current system. It maintains the accumulated union of previously observed CSR patterns. Missing entries have value zero. When new entries arrive, the driver constructs the expanded union, resets the existing sequence state before releasing the previous matrix, and creates a new factorization. When the pattern is unchanged, it updates values and marks the matrix generation before a frozen-pattern numerical refresh. It never uses future matrices. It checks the solver status and recomputes the relative residual against the original input operator; acceptance requires a finite residual at most 1e-8 (absolute residual for a zero RHS).

## Build and run

Use an already configured and built non-MPI, real-double, int32, static LIS build with OpenMP. Linux/GNU linker required for the instrumentation wrappers. Initial local pilot used the LIS 2.1.26 release. This branch is based on upstream develop; its own build and CI remain to be verified.

Invoke from the repository root:

```bash
bash tools/run_stream_union_reference.sh /path/to/lis-build reuse \
    /path/to/A1.mtx /path/to/b1.mtx /path/to/dofs1.csv \
    /path/to/A2.mtx /path/to/b2.mtx /path/to/dofs2.csv
```

Use `fresh` instead of `reuse` to recreate the preconditioner on every system with exactly the same growing pattern. Supply one ordered triple per system. A and b must be real Matrix Market data (b a single-column array), with sorted duplicate-free assembled CSR after LIS import, and byte-identical DOF mapping files. These are trusted, caller-controlled input files. No data downloads are performed.

## Limitations

- Intended only for single-threaded real-double serial CSR with structurally symmetric patterns suitable for symbolic full LU and minimum-degree ordering. No claims for MPI, complex, or extended-precision configurations.
- GNU linker wrappers count actual create and frozen refresh calls. A refresh is still a numerical factorization.
- No stale numerical factor reuse, compression, global memory-budget enforcement, or pivot-recovery strategy. The 64 million entry limits are guards, not process RSS bounds.
- Pattern growth can temporarily hold old and new CSR storage plus the current input and existing factors. The union grows monotonically; a general-purpose application needs a compaction policy and a DOF compatibility contract stronger than a byte comparison.
- Fail closed on unsuccessful solves or certification. The driver is not an output-commit API and does not export a solution.
- Timings include union updates, solve and original residual checks; load and end-to-end wall are reported separately. Use isolated repetitions in rotating order before making performance claims.
- Private engineering datasets, DOF mappings, paths, input checksums, and results are deliberately omitted. The caller must supply data for which they have permission.

This is an experimental reference driver; no upstream merge is requested by this branch.
