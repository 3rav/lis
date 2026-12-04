# Experimental streaming stale-factor reuse

This application-side driver extends the streaming structural union experiment.
It is not a new installed API or a production nonlinear contact solver.

The driver reads each ordered system only when needed. It accumulates the observed
CSR pattern, inserting explicit zeros for entries absent from the current input.
If the pattern grows, it retires the old factor object before allocating the
expanded CSR and creates new factors. If the pattern is unchanged, it updates
the values and marks the matrix generation.

Two modes use the same low-level LIS execution path and factor ownership:

- `refresh`: always recompute numeric factors on an unchanged pattern.
- `hybrid`: attempt FGMRES with the retained numerical factors for at most
  three subsequent systems after each factor creation or refresh. Check the
  projected residual at iterations four and eight. Stop the pilot at eight
  if the ratio exceeds 0.25 or is invalid; otherwise continue within a
  total budget of 30 iterations. Accept only solver SUCCESS and independently
  certified physical residual <= 1e-8. On ordinary nonconvergence or
  breakdown with finite physical residual, refresh numerical factors once
  in place and retry from zero. Abort on hard API errors or a failed refresh.

The driver retains one factor object, not two. This does not impose a
global memory bound: factor creation/refresh can allocate temporary buffers.
No input matrices or results from private engineering models are included.

## Reproduction

Use an already configured, static, non-MPI, real-double, int32 LIS build with
OpenMP and GNU linker support. The local pilot used the 2.1.26 release.
Compilation of this branch against current develop and CI are outstanding.

```bash
bash tools/run_stream_hybrid_reference.sh /path/to/lis-build refresh \
  /path/to/A1.mtx /path/to/b1.mtx /path/to/dofs1.csv \
  /path/to/A2.mtx /path/to/b2.mtx /path/to/dofs2.csv
bash tools/run_stream_hybrid_reference.sh /path/to/lis-build hybrid \
  /path/to/A1.mtx /path/to/b1.mtx /path/to/dofs1.csv \
  /path/to/A2.mtx /path/to/b2.mtx /path/to/dofs2.csv
```

Supply one triple per system. See [streaming union reference](stream-union-reference.md)
for input requirements and structural limitations. All DOF mapping files must be
byte-identical. The runner was syntax-checked and exercised with a deliberately
mismatched second mapping; it rejected the next system before reading its matrix.

Report setup, refresh, pilot, compute, load, wall and peak RSS. Count rejected
pilots as part of the cost. Rotate run order and repeat on an isolated machine
before drawing performance conclusions. A single pilot pair does not establish
a general speedup. Stale solves may have larger certified residuals than
fresh numerical factorization; compare against the same physical tolerance.

The stopping policy and age limit are experimental heuristics. They do not
predict convergence, do not guarantee efficiency on a new sequence, and
have not been validated on held-out data. The driver uses internal LIS
interfaces, relies on trusted input files, and does not export a solution.
No MPI, complex, extended precision, hard memory budget, compaction,
pivot recovery, or production fallback contract is claimed.

This branch is experimental and no upstream merge is requested.
