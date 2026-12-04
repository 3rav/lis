# Native ordering memory preflight

Research-only tools based on PR #288 and the previous symbolic audit.
No numerical LU factor rows are allocated. Modes: MD, raw native ND,
and Guarded ND (the exact selector used by LIS). METIS is not required.
Use canonical symmetric structural int32 CSR input; graph preparation
symmetrizes stored positions for analysis only, so it does not certify
that the original numeric operator is supported.

Configure and compile locally:

```sh
./configure --disable-fortran --disable-f90 --disable-saamg --disable-mpi --disable-shared
gcc -O2 -ffunction-sections -fdata-sections -Wl,--gc-sections \
  -Iinclude -Isrc/precon tools/lis_ordering_audit.c -lm -o ordering_audit
gcc -O2 -Wall -Wextra -Werror tools/lis_level_shape_audit.c -o level_shape_audit
python3 tools/prepare_ordering_graph.py Frequency.mtx Frequency.graph
python3 tools/native_memory_preflight.py Frequency.graph \
  --audit ./ordering_audit --levels ./level_shape_audit \
  --budget-gib 4 --fraction .75 --output Frequency-preflight.json
```

The report runs independent subprocesses for MD, raw native ND, guarded
ND at the analysis cap, and guarded ND at the factor-payload cap. It
counts fill and dependency levels without allocating numeric factors.
The 4 GiB budget with 75% payload fraction is a conservative screening
policy, not a library option or measured RSS bound. Each off-diagonal
entry requires at least 12 bytes (int32 + FP64); 3 GiB allows 268435456
entries. The remaining 1 GiB is not proven sufficient for CSR, row
metadata, alignment, allocator overhead, ordering workspaces, Krylov
vectors, or parallel scratch. A payload pass does not imply a feasible
factorization. A cap failure in the selector can also be allocation
failure: report it as such, never as an exact fill count. Timeouts are
reported separately. The structural report is not a numerical
stability or convergence certificate.

Private engineering data remain local; no Frequency dataset or result
is included. Use the generated grid smoke tests to verify the tool.
