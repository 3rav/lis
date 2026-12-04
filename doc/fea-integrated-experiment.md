# Integrated experimental FEA sequence

This branch combines three independently validated experimental changes on upstream develop:
native CSR union, bounded stale-factor AUTO, and cached level-scheduled numeric refresh.
It intentionally excludes the experimental direct FP32 refresh.

The application calls lis_matrix_csr_union_step for each new CSR with the same equation
ordering. Growth returns a newly owned matrix; reset the solver sequence before releasing
the old one. A subset updates only values and advances the value generation. No future
matrices are used. Select ordinary FROZEN_PATTERN numeric refresh, or the experimental
ADAPTIVE_ILUTP policy with a positive maximum age. The latter certifies the physical
residual and forces one eager numerical refresh/recovery if a stale attempt fails.
The cached-level switch affects only numeric refresh, not initial factor creation.

Use a static real-double int32 non-MPI LIS with OpenMP and GNU linker:
```bash
OMP_NUM_THREADS=4 LIS_EXPERIMENT_ILUTP_CACHED_LEVEL_REFRESH=0 \
  bash tools/run_fea_integrated_reference.sh BUILD refresh A1 b1 dofs1 A2 b2 dofs2
OMP_NUM_THREADS=4 LIS_EXPERIMENT_ILUTP_CACHED_LEVEL_REFRESH=0 \
  bash tools/run_fea_integrated_reference.sh BUILD adaptive A1 b1 dofs1 A2 b2 dofs2
OMP_NUM_THREADS=4 LIS_EXPERIMENT_ILUTP_CACHED_LEVEL_REFRESH=1 \
  bash tools/run_fea_integrated_reference.sh BUILD adaptive A1 b1 dofs1 A2 b2 dofs2
```
Replace placeholders with caller-authorized real Matrix Market systems and identical
equation maps; see the individual experiment documents. Fresh mode resets the
sequence at every solve. GNU linker wrappers count actual factor creates and numeric
updates. Compute time includes CSR union and residual certification but not file load;
wall and process RSS are separate. All modes require original-operator residual <= 1e-8.
One execution of each profile is only a pilot; repeat in rotated order on an isolated
machine for performance claims.

The combined public synthetic regression exercises multiple 2x2 blocks, growth,
cap failure, subset update, successful stale reuse, failed stale recovery, age cap,
policy switching, singular refresh and recovery. It also checks actual operation counts
and independent residuals. The branch CI executes it and the three component
regressions with one and four threads, level scheduling enabled and disabled,
in release and ASan/UBSan builds. It does not cover ThreadSanitizer, allocation fault
injection or full production API review. The underlying mechanisms remain experimental.

No private data, paths, input checksums or numerical results are included. Neither
this branch nor the separate FP32 experiment is a request for upstream merge.
