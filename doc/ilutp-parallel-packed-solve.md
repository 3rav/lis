# Parallel packed triangular solve and thread-aware tuning

Research-only extension of the parallel bounded FP32 branch. Enable
`LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED_SOLVE` alongside the existing
bounded, direct FP32 and parallel packed flags. Ordinary packed
symbolic substitution gathers from completed dependency rows. The
private apply-only plan stores both packed offsets, dependency levels
and work estimates; every upper edge is checked against reverse levels.
The plan is allocated lazily on the first eligible application and
released via the existing private attached-state destructor. No public
structure field is added. The existing private ilutp_reuse pointer
owns this plan, but it does not represent numeric reuse: FP32 refresh
is explicitly rejected, and adaptive sequence reuse excludes it.
Nested OpenMP, allocation failure, small work or one thread retain
serial substitution. Adjoint remains serial. The same preconditioner
must be externally serialized, as with the existing ordered workspace.

The test compares ordinary/adjoint results bitwise with one-thread
apply, and measures mean warmed apply time for 12 repetitions.
The existing 72 process sweep remains. Block runs retain extra
reference allocations; RSS is not a single-factor measurement.

The local tuner includes the CSR sorting fix from a3e1c7f.
Use --threads 1 2 4 8 and increase --max-trials (default 12) to cover
the expanded candidate set. The requested OpenMP maximum is verified
by the worker, not a guarantee of actual team size. FP64 factorization
remains serial; OpenMP may still affect the iterative solver.
The output includes the chosen environment as well as solver options.
Per-trial RLIMIT_AS includes OpenMP stack/address space. Example:

```sh
python3 tools/ilutp_budget_tune.py Frequency.mtx --worker ./budget-worker \
  --memory-gib 4 --precision fp32 --ordering nd --threads 1 2 4 8 \
  --max-trials 12 --output Frequency-tune.json
```

All prior memory and numerical caveats apply. No packed numeric refresh,
TSan certification, or private FEA measurements.
