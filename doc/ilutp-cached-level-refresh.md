# Experimental cached OpenMP levels for symbolic ILUTP refresh

This experiment changes only numeric refresh of fixed-pattern full symbolic
ILUTP; initial symbolic ordering/factorization and triangular application
are unchanged. It is disabled by default.

Use a non-MPI, real-double, int32, CSR build with OpenMP and the existing
full symbolic ILUTP, minimum-degree ordering, and frozen-pattern numeric
reuse configuration. Enable the prototype with:

```bash
export OMP_NUM_THREADS=4
export OMP_DYNAMIC=FALSE
export LIS_EXPERIMENT_ILUTP_CACHED_LEVEL_REFRESH=1
```

Dependency levels are built lazily from the strict lower factor pattern
and retained in the private owning reuse session. One OpenMP team
processes a group of consecutive narrow levels serially, or a wider
level in parallel. Each worker uses a private dense scratch row. All
workers synchronize before advancing. On failure, return the actual row
error and preserve the existing factor invalidation and recovery path.
The schedule is freed on session destruction and rebuilt for a new
pattern. No new public ABI or solver options are introduced.

For one thread, no OpenMP, an unset switch, or more than 64 configured
threads the existing serial numeric refresh is used. Scratch allocation
is proportional to n times the configured number of threads; there is
no hard process-memory budget. The opt-in is a process-wide experimental
environment switch, not a production per-solver option. Do not modify it
concurrently with running solves. The prototype does not combine with
official FP32 mode, does not parallelize initial setup or triangular
application, and makes no universal scaling claim.

The extended synthetic regression compares every factor entry with fresh
factors, checks physical residual and known solution error, repeats
refresh, and exercises both a late zero pivot and wide dependency levels
with a singular independent block. The experiment CI runs this
regression with the switch off and on (1, 2 and 4 threads) in release and
ASan/UBSan builds. ThreadSanitizer and allocator fault injection are not
covered by that workflow. Test only on public or authorized data. No
private engineering input or results are committed.
