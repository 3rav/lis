# Synthetic wide-level numeric refresh benchmark

This reference driver constructs 64 disconnected dense blocks of size 160
(10240 rows, 1638400 stored entries). The numerical values are strictly
diagonally dominant. No external data are required. The driver creates
one symbolic minimum-degree ILUTP factorization, performs five numeric
refreshes with a fixed pattern, and verifies original-system residual
and known-solution error after every solve.

Use a static real-double int32 non-MPI LIS with OpenMP from the cached
refresh PR branch. Build and run (GNU compiler):

```bash
gcc -O2 -g -fopenmp -I /path/to/build/include -I /path/to/build \
  tools/ilutp_level_scaling_reference.c /path/to/build/src/.libs/liblis.a \
  -lm -o level_scaling
export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for rep in 1 2 3; do
  for threads in 2 4; do
    for offset in 0 1; do
      mode=$((1+(rep+offset)%2))
      OMP_NUM_THREADS=$threads /usr/bin/time -f 'RESOURCE rss_kib=%M wall=%e exit=%x' \
        ./level_scaling "$mode"
    done
  done
done
```

Local measurement on AMD EPYC 9V74, GCC 14.2.0, four-CPU quota,
OpenMP dynamic teams disabled, optimized static library (affected
source files verified against commit d5d89b0; local build from the
earlier base with identical affected files). Three independent processes
per combination; each contains five timed refreshes. The table reports
the median of process-level median refresh times.

| Threads | Serial refresh (s) | Cached levels (s) |
| ---: | ---: | ---: |
| 2 | 0.062075467 | 0.034548255 |
| 4 | 0.060209191 | 0.022332491 |

All 72 solves passed the original residual and known solution gates.
Maximum relative residual across all runs was 4.49e-15 (rounded up).
This synthetic graph is intentionally favorable to row-level parallelism;
the timings exclude initial factor setup and do not establish end-to-end
speedup, performance on other sparsity patterns, or parallel triangular
substitution. No timing threshold is used in CI.
