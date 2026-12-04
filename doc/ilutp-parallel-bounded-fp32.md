# Parallel bounded packed FP32 (research)

Based on the combined bounded FP32 and local autotune experiments.
Enable the two previous flags plus
`LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED` in an OpenMP build. Optional
`LIS_ILUTP_EXPERIMENTAL_PACKED_TRACE` reports requested, selected and
actual team size, levels and fallback. The numeric pass only is
parallelized for bounded packed FP32. Full-pattern FP32 and FP64
retain their original paths; no public ABI change.

The retained L entries define the dependency levels. Each row owns
its packed L and U slices, diagonal, private dense FP64 workspace
and private index mask. Serial and parallel use the same arithmetic
kernel. The scheduler estimates work from retained U row lengths,
uses static or dynamic assignment depending on skew, groups cheap
levels into serial runs, and bounds the team by available processors
and 64 MiB of additional numeric scratch (FP64 row + int32 mask).
Temporary level metadata is additional O(n) storage, not included
in the scratch cap. The pre-existing serial workspace also remains
allocated. No new cache or refresh. Triangular apply remains serial.
Optional scheduler/scratch allocation failure falls back before
writes; numeric failure destroys the incomplete factors.

CI compares packed factors byte-for-byte, includes dense independent
blocks that must exercise the parallel path, forces scratch failure,
and certifies original FP64 residuals. The OpenMP sweep uses 72
independent processes: blocks, 20^3 and 30^3 Poisson grids, 1x and
16x input cap, 1/2/4/8 threads, three repetitions. Dense blocks are
already full within components, so extra budget need not change
their pattern. The block benchmark also performs extra reference
and allocation-failure checks at multiple threads, so its process
peak RSS and elapsed time are not directly comparable to isolated
single-factor grid trials; setup_s excludes those checks.
Autotuner still requests one thread per trial. No TSan qualification,
private FEA result, or guarantee of RSS or convergence is claimed.
