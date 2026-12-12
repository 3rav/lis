# Experimental OpenCL locality qualification

AMD Infinity Cache (and analogous hardware last-level caches) is managed by the
device/driver, not by LIS's persistent context, CSR, SELL or tuning caches.
OpenCL does not provide a portable way to reserve Infinity Cache. This pilot
changes the ordering of an offline matrix, not the OpenCL runtime or defaults.

The tool constructs a deterministic component-wise Reverse Cuthill-McKee (RCM)
ordering from the undirected structural graph. It produces P A P^T and an
old-to-new, one-based permutation CSV. For general matrices both coordinates
are permuted independently; for symmetric Matrix Market files, lower triangle
storage is preserved. Coefficients are not rounded or dropped. Isolated
vertices and disconnected components are included. Duplicate structural edges
are allowed and count toward degrees; this is a heuristic, not a bandwidth
optimality guarantee. For actual application use, also permute the RHS,
initial guess and any basis/constraints; unpermute the solution. This pilot
only benchmarks the native harness's manufactured x=ones and Jacobi
preconditioner. It does not change application integration or accept arbitrary
RHS vectors.

## Usage

From a LIS checkout with Python 3 (standard library only):

    python3 tools/benchmark_opencl_locality.py --synthetic-rows 65536 --width 9 --out locality-small
    python3 tools/benchmark_opencl_locality.py --matrix model.mtx --out locality-model
    python3 tools/benchmark_opencl_locality.py --synthetic-rows 400000 --width 17 --binary ./bench_opencl_native --out locality-rx9000

The last command expects a native OpenCL-enabled bench_opencl_native built as
described in OPENCL.md. Use an empty output directory. Set --precision fp32 or
mixed and an appropriate --tol if the device and solver support them. CG
requires a suitable SPD matrix; use GMRES for general nonsymmetric cases.
Repeat with --reverse-order and a fresh output directory to reduce run-order
bias. Select the same device with existing LIS OpenCL device selection options.

Default limits: 500,000 rows and 5,000,000 stored entries. These are explicit
offline graph size limits, not VRAM or hardware cache budgets; increasing them
can increase Python memory and run time substantially. Only real coordinate
general or lower-triangular symmetric Matrix Market files are accepted.

## Interpretation

locality.json records hashes, bandwidth, mean absolute row-column distance,
estimated CSR bytes (32-bit indices, FP32/FP64 values), offline reorder wall time,
and, when requested,
the existing benchmark_opencl_reuse.py's certified CPU and GPU samples for both
orderings, with LIS software cache disabled and enabled. The ratio is original
warm median solve time divided by reordered warm median solve time. The first
solve and subsequent solves are reported separately by that helper; they are
not controlled hardware cold/warm-cache experiments. Failed, fallback,
software-device or inconsistent runs do not yield a ratio. The comparison also
requires matching reported GPU/driver identity across both orderings and cache
modes; identical reported names alone cannot distinguish identical physical GPUs.

Use several estimated payload sizes below and above the device cache size,
and real FEA matrices. The estimate excludes vectors, padding, preconditioners,
driver overhead and cache contention. Reduced bandwidth is not evidence of
a higher hardware hit rate, and solve time includes setup and iterations.
Verify physical device/driver identity in the retained logs; use vendor
performance counters and kernel-level profiling for any claim about Infinity
Cache or GDDR traffic. No speedup is assumed and no production solver is
changed by this pilot.

Offline tests:

    python3 test/test_opencl_locality.py
