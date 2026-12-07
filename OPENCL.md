# Experimental OpenCL GPU support

Base: upstream LIS develop (2.1.26), commit 43c4466c175bcff4841440fcb24e3cc0d91c1e38.

Phase 1: a correctness-first CSR sparse matrix-vector multiplication (SpMV)
backend for real double precision and 32-bit indices in non-MPI builds.
Existing CPU behavior remains the default. OpenMP CPU fallback is unchanged.

## Build and run (Linux)

Install an OpenCL loader development package, headers and the GPU vendor's
OpenCL runtime. A GPU must support FP64 and OpenCL C 1.2.

```sh
sh reconfigure.sh
./configure --enable-opencl
make -j
```

The generated Autotools files are not updated in this initial branch;
run reconfigure.sh before using the new configure option.

Enable offload explicitly when running an existing LIS application:
```sh
export LIS_OPENCL=1
# Run your existing LIS executable or test command here.
```

Unset LIS_OPENCL or set it to 0 for normal CPU behavior.
No compatible GPU, split CSR, non-square local layout or an OpenCL error
causes transparent CPU fallback. A successful GPU result is staged on the
host before replacing the output. Other matrix formats and transpose
operations are unchanged. MPI, complex, long double and 64-bit index
configurations are not supported by this initial OpenCL build option.

## Standalone correctness smoke test

```sh
cc -std=c99 -O2 test/test_opencl_csr.c -lOpenCL -lm -o test_opencl_csr
./test_opencl_csr
```

Exit 0 = success; 1 = failure; 77 = no suitable GPU.
On macOS use -framework OpenCL instead of -lOpenCL, subject to runtime
availability. The smoke test explicitly checks offload rather than silently
accepting CPU fallback. Also compare complete LIS solver residuals and
iteration counts with LIS_OPENCL unset and set to 1 before production use.

## Known limitations and next phases

- Each call discovers a device, builds the program, allocates buffers,
  transfers CSR/vector data, executes, and reads back the result. This is
  intentionally a functional baseline, not a performance implementation.
- No persistent device state, selection by device ID, or detailed diagnostics
  yet. First suitable available FP64 GPU is selected.
- Next: persistent per-solver device context and matrix/vector residency,
  explicit lifetime and invalidation, vector operations and reductions,
  GPU-resident CG and BiCGSTAB, Jacobi preconditioning, and end-to-end
  CPU/GPU convergence and performance benchmarks.
- Do not use this experimental backend for production without validation.
