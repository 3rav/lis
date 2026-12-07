# Experimental OpenCL GPU support

Base: upstream LIS develop (2.1.26), commit 43c4466c175bcff4841440fcb24e3cc0d91c1e38.

Phase 2: a solve-scoped, correctness-first CSR sparse matrix-vector multiplication (SpMV)
backend for real double precision and 32-bit indices in non-MPI builds.
Existing CPU behavior remains the default. OpenMP CPU fallback is unchanged.

## Build and run (Linux)

Install an OpenCL loader development package, headers and the GPU vendor's
OpenCL runtime. A GPU must support FP64 and OpenCL C 1.2. The host compiler must support C11 thread-local storage.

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

## Correctness and transfer-reuse regression

```sh
cc -std=c11 -O2 test/test_opencl_csr.c -lOpenCL -lm -o test_opencl_csr
./test_opencl_csr
```

Exit 0 = success; 1 = failure; 77 = no suitable GPU. The test is also registered in the optional OpenCL build's make check suite. It checks reuse, changes to values/indices/row offsets, and buffer resizing.
On macOS use -framework OpenCL instead of -lOpenCL, subject to runtime
availability. The smoke test explicitly checks offload rather than silently
accepting CPU fallback. Also compare complete LIS solver residuals and
iteration counts with LIS_OPENCL unset and set to 1 before production use.

## Resource lifetime and matrix residency

Each standard solve kernel call (including the FGMRES stop-hook path) owns
a thread-local scope. Nested solves get independent scopes and restore their
parent scope at exit. The first supported SpMV initializes the device context,
command queue, program and kernel. All resources are released on return,
including error returns. No public LIS structure or ABI was changed.

The five device buffers (CSR row offsets, indices, values, input and output)
are reused when their byte sizes match. Exact host snapshots of the three CSR
arrays detect changes even if the application edits the same memory in place;
only modified arrays are uploaded again. Input vectors are uploaded and
results downloaded on every call. An OpenCL failure releases the resources and
disables further offload in that solve, leaving the CPU path available.
Calls outside a solver scope use a temporary state.

## Known limitations and next phases

- Bytewise CSR comparisons cost host memory bandwidth and require an
  additional host copy of the matrix. This is a safe baseline, not a
  zero-overhead matrix generation cache. Do not mutate arrays concurrently
  with SpMV.
- Reuse lasts for one solve kernel invocation, not across independent solves.
  Vectors remain host-authoritative; vector updates and reductions are still
  CPU operations.
- First suitable FP64 GPU is selected; device selection and detailed
  diagnostics remain future work.
- Next: GPU-resident vector operations and reductions, CG and BiCGSTAB,
  Jacobi preconditioning, integration tests and performance benchmarks.
- Do not use this experimental backend for production without validation.
