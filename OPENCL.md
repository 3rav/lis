# Experimental OpenCL GPU support

Base: upstream LIS develop (2.1.26), commit 43c4466c175bcff4841440fcb24e3cc0d91c1e38.

Phase 3: an OpenCL 3.1 (specification revision 3.1.2), solve-scoped, correctness-first CSR sparse matrix-vector multiplication (SpMV)
backend for real double precision and 32-bit indices in non-MPI builds.
Existing CPU behavior remains the default. OpenMP CPU fallback is unchanged.

## Build and run (Linux)

Install Khronos OpenCL 3.1 headers, a modern ICD loader (exporting
clCreateCommandQueueWithProperties), and the GPU vendor's OpenCL runtime.
The host compiler must support C11 thread-local storage. The host API target
is CL_TARGET_OPENCL_VERSION=310; 3.1.2 is a specification revision, not a
kernel compiler language version. See https://registry.khronos.org/OpenCL/.
A compatible GPU must support FP64 and source compilation.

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
export LIS_OPENCL_VERBOSE=1
# Run your existing LIS executable or test command here.
```

Unset LIS_OPENCL or set it to 0 for normal CPU behavior.

## Runtime version negotiation

The backend ranks available FP64 GPUs by their highest supported OpenCL C
language version, then by API version. OpenCL 3.x devices are queried using
CL_DEVICE_OPENCL_C_ALL_VERSIONS; older devices use the legacy compiler
version query. The preferred order is CL3.1, CL3.0, CL2.0, CL1.2.
OpenCL 2.1/2.2 runtimes use CL2.0 when supported. Runtime API 2.0 or newer
uses clCreateCommandQueueWithProperties; only OpenCL 1.2 uses the deprecated
queue creation API.

```sh
# Default: prefer 3.1, allow older compatible GPU runtimes.
export LIS_OPENCL_MIN_VERSION=auto
# Strict: accept only API and compiler 3.1 or newer (supported language 3.1).
export LIS_OPENCL_MIN_VERSION=3.1
```

Other accepted minimums are 3.0, 2.0 and 1.2. An invalid minimum rejects
offload. If the selected compiler fails to build the program, the backend
falls back to CPU rather than silently retrying an older language or GPU.
Verbose mode reports the selected API and compiler option and build failures.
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

Exit 0 = success; 1 = failure; 77 = no suitable GPU. The test is also registered in the optional OpenCL build's make check suite. It checks language version policy even without a GPU, plus actual selected version, reuse, changes to values/indices/row offsets, and buffer resizing on a GPU.
The legacy Apple system OpenCL framework alone does not satisfy the modern
header/loader requirement; macOS needs a suitable separately installed loader
and headers. Configure with CPPFLAGS/LDFLAGS if they are outside default paths. The smoke test explicitly checks offload rather than silently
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
- The highest supported compiler version is preferred; ties use the API version
  and then enumeration order. Explicit device selection, SPIR-V, subgroups
  and command-buffer optimizations are not yet implemented.
- Next: GPU-resident vector operations and reductions, CG and BiCGSTAB,
  Jacobi preconditioning, integration tests and performance benchmarks.
- Do not use this experimental backend for production without validation.
