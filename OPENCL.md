# Experimental OpenCL GPU support

Base: upstream LIS develop (2.1.26), commit 43c4466c175bcff4841440fcb24e3cc0d91c1e38.

Phase 5: a dependency-minimized OpenCL 3.1 (specification revision 3.1.2), solve-scoped, correctness-first CSR sparse matrix-vector multiplication (SpMV)
backend for real double precision and 32-bit indices in non-MPI builds.
Existing CPU behavior remains the default. OpenMP CPU fallback is unchanged.

## Build and run (Linux)

No OpenCL SDK, installed OpenCL development headers, linker import library,
CLBlast, clBLAS, CUDA, or other numerical library is required to build LIS.
Four original Khronos OpenCL headers are bundled in
`src/matvec/opencl_headers/CL`, with their Apache-2.0 license, from
https://github.com/KhronosGroup/OpenCL-Headers/tree/669be0b6da0d23988025586045d9514d5a893bcd.
The host compiler must support C11 thread-local storage.
The host API target is CL_TARGET_OPENCL_VERSION=310; 3.1.2 is a specification
revision, not a kernel compiler language version.

When offload is requested, LIS opens the system OpenCL runtime dynamically
and resolves its functions without linking libOpenCL. It uses POSIX dlopen
(libdl only where needed) or Windows LoadLibraryEx/GetProcAddress. A compatible
vendor GPU driver/runtime with FP64 and source compilation is still necessary
to actually run GPU work; without it LIS uses CPU. The default CPU-only build
adds no dependencies. The optional GPU-enabled build can run on a CPU-only
system with no OpenCL library installed. The Apple system framework can be
loaded dynamically for its supported legacy language; Windows/macOS have not
been validated in this prototype.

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
cc -std=c11 -O2 -Isrc/matvec/opencl_headers test/test_opencl_csr.c -ldl -lm -o test_opencl_csr
./test_opencl_csr --policy-only
./test_opencl_csr
```

Exit 0 = success; 1 = failure; 77 = no suitable GPU. The test is also registered in the optional OpenCL build's make check suite. It checks language version policy even without a GPU, plus actual selected version, reuse, changes to values/indices/row offsets, buffer resizing, and device BLAS on a GPU.
On platforms where dlopen is part of libc, omit -ldl if necessary.
The test checks the fallback contract when the loader or a GPU is missing,
and the policy-only mode returns success without requiring any runtime.
The smoke test explicitly checks offload rather than silently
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

## Native device-resident FP64 BLAS

Private kernels are compiled from the same embedded OpenCL C source as CSR
SpMV. COPY, SCALE and AXPY enqueue operations on caller-owned device vectors.
DOT and NRM2 use a portable multi-pass work-group reduction with reusable
scratch buffers; intermediate partials stay on GPU and only the final scalar
is read. NRM2 combines values with hypot to avoid the overflow/underflow
of naive sum-of-squares. Device-to-device SpMV accepts the uploaded CSR
matrix and distinct device vectors, without intermediate host transfers.
The experimental resident CG path owns device vectors and discards a failed
trial before resuming the CPU solver. Other Krylov loops are unchanged.

Tests cover a non-power-of-two length, chained vector operations, extreme
norms, resident SpMV/DOT, invalid inputs and the empty reduction.

## Experimental GPU-resident CG

Enable explicitly:
```sh
export LIS_OPENCL=1
export LIS_OPENCL_CG=1
export LIS_OPENCL_MIN_VERSION=3.1
export LIS_OPENCL_VERBOSE=1
# LIS solver options: -i cg -p none -scale none -print none -maxiter_noimp 0
```

The standard CG path accepts this option for serial, real FP64, unsplit
square CSR, 32-bit indices, identity preconditioner, NRM2 convergence,
no scaling, no output/history, no stagnation limit, and no application
monitor/convergence callbacks or nullspace handling. The matrix must be
SPD as for ordinary CG; the backend does not prove SPD.

Native LIS initial residual and tolerance handling remain in place. The
matrix and four working vectors (x,r,p,q) stay on GPU during the trial.
Only reduction scalars cross to CPU per iteration; scalar alpha/beta and
iteration control are on CPU. The candidate solution is read once on
convergence and independently certified with host CSR arithmetic and
the LIS residual normalization. Only a certified result updates x and
solver metadata. Ordinary LIS final residual certification still runs.
A rejected GPU trial (including exhaustion of its iteration budget or
numerical breakdown) discards GPU resources and restarts the existing
CPU CG loop from the unchanged initial state. This may repeat up to the
entire iteration budget. Explicit CG mode keeps native initial/final
SpMV and ineligible/rejected CG loops on CPU. Other solvers keep the
previous generic SpMV offload behavior.

The standalone GPU test now covers an SPD warm start, certified solution
and transactional iteration-limit rejection. The native integration test
is registered in make check; run it explicitly with GPU mode and diagnostics:

```sh
LIS_OPENCL=0 ./test/test_opencl_cg
LIS_OPENCL=1 LIS_OPENCL_CG=1 LIS_OPENCL_VERBOSE=1 ./test/test_opencl_cg
```

A successful GPU trial prints `resident CG certified`; a passing solution
alone does not prove GPU execution because fallback is intentional.
The GPU path is experimental
and not yet qualified on physical GPU hardware.

## Known limitations and next phases

- Bytewise CSR comparisons cost host memory bandwidth and require an
  additional host copy of the matrix. This is a safe baseline, not a
  zero-overhead matrix generation cache. Do not mutate arrays concurrently
  with SpMV.
- Reuse lasts for one solve kernel invocation, not across independent solves.
  Other existing LIS solver loops remain host-authoritative; resident CG is
  an explicit opt-in path with restricted eligibility.
- The highest supported compiler version is preferred; ties use the API version
  and then enumeration order. Explicit device selection, SPIR-V, subgroups
  and command-buffer optimizations are not yet implemented.
- Next: GPU Jacobi/PCG, BiCGSTAB, native integration tests and performance
  benchmarks. Support residual history and additional convergence modes only
  after their CPU semantics are covered.
- Do not use this experimental backend for production without validation.
