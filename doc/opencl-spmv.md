# Experimental scalar CSR SpMV

This stacked change adds only serial real FP64 / 32-bit-index scalar CSR
offload. Regenerate the configuration with `sh configure-opencl.sh`.
Use `LIS_OPENCL=1 LIS_OPENCL_GENERIC_SPMV=1` to opt in to host-staged SpMV
inside a solve. Default CPU builds and MPI paths remain native CPU.
No external numerical libraries, installed SDK or OpenCL link dependency
are added. A system GPU OpenCL runtime is needed only for actual offload.

Each solve owns its context, queue and buffers. Exact byte comparisons
invalidate cached CSR arrays after in-place mutations; input vectors are
uploaded for every call. Invalid CSR or unavailable resources reject
offload. The output is copied back only after successful blocking read.
Nested scope failures suspend offload rather than borrowing a parent scope.

This is a scalar baseline. Resident Krylov, preconditioners, MPI offload,
multi-device execution and advanced optimizations are intentionally deferred.
The standalone and native tests check both fallback and actual kernel use.
PoCL in CI is not evidence of physical GPU performance.
