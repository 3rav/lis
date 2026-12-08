# FP32 OpenCL foundation

This experimental private module adds native binary32 scalar CSR SpMV,
4-byte coefficient/vector storage, and precision-aware device discovery.
The original host LIS scalar type and FP64 solver dispatch are unchanged.
FP32 does not require the device to report FP64. The host still needs
the supported real binary64 / 32-bit index LIS layout.

The typed FP32 state shares the dynamic loader and resource lifetime
implementation, not a live FP64 context or buffers. The result is
published only after successful readback and a finite-value check.
Invalid indices, nonfinite data, conversion overflow and conversion
underflow to zero are rejected; original buffers remain untouched.
Devices may flush subnormals. FP32 error is not equivalent to FP64 error.

There is deliberately no public precision switch yet. Directly replacing
SpMV in a native FP64 Krylov solver would contaminate its residual test.
The next stage must implement native FP32 vector operations and resident
trials with an independent FP64 CPU residual, and then iterative
refinement with bounded corrections and fallback.

No external numerical library, SDK or direct OpenCL linkage is required.
The hosted CI runtime is for tests only. A simulated missing-FP64 device
query verifies selection logic; actual single-precision-only hardware
qualification remains outstanding.

## Device-resident FP32 vector operations

COPY, SCALE, AXPY, DOT, NRM2 and identity/Jacobi use native float kernels.
Reduction partials and local scratch occupy four bytes per scalar. Every
reduction pass executes on the device; only the final scalar is promoted
to host double for control. Stable hypot avoids squaring large or tiny
values. Nonfinite reduction results and out-of-range scalar conversions
are rejected without publishing a host result. An enclosing trial must
abandon its device vectors on failure. The public solver remains FP64.
