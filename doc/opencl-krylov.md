# Experimental resident Krylov baseline

This stacked change adds native FP64 vector updates and reductions and
CG, BiCGSTAB, restarted GMRES and FGMRES for serial CSR with identity
or fixed Jacobi preconditioning. Enable explicitly using LIS_OPENCL=1
and LIS_OPENCL_CG=1, LIS_OPENCL_BICGSTAB=1 or LIS_OPENCL_GMRES=1.
The original native initial residual and independent CPU residual
certification remain authoritative. Failed trials leave the original
iterate intact and fall back to CPU; LIS_OPENCL_TRIAL_MAXITER limits
speculative iterations (default 256, 0 permits the full native budget).
Unsupported preconditioners, precision modes, user convergence hooks,
nullspaces and MPI remain native CPU. No extra numerical library or SDK.
This extracts the historical identity/Jacobi baseline; ILU/MFAMG,
MPI, fused kernels and more recent optional acceleration policies remain
in the full integration branch for later stacked changes.
