# Combined budget-bounded symbolic LU and direct FP32 (research)

Based on the bounded-pattern experiment with the direct FP32 kernel
ported from the separately qualified direct FP32 branch. Neither
upstream PR is modified. Compile with both experimental flags:

```sh
CFLAGS="-O2 -g -DLIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN -DLIS_ILUTP_EXPERIMENTAL_DIRECT_FP32" ./configure
```

```text
-i fgmres -p ilut -ilutp 2 -ilutp_full 0 -ilutp_threshold 0
-ilutp_symbolic 2 -ilutp_md 2 -ilutp_reuse 0 -scale none
-ilutp_full_limit 402653184
```

Use a smaller cap as appropriate for the actual available memory.
The example is 3 GiB of int32+FP32 factor payload in a nominal 4 GiB
environment, not a proven RSS limit. The cap is combined off-diagonal
entries; the input pattern must fit. All original structural positions
are kept; the bounded heuristic allocates a fixed quota of optional
complete-reach entries to each lower row, then transposes it for U.
Masked elimination avoids stale workspace and writes directly into
packed FP32 storage, using rounded L and U coefficients for updates.
The dense arithmetic workspace, inverse pivots, substitutions and
FGMRES arithmetic are FP64. No full-size FP64 coefficient arrays are
allocated in packed mode. There is no pivoting, no fixed-pattern
refresh, no parallel numeric factorization or parallel substitution.

CI compares original pattern retention, entry caps, ordinary FGMRES
solutions against original operator residual and known solution error,
and full-pattern equivalence at small generous caps in both precisions.
It also exercises the existing complete direct FP32 and ND paths.
A positive diagonally dominant grid, alternating-sign diagonal grid,
and shifted 3D Poisson (diagonal 6.01, off-diagonal -1) are used.
The serial benchmark uses 20^3 and 30^3 Poisson grids, MD and guarded
ND, 1x/4x/16x input off-diagonal cap, FP64 and FP32, three independent
process repetitions per combination (72 processes). The residual
threshold is 1e-12; the known-solution threshold for Poisson is 1e-9
rather than the 1e-11 for the better-conditioned cases. Reports include
setup/solve time, iterations, actual fill and process peak RSS.

Fixed uniform quota and full-fill ordering are not optimal and may
leave budget unused. Symbolic traversal still visits complete reach.
The numerical algorithm is approximate and can break down or fail to
converge on harder indefinite matrices. These synthetic tests do not
certify Frequency or any real FEA model. No private inputs bundled.
