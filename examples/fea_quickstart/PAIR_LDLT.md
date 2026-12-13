# Optional symmetric pair-block preconditioner example

This intentionally small application-linked USERDEF example recovers only the
normalized 2x2 pivot arithmetic from the experimental LDLT RFC #269
(`bk_ldlt.c`, `packed_ldlt.c`). It is **block Jacobi** with disjoint 1x1/2x2
principal blocks, not a global LDLT factorization, incomplete LDLT or a contact
algorithm. It has no multifrontal, symbolic ordering, supernodal, SIMD or disk
cache implementation. It introduces no core library, ABI or default changes.

Call `fea_pair_register()` once after `lis_initialize()`, before setting:

    -i fgmres -p pairldlt -scale none

GMRES is also supported. Use only a real double, non-MPI assembled CSR with
strictly sorted unique column indices and exact mirrored entries (including
explicit zeros). The implementation does not modify the matrix. Missing
diagonal entries are treated as zero. A greedy graph pairing tries zero
diagonals first, then weak diagonals using the Bunch–Kaufman alpha threshold
as a heuristic on the original matrix, not on a Schur complement. It selects
the largest available safe off-diagonal partner. Unpaired nonzero diagonals
use scalar inverses; an unmatched zero diagonal fails setup. The resulting
inverse may be indefinite: do not use CG or preconditioned MINRES.

Setup uses O(n) auxiliary memory and scans CSR with binary searches to check
symmetry. Apply uses O(n) work and no allocations. A shared context is not
concurrently callable. No numerical refresh, PSD reuse or automatic contact
classification is provided. Mark matrix changes via the LIS generation API
and rebuild the preconditioner; stale applies are rejected. Application must
independently check the original system residual. This example does not
guarantee convergence or improve all contact matrices.

Build in an already configured and built real-double serial LIS tree:

    ./libtool --tag=CC --mode=link cc -std=c99 -DHAVE_CONFIG_H -I. -Iinclude -O2 -Wall -Wextra -Werror examples/fea_quickstart/test_pair_ldlt.c src/liblis.la -lm -o /tmp/test_pair_ldlt
    /tmp/test_pair_ldlt

Regression covers a nonadjacent indefinite 2x2 pair, scalar negative pivots,
coupled blocks, GMRES/FGMRES, independent residual, alias-safe application,
stale generations, nonfinite RHS, singular local blocks, extreme scales,
nonsymmetry and unsupported options. No private FEA inputs are distributed.

## Scope of contact evidence

A local pilot replayed two difficult private symmetric CalculiX contact matrices
(60,265 equations each) with FGMRES, restart 80, 100-iteration budget,
no scaling, and tolerance 1e-8. Independent original-system residuals:

| Snapshot | Selected pairs | Pair-block residual | Scalar Jacobi residual |
|---|---:|---:|---:|
| 2 | 68 | 0.376 | 0.377 |
| 3 | 5792 | 0.562 | 0.0762 |

Both configurations reached the iteration limit in both cases. The USERDEF
reported residual was NaN at the iteration limit, so only the independently
computed finite residuals are shown. This example is **not** an effective
standalone contact recovery profile on these inputs. It demonstrates bounded
local pivot arithmetic for later composition with stronger preconditioners;
no contact speedup or robustness improvement is claimed. Private matrices
are not distributed. The reproducible regression above is the acceptance test.
