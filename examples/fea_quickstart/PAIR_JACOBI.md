# Optional symmetric pair-block Jacobi USERDEF example

This deliberately narrow, application-linked example recovers normalized 2x2
pivot arithmetic from RFC #269 (`bk_ldlt.c`, `packed_ldlt.c`). It is
**block Jacobi** with disjoint 1x1/2x2 principal blocks, not LDLT, incomplete
LDLT, a contact algorithm, or a built-in solver. No multifrontal, symbolic
ordering, supernodal, SIMD or disk-cache implementation is included.

Register once with `fea_pair_register()` after `lis_initialize()`, before setting:

    -i fgmres -p pairjacobi -scale none

GMRES is also supported. Use an assembled real-double non-MPI CSR with strictly
sorted unique columns and exact mirrored entries (including explicit zeros).
The matrix is not modified. Missing diagonal entries are treated as zero.
The greedy pairing is deterministic for a fixed equation ordering, not a
maximum matching or Bunch-Kaufman elimination. Zero-zero pairs are attempted
before zero-nonzero pairs. For nonzero diagonals both rows must be weak relative
to the maximum of their complete off-diagonal rows, and the shared edge must
be at least half of both maxima. All candidate blocks need a finite inverse
and a local reciprocal infinity-norm condition estimate of at least
sqrt(DBL_EPSILON). For two nonzero diagonals the block estimate must not be
worse than that of the corresponding diagonal block, apart from roundoff.
These are local heuristics, not convergence or global conditioning guarantees.
Unmatched zero diagonals fail setup; an admissible matching can still be missed.

The normalized determinant and inverse use double, fma, frexp and scalbn;
extended precision is not required. Unrepresentable coefficients and nonfinite
intermediate products are rejected conservatively. Setup has O(n) auxiliary
storage and binary searches for symmetry checks. Apply has O(n) storage/work
and no allocation, and commits the output only on success. A shared context
is not concurrently callable. Matrix generations are checked before apply;
rebuild after marking matrix changes. CG and preconditioned MINRES are not
supported because the inverse can be indefinite. Independent original-system
residual checks remain necessary.

## Public regression

In a configured real-double serial LIS tree:

    ./libtool --tag=CC --mode=link cc -std=c99 -DHAVE_CONFIG_H -I. -Iinclude -O2 -Wall -Wextra -Werror examples/fea_quickstart/test_pair_jacobi.c src/liblis.la -lm -o /tmp/test_pair_jacobi
    /tmp/test_pair_jacobi

The regression generates a public 4096-equation algebraic model of coupled
indefinite pairs with zero diagonals. It checks that scalar Jacobi does not
produce a certified solution while pair Jacobi succeeds. A local Linux FP64
run gave BREAKDOWN for scalar Jacobi and 5 FGMRES iterations with relative
residual 5.99975e-13 for pair Jacobi. This is a reproducible algebraic
surrogate, not a full CalculiX contact analysis. Iteration counts are not a
cross-platform performance guarantee.

Additional tests cover normalized inverses at extreme scales, singular and
near-singular blocks, zero-zero preference, conditioning-based rejection,
nonsymmetry, invalid options, aliasing, nonfinite RHS, stale generations,
GMRES/FGMRES, and independent residual checks. The ordinary FGMRES iteration
limit reports the already-formed explicit residual without callback reentry;
a deliberately failing USERDEF callback tests preservation of error handling.
No internal header is needed for the example tests.

## Limitations from private contact replay

In a local pilot of 15 private symmetric CalculiX contact snapshots (60,265
equations each), old and revised pair Jacobi both failed to certify any
solution with a 100-iteration FGMRES budget, with or without external Ruiz
scaling. The revised conservative selection reduces the worst degradation
but does not solve the contact problem. For example, without scaling:

| Snapshot | Scalar Jacobi residual | Old pair residual | Revised pair residual |
|---|---:|---:|---:|
| 2 | 0.377 | 0.376 | 0.362 |
| 3 | 0.0762 | 0.562 | 0.0805 |

The revised ordinary MAXITER path reported a finite residual in all 30 new
pair trials. Private data are not distributed, so the public regression,
rather than the private pilot, is the reproducible acceptance test. No
contact speedup or robustness improvement over established preconditioners
is claimed. Further work on composition or incomplete factorization needs
independent qualification before a contact solver profile is proposed.

For actual sparse incomplete factorization and bounded dynamic local pivoting,
see [BLOCK_ILDL.md](BLOCK_ILDL.md). Pair Jacobi remains the baseline example.
