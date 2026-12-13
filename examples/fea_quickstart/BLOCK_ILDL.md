# Bounded symmetric incomplete LDLT and local BK/Schwarz examples

This is a deliberately bounded recovery of numerical ideas from RFC #269.
No multifrontal solver, global direct factorization engine, supernodal graph,
new external dependency, installed API, default or built-in preconditioner
is introduced. These application-linked examples require real-double non-MPI
assembled unscaled unsplit sorted symmetric CSR with exact mirrored entries.
No contact law or automatic contact classification is implemented.
CG and preconditioned MINRES are not supported: the factors may be indefinite.

## Threshold block ILDL

Include `fea_block_ildl.h`, register once with `fea_ildl_register()`, and use

    -i fgmres -p blockildl -scale none

GMRES is supported as well. This is a genuine sparse incomplete factorization:
static disjoint 1x1/2x2 principal blocks selected by the conservative pair
Jacobi heuristic; optional caller permutation or reverse order; left-looking
Schur updates using retained columns; threshold dropping and a per-column
cap on retained blocks; triangular forward/backward application with
block-diagonal inverse. It is not global dynamic Bunch-Kaufman elimination.
Scalar-scalar factors store one value; blocks touching paired equations
store up to three additional values in a separate packed array.

The explicit `fea_ildl_options` carries limits for retained blocks per column,
total retained blocks, update count, multiplier/Schur growth, dropping,
pivot floor, and optional new-to-old ordering. The registered example uses
64 blocks/column, 4,000,000 retained blocks, 600,000,000 block updates,
drop 1e-4, relative pivot floor 1e-3, growth limit 1e10. Shifts of unsafe
small pivots modify only the preconditioner, not A. The growth estimate is
a local column-scale diagnostic, not a condition-number bound or stability
proof. A missing admissible pair, exhausted budget or unsafe factorization
can cause setup failure. Limits count factor blocks and update operations,
not process RSS or wall time. Factor growth uses bounded reallocations;
temporary allocation and allocator overhead are not included in the entry
cap. Setup has O(n) scratch in addition to retained factors.

`fea_ildl_refactor` uses the same matrix object and unchanged structure
generation; it retains the previous equation grouping, order and factor
graph, recomputes the numbers, and publishes only a successful candidate.
The ordering and dropping settings are ignored for fixed-graph refactor;
pivot and budget guards still apply. The old context is preserved on
failure, but it is not valid for a changed values generation.
`fea_ildl_rebuild` instead selects a new factor graph. Neither API
automatically refreshes a LIS USERDEF context.

## Local dynamic Bunch-Kaufman and overlapping Schwarz

`fea_local_bk.h` adapts the active-Schur pivot selection, symmetric swaps and
packed lower factor arithmetic of #269 for individual dense principal
patches of at most 128 equations. It uses actual dynamic 1x1 and 2x2 pivot
selection on the trailing local Schur matrix (not the static pairing
heuristic), checks multiplier and growth limits, rejects singular blocks
and does not change the supplied matrix. Its solve is allocation-free and
transactional with respect to the output.

`fea_patch_bk.h` uses these factors in weighted additive Schwarz:
each patch inverse is applied with symmetric inverse-square-root
membership weights on both sides. Explicit sorted unique patch indices
can overlap; every global equation must be covered. The caller supplies
member and packed-factor limits. The convenience `fea_patch_register()`
example uses contiguous 32-row cores and up to 8 rows of overlap at each
end; this is only an algebraic layout, not physical contact metadata.

    -i fgmres -p patchbk -scale none

The explicit patch build/rebuild functions support host-supplied partitions.
Setup rejects a singular patch, rather than silently shifting it.
All three preconditioners reject stale generations, and shared contexts
are not concurrently callable.

## Reproducible validation

In a configured real-double non-MPI LIS tree:

    ./libtool --tag=CC --mode=link cc -std=c99 -DHAVE_CONFIG_H -I. -Iinclude -O2 -Wall -Wextra -Werror examples/fea_quickstart/test_block_ildl.c src/liblis.la -lm -o /tmp/test_block_ildl
    /tmp/test_block_ildl

The regression generates a 2048-equation symmetric indefinite 2D coupled
pair model with zero diagonal and strong inter-pair coupling. Local FP64
measurements (one thread, restart 80, tolerance 1e-10):

| Preconditioner | Iterations | Independent relative residual |
|---|---:|---:|
| pairjacobi | 71 | 7.87e-11 |
| blockildl | 3 | 4.64e-11 |
| patchbk | 52 | 8.40e-11 |

These are iteration counts, not a speedup claim or a CalculiX contact
validation. Tests also cover nonadjacent 2x2 and swapped 1x1 BK pivots,
32 deterministic dense indefinite cases, local growth and singularity
guards, exact small sparse factorization, ordering and work budgets,
frozen-graph numerical refactor, symmetry of overlapping Schwarz,
aliasing, finite values, and stale generations. Local strict C99,
example ASan/UBSan and one/four-thread OpenMP tests passed.

## Private contact pilot and remaining limitations

On 15 symmetric CalculiX snapshots with 60,265 equations each, the threshold
ILDL profile with five external symmetric Ruiz scaling sweeps, restart 80,
200 iterations and independently checked physical tolerance 1e-8 solved
4/15. These are the four repeated-matrix snapshots, not four different
matrix structures. Example residuals: snapshot 2, 2.49e-5; snapshot 3, 1.00.
The patch Schwarz convenience layout solved 0/15 with 100 iterations.
This is not a robust general contact solver. Neither example should replace
established ILUTP or direct fallback by default. Previous full symbolic
ILUTP solved 15/15 but with a substantially stronger factorization.
Timings of the pilot are not controlled performance comparisons.
The private matrices are not distributed. Public regression is the
reproducible acceptance test.

Full sparse multifrontal assembly, supernodal elimination, cross-front
delayed pivoting, global symbolic ordering engines, disk caching and
architecture-specific SIMD from #269 are deliberately excluded in accordance
with the maintainer's earlier decision. Local dense pivoting and incomplete
sparse factorization are distinct paths. No claim is made that the original
full engine or every capability of RFC #269 is recovered.
