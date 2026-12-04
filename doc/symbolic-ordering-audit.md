# Standalone symbolic ordering audit

Research tool, not an installed solver API or production input parser.
Compare symbolic full-LU fill for a structurally symmetric, sorted, unique
int32 CSR graph. The count excludes the diagonal and includes both
triangular factors. The elimination reach uses O(n) auxiliary memory
without allocating the filled factors. A cap failure reports a lower
bound rather than an exact count. Minimum degree can separately fail
during ordering because of its fill cap or another error.

With a configured real-double int32 non-MPI LIS build:

```bash
gcc -O2 -ffunction-sections -fdata-sections -Wl,--gc-sections \
  -I BUILD/include -I SOURCE/src/precon tools/lis_ordering_audit.c \
  -lm -o ordering_audit
python tools/prepare_ordering_graph.py A.mtx A.graph --rcm-output A.rcm
./ordering_audit A.graph natural 512000000
./ordering_audit A.graph rcm 512000000 A.rcm
./ordering_audit A.graph md 512000000 A.md.perm
python tools/test_ordering_audit.py ./ordering_audit
```

Replace BUILD and SOURCE with local paths. NumPy and SciPy are used only
by the reference scripts. Graph preparation preserves stored positions,
symmetrizes the structural graph and removes diagonal entries. The
binary input format is native-endian int32 n, nnz, row offsets and
column indices. Only trusted locally prepared graphs should be passed
to the C audit. The C program checks row syntax, structural symmetry,
permutation validity and numeric fill-cap syntax. RCM uses SciPy's ordering,
not LIS's own RCM implementation. RCM timing in the C program measures
loading the permutation, not computing it.

For optional nested dissection using a current int32 METIS 5.x library,
compile with `-DHAVE_METIS5` and link `-lmetis` (header metis.h must be
available). The legacy `-DHAVE_METIS4` mode instead requires the
seven-argument METIS_NodeND API and an int32 METIS 4.x library. Do not
mix the two ABIs. Then run:

```bash
./ordering_audit A.graph nd 512000000 A.nd.perm
python tools/test_ordering_audit.py ./ordering_audit --metis
```

The optional output permutation uses new-to-old indexing. The public
test independently counts fill by explicit clique elimination on
small connected graphs and checks cap rejection. Run
`python tools/test_ordering_invalid.py ./ordering_audit` for malformed
input and empty graph checks. This is a symbolic
prediction for no-pivot complete-fill LU, not a proof of numerical
stability or solve convergence. Symmetrizing a graph for analysis
does not change the actual operator supplied to a numerical solver.
Factor entries times 12 bytes is a lower-bound payload estimate for
int32 indices and FP64 values, not process RSS. A large symbolic cap
does not authorize an equally large numerical allocation.

No private engineering data, permutations or measurements are included.
The tools do not introduce a METIS dependency into LIS itself.


## Numerical reference

With a built static real-double int32 non-MPI LIS library, compile:

```bash
gcc -O2 -fopenmp -I BUILD/include -I BUILD tools/lis_ordered_worker.c \
  BUILD/src/.libs/liblis.a -lm -o ordered_worker
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 \
  python tools/numeric_order_audit.py ./ordered_worker A.mtx A.nd.perm --log nd.log
```

Omit `-fopenmp` for a library built without OpenMP. The driver applies
an external symmetric new-to-old permutation, creates a manufactured
right-hand side, disables internal MD, and uses the existing symbolic
full LU implementation with a 64 million off-diagonal entry guard.
It certifies both original-operator residual and known solution error
after undoing the permutation. The worker's binary input protocol is
for trusted local inputs produced by the Python driver only. For
`--binary` input, the matrix file must contain native-endian int32
dimension, entry count, row offsets and column indices, followed by
FP64 values. The actual operator must meet the existing symbolic LU
structural and numerical requirements.

The worker setup timer excludes the external ordering and permutation,
and its reported RSS does not include the Python parent. Compare full
end-to-end costs separately; the guard is not a hard memory cap.
This is a linear-system reference experiment, not a native ND option,
eigensolver, or guarantee that any given ordering is numerically stable.


## Dependency-level shape

To estimate the parallelism exposed by a complete-fill permutation
without storing its factor pattern, run:

```bash
gcc -O2 -Wall -Wextra -Werror tools/lis_level_shape_audit.c -o level_shape_audit
python tools/test_level_shape.py ./level_shape_audit
timeout 120 ./level_shape_audit A.graph A.nd.perm
```

The independent test computes symbolic clique elimination on small
graphs, including disconnected vertices, and compares fill counts and
all reported level statistics for natural and shuffled orders.
The C audit computes the longest dependency chain in row count,
maximum level width, and numbers of rows on levels of width at
least 4 or 8. These correspond to the current narrow-level grouping
thresholds for two and four threads, respectively. It traverses the
full symbolic reach and allocates only O(n) auxiliary memory in
addition to the input graph; use an external timeout for large or
dense graphs. It is not a bound on elapsed factorization time, work,
memory bandwidth, or actual parallel speedup. Different levels and
rows can have radically different arithmetic costs.
