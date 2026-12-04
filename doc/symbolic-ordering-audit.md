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
