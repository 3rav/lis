# Experimental independent flexible SPAI directions on the signed Schur operator

This stacked example extends SIGNED_CA_NORMAL.md without modifying the
FGCRO-DR core. The application-linked preconditioner registered as
`sgncaspai` alternates successful nonzero flexible applications between
the existing `signedca` path and a candidate sparse approximate inverse
direction. At every other successful application, try a separate direction
`d=M v` with M fitted directly to S M approximately I, not to the normal
operator H. Fit at most eight entries per column, bounded 64 MiB conservative
setup payload, normalized local least squares with ridge, mean squared defect
<=0.25 and all columns represented. Failed setup retains the existing CA path.
Both the library and this example use the same private SPAI fitting kernel.

For a proposed SPAI direction, compute h=S d and
alpha=(v^T h)/(h^T h). Return alpha*d only if finite and predicted squared
residual decreases by more than 1e-4 relatively. Otherwise take the unchanged
CA path. The local gate is a heuristic, not a guarantee of outer progress.
The native flexible Arnoldi core computes its own image S*z_j; the W/Z
relation and harmonic extraction are not changed. The chosen direction is
one separate outer column, not the sum of CA and SPAI directions and not a
block Arnoldi step with two columns for the same residual. This is reduced
operator SPAI, not yet the historical independently lifted full-system SPAI.

Opt in with `-i fgcrodr -p sgncaspai -scale none`; ordinary
`signedca` remains unchanged. Same real FP64 int32 CSR, generation,
partition/mode and nonconcurrent context requirements as signedca.
Alternation is per context and successful application (zero applications
also advance its counter); no global state or new public ABI. Scratch
vectors already owned by signedca are reused. The SPAI trial costs one
signed-operator product when reached. The outer solver then computes its
own image. Diagnostics count SPAI trials/acceptances, CA-path directions,
CA cycles and signed products **inside** the preconditioner; they exclude
outer Arnoldi, recycling/true residual products, normal hierarchy products,
setup and total runtime. No total-SpMV or time speedup is implied.

## Qualification

Portable regression covers 64 signed tridiagonal matrices, independent
actual residual check and 192 rejection cases (zero/nonfinite input and
zero direction); native regression compares none, signedca and sgncaspai
on identical reduced 256/1152-row manufactured models, checks activation,
separate accepted directions, failed input/generation rollback, and reports
inner work and original residual. Tests and ASan/UBSan are added to CI.
Prior native CI on both manufactured models reported 6 outer steps versus
5 for signedca, 3 versus 5 CA cycles, and 12 versus 15 inner signed products.
Total cost including setup was not improved on the later larger benchmark.
Keep this optional and experimental. Combined-patch native CI is required.
No private data or full physical-space block enrichment.
