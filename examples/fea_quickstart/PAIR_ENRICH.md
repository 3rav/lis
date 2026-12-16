# Experimental two-direction physical residual enrichment before FGCRO-DR

Independent experimental comparison of lifted Schur CA and full-space SPAI. On the original signed system A x=b,
from zero initial iterate, construct a physical direction by reducing b with
signed Schur, applying the existing signedca to the retained right hand side,
then lifting with the matching elimination work. Construct an independent
full-space SPAI direction M_A b using the bounded fitting kernel on A itself,
not on S or H. For the experiment, full-space setup must pass mean squared
defect <=.25 and represent every column; otherwise the fixture fails. A real
application should skip unavailable optional directions.

Solve the two-column residual minimization in span(p_CA,p_SPAI). Compute each
image independently, normalize, apply twice modified Gram-Schmidt to the
second normalized image, and treat image rank as one when its orthogonal
remainder is <=1e-12. Form the two single-direction trials and the joint
trial, recompute their actual physical residuals in long double, and keep
the best decreasing result. Reject nonfinite or negligible improvement;
no publication on failure. In exact arithmetic a valid joint minimum cannot
be worse than either single direction. Finite precision may choose a single
instead. Up to five full A products in the projection (two image products,
three independent certifications), plus the separate physical residual
before reduction and final certification. Four n-vector scratch payload;
strict sorted finite CSR, n<=250000, nnz<=6000000, no overlapping arrays.
No global normal matrix for this projection. No total RSS guarantee.

Solve the remaining physical residual using the existing signed reduction and
native FGCRO-DR with signedca, lift and add the correction, independently
certify the original system. This is a genuine simultaneous two-direction
initial residual minimization, NOT multi-column Arnoldi inside FGCRO-DR,
NOT repeated multi-preconditioned GCR, NOT a change to harmonic recycling.
The ordinary solver path and ABI are unchanged. Test compares baseline,
CA-only, full-SPAI-only and joint warm correction on identical original
public synthetic models (256 and 1152 rows). Report initial/final physical
residual, selected direction(s), rank, projection products, outer iterations,
CA cycles/inner S products and phase/total time. Total timing includes the
fresh reduction, setup, full-space SPAI fitting if selected, solve, lift,
certification and cleanup. No timing threshold and no claim of speedup.

Local strict C99 and ASan/UBSan/leak portable test passed: 256 independent
rank-two exact-span models and 1024 dependent/zero/nonfinite edge cases,
maximum rank-two relative residual 1.5677597591095253e-16. The joint result
was no worse than either independently certified single in all 256 cases.
Prior native CI passed all eight solves. Joint versus CA-only initial
physical residual improved by 0.0012% and 0.221% on the 256/1152-row models,
with no outer iteration benefit over CA-only. Keep as an experimental
reference, not a recommended default. Combined native CI remains required.
No real contact qualification.
