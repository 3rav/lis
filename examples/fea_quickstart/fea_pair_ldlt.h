/* Application-linked example: bounded symmetric 1x1/2x2 block Jacobi.
 * The normalized determinant and block inverse follow PR #269
 * (experimental/native-ldlt/bk_ldlt.c and packed_ldlt.c).
 * No multifrontal elimination or global factorization is performed.
 */
#ifndef FEA_PAIR_LDLT_H
#define FEA_PAIR_LDLT_H
#include "lis.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(_COMPLEX) || defined(_LONG__DOUBLE) || defined(USE_MPI)
#error "This example requires a non-MPI real double LIS build."
#endif

typedef struct {
    LIS_INT mate;
    double diag, cross;
} fea_pair_row;

typedef struct {
    LIS_MATRIX A;
    LIS_INT n, pairs;
    LIS_UNSIGNED_INT structure, values;
    fea_pair_row *row;
    double *work;
} fea_pair_context;

/* Reject rather than silently round a nonzero inverse coefficient to zero. */
static int fea_pair_double(long double v, double *out)
{
    double d;
    if (!isfinite(v) || fabsl(v) > DBL_MAX) return 0;
    d = (double)v;
    if (v != 0 && d == 0) return 0;
    *out = d;
    return 1;
}

/* Transactional inverse of a symmetric block. Scale first, as in #269.
 * The tolerance is deliberately based on double output precision.
 * This is a local cancellation guard, not a global pivoting criterion.
 */
static int fea_pair_inverse(double a, double b, double c, double out[3])
{
    long double aa = a, bb = b, cc = c, s, det;
    double tmp[3];
    if (!out || !isfinite(a) || !isfinite(b) || !isfinite(c)) return 0;
    s = fmaxl(fabsl(aa), fmaxl(fabsl(bb), fabsl(cc)));
    if (s == 0) return 0;
    aa /= s; bb /= s; cc /= s;
    det = fmal(aa, cc, -bb * bb);
    if (!isfinite(det) ||
        fabsl(det) <= 8 * DBL_EPSILON * (fabsl(aa * cc) + bb * bb))
        return 0;
    if (!fea_pair_double((cc / det) / s, &tmp[0]) ||
        !fea_pair_double((-bb / det) / s, &tmp[1]) ||
        !fea_pair_double((aa / det) / s, &tmp[2])) return 0;
    memcpy(out, tmp, sizeof tmp);
    return 1;
}

static void fea_pair_free(fea_pair_context *p)
{
    if (!p) return;
    free(p->row);
    free(p->work);
    free(p);
}

/* Find a column in a validated, strictly sorted CSR row. */
static LIS_INT fea_pair_find(LIS_MATRIX A, LIS_INT i, LIS_INT j)
{
    LIS_INT lo = A->ptr[i], hi = A->ptr[i+1];
    while (lo < hi) {
        LIS_INT mid = lo + (hi-lo)/2;
        if (A->index[mid] < j) lo = mid+1;
        else hi = mid;
    }
    return lo < A->ptr[i+1] && A->index[lo] == j ? lo : -1;
}

static LIS_INT fea_pair_create(LIS_SOLVER solver, LIS_PRECON precon)
{
    LIS_MATRIX A = solver->A;
    fea_pair_context *p = NULL;
    double *diag = NULL;
    LIS_INT i, j, k, q, pass, rc = LIS_ERR_ILL_ARG;
    const long double alpha = (1 + sqrtl(17.0L))/8;
    if (!A || A->matrix_type != LIS_MATRIX_CSR || A->is_splited ||
        A->is_scaled || A->n <= 0 || A->n != A->gn || A->is != 0 ||
        A->nnz < 0 || !A->ptr || (A->nnz && (!A->index || !A->value)) ||
        solver->options[LIS_OPTIONS_SCALE] != LIS_SCALE_NONE ||
        solver->options[LIS_OPTIONS_PRECISION] != LIS_PRECISION_DEFAULT ||
        solver->options[LIS_OPTIONS_ADDS] ||
        (solver->options[LIS_OPTIONS_SOLVER] != LIS_SOLVER_FGMRES &&
         solver->options[LIS_OPTIONS_SOLVER] != LIS_SOLVER_GMRES))
        return rc;
    if ((uintmax_t)A->n > SIZE_MAX/sizeof(fea_pair_row) ||
        (uintmax_t)A->n > SIZE_MAX/sizeof(double)) return rc;
    /* Check every row boundary and index before doing any binary searches. */
    if (A->ptr[0] != 0 || A->ptr[A->n] != A->nnz) return rc;
    for (i=0; i<A->n; ++i) {
        if (A->ptr[i] < 0 || A->ptr[i] > A->ptr[i+1] ||
            A->ptr[i+1] > A->nnz) return rc;
        for (k=A->ptr[i]; k<A->ptr[i+1]; ++k) {
            j=A->index[k];
            if (j<0 || j>=A->n || !isfinite(A->value[k]) ||
                (k>A->ptr[i] && A->index[k-1]>=j)) return rc;
        }
    }
    p = calloc(1,sizeof *p);
    if (!p) return LIS_OUT_OF_MEMORY;
    p->A=A; p->n=A->n;
    p->row=calloc((size_t)p->n,sizeof *p->row);
    p->work=malloc((size_t)p->n*sizeof *p->work);
    diag=calloc((size_t)p->n,sizeof *diag);
    if (!p->row || !p->work || !diag) { rc=LIS_OUT_OF_MEMORY; goto fail; }
    for (i=0; i<p->n; ++i) {
        p->row[i].mate=-1;
        for (k=A->ptr[i]; k<A->ptr[i+1]; ++k) {
            j=A->index[k];
            if (j==i) { diag[i]=A->value[k]; continue; }
            q=fea_pair_find(A,j,i);
            if (q<0 || A->value[k]!=A->value[q]) goto fail;
        }
    }
    /* Greedy disjoint graph pairing: zero diagonals first, then weak
     * diagonals. The BK alpha threshold is only a pairing heuristic;
     * this does not implement Bunch-Kaufman on a global Schur matrix.
     * Each candidate is checked before it is accepted. No dense n*n work.
     */
    for (pass=0; pass<2; ++pass) {
        for (i=0; i<p->n; ++i) {
            LIS_INT best=-1;
            double strength=0, inv[3], chosen[3]={0,0,0};
            if (p->row[i].mate>=0 || ((diag[i]==0) != (pass==0))) continue;
            for (k=A->ptr[i]; k<A->ptr[i+1]; ++k) {
                double edge=A->value[k], mag=fabs(edge);
                j=A->index[k];
                if (j==i || p->row[j].mate>=0 || mag<=strength ||
                    fabsl(diag[i])>=alpha*mag) continue;
                if (!fea_pair_inverse(diag[i],edge,diag[j],inv)) continue;
                best=j; strength=mag;
                memcpy(chosen,inv,sizeof chosen);
            }
            if (best>=0) {
                p->row[i]=(fea_pair_row){best,chosen[0],chosen[1]};
                p->row[best]=(fea_pair_row){i,chosen[2],chosen[1]};
                ++p->pairs;
            }
        }
    }
    for (i=0; i<p->n; ++i) {
        double inv;
        if (p->row[i].mate>=0) continue;
        if (diag[i]==0 || !fea_pair_double(1.0L/diag[i],&inv)) {
            rc=LIS_BREAKDOWN; goto fail;
        }
        p->row[i]=(fea_pair_row){i,inv,0};
    }
    rc=lis_matrix_get_generation(A,&p->structure,&p->values);
    if (rc) goto fail;
    rc=lis_precon_set_user_data(precon,p);
    if (rc) goto fail;
    free(diag);
    return LIS_SUCCESS;
fail:
    free(diag);
    fea_pair_free(p);
    return rc;
}

static LIS_INT fea_pair_apply(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x)
{
    void *data=NULL;
    fea_pair_context *p;
    LIS_UNSIGNED_INT structure, values;
    LIS_INT i, rc;
    if (!solver || !solver->precon || !b || !x) return LIS_ERR_ILL_ARG;
    rc=lis_precon_get_user_data(solver->precon,&data);
    if (rc) return rc;
    p=data;
    if (!p || solver->A!=p->A || b->n!=p->n || x->n!=p->n ||
        b->gn!=p->n || x->gn!=p->n || !b->value || !x->value)
        return LIS_ERR_ILL_ARG;
    rc=lis_matrix_get_generation(p->A,&structure,&values);
    if (rc) return rc;
    if (structure!=p->structure || values!=p->values) return LIS_ERR_ILL_ARG;
    for (i=0; i<p->n; ++i) {
        fea_pair_row r=p->row[i];
        double v=b->value[i];
        if (!isfinite(v)) return LIS_BREAKDOWN;
        if (r.mate==i) {
            double y=r.diag*v;
            if (!isfinite(y)) return LIS_BREAKDOWN;
            p->work[i]=y;
        } else {
            double w=b->value[r.mate];
            long double y;
            if (!isfinite(w)) return LIS_BREAKDOWN;
            y=(long double)r.diag*v+(long double)r.cross*w;
            if (!isfinite(y) || fabsl(y)>DBL_MAX) return LIS_BREAKDOWN;
            p->work[i]=(double)y;
        }
    }
    memcpy(x->value,p->work,(size_t)p->n*sizeof *p->work);
    return LIS_SUCCESS;
}

static LIS_INT fea_pair_destroy(LIS_PRECON precon)
{
    void *data=NULL;
    LIS_INT rc=lis_precon_get_user_data(precon,&data);
    if (rc) return rc;
    fea_pair_free(data);
    return lis_precon_set_user_data(precon,NULL);
}

/* The inverse is real symmetric, so the adjoint is the same operation.
 * Register once in the application, not as a built-in LIS option.
 */
static LIS_INT fea_pair_register(void)
{
    return lis_precon_register_ex("pairldlt",fea_pair_create,fea_pair_apply,
                                 fea_pair_apply,fea_pair_destroy);
}
#endif
