#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "fea_pair_ldlt.h"
#include "lislib.h" /* Internal lifecycle regression only. */
#include <stdio.h>

#define CHECK(c) do { if (!(c)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#c); return 1; } } while (0)

static LIS_MATRIX matrix(const double a[16])
{
    LIS_MATRIX A=NULL;
    LIS_INT *ptr,*col, i,j,k=0;
    LIS_SCALAR *v;
    if (lis_matrix_create(LIS_COMM_WORLD,&A) ||
        lis_matrix_set_size(A,0,4) ||
        lis_matrix_malloc_csr(4,16,&ptr,&col,&v)) return NULL;
    for (i=0;i<4;i++) {
        ptr[i]=k;
        for (j=0;j<4;j++) { col[k]=j; v[k++]=a[4*i+j]; }
    }
    ptr[4]=k;
    if (lis_matrix_set_csr(k,ptr,col,v,A) || lis_matrix_assemble(A)) {
        lis_matrix_destroy(A); return NULL;
    }
    return A;
}

static int solve_test(LIS_MATRIX A,const char *opts)
{
    LIS_VECTOR b=NULL,x=NULL,exact=NULL;
    LIS_SOLVER s=NULL;
    LIS_INT i,j,k,it;
    long double rr=0,bb=0;
    CHECK(!lis_vector_duplicate(A,&b));
    CHECK(!lis_vector_duplicate(A,&x));
    CHECK(!lis_vector_duplicate(A,&exact));
    for (i=0;i<4;i++) exact->value[i]=(double)(i+1);
    CHECK(!lis_matvec(A,exact,b));
    CHECK(!lis_vector_set_all(0,x));
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option((char *)opts,s));
    CHECK(!lis_solve(A,b,x,s));
    CHECK(!lis_solver_get_iter(s,&it));
    CHECK(it>0 && it<=4);
    for (i=0;i<4;i++) {
        long double e=b->value[i];
        for (k=A->ptr[i];k<A->ptr[i+1];k++) {
            j=A->index[k]; e-=(long double)A->value[k]*x->value[j];
        }
        rr+=e*e; bb+=(long double)b->value[i]*b->value[i];
        CHECK(fabs(x->value[i]-exact->value[i])<1e-10);
    }
    CHECK(sqrtl(rr/bb)<1e-12);
    lis_solver_destroy(s);
    lis_vector_destroy(exact); lis_vector_destroy(x); lis_vector_destroy(b);
    return 0;
}

static int lifecycle_test(LIS_MATRIX A)
{
    LIS_SOLVER s=NULL;
    LIS_PRECON p=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    void *data=NULL;
    fea_pair_context *ctx;
    LIS_INT i;
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i fgmres -p pairldlt -scale none",s));
    CHECK(!lis_solver_set_matrix(A,s));
    CHECK(!lis_precon_create(s,&p));
    CHECK(!lis_precon_get_user_data(p,&data));
    ctx=data;
    CHECK(ctx && ctx->pairs==1);
    CHECK(ctx->row[0].mate==2 && ctx->row[2].mate==0);
    CHECK(ctx->row[1].mate==1 && ctx->row[3].mate==3);
    CHECK(!lis_vector_duplicate(A,&b));
    CHECK(!lis_vector_duplicate(A,&x));
    s->precon=p;
    for(i=0;i<4;i++) b->value[i]=i+1;
    CHECK(!fea_pair_apply(s,b,x));
    CHECK(fabs(x->value[0]-1.5)<1e-14);
    CHECK(fabs(x->value[2]-0.5)<1e-14);
    CHECK(fabs(x->value[1]-0.5)<1e-14);
    CHECK(fabs(x->value[3]+2.0)<1e-14);
    CHECK(!fea_pair_apply(s,b,b)); /* alias-safe */
    CHECK(fabs(b->value[0]-1.5)<1e-14 && fabs(b->value[2]-0.5)<1e-14);
    CHECK(!lis_vector_set_all(7,x));
    b->value[0]=NAN;
    CHECK(fea_pair_apply(s,b,x)==LIS_BREAKDOWN);
    for(i=0;i<4;i++) CHECK(x->value[i]==7);
    b->value[0]=1;
    CHECK(!lis_matrix_mark_values_changed(A));
    CHECK(fea_pair_apply(s,b,x)==LIS_ERR_ILL_ARG);
    for(i=0;i<4;i++) CHECK(x->value[i]==7);
    s->precon=NULL;
    CHECK(!lis_precon_destroy(p));
    lis_solver_destroy(s);
    lis_vector_destroy(b); lis_vector_destroy(x);
    return 0;
}

static int rejected(const double a[16],const char *opts,LIS_INT expected)
{
    LIS_MATRIX A=matrix(a);
    LIS_SOLVER s=NULL;
    LIS_PRECON p=NULL;
    CHECK(A);
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option((char *)opts,s));
    CHECK(!lis_solver_set_matrix(A,s));
    CHECK(lis_precon_create(s,&p)==expected && p==NULL);
    lis_solver_destroy(s); lis_matrix_destroy(A);
    return 0;
}

int main(int argc,char **argv)
{
    /* Nonadjacent pair, nonzero couplings to scalar blocks; indefinite. */
    const double a[16]={0,.1,2,0, .1,4,0,.2, 2,0,0,.1, 0,.2,.1,-2};
    const double nonsym[16]={0,0,2,0, 0,4,0,0, 1,0,0,0, 0,0,0,-2};
    const double singular[16]={0,0,0,0, 0,4,0,0, 0,0,1,0, 0,0,0,-2};
    const double diagonal[16]={1,0,0,0, 0,4,0,0, 0,0,1,0, 0,0,0,-2};
    double inv[3]={7,8,9};
    LIS_MATRIX A;
    CHECK(fea_pair_inverse(0,2,0,inv) && inv[0]==0 && inv[1]==.5 && inv[2]==0);
    CHECK(fea_pair_inverse(0,1e300,0,inv) && fabs(inv[1]*1e300-1)<1e-14);
    CHECK(fea_pair_inverse(0,1e-300,0,inv) && fabs(inv[1]*1e-300-1)<1e-14);
    inv[0]=7; inv[1]=8; inv[2]=9;
    CHECK(!fea_pair_inverse(1,1,1,inv) && inv[0]==7 && inv[1]==8 && inv[2]==9);
    CHECK(!fea_pair_inverse(NAN,1,0,inv));
    CHECK(!lis_initialize(&argc,&argv));
    CHECK(!fea_pair_register());
    A=matrix(a); CHECK(A);
    CHECK(!solve_test(A,"-i fgmres -p pairldlt -scale none -tol 1e-13 -maxiter 20 -restart 4 -print none"));
    CHECK(!solve_test(A,"-i gmres -p pairldlt -scale none -tol 1e-13 -maxiter 20 -restart 4 -print none"));
    CHECK(!lifecycle_test(A));
    lis_matrix_destroy(A);
    CHECK(!rejected(nonsym,"-i fgmres -p pairldlt -scale none",LIS_ERR_ILL_ARG));
    CHECK(!rejected(singular,"-i fgmres -p pairldlt -scale none",LIS_BREAKDOWN));
    CHECK(!rejected(diagonal,"-i cg -p pairldlt -scale none",LIS_ERR_ILL_ARG));
    CHECK(!rejected(diagonal,"-i fgmres -p pairldlt -scale jacobi",LIS_ERR_ILL_ARG));
    A=matrix(diagonal); CHECK(A);
    CHECK(!solve_test(A,"-i fgmres -p pairldlt -scale none -tol 1e-13 -maxiter 20 -restart 4 -print none"));
    lis_matrix_destroy(A);
    lis_precon_register_free();
    lis_finalize();
    puts("PASS: symmetric pair kernels, GMRES/FGMRES, lifecycle and guards");
    return 0;
}
