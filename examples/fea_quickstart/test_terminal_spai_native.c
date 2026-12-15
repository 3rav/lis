/* Public stalled-hierarchy fixture, derived from stage 101. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG) || defined(LIS_ENABLE_OPENCL)
#error "Requires non-MPI, real FP64 int32, non-OpenCL LIS"
#endif
extern LIS_INT lis_mfamg_terminal_spai_info_for_test(LIS_PRECON,int *,unsigned long *,unsigned long *);
#define CHECK(x) do { if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);goto cleanup;} } while(0)
int main(int argc,char **argv)
{
    const int n=1152,part=8;
    int i,k=0,rc=1,active=0,expected=0;
    unsigned long attempts=0,accepted=0;
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,v=NULL,alias=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT *p=NULL,*j=NULL,*labels=NULL,it=0,status=-1;
    LIS_SCALAR *a=NULL;
    long double rr=0,bb=0;
    const char *opt=getenv("LIS_MFAMG_TERMINAL_SPAI");
    expected=opt&&strcmp(opt,"1")==0;
    if(lis_initialize(&argc,&argv))return 1;
    labels=malloc((size_t)n*sizeof *labels);
    CHECK(labels);
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
    CHECK(!lis_matrix_set_size(A,0,n));
    CHECK(!lis_matrix_malloc_csr(n,3*n-2,&p,&j,&a));
    for(i=0;i<n;i++){
        p[i]=k;labels[i]=i/part;
        if(i){j[k]=i-1;a[k++]=-1;}
        j[k]=i;a[k++]=2.005;
        if(i+1<n){j[k]=i+1;a[k++]=-1;}
    }
    p[n]=k;
    CHECK(!lis_matrix_set_csr(k,p,j,a,A));
    p=NULL;j=NULL;a=NULL;
    CHECK(!lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b));CHECK(!lis_vector_duplicate(A,&x));
    CHECK(!lis_vector_duplicate(A,&v));CHECK(!lis_vector_duplicate(A,&alias));
    for(i=0;i<n;i++){b->value[i]=1+.125*(i%7);v->value[i]=1;}
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i fgmres -p ca-mfamg -scale none -print none -tol 1e-10 -maxiter 300 -restart 40 -mfamg_fine_agg_factor 2 -mfamg_vcycle_smooth_steps 2 -mfamg_block_size 1",s));
    CHECK(!lis_solver_set_amg_coarse_basis(s,1,&v));
    CHECK(!lis_solver_set_mfamg_contact_partition(s,n,labels));
    CHECK(!lis_solver_set_matrix(A,s));CHECK(!lis_precon_create(s,&pc));
    s->precon=pc;
    CHECK(!lis_psolve(s,b,x));
    CHECK(!lis_mfamg_terminal_spai_info_for_test(pc,&active,&attempts,&accepted));
    CHECK(active==expected);
    CHECK(expected?(attempts>0&&accepted>0):(attempts==0&&accepted==0));
    CHECK(!lis_vector_copy(b,alias));CHECK(!lis_psolve(s,alias,alias));
    CHECK(!memcmp(x->value,alias->value,(size_t)n*sizeof(double)));
    s->precon=NULL;CHECK(!lis_precon_destroy(pc));pc=NULL;
    CHECK(!lis_vector_set_all(0,x));
    (void)lis_solve(A,b,x,s);
    CHECK(!lis_solver_get_status(s,&status));CHECK(!lis_solver_get_iter(s,&it));
    for(i=0;i<n;i++){
        long double e=b->value[i];
        for(k=A->ptr[i];k<A->ptr[i+1];k++)e-=(long double)A->value[k]*x->value[A->index[k]];
        rr+=e*e;bb+=(long double)b->value[i]*b->value[i];
    }
    printf("TERMINAL_SPAI active=%d attempts=%lu accepted=%lu status=%d iterations=%d physical_residual=%.17Lg\n",
           active,attempts,accepted,(int)status,(int)it,sqrtl(rr/bb));
    CHECK(status==LIS_SUCCESS&&isfinite(rr)&&bb>0&&sqrtl(rr/bb)<1e-8L);
    rc=0;
cleanup:
    if(pc){if(s)s->precon=NULL;lis_precon_destroy(pc);}
    if(s)lis_solver_destroy(s);
    if(alias)lis_vector_destroy(alias);
    if(v)lis_vector_destroy(v);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(p)lis_free(p);
    if(j)lis_free(j);
    if(a)lis_free(a);
    free(labels);lis_finalize();return rc;
}
