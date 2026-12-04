/* Experimental first numeric pass. GNU ld wrapping is test-only. */
#include "lis.h"
#include "lis_precon.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static int armed, fail_scratch, attempted, plan_builds;
static size_t rows;
extern void *__real_calloc(size_t,size_t);
void *__wrap_calloc(size_t n,size_t s)
{
    if(armed && s==sizeof(LIS_INT) && n==rows+1)++plan_builds;
    if(armed && s==sizeof(LIS_SCALAR) && n>rows && n%rows==0 && n/rows<=64) {
        ++attempted;
        if(fail_scratch)return NULL;
    }
    return __real_calloc(n,s);
}
#define CK(c) do {if(!(c)){fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#c);goto done;}}while(0)
#define OK(c) CK((c)==LIS_SUCCESS)
static int same(LIS_PRECON a,LIS_PRECON b,LIS_INT n)
{
    LIS_INT i;
    for(i=0;i<n;i++) {
        size_t l=(size_t)a->L->nnz[i],u=(size_t)a->U->nnz[i];
        if(a->ilut_perm[i]!=b->ilut_perm[i] ||
           a->D->value[i]!=b->D->value[i] ||
           l!=(size_t)b->L->nnz[i] || u!=(size_t)b->U->nnz[i])return 0;
        if(l && (memcmp(a->L->index[i],b->L->index[i],l*sizeof(LIS_INT)) ||
                 memcmp(a->L->value[i],b->L->value[i],l*sizeof(LIS_SCALAR))))return 0;
        if(u && (memcmp(a->U->index[i],b->U->index[i],u*sizeof(LIS_INT)) ||
                 memcmp(a->U->value[i],b->U->value[i],u*sizeof(LIS_SCALAR))))return 0;
    }
    return 1;
}
static int run(int ordering,int grid)
{
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;
    LIS_PRECON ref=NULL,p=NULL;
    LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT i,j,k,step,status,n=grid?1728:1024;
    int ret=1;
    char option[80];
    double start,setup;
    LIS_REAL bn,rn,tn,en;
    unsigned long long fill=0;
    rows=(size_t)n;
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));
    OK(lis_matrix_set_size(A,0,n));
    for(i=0;i<n;i++)for(j=0;j<n;j++){
        int edge=grid?(abs((int)(i%12-j%12))+abs((int)((i/12)%12-(j/12)%12))+abs((int)(i/144-j/144))==1):i/32==j/32;
        if(i==j||edge)OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?((i%2)?-8.0:8.0):0.001*(1+(i+2*j)%7),A));
    }
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 1000000 -ilutp_symbolic 1 -scale none -tol 1e-12 -maxiter 30 -print none",s));
    snprintf(option,sizeof(option),"-ilutp_md %d -ilutp_reuse 1",ordering);
    OK(lis_solver_set_option(option,s));OK(lis_solver_set_matrix(A,s));
    OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&t));OK(lis_vector_duplicate(A,&r));
    for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
    for(step=0;step<3;step++){
        if(step){for(k=0;k<A->nnz;k++)A->value[k]*=1.0+0.001*((k+step)%5);OK(lis_matrix_mark_values_changed(A));}
        OK(lis_solver_set_option("-ilutp_reuse 1",s));
        start=lis_wtime();OK(lis_precon_create(s,&ref));setup=lis_wtime()-start;
        printf("SETUP graph=%s md=%d reuse=1 step=%d seconds=%.9f\n",grid?"grid":"blocks",ordering,(int)step,setup);
        OK(lis_solver_set_option("-ilutp_reuse 2",s));
        attempted=0;fail_scratch=step==2;armed=1;
        start=lis_wtime();status=lis_precon_create(s,&p);setup=lis_wtime()-start;armed=0;
        OK(status);CK(ref&&p&&ref->ilutp_symbolic_valid&&p->ilutp_symbolic_valid);
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_INITIAL)
        if(!grid && omp_get_max_threads()>1 && omp_get_max_threads()<=64 && omp_get_num_procs()>1)CK(attempted>0);
#endif
        CK(same(ref,p,n));
#ifdef _OPENMP
        if(attempted && !grid) {
            /* An initial plan was built, even if scratch allocation failed.
             * No level-offset allocation is allowed on the first refresh. */
            plan_builds=0;fail_scratch=0;armed=1;
            status=lis_precon_update_ilut_frozen(s,p);armed=0;
            OK(status);CK(plan_builds==0&&same(ref,p,n));
            puts("PASS initial plan reused by first refresh");
#ifdef LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_REFRESH
            attempted=0;plan_builds=0;fail_scratch=1;armed=1;
            status=lis_precon_update_ilut_frozen(s,p);armed=0;fail_scratch=0;
            OK(status);CK(attempted>0&&plan_builds==0&&same(ref,p,n));
            puts("PASS adaptive refresh scratch failure uses serial fallback");
#endif
        }
#endif
        printf("SETUP graph=%s md=%d reuse=2 step=%d scratch_attempts=%d forced_fail=%d seconds=%.9f\n",grid?"grid":"blocks",ordering,(int)step,attempted,step==2,setup);
        fill=0;for(i=0;i<n;i++)fill+=(unsigned long long)p->L->nnz[i]+p->U->nnz[i];
        if(grid&&ordering==2)CK(fill==144534);
        OK(lis_matvec(A,t,b));OK(lis_vector_set_all(0,x));
        /* Compare ordinary and adjoint preconditioner applications
         * using identical factors and RHS, without changing the session. */
        s->precon=p;s->ilutp_reuse=1;
        OK(lis_psolve_ilut_csr(s,b,r));s->ilutp_reuse=2;
        OK(lis_psolve_ilut_csr(s,b,x));CK(!memcmp(x->value,r->value,(size_t)n*sizeof(LIS_SCALAR)));
        s->ilutp_reuse=1;OK(lis_psolveh_ilut_csr(s,b,r));s->ilutp_reuse=2;
        OK(lis_psolveh_ilut_csr(s,b,x));CK(!memcmp(x->value,r->value,(size_t)n*sizeof(LIS_SCALAR)));
        s->precon=NULL;puts("PASS triangular and adjoint reference equivalence");
        OK(lis_vector_set_all(0,x));
        OK(lis_solve_kernel(A,b,x,s,p));OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS);
        OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&isfinite(rn)&&rn/bn<1e-12);
        OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));CK(tn>0&&isfinite(en)&&en/tn<1e-11);
        printf("PASS initial graph=%s md=%d step=%d fill=%llu residual=%.3e error=%.3e\n",grid?"grid":"blocks",ordering,(int)step,fill,(double)(rn/bn),(double)(en/tn));
        s->precon=NULL;lis_precon_destroy(p);p=NULL;lis_precon_destroy(ref);ref=NULL;
    }
    for(k=0;k<A->nnz;k++)A->value[k]=0.0;
    OK(lis_matrix_mark_values_changed(A));
    CK(lis_precon_create(s,&p)==LIS_BREAKDOWN && p==NULL);
    puts("PASS initial zero pivot cleanup");
    ret=0;
done:
    armed=0;if(s)s->precon=NULL;
    if(p)lis_precon_destroy(p);
    if(ref)lis_precon_destroy(ref);
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(t)lis_vector_destroy(t);
    if(r)lis_vector_destroy(r);
    if(A)lis_matrix_destroy(A);
    return ret;
}
int main(int argc,char **argv)
{
    int rc;
    if(lis_initialize(&argc,&argv))return 1;
    rc=run(1,0)||run(2,0)||run(1,1)||run(2,1);
    lis_finalize();return rc;
}
