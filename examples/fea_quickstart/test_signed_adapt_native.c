/* Public synthetic benchmark; no contact data or required speedup.
 * Each run includes fresh signed reduction, matrix/precon setup and lift. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "fea_signed_ca.h"
#include "fea_signed_reduce.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);goto cleanup;}}while(0)
enum { MODES=4, REPEATS=3 };
static const char *names[MODES]={"none","signedca","sgncaspai","sgncaadapt"};
static const char *options[MODES]={
    "-i fgcrodr -p none -scale none -initx_zeros false -restart 24 -maxiter 600 -tol 1e-12 -print none",
    "-i fgcrodr -p signedca -scale none -initx_zeros false -restart 24 -maxiter 600 -tol 1e-12 -print none",
    "-i fgcrodr -p sgncaspai -scale none -initx_zeros false -restart 24 -maxiter 600 -tol 1e-12 -print none",
    "-i fgcrodr -p sgncaadapt -scale none -initx_zeros false -restart 24 -maxiter 600 -tol 1e-12 -print none"
};
typedef struct {double reduce,setup,solve,total,rr;int it;} result;
static double residual(const fsr_csr *A,const double *b,const double *x)
{
    long double rr=0,bb=0;
    for(int i=0;i<A->n;i++){
        long double e=b[i];for(int k=A->p[i];k<A->p[i+1];k++)e-=(long double)A->a[k]*x[A->j[k]];
        rr+=e*e;bb+=(long double)b[i]*b[i];
    }
    return (double)sqrtl(rr/bb);
}
static int one(const fsr_csr *A,const double *b,int mode,int rep,int cross,result *out)
{
    fsr_csr S={0};fsr_factor *f=NULL;
    LIS_MATRIX M=NULL;LIS_VECTOR rhs=NULL,y=NULL,v=NULL;
    LIS_SOLVER solver=NULL;LIS_PRECON pc=NULL;
    LIS_INT *p=NULL,*j=NULL,*labels=NULL,status=-1,it=0;LIS_SCALAR *a=NULL;
    int rc=1,n=A->n,active=0,hnnz=0,retained=0,nnz=0,pairs=0;
    unsigned long cycles=0,apps=0,trials=0,accepted=0,ca=0,products=0;
    double t0=lis_wtime(),t,reduce=0,setup=0,solve=0,cert=0,rr=INFINITY;
    double *work=malloc((size_t)4*n*sizeof *work),*r=NULL,*xc=NULL,*x=NULL;
    CHECK(work);r=work+n;xc=r+n;x=xc+n;
    CHECK(!fsr_build(n,A->nnz,A->p,A->j,A->a,&f,&S));CHECK(!fsr_reduce(f,b,work,r));
    retained=S.n;nnz=S.nnz;pairs=fsr_pairs(f);CHECK(retained>0&&retained<n&&pairs>0);
    t=lis_wtime();reduce=t-t0;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&M));CHECK(!lis_matrix_set_size(M,0,retained));
    CHECK(!lis_matrix_malloc_csr(retained,nnz,&p,&j,&a));
    memcpy(p,S.p,((size_t)retained+1)*sizeof *p);memcpy(j,S.j,(size_t)nnz*sizeof *j);memcpy(a,S.a,(size_t)nnz*sizeof *a);
    CHECK(!lis_matrix_set_csr(nnz,p,j,a,M));p=NULL;j=NULL;a=NULL;
    CHECK(!lis_matrix_assemble(M));CHECK(!lis_vector_duplicate(M,&rhs));CHECK(!lis_vector_duplicate(M,&y));
    memcpy(rhs->value,r,(size_t)retained*sizeof *r);CHECK(!lis_vector_set_all(0,y));
    CHECK(!lis_solver_create(&solver));CHECK(!lis_solver_set_option((char *)options[mode],solver));
    if(mode){
        labels=malloc((size_t)retained*sizeof *labels);CHECK(labels);
        CHECK(!lis_vector_duplicate(M,&v));
        for(int i=0;i<retained;i++){labels[i]=i/32;v->value[i]=1;}
        CHECK(!lis_solver_set_amg_coarse_basis(solver,1,&v));
        CHECK(!lis_solver_set_mfamg_contact_partition(solver,retained,labels));
    }
    CHECK(!lis_solver_set_matrix(M,solver));CHECK(!lis_precon_create(solver,&pc));
    setup=lis_wtime()-t;t=lis_wtime();
    CHECK(!lis_solve_kernel(M,rhs,y,solver,pc));
    solve=lis_wtime()-t;t=lis_wtime();
    CHECK(!lis_solver_get_status(solver,&status));CHECK(!lis_solver_get_iter(solver,&it));
    if(mode){
        CHECK(!fsca_info(pc,&hnnz,&cycles,&apps));
        CHECK(!fsca_spai_info(pc,&active,&trials,&accepted,&ca,&products));
        CHECK(apps==ca+accepted&&accepted<=trials);
        CHECK(mode!=1||(!active&&!trials&&!accepted));
        if(mode==3&&active)CHECK(ca>0&&accepted<=3*ca);
        if(n==256&&mode>=2)CHECK(active&&trials>0);
    }
    memcpy(xc,y->value,(size_t)retained*sizeof *xc);CHECK(!fsr_lift(f,work,xc,x));
    rr=residual(A,b,x);cert=lis_wtime()-t;
    /* Report nonconvergence as a regression, not as a timing victory. */
    CHECK(status==LIS_SUCCESS&&isfinite(rr)&&rr<1e-8);
    rc=0;
cleanup:
    if(pc){if(solver)solver->precon=NULL;lis_precon_destroy(pc);}
    if(solver)lis_solver_destroy(solver);
    if(v)lis_vector_destroy(v);
    if(y)lis_vector_destroy(y);
    if(rhs)lis_vector_destroy(rhs);
    if(M)lis_matrix_destroy(M);
    if(p)lis_free(p);
    if(j)lis_free(j);
    if(a)lis_free(a);
    free(labels);free(work);fsr_csr_free(&S);fsr_free(f);
    double total=lis_wtime()-t0;
    printf("SIGNED_ADAPT_BENCH model=%s n=%d retained=%d nnz=%d pairs=%d mode=%s rep=%d status=%d iterations=%d physical=%.17g active=%d H_nnz=%d ca_cycles=%lu apps=%lu spai_trials=%lu spai_accepted=%lu inner_signed_products=%lu reduce_s=%.9g setup_s=%.9g solve_s=%.9g cert_s=%.9g total_s=%.9g\n",
           cross?"cross":"chain",n,retained,nnz,pairs,names[mode],rep,(int)status,(int)it,rr,active,hnnz,cycles,apps,trials,accepted,products,reduce,setup,solve,cert,total);
    if(!rc)*out=(result){reduce,setup,solve,total,rr,(int)it};
    return rc;
}
static double median(double a,double b,double c)
{
    return a>b?(b>c?b:a>c?c:a):(a>c?a:b>c?c:b);
}
static int run(int n,int cross)
{
    fsr_csr A={0};double *x=NULL,*b=NULL;int rc=1,z=0;
    result rows[MODES][REPEATS];
    A.n=n;A.p=malloc(((size_t)n+1)*sizeof *A.p);
    A.j=malloc((size_t)5*n*sizeof *A.j);A.a=malloc((size_t)5*n*sizeof *A.a);
    x=malloc((size_t)n*sizeof *x);b=malloc((size_t)n*sizeof *b);
    CHECK(A.p&&A.j&&A.a&&x&&b);
    /* Cross model includes a second graph direction, not just larger n. */
    for(int i=0;i<n;i++){
        A.p[i]=z;
        if(cross&&i>=64){A.j[z]=i-64;A.a[z++]=.06;}
        if(i){A.j[z]=i-1;A.a[z++]=(i-1)%4==0?1+.002*((i-1)/4):cross?.10:.02;}
        A.j[z]=i;A.a[z++]=i%4<2?0:(i%2?-2.:3.);
        if(i+1<n){A.j[z]=i+1;A.a[z++]=i%4==0?1+.002*(i/4):cross?.10:.02;}
        if(cross&&i+64<n){A.j[z]=i+64;A.a[z++]=.06;}
        x[i]=sin(.1*i)+.1;
    }
    A.p[n]=z;A.nnz=z;
    for(int i=0;i<n;i++){b[i]=0;for(int k=A.p[i];k<A.p[i+1];k++)b[i]+=A.a[k]*x[A.j[k]];}
    /* Rotate mode order by repetition. No performance threshold in CI. */
    for(int rep=0;rep<REPEATS;rep++)for(int k=0;k<MODES;k++){
        int mode=(k+rep)%MODES;
        CHECK(!one(&A,b,mode,rep,cross,&rows[mode][rep]));
    }
    for(int mode=0;mode<MODES;mode++){
        const result *q=rows[mode];
        printf("SIGNED_ADAPT_MEDIAN model=%s n=%d mode=%s repeats=%d reduce_s=%.9g setup_s=%.9g solve_s=%.9g total_s=%.9g\n",
               cross?"cross":"chain",n,names[mode],REPEATS,
               median(q[0].reduce,q[1].reduce,q[2].reduce),
               median(q[0].setup,q[1].setup,q[2].setup),
               median(q[0].solve,q[1].solve,q[2].solve),
               median(q[0].total,q[1].total,q[2].total));
    }
    rc=0;
cleanup:
    fsr_csr_free(&A);free(x);free(b);return rc;
}
int main(int argc,char **argv)
{
    if(lis_initialize(&argc,&argv))return 1;
    int rc=fsca_register();if(!rc)rc=run(256,0)||run(4096,1)||run(8192,0);
    lis_precon_register_free();lis_finalize();return rc;
}
