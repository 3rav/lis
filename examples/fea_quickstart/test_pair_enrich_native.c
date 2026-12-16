/* Public synthetic comparison: physical two-direction enrichment before native FGCRO-DR. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "fea_signed_ca.h"
#include "fea_signed_reduce.h"
#include "fea_pair_enrich.h"
#include "../../src/precon/lis_mfamg_spai.inc"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(USE_MPI)||defined(_COMPLEX)||defined(USE_COMPLEX)||defined(_LONG__DOUBLE)||defined(_LONG__LONG)||defined(LIS_ENABLE_OPENCL)
#error "Requires non-MPI real FP64 int32 non-OpenCL LIS."
#endif
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);goto cleanup;}}while(0)
static const char *names[]={"none","ca-lift","full-spai","joint"};
static double residual(const fsr_csr *A,const double *b,const double *x,double *r)
{
    long double rr=0,bb=0;
    for(int i=0;i<A->n;i++){
        long double e=b[i];for(int k=A->p[i];k<A->p[i+1];k++)e-=(long double)A->a[k]*x[A->j[k]];
        if(r)r[i]=(double)e;
        rr=hypotl(rr,e);bb=hypotl(bb,b[i]);
    }
    return (double)(rr/(bb?bb:1));
}
static int one(const fsr_csr *A,const double *b,int mode,double *warm_out)
{
    fsr_csr S={0};fsr_factor *f=NULL;lis_spai_csr M={0};
    LIS_MATRIX B=NULL;LIS_VECTOR rhs=NULL,y=NULL,v=NULL;
    LIS_SOLVER solver=NULL;LIS_PRECON pc=NULL;
    LIS_INT *ptr=NULL,*col=NULL,*labels=NULL,status=-1,it=0;LIS_SCALAR *val=NULL;
    int n=A->n,rc=1,hnnz=0,active=0,used=0,retained=0;double mean=1,worst=1;
    unsigned long cycles=0,apps=0,trials=0,accepted=0,ca=0,products=0;
    fpe_info info={0,0,0,1};double warm=1,rr=INFINITY;
    double *buf=calloc((size_t)7*n,sizeof *buf),*work=NULL,*r=NULL,*p=NULL,*q=NULL,*x=NULL,*physical=NULL,*delta=NULL;
    double t0=lis_wtime(),t,reduce=0,setup=0,enrich=0,solve=0,cert=0;
    CHECK(buf);work=buf;r=work+n;p=r+n;q=p+n;x=q+n;physical=x+n;delta=physical+n;
    CHECK(!fsr_build(n,A->nnz,A->p,A->j,A->a,&f,&S));CHECK(S.n<n&&fsr_pairs(f)>0);
    retained=S.n;t=lis_wtime();reduce=t-t0;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&B));CHECK(!lis_matrix_set_size(B,0,S.n));
    CHECK(!lis_matrix_malloc_csr(S.n,S.nnz,&ptr,&col,&val));
    memcpy(ptr,S.p,((size_t)S.n+1)*sizeof *ptr);memcpy(col,S.j,(size_t)S.nnz*sizeof *col);memcpy(val,S.a,(size_t)S.nnz*sizeof *val);
    CHECK(!lis_matrix_set_csr(S.nnz,ptr,col,val,B));ptr=NULL;col=NULL;val=NULL;
    CHECK(!lis_matrix_assemble(B));CHECK(!lis_vector_duplicate(B,&rhs));CHECK(!lis_vector_duplicate(B,&y));CHECK(!lis_vector_duplicate(B,&v));
    labels=malloc((size_t)S.n*sizeof *labels);CHECK(labels);
    for(int i=0;i<S.n;i++){labels[i]=i/32;v->value[i]=1;}
    CHECK(!lis_solver_create(&solver));
    CHECK(!lis_solver_set_option("-i fgcrodr -p signedca -scale none -initx_zeros false -restart 24 -maxiter 600 -tol 1e-12 -print none",solver));
    CHECK(!lis_solver_set_amg_coarse_basis(solver,1,&v));CHECK(!lis_solver_set_mfamg_contact_partition(solver,S.n,labels));
    CHECK(!lis_solver_set_matrix(B,solver));CHECK(!lis_precon_create(solver,&pc));solver->precon=pc;
    setup=lis_wtime()-t;t=lis_wtime();
    if(mode&1){
        CHECK(!fsr_reduce(f,b,work,r));memcpy(rhs->value,r,(size_t)S.n*sizeof *r);
        CHECK(!lis_psolve(solver,rhs,y));CHECK(!fsr_lift(f,work,y->value,p));
    }
    if(mode&2){
        lis_spai_csr view={n,A->nnz,A->p,A->j,A->a};
        CHECK(!lis_spai_build(&view,8,0,&M,&mean,&worst,&used));CHECK(used==n&&isfinite(mean)&&mean<=.25);
        /* Raw full-space direction: do not reject useful complementary
         * directions using an individual residual threshold. */
        lis_spai_apply(&M,b,q);
    }
    if(mode){CHECK(!fpe_enrich(A,b,(mode&1)?p:NULL,(mode&2)?q:NULL,x,&info));CHECK(info.selected>0);}
    warm=residual(A,b,x,physical);CHECK(isfinite(warm));
    if(mode)CHECK(fabs(warm-info.relative)<1e-12);
    CHECK(!fsr_reduce(f,physical,work,r));memcpy(rhs->value,r,(size_t)S.n*sizeof *r);
    CHECK(!lis_vector_set_all(0,y));enrich=lis_wtime()-t;t=lis_wtime();
    CHECK(!lis_solve_kernel(B,rhs,y,solver,pc));solve=lis_wtime()-t;t=lis_wtime();
    CHECK(!lis_solver_get_status(solver,&status));CHECK(!lis_solver_get_iter(solver,&it));
    CHECK(!fsca_info(pc,&hnnz,&cycles,&apps));CHECK(!fsca_spai_info(pc,&active,&trials,&accepted,&ca,&products));
    CHECK(!fsr_lift(f,work,y->value,delta));for(int i=0;i<n;i++)x[i]+=delta[i];
    rr=residual(A,b,x,NULL);cert=lis_wtime()-t;CHECK(status==LIS_SUCCESS&&isfinite(rr)&&rr<1e-8);
    rc=0;*warm_out=warm;
cleanup:
    if(pc){if(solver)solver->precon=NULL;lis_precon_destroy(pc);}
    if(solver)lis_solver_destroy(solver);
    if(v)lis_vector_destroy(v);
    if(y)lis_vector_destroy(y);
    if(rhs)lis_vector_destroy(rhs);
    if(B)lis_matrix_destroy(B);
    if(ptr)lis_free(ptr);
    if(col)lis_free(col);
    if(val)lis_free(val);
    free(labels);free(buf);lis_spai_free(&M);fsr_csr_free(&S);fsr_free(f);
    printf("PAIR_NATIVE n=%d retained=%d mode=%s status=%d iterations=%d rank=%d selected=%d projection_products=%d warm_physical=%.17g physical=%.17g ca_cycles=%lu inner_signed_products=%lu reduce_s=%.9g setup_s=%.9g enrich_s=%.9g solve_s=%.9g cert_s=%.9g total_s=%.9g\n",n,retained,names[mode],(int)status,(int)it,info.rank,info.selected,info.products,warm,rr,cycles,products,reduce,setup,enrich,solve,cert,lis_wtime()-t0);
    return rc;
}
static int run(int n)
{
    fsr_csr A={0};double *x=NULL,*b=NULL;int z=0,rc=1;double warm[4];
    A.n=n;A.p=malloc(((size_t)n+1)*sizeof *A.p);A.j=malloc((size_t)3*n*sizeof *A.j);A.a=malloc((size_t)3*n*sizeof *A.a);
    x=malloc((size_t)n*sizeof *x);b=malloc((size_t)n*sizeof *b);CHECK(A.p&&A.j&&A.a&&x&&b);
    for(int i=0;i<n;i++){
        A.p[i]=z;
        if(i){A.j[z]=i-1;A.a[z++]=(i-1)%4==0?1+.002*((i-1)/4):.02;}
        A.j[z]=i;A.a[z++]=i%4<2?0:(i%2?-2.:3.);
        if(i+1<n){A.j[z]=i+1;A.a[z++]=i%4==0?1+.002*(i/4):.02;}
        x[i]=sin(.1*i)+.1;
    }A.p[n]=z;A.nnz=z;
    for(int i=0;i<n;i++){b[i]=0;for(int k=A.p[i];k<A.p[i+1];k++)b[i]+=A.a[k]*x[A.j[k]];}
    for(int mode=0;mode<4;mode++)CHECK(!one(&A,b,mode,&warm[mode]));
    CHECK(warm[3]<=fmin(warm[1],warm[2])+1e-12);rc=0;
cleanup:fsr_csr_free(&A);free(x);free(b);return rc;
}
int main(int argc,char **argv)
{
    if(lis_initialize(&argc,&argv))return 1;
    int rc=fsca_register();if(!rc)rc=run(256)||run(1152);
    lis_precon_register_free();lis_finalize();return rc;
}
