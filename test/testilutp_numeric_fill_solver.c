/* Experimental bounded symbolic pattern: independent process per budget. */
#include "lis.h"
#include "lis_precon.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
static int armed, fail_scratch, attempted;
static size_t test_rows;
extern void *__real_calloc(size_t,size_t);
void *__wrap_calloc(size_t n,size_t s)
{
    if(armed && s==sizeof(LIS_SCALAR) && n>test_rows && n%test_rows==0 && n/test_rows<=64) {
        attempted++;
        if(fail_scratch)return NULL;
    }
    return __real_calloc(n,s);
}
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) CK((q)==LIS_SUCCESS)
static uint64_t factor_hash(uint64_t h,const void *ptr,size_t bytes)
{
    const unsigned char *p=ptr;
    while(bytes--)h=(h^*p++)*UINT64_C(1099511628211);
    return h;
}
static int contains(LIS_MATRIX_ILU F,LIS_INT i,LIS_INT j)
{
    LIS_INT lo=0,hi=F->nnz[i];
    while(lo<hi){LIS_INT mid=lo+(hi-lo)/2;if(F->index[i][mid]<j)lo=mid+1;else hi=mid;}
    return lo<F->nnz[i]&&F->index[i][lo]==j;
}
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL,ref=NULL;
    LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT i,j,k,n,w,md,sign,status,it,*inv=NULL,cap,input,mode;
    uint64_t digest=UINT64_C(14695981039346656037),fill=0;double start,setup,solve;
    LIS_REAL bn,rn,en,tn;
    int ret=1,init=0;
    char option[128];
    if(argc!=6){fprintf(stderr,"usage: %s {1|2|3} {4|8|12|20|30} {0|1|2|3} {0|1|4|16} {1|2}\n",argv[0]);return 2;}
    md=atoi(argv[1]);w=atoi(argv[2]);sign=atoi(argv[3]);cap=atoi(argv[4]);mode=atoi(argv[5]);
    if((md!=1&&md!=2&&md!=3)||(w!=4&&w!=8&&w!=12&&w!=20&&w!=30)||sign<0||sign>3||(mode!=1&&mode!=2)||
       (cap!=0&&cap!=1&&cap!=4&&cap!=16))return 2;
    {int ac=1;char *av[]={argv[0],NULL};char **args=av;OK(lis_initialize(&ac,&args));init=1;}
    n=w==8?4096:w*w*w;
    test_rows=(size_t)n;
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,n));
    for(i=0;i<n;i++) {
        LIS_INT cols[7];int c=0;
        if(w==8){
            for(j=(i/64)*64;j<(i/64+1)*64;j++)
                OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?8.0:0.001*(1+(i+2*j)%7),A));
            continue;
        }
        if(i>=w*w)cols[c++]=i-w*w;
        if((i/w)%w)cols[c++]=i-w;
        if(i%w)cols[c++]=i-1;
        cols[c++]=i;
        if(i%w!=w-1)cols[c++]=i+1;
        if((i/w)%w!=w-1)cols[c++]=i+w;
        if(i<n-w*w)cols[c++]=i+w*w;
        for(k=0;k<c;k++) {
            double v;j=cols[k];
            /* Nonsymmetric values, symmetric pattern, diagonal dominance.
             * Sign alternating variant exercises non-SPD arithmetic. */
            v=sign==2?(i==j?6.01:-1.0):(i==j?(sign&&i%2?-4.0:4.0):-0.08*(1+(i+2*j)%5));
            /* Anisotropic, mildly nonsymmetric shifted diffusion:
             * strong x edges, weaker y/z edges, strict row dominance. */
            if(sign==3){
                int d=abs(i-j);
                v=i==j?22.5:-(d==1?10.0:d==w?1.0:0.1)*(1.0+0.001*((i+2*j)%5));
            }
            OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,v,A));
        }
    }
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    input=A->nnz-n;
    cap=cap?cap*input:20000000;
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 0 -ilutp_threshold 0 -ilutp_symbolic 2 -ilutp_reuse 0 -scale none -tol 1e-12 -maxiter 300 -restart 40 -print none",s));
    snprintf(option,sizeof(option),"-ilutp %d -ilutp_md %d -ilutp_full_limit %d",(int)mode,(int)md,(int)cap);
    OK(lis_solver_set_option(option,s));OK(lis_solver_set_matrix(A,s));
    OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&t));OK(lis_vector_duplicate(A,&r));
    for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
    attempted=0;armed=1;
    start=lis_wtime();OK(lis_precon_create(s,&pc));setup=lis_wtime()-start;
    armed=0;
    CK(pc&&pc->ilutp_symbolic_valid&&pc->ilutp_symbolic_factor&&!pc->ilutp_reuse);
    if(mode==2)CK(pc->ilutp_fp32_l&&pc->ilutp_fp32_u);
    else CK(!pc->ilutp_fp32_l&&!pc->ilutp_fp32_u);
    inv=malloc((size_t)n*sizeof(*inv));CK(inv);
    for(i=0;i<n;i++){
        fill+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
        inv[pc->ilut_perm[i]]=i;
        if(mode==2)CK(!pc->L->value[i]&&!pc->U->value[i]);
    }
    CK(fill<=(uint64_t)cap&&fill>=(uint64_t)input);
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED)
    if(mode==2 && (w==4||w==8||w==12) && omp_get_max_threads()>1) {
        int team=omp_get_max_threads(),parallel_alloc=attempted,pass;
        size_t half=(size_t)(fill/2);
        if(w==8 && omp_get_num_procs()>1 && team<=64)CK(parallel_alloc>0);
        for(pass=0;pass<(parallel_alloc?2:1);pass++){
            if(!pass)omp_set_num_threads(1);
            else {omp_set_num_threads(team);fail_scratch=1;attempted=0;armed=1;}
            OK(lis_precon_create(s,&ref));armed=0;fail_scratch=0;
            omp_set_num_threads(team);
            CK(ref&&ref->ilutp_fp32_l&&ref->ilutp_fp32_u);
            for(i=0;i<n;i++){
                size_t l=(size_t)pc->L->nnz[i],u=(size_t)pc->U->nnz[i];
                CK(pc->ilut_perm[i]==ref->ilut_perm[i]&&pc->D->value[i]==ref->D->value[i]);
                CK(l==(size_t)ref->L->nnz[i]&&u==(size_t)ref->U->nnz[i]);
                if(l)CK(!memcmp(pc->L->index[i],ref->L->index[i],l*sizeof(LIS_INT)));
                if(u)CK(!memcmp(pc->U->index[i],ref->U->index[i],u*sizeof(LIS_INT)));
            }
            CK(!memcmp(pc->ilutp_fp32_l,ref->ilutp_fp32_l,half*sizeof(float)));
            CK(!memcmp(pc->ilutp_fp32_u,ref->ilutp_fp32_u,half*sizeof(float)));
            lis_precon_destroy(ref);ref=NULL;
            if(pass){CK(attempted>0);puts("PASS packed scratch failure serial fallback");}
            else puts("PASS packed factors bitwise serial equivalence");
        }
    }
#endif
    if(cap==input)CK(fill==(uint64_t)input);
    if(md==3){
        uint64_t work=fill;
        LIS_INT depth=0,*level=malloc((size_t)n*sizeof(*level));
        CK(level);
        for(i=0;i<n;i++){
            LIS_INT l=1;
            for(k=0;k<pc->L->nnz[i];k++){
                j=pc->L->index[i][k];if(level[j]+1>l)l=level[j]+1;
            }
            level[i]=l;if(l>depth)depth=l;
            work+=(uint64_t)pc->U->nnz[i]*(uint64_t)pc->U->nnz[i];
        }
        free(level);
        printf("BUDGET_ACTUAL n=%d cap=%d fill=%" PRIu64 " work=%" PRIu64 " levels=%d\n",
            (int)n,(int)cap,fill,work,(int)depth);
    }
    for(i=0;i<n;i++){
        digest=factor_hash(digest,&pc->ilut_perm[i],sizeof(LIS_INT));
        digest=factor_hash(digest,&pc->D->value[i],sizeof(LIS_SCALAR));
        digest=factor_hash(digest,&pc->L->nnz[i],sizeof(LIS_INT));
        digest=factor_hash(digest,&pc->U->nnz[i],sizeof(LIS_INT));
        if(pc->L->nnz[i])digest=factor_hash(digest,pc->L->index[i],(size_t)pc->L->nnz[i]*sizeof(LIS_INT));
        if(pc->U->nnz[i])digest=factor_hash(digest,pc->U->index[i],(size_t)pc->U->nnz[i]*sizeof(LIS_INT));
        if(mode==1){
            if(pc->L->nnz[i])digest=factor_hash(digest,pc->L->value[i],(size_t)pc->L->nnz[i]*sizeof(LIS_SCALAR));
            if(pc->U->nnz[i])digest=factor_hash(digest,pc->U->value[i],(size_t)pc->U->nnz[i]*sizeof(LIS_SCALAR));
        }
    }
    if(mode==2){
        digest=factor_hash(digest,pc->ilutp_fp32_l,(size_t)(fill/2)*sizeof(float));
        digest=factor_hash(digest,pc->ilutp_fp32_u,(size_t)(fill/2)*sizeof(float));
    }
    printf("FACTOR_HASH mode=%d md=%d n=%d sign=%d cap=%d fill=%" PRIu64 " hash=%016" PRIx64 "\n",
        (int)mode,(int)md,(int)n,(int)sign,(int)cap,fill,digest);
    for(i=0;i<n;i++) {
        LIS_INT old=pc->ilut_perm[i];
        for(k=A->ptr[old];k<A->ptr[old+1];k++) {
            j=inv[A->index[k]];
            if(j<i)CK(contains(pc->L,i,j));
            if(j>i)CK(contains(pc->U,i,j));
        }
        for(k=0;k<pc->L->nnz[i];k++)CK(contains(pc->U,pc->L->index[i][k],i));
    }
    OK(lis_matvec(A,t,b));OK(lis_vector_set_all(0,x));
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED_SOLVE)
    if(mode==2) {
        int team=omp_get_max_threads(),q;
        double serial,selected,begin;
        s->precon=pc;
        omp_set_num_threads(1);
        OK(lis_psolve_ilut_csr(s,b,r));begin=lis_wtime();
        for(q=0;q<12;q++)OK(lis_psolve_ilut_csr(s,b,r));
        serial=(lis_wtime()-begin)/12;
        omp_set_num_threads(team);
        OK(lis_psolve_ilut_csr(s,b,x));begin=lis_wtime();
        for(q=0;q<12;q++)OK(lis_psolve_ilut_csr(s,b,x));
        selected=(lis_wtime()-begin)/12;
        CK(!memcmp(r->value,x->value,(size_t)n*sizeof(LIS_SCALAR)));
        omp_set_num_threads(1);OK(lis_psolveh_ilut_csr(s,b,r));
        omp_set_num_threads(team);OK(lis_psolveh_ilut_csr(s,b,x));
        CK(!memcmp(r->value,x->value,(size_t)n*sizeof(LIS_SCALAR)));
        printf("PASS packed apply equivalence n=%d threads=%d serial_s=%.9g selected_s=%.9g\n",(int)n,team,serial,selected);
        s->precon=NULL;OK(lis_vector_set_all(0,x));
    }
#endif
    start=lis_wtime();OK(lis_solve_kernel(A,b,x,s,pc));solve=lis_wtime()-start;
    OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS);
    OK(lis_solver_get_iter(s,&it));
    OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&isfinite(rn)&&rn/bn<1e-12);
    OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));CK(tn>0&&isfinite(en)&&en/tn<(sign>=2?1e-9:1e-11));
    printf("PASS combined mode=%d md=%d n=%d sign=%d input=%d cap=%d fill=%" PRIu64 " setup_s=%.9g solve_s=%.9g iter=%d residual=%.9g error=%.9g\n",(int)mode,(int)md,(int)n,(int)sign,(int)input,(int)cap,fill,setup,solve,(int)it,(double)(rn/bn),(double)(en/tn));
    if(w==4) {
        /* Large budget retains the full pattern and exact arithmetic.
         * Compare with the existing complete-fill path. */
        if(cap==20000000 && md!=3) {
            OK(lis_solver_set_option("-ilutp_full 1 -ilutp_symbolic 1",s));
            OK(lis_precon_create(s,&ref));
            for(i=0;i<n;i++){
                size_t l=(size_t)pc->L->nnz[i],u=(size_t)pc->U->nnz[i];
                CK(pc->ilut_perm[i]==ref->ilut_perm[i]&&pc->D->value[i]==ref->D->value[i]);
                CK(l==(size_t)ref->L->nnz[i]&&u==(size_t)ref->U->nnz[i]);
                if(l)CK(!memcmp(pc->L->index[i],ref->L->index[i],l*sizeof(LIS_INT)));
                if(u)CK(!memcmp(pc->U->index[i],ref->U->index[i],u*sizeof(LIS_INT)));
                if(mode==1) {
                    if(l)CK(!memcmp(pc->L->value[i],ref->L->value[i],l*sizeof(LIS_SCALAR)));
                    if(u)CK(!memcmp(pc->U->value[i],ref->U->value[i],u*sizeof(LIS_SCALAR)));
                } else CK(!pc->L->value[i]&&!pc->U->value[i]&&!ref->L->value[i]&&!ref->U->value[i]);
            }
            if(mode==2){
                size_t half=(size_t)(fill/2);
                CK(ref->ilutp_fp32_l&&ref->ilutp_fp32_u);
                CK(!memcmp(pc->ilutp_fp32_l,ref->ilutp_fp32_l,half*sizeof(float)));
                CK(!memcmp(pc->ilutp_fp32_u,ref->ilutp_fp32_u,half*sizeof(float)));
            }
            lis_precon_destroy(ref);ref=NULL;
            puts("PASS untrimmed bounded pattern equals complete LU");
        }
        OK(lis_solver_set_option("-ilutp_full 0 -ilutp_symbolic 2",s));
        CK(lis_precon_update_ilut_frozen(s,pc)==LIS_ERR_NOT_IMPLEMENTED);
        s->precon=NULL;lis_precon_destroy(pc);pc=NULL;
        snprintf(option,sizeof(option),"-ilutp_full_limit %d",(int)input-1);
        OK(lis_solver_set_option(option,s));
        CK(lis_precon_create(s,&pc)==LIS_OUT_OF_MEMORY&&pc==NULL);
        puts("PASS cap below original pattern rejected");
        OK(lis_solver_set_option("-ilutp_full_limit 20000000 -ilutp_reuse 1",s));
#ifdef LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH
        if(mode==2){
            OK(lis_precon_create(s,&pc));CK(pc->ilutp_reuse);
            lis_precon_destroy(pc);pc=NULL;
        }else
#endif
        CK(lis_precon_create(s,&pc)==LIS_ERR_NOT_IMPLEMENTED&&pc==NULL);
        OK(lis_solver_set_option("-ilutp_reuse 0 -ilutp_full 1",s));
        CK(lis_precon_create(s,&pc)==LIS_ERR_NOT_IMPLEMENTED&&pc==NULL);
        puts("PASS incompatible reuse/full settings rejected");
    }
    ret=0;
done:
    armed=0;fail_scratch=0;
    if(s)s->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(ref)lis_precon_destroy(ref);
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(t)lis_vector_destroy(t);
    if(r)lis_vector_destroy(r);
    if(A)lis_matrix_destroy(A);
    free(inv);
    if(init)lis_finalize();
    return ret;
}
