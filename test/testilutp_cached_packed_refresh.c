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
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL,ref=NULL;
    LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT i,j,k,n,w,md,sign,status,it,cap,input,mode,step,rc;
    uint64_t fill=0;double start,setup,refresh=0,rebuild=0,solve=0;
    LIS_SCALAR *original=NULL;
    float *saved_l,*saved_u;
    struct LIS_ILUTP_REUSE_STRUCT *session;
    int team=1;
    LIS_REAL bn,rn,en,tn;
    int ret=1,init=0;
    char option[128];
    if(argc!=6){fprintf(stderr,"usage: %s {1|2|3} {4|8|12|20|30} {0|1|2|3} {0|1|4|16} {1|2}\n",argv[0]);return 2;}
    md=atoi(argv[1]);w=atoi(argv[2]);sign=atoi(argv[3]);cap=atoi(argv[4]);mode=atoi(argv[5]);
    if((md!=1&&md!=2&&md!=3)||(w!=4&&w!=8&&w!=12&&w!=20&&w!=30)||sign<0||sign>3||mode!=2||
       (cap!=0&&cap!=1&&cap!=4&&cap!=16))return 2;
    {int ac=1;char *av[]={argv[0],NULL};char **args=av;OK(lis_initialize(&ac,&args));init=1;}
    n=w==8?4096:w*w*w;
    test_rows=(size_t)n;
#ifdef _OPENMP
    team=omp_get_max_threads();
#endif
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
    OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 0 -ilutp_threshold 0 -ilutp_symbolic 2 -ilutp_reuse 1 -scale none -tol 1e-12 -maxiter 300 -restart 40 -print none",s));
    snprintf(option,sizeof(option),"-ilutp %d -ilutp_md %d -ilutp_full_limit %d",(int)mode,(int)md,(int)cap);
    OK(lis_solver_set_option(option,s));OK(lis_solver_set_matrix(A,s));
    OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&t));OK(lis_vector_duplicate(A,&r));
    for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
    original=malloc((size_t)A->nnz*sizeof(*original));CK(original);
    memcpy(original,A->value,(size_t)A->nnz*sizeof(*original));
    start=lis_wtime();OK(lis_precon_create(s,&pc));setup=lis_wtime()-start;
    CK(pc&&pc->ilutp_reuse&&pc->ilutp_symbolic_valid&&pc->ilutp_fp32_l&&pc->ilutp_fp32_u);
    saved_l=pc->ilutp_fp32_l;saved_u=pc->ilutp_fp32_u;session=pc->ilutp_reuse;
    for(i=0;i<n;i++)fill+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
    CK(fill<=(uint64_t)cap&&fill>=(uint64_t)input);
    for(step=0;step<3;step++){
        /* Binary scaling preserves the normalized numeric ranking and
         * hence the rebuild permutation and pattern exactly. */
        for(k=0;k<A->nnz;k++)A->value[k]=original[k]*(step%2?0.5:2.0);
        OK(lis_matrix_mark_values_changed(A));
        start=lis_wtime();OK(lis_precon_update_ilut_frozen(s,pc));refresh+=lis_wtime()-start;
        CK(pc->ilutp_symbolic_valid&&pc->ilutp_reuse==session&&
           pc->ilutp_fp32_l==saved_l&&pc->ilutp_fp32_u==saved_u);
        start=lis_wtime();OK(lis_precon_create(s,&ref));rebuild+=lis_wtime()-start;
        for(i=0;i<n;i++){
            size_t l=(size_t)pc->L->nnz[i],u=(size_t)pc->U->nnz[i];
            CK(pc->ilut_perm[i]==ref->ilut_perm[i]&&pc->D->value[i]==ref->D->value[i]);
            CK(l==(size_t)ref->L->nnz[i]&&u==(size_t)ref->U->nnz[i]);
            if(l)CK(!memcmp(pc->L->index[i],ref->L->index[i],l*sizeof(LIS_INT)));
            if(u)CK(!memcmp(pc->U->index[i],ref->U->index[i],u*sizeof(LIS_INT)));
            CK(!pc->L->value[i]&&!pc->U->value[i]);
        }
        CK(!memcmp(saved_l,ref->ilutp_fp32_l,(size_t)(fill/2)*sizeof(float)));
        CK(!memcmp(saved_u,ref->ilutp_fp32_u,(size_t)(fill/2)*sizeof(float)));
        lis_precon_destroy(ref);ref=NULL;
        OK(lis_matvec(A,t,b));OK(lis_vector_set_all(0,x));
        start=lis_wtime();OK(lis_solve_kernel(A,b,x,s,pc));solve+=lis_wtime()-start;
        OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS);
        OK(lis_solver_get_iter(s,&it));
        OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));
        OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&isfinite(rn)&&rn/bn<1e-12);
        OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));
        OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));CK(tn>0&&isfinite(en)&&en/tn<1e-9);
        printf("REFRESH_CERT step=%d iter=%d residual=%.9g error=%.9g\n",(int)step,(int)it,(double)(rn/bn),(double)(en/tn));
        s->precon=NULL;
    }
    printf("PASS refresh md=%d n=%d sign=%d threads=%d cap=%d fill=%" PRIu64 " setup_s=%.9g refresh_s=%.9g rebuild_s=%.9g solve_s=%.9g\n",
       (int)md,(int)n,(int)sign,team,(int)cap,fill,setup,refresh/3,rebuild/3,solve/3);
    if(w==4||w==8||w==12){
        /* Nonuniform value changes need not preserve numeric ranking.
         * Compare two frozen sessions instead of a fresh pattern. */
        OK(lis_precon_create(s,&ref));
        for(k=0;k<A->nnz;k++)A->value[k]*=1.0+0.001*(k%5);
        OK(lis_matrix_mark_values_changed(A));
#ifdef _OPENMP
        omp_set_num_threads(1);
#endif
        OK(lis_precon_update_ilut_frozen(s,ref));
#ifdef _OPENMP
        omp_set_num_threads(team);
#endif
        if(w==8&&team>1){attempted=0;armed=1;fail_scratch=1;}
        OK(lis_precon_update_ilut_frozen(s,pc));armed=0;fail_scratch=0;
#ifdef _OPENMP
        if(w==8&&team>1&&omp_get_num_procs()>1)CK(attempted>0);
#endif
        CK(!memcmp(saved_l,ref->ilutp_fp32_l,(size_t)(fill/2)*sizeof(float)));
        CK(!memcmp(saved_u,ref->ilutp_fp32_u,(size_t)(fill/2)*sizeof(float)));
        CK(!memcmp(pc->D->value,ref->D->value,(size_t)n*sizeof(LIS_SCALAR)));
        lis_precon_destroy(ref);ref=NULL;
        puts("PASS nonuniform refresh and serial equivalence");
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_CACHED_PACKED_REFRESH)
        if(w==8&&team>1){
            int trial,counts[4]={2,1,team,team};
            OK(lis_precon_create(s,&ref));
            for(trial=0;trial<4;trial++){
                /* Preserve values here: reference and frozen session
                 * have the same complete block pattern. */
                omp_set_num_threads(counts[trial]);
                OK(lis_precon_update_ilut_frozen(s,pc));
                omp_set_num_threads(1);
                OK(lis_precon_update_ilut_frozen(s,ref));
                CK(pc->ilutp_reuse==session&&pc->ilutp_fp32_l==saved_l&&pc->ilutp_fp32_u==saved_u);
                CK(!memcmp(saved_l,ref->ilutp_fp32_l,(size_t)(fill/2)*sizeof(float)));
                CK(!memcmp(saved_u,ref->ilutp_fp32_u,(size_t)(fill/2)*sizeof(float)));
                CK(!memcmp(pc->D->value,ref->D->value,(size_t)n*sizeof(LIS_SCALAR)));
            }
            omp_set_num_threads(team);
            lis_precon_destroy(ref);ref=NULL;
            puts("PASS cached refresh thread changes and bitwise equivalence");
        }
#endif
    }
    if(w==4){
        for(step=0;step<5;step++){
            s->precon=NULL;lis_precon_destroy(pc);pc=NULL;
            memcpy(A->value,original,(size_t)A->nnz*sizeof(*original));
            OK(lis_solver_set_option(option,s));
            OK(lis_precon_create(s,&pc));
            if(step==0){j=A->index[0];A->index[0]=(j+1)%n;}
            if(step==1)A->value[0]=NAN;
            if(step==2)for(k=0;k<A->nnz;k++)A->value[k]=0;
            if(step==3)OK(lis_solver_set_option("-ilutp_full_limit 1",s));
            if(step==4)OK(lis_solver_set_option("-ilutp_reuse 0",s));
            rc=lis_precon_update_ilut_frozen(s,pc);
            if(step==0)A->index[0]=j;
            CK(rc!=LIS_SUCCESS&&!pc->ilutp_symbolic_valid);
            if(step==2)CK(rc==LIS_BREAKDOWN);
            if(step==3)CK(rc==LIS_OUT_OF_MEMORY);
            s->precon=pc;
            CK(lis_psolve_ilut_csr(s,b,x)!=LIS_SUCCESS);
            CK(lis_psolveh_ilut_csr(s,b,x)!=LIS_SUCCESS);
            s->precon=NULL;
            CK(lis_precon_update_ilut_frozen(s,pc)!=LIS_SUCCESS);
            OK(lis_solver_set_option("-ilutp_reuse 1",s));
        }
        puts("PASS refresh failure invalidation: structure, nonfinite, zero pivot, cap, config");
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
    free(original);
    if(init)lis_finalize();
    return ret;
}
