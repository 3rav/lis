/* Local experiment worker. Each trial owns one matrix and one LU.
 * Inspect and solve use the original operator, never a symmetrized proxy. */
#include "lis.h"
#include "lis_precon.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <string.h>
#include <errno.h>
#include <limits.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define CK(q) do {if(!(q)){fprintf(stderr,"TUNE_FAIL line=%d check=%s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) do {LIS_INT err=(q);if(err){fprintf(stderr,"TUNE_FAIL line=%d rc=%d\n",__LINE__,(int)err);goto done;}}while(0)
static long parse_int(const char *s,long low,long high)
{
    char *end=NULL;long v;
    errno=0;v=strtol(s,&end,10);
    if(errno||end==s||*end||v<low||v>high)return -1;
    return v;
}
/* Sort only column/value pairs within a row. Do not combine duplicate
 * positions or alter numerical values. The worker exclusively owns A. */
typedef struct { LIS_INT col; LIS_SCALAR value; } budget_entry;
static int budget_cmp(const void *a,const void *b)
{
    LIS_INT x=((const budget_entry*)a)->col,y=((const budget_entry*)b)->col;
    return (x>y)-(x<y);
}
static LIS_INT budget_sort_csr(LIS_MATRIX A)
{
    LIS_INT i,k,n=A->n,longest=0;
    budget_entry *row;
    if(A->ptr[0]!=0||A->ptr[n]!=A->nnz)return LIS_ERR_ILL_ARG;
    for(i=0;i<n;i++){
        LIS_INT len;
        if(A->ptr[i]<0||A->ptr[i+1]<A->ptr[i]||A->ptr[i+1]>A->nnz)return LIS_ERR_ILL_ARG;
        len=A->ptr[i+1]-A->ptr[i];
        if(len>longest)longest=len;
    }
    if(!longest)return LIS_SUCCESS;
    if((size_t)longest>SIZE_MAX/sizeof(*row))return LIS_OUT_OF_MEMORY;
    row=malloc((size_t)longest*sizeof(*row));
    if(!row)return LIS_OUT_OF_MEMORY;
    for(i=0;i<n;i++){
        LIS_INT begin=A->ptr[i],len=A->ptr[i+1]-begin;
        int sorted=1;
        for(k=1;k<len;k++)if(A->index[begin+k-1]>=A->index[begin+k]){sorted=0;break;}
        if(sorted)continue;
        for(k=0;k<len;k++){
            row[k].col=A->index[begin+k];row[k].value=A->value[begin+k];
        }
        qsort(row,(size_t)len,sizeof(*row),budget_cmp);
        for(k=0;k<len;k++){
            A->index[begin+k]=row[k].col;A->value[begin+k]=row[k].value;
        }
    }
    free(row);return LIS_SUCCESS;
}
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL,P=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT i,k,j,n,status,it,mode=0,md=0,cap=0,maxiter=0,restart=0;
    uint64_t input=0,fill=0;
    LIS_REAL bn,rn,en,tn;
    double tol=0,start,setup,solve,residual,error=-1.0;
    int inspect,generated=0,init=0,ret=1,threads=1;
    char option[256],*end=NULL;
    if(argc<3)return 2;
    inspect=!strcmp(argv[1],"inspect");
    if((inspect&&argc!=3)||(!inspect&&(strcmp(argv[1],"solve")||argc!=10)))return 2;
    if(!inspect) {
        md=(LIS_INT)parse_int(argv[4],0,1);mode=(LIS_INT)parse_int(argv[5],1,2);
        cap=(LIS_INT)parse_int(argv[6],1,INT32_MAX);
        maxiter=(LIS_INT)parse_int(argv[7],1,1000000);
        restart=(LIS_INT)parse_int(argv[8],2,10000);
        errno=0;tol=strtod(argv[9],&end);
        if(md<0||mode<1||cap<1||maxiter<1||restart<2||errno||
           end==argv[9]||*end||!isfinite(tol)||tol<=0||tol>=1)return 2;
    }
    {int ac=1;char *av[]={argv[0],NULL};char **args=av;OK(lis_initialize(&ac,&args));init=1;}
#ifdef _OPENMP
    threads=omp_get_max_threads();
#endif
    CK(sizeof(LIS_INT)==4&&sizeof(LIS_SCALAR)==8);
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_input_matrix(A,argv[2]));
    if(A->matrix_type!=LIS_MATRIX_CSR){
        OK(lis_matrix_duplicate(A,&P));OK(lis_matrix_set_type(P,LIS_MATRIX_CSR));
        OK(lis_matrix_convert(A,P));lis_matrix_destroy(A);A=P;P=NULL;
    }
    n=A->n;
    CK(n>0&&A->gn==n&&A->nprocs==1&&A->is==0&&A->ptr&&A->index&&A->value);
    CK(A->ptr[0]==0&&A->ptr[n]==A->nnz);
    OK(budget_sort_csr(A));
    for(i=0;i<n;i++){
        CK(A->ptr[i]>=0&&A->ptr[i]<=A->ptr[i+1]&&A->ptr[i+1]<=A->nnz);
        for(k=A->ptr[i];k<A->ptr[i+1];k++){
            j=A->index[k];CK(j>=0&&j<n&&isfinite((double)A->value[k]));
            CK(k==A->ptr[i]||A->index[k-1]<j);
            if(j!=i)input++;
        }
    }
    /* Reject asymmetric structure instead of silently solving A+A^T. */
    for(i=0;i<n;i++)for(k=A->ptr[i];k<A->ptr[i+1];k++){
        LIS_INT lo,hi;j=A->index[k];
        if(j==i)continue;
        lo=A->ptr[j];hi=A->ptr[j+1];
        while(lo<hi){LIS_INT mid=lo+(hi-lo)/2;if(A->index[mid]<i)lo=mid+1;else hi=mid;}
        CK(lo<A->ptr[j+1]&&A->index[lo]==i);
    }
    printf("TUNE_INPUT n=%d nnz=%d offdiag=%" PRIu64 "\n",(int)n,(int)A->nnz,input);
    if(inspect){ret=0;goto done;}
    CK(input<=(uint64_t)cap);
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p ilut -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_reuse 0 -scale none -print none",s));
    snprintf(option,sizeof(option),"-ilutp %d -ilutp_md %d -ilutp_full_limit %d -maxiter %d -restart %d -tol %.17g",
        (int)mode,(int)md,(int)cap,(int)maxiter,(int)restart,tol);
    OK(lis_solver_set_option(option,s));OK(lis_solver_set_matrix(A,s));
    OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&r));
    if(!strcmp(argv[3],"-")){
        generated=1;OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&t));
        for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
        OK(lis_matvec(A,t,b));
    } else {
        OK(lis_vector_create(LIS_COMM_WORLD,&b));OK(lis_input_vector(b,argv[3]));
        CK(b->n==n&&b->gn==n);
    }
    OK(lis_vector_nrm2(b,&bn));CK(isfinite((double)bn)&&bn>0);
    OK(lis_vector_set_all(0,x));
    start=lis_wtime();OK(lis_precon_create(s,&pc));setup=lis_wtime()-start;
    CK(pc&&pc->ilutp_symbolic_factor&&pc->ilutp_symbolic_valid&&!pc->ilutp_reuse);
    if(mode==2)CK(pc->ilutp_fp32_l&&pc->ilutp_fp32_u);
    else CK(!pc->ilutp_fp32_l&&!pc->ilutp_fp32_u);
    for(i=0;i<n;i++){
        fill+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
        if(mode==2)CK(!pc->L->value[i]&&!pc->U->value[i]);
    }
    CK(fill>=input&&fill<=(uint64_t)cap);
    start=lis_wtime();OK(lis_solve_kernel(A,b,x,s,pc));solve=lis_wtime()-start;
    OK(lis_solver_get_status(s,&status));OK(lis_solver_get_iter(s,&it));
    /* Never accept a solver's reported convergence without checking b-Ax. */
    OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(r,&rn));
    residual=(double)(rn/bn);
    CK(isfinite(residual)&&residual>=0);
    if(generated){
        OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));
        OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));
        CK(tn>0&&isfinite((double)en));error=(double)(en/tn);
    }
    printf("TUNE_RESULT threads=%d md=%d mode=%d cap=%d fill=%" PRIu64 " setup_s=%.17g solve_s=%.17g iter=%d solver_status=%d residual=%.17g known_error=%.17g\n",
       threads,(int)md,(int)mode,(int)cap,fill,setup,solve,(int)it,(int)status,residual,error);
    CK(status==LIS_SUCCESS&&residual<=tol);ret=0;
done:
    if(s)s->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(t)lis_vector_destroy(t);
    if(r)lis_vector_destroy(r);
    if(A)lis_matrix_destroy(A);
    if(P)lis_matrix_destroy(P);
    if(init)lis_finalize();
    return ret;
}
