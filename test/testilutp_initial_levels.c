/* Independent cold-start benchmark, one factorization per process. */
#include "lis.h"
#include "lis_precon.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <string.h>
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL %d %s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) CK((q)==LIS_SUCCESS)
static uint64_t hash_bytes(uint64_t h,const void *ptr,size_t n)
{
    const unsigned char *p=ptr;
    while(n--){h^=*p++;h*=UINT64_C(1099511628211);}
    return h;
}
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT i,j,k,n,w,mode,status,it,lo,hi,md;
    int block,ret=1,init=0;
    uint64_t fill=0,h=UINT64_C(14695981039346656037);
    double start,setup,solve;
    LIS_REAL bn,rn,en,tn;
    char option[64];
    if(argc!=5)return 2;
    md=atoi(argv[4]);
    if(md!=1&&md!=2)return 2;
    block=!strcmp(argv[1],"blocks");
    if(!block&&strcmp(argv[1],"grid"))return 2;
    w=atoi(argv[2]);mode=atoi(argv[3]);
    if((mode!=1&&mode!=2)||(block?w!=128:(w!=20&&w!=30)))return 2;
    {int ac=1;char *av[]={argv[0],NULL};char **args=av;OK(lis_initialize(&ac,&args));init=1;}
    n=block?80*w:w*w*w;
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,n));
    for(i=0;i<n;i++){
        if(block){
            lo=i/w*w;hi=lo+w;
            for(j=lo;j<hi;j++)OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?4.0:0.001*(1+(i+2*j)%7),A));
        }else{
            LIS_INT cols[7];int c=0;
            if(i>=w*w)cols[c++]=i-w*w;
            if((i/w)%w)cols[c++]=i-w;
            if(i%w)cols[c++]=i-1;
            cols[c++]=i;
            if(i%w!=w-1)cols[c++]=i+1;
            if((i/w)%w!=w-1)cols[c++]=i+w;
            if(i<n-w*w)cols[c++]=i+w*w;
            for(k=0;k<c;k++){
                j=cols[k];
                OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?6.01:-1.0,A));
            }
        }
    }
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_full_limit 20000000 -scale none -tol 1e-12 -maxiter 80 -restart 30 -print none",s));
    snprintf(option,sizeof(option),"-ilutp_md %d",(int)md);
    OK(lis_solver_set_option(option,s));
    OK(lis_solver_set_option(mode==1?"-ilutp_reuse 1":"-ilutp_reuse 2",s));
    OK(lis_solver_set_matrix(A,s));
    OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&t));OK(lis_vector_duplicate(A,&r));
    for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
    start=lis_wtime();OK(lis_precon_create(s,&pc));setup=lis_wtime()-start;
    CK(pc&&pc->ilutp_symbolic_valid&&pc->ilutp_reuse);
    h=hash_bytes(h,pc->ilut_perm,(size_t)n*sizeof(LIS_INT));
    h=hash_bytes(h,pc->D->value,(size_t)n*sizeof(LIS_SCALAR));
    for(i=0;i<n;i++){
        LIS_INT l=pc->L->nnz[i],u=pc->U->nnz[i];
        fill+=(uint64_t)l+u;
        h=hash_bytes(h,&l,sizeof(l));h=hash_bytes(h,&u,sizeof(u));
        h=hash_bytes(h,pc->L->index[i],(size_t)l*sizeof(LIS_INT));
        h=hash_bytes(h,pc->U->index[i],(size_t)u*sizeof(LIS_INT));
        h=hash_bytes(h,pc->L->value[i],(size_t)l*sizeof(LIS_SCALAR));
        h=hash_bytes(h,pc->U->value[i],(size_t)u*sizeof(LIS_SCALAR));
    }
    OK(lis_matvec(A,t,b));OK(lis_vector_set_all(0,x));
    start=lis_wtime();OK(lis_solve_kernel(A,b,x,s,pc));solve=lis_wtime()-start;
    OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS);OK(lis_solver_get_iter(s,&it));
    OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&isfinite(rn)&&rn/bn<1e-12);
    OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));CK(tn>0&&isfinite(en)&&en/tn<1e-10);
    printf("INITIAL_CERT model=%s w=%d md=%d reuse=%d n=%d fill=%" PRIu64 " hash=%016" PRIx64 " setup_s=%.9g solve_s=%.9g iter=%d residual=%.9g error=%.9g\n",argv[1],(int)w,(int)md,(int)mode,(int)n,fill,h,setup,solve,(int)it,(double)(rn/bn),(double)(en/tn));
    ret=0;
done:
    if(s)s->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(t)lis_vector_destroy(t);
    if(r)lis_vector_destroy(r);
    if(A)lis_matrix_destroy(A);
    if(init)lis_finalize();
    return ret;
}
