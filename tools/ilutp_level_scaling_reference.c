/* Public synthetic benchmark: independent dense blocks, repeated refresh. */
#include "lis.h"
#include "lis_precon.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL %d %s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) CK((q)==LIS_SUCCESS)
int main(int argc,char **argv){
    const LIS_INT nb=64,bs=160,n=nb*bs,nz=n*bs;
    LIS_INT *ptr=NULL,*idx=NULL,i,j,k,step,status,mode;
    LIS_SCALAR *val=NULL; LIS_MATRIX a=NULL;LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    int init=0,ret=1; double begin,refresh,solve; LIS_REAL bn,rn,en,tn;
    if(argc!=2)return 2; mode=atoi(argv[1]);if(mode!=1&&mode!=2)return 2;
    int ac=1;char *av[]={argv[0],NULL};char **ap=av;
    OK(lis_initialize(&ac,&ap));init=1;
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,n));OK(lis_matrix_malloc_csr(n,nz,&ptr,&idx,&val));
    for(i=0;i<n;i++){ptr[i]=i*bs;for(j=0;j<bs;j++){k=i*bs+j;idx[k]=(i/bs)*bs+j;val[k]=idx[k]==i?2.0:0.0005*(1+(i+3*j)%7);}}ptr[n]=nz;
    OK(lis_matrix_set_csr(nz,ptr,idx,val,a));ptr=NULL;idx=NULL;val=NULL;OK(lis_matrix_assemble(a));
    OK(lis_solver_create(&s));OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 64000000 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1 -scale none -print none -tol 1e-10 -restart 20 -maxiter 30",s));if(mode==2)OK(lis_solver_set_option("-ilutp_reuse 2",s));
    OK(lis_solver_set_matrix(a,s));OK(lis_vector_duplicate(a,&b));OK(lis_vector_duplicate(a,&x));OK(lis_vector_duplicate(a,&t));OK(lis_vector_duplicate(a,&r));for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
    begin=lis_wtime();OK(lis_precon_create(s,&pc));printf("CREATE mode=%d n=%d nnz=%d seconds=%.9f\n",(int)mode,(int)n,(int)nz,lis_wtime()-begin);fflush(stdout);
    for(step=0;step<6;step++){
        refresh=0.0;if(step){for(k=0;k<nz;k++)a->value[k]*=1.0+0.001*((k+step)%5);OK(lis_matrix_mark_values_changed(a));begin=lis_wtime();OK(lis_precon_update_ilut_frozen(s,pc));refresh=lis_wtime()-begin;}
        OK(lis_matvec(a,t,b));OK(lis_vector_set_all(0,x));begin=lis_wtime();OK(lis_solve_kernel(a,b,x,s,pc));solve=lis_wtime()-begin;
        OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS);OK(lis_matvec(a,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&isfinite(rn)&&rn/bn<1e-10);
        OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));CK(tn>0&&en/tn<1e-9);
        printf("SAMPLE step=%d refresh=%.9f solve=%.9f residual=%.12g error=%.12g\n",(int)step,refresh,solve,(double)(rn/bn),(double)(en/tn));fflush(stdout);
    }ret=0;
done:
    if(s)s->precon=NULL;if(pc)lis_precon_destroy(pc);if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);if(t)lis_vector_destroy(t);if(r)lis_vector_destroy(r);if(a)lis_matrix_destroy(a);if(ptr)lis_free(ptr);if(idx)lis_free(idx);if(val)lis_free(val);if(init)lis_finalize();return ret;
}
