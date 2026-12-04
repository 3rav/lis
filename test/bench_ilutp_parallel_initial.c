/* Independent-process benchmark, generated matrices only.
 * One preconditioner per process, fresh setup then two frozen refreshes. */
#include "lis.h"
#include "lis_precon.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL benchmark line %d: %s\n",__LINE__,#q);goto done;}}while(0)
#define OK(q) CK((q)==LIS_SUCCESS)
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT *ptr=NULL,*idx=NULL,i,j,k,n,nz=0,cap,status;
    LIS_SCALAR *val=NULL;
    int blocks,w,ordering,reuse,step,rep,ret=1,init=0;
    char option[128];const char *name;
    double start,setup=0,refresh=0,solve=0,maxres=0,maxerr=0,apply_serial=0,apply_selected=0;
    LIS_REAL bn,rn,en,tn;
    unsigned long long fill=0;
    if(argc!=4){fprintf(stderr,"usage: %s {blocks|grid16|grid20|grid24|grid30} {1|2} {1|2}\n",argv[0]);return 2;}
    name=argv[1];blocks=!strcmp(name,"blocks");w=!strcmp(name,"grid16")?16:!strcmp(name,"grid20")?20:!strcmp(name,"grid24")?24:!strcmp(name,"grid30")?30:0;
    ordering=atoi(argv[2]);reuse=atoi(argv[3]);
    if((!blocks&&!w)||(ordering!=1&&ordering!=2)||(reuse!=1&&reuse!=2))return 2;
    n=blocks?64*160:w*w*w;
    cap=blocks?n*160:7*n;
    {int lisargc=1;char *lisargs[]={argv[0],NULL};char **lisargv=lisargs;
     OK(lis_initialize(&lisargc,&lisargv));init=1;}
    ptr=malloc(((size_t)n+1)*sizeof(*ptr));idx=malloc((size_t)cap*sizeof(*idx));val=malloc((size_t)cap*sizeof(*val));
    CK(ptr&&idx&&val);
    for(i=0;i<n;i++) {
        LIS_INT cols[7];int count=0,c;
        ptr[i]=nz;
        if(blocks) {
            for(j=(i/160)*160;j<(i/160+1)*160;j++) {
                idx[nz]=j;val[nz++]=i==j?10.0:0.001*(1+(i+2*j)%7);
            }
        } else {
            if(i>=w*w)cols[count++]=i-w*w;
            if((i/w)%w)cols[count++]=i-w;
            if(i%w)cols[count++]=i-1;
            cols[count++]=i;
            if(i%w!=w-1)cols[count++]=i+1;
            if((i/w)%w!=w-1)cols[count++]=i+w;
            if(i<n-w*w)cols[count++]=i+w*w;
            for(c=0;c<count;c++){
                j=cols[c];idx[nz]=j;val[nz++]=i==j?10.0:0.01*(1+(i+2*j)%7);
            }
        }
    }
    ptr[n]=nz;CK(nz<=cap);
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,n));
    OK(lis_matrix_set_csr_external(nz,ptr,idx,val,A));OK(lis_matrix_assemble(A));
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 20000000 -ilutp_symbolic 1 -scale none -tol 1e-12 -maxiter 30 -print none",s));
    snprintf(option,sizeof(option),"-ilutp_md %d -ilutp_reuse %d",ordering,reuse);
    OK(lis_solver_set_option(option,s));OK(lis_solver_set_matrix(A,s));
    OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));OK(lis_vector_duplicate(A,&t));OK(lis_vector_duplicate(A,&r));
    for(i=0;i<n;i++)t->value[i]=0.5+0.1*(i%13);
    for(step=0;step<3;step++) {
        if(step) {
            for(k=0;k<A->nnz;k++)A->value[k]*=1.0+0.001*((k+step)%5);
            OK(lis_matrix_mark_values_changed(A));
            start=lis_wtime();OK(lis_precon_update_ilut_frozen(s,pc));
            refresh+=lis_wtime()-start;
        } else {
            start=lis_wtime();OK(lis_precon_create(s,&pc));setup=lis_wtime()-start;
            CK(pc&&pc->ilutp_symbolic_valid&&pc->ilutp_reuse);
            for(i=0;i<n;i++)fill+=(unsigned long long)pc->L->nnz[i]+pc->U->nnz[i];
        }
        OK(lis_matvec(A,t,b));OK(lis_vector_set_all(0,x));
        if(!step) {
            /* Warm both paths before timing. Reuse 1 forces serial even
             * with identical factors; no numerical refresh is involved. */
            s->precon=pc;s->ilutp_reuse=1;OK(lis_psolve_ilut_csr(s,b,r));
            s->ilutp_reuse=reuse;OK(lis_psolve_ilut_csr(s,b,x));
            CK(!memcmp(x->value,r->value,(size_t)n*sizeof(LIS_SCALAR)));
            s->ilutp_reuse=1;start=lis_wtime();
            for(rep=0;rep<12;rep++)OK(lis_psolve_ilut_csr(s,b,r));
            apply_serial=(lis_wtime()-start)/12;
            s->ilutp_reuse=reuse;start=lis_wtime();
            for(rep=0;rep<12;rep++)OK(lis_psolve_ilut_csr(s,b,x));
            apply_selected=(lis_wtime()-start)/12;
            CK(!memcmp(x->value,r->value,(size_t)n*sizeof(LIS_SCALAR)));
            s->ilutp_reuse=1;OK(lis_psolveh_ilut_csr(s,b,r));
            s->ilutp_reuse=reuse;OK(lis_psolveh_ilut_csr(s,b,x));
            CK(!memcmp(x->value,r->value,(size_t)n*sizeof(LIS_SCALAR)));
            printf("BENCH_APPLY model=%s md=%d reuse=%d serial_s=%.9g selected_s=%.9g exact=1\n",name,ordering,reuse,apply_serial,apply_selected);
            s->precon=NULL;OK(lis_vector_set_all(0,x));
        }
        start=lis_wtime();OK(lis_solve_kernel(A,b,x,s,pc));solve+=lis_wtime()-start;
        OK(lis_solver_get_status(s,&status));CK(status==LIS_SUCCESS);
        OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&isfinite(rn)&&rn/bn<1e-12);
        OK(lis_vector_copy(x,r));OK(lis_vector_axpy(-1,t,r));OK(lis_vector_nrm2(r,&en));OK(lis_vector_nrm2(t,&tn));CK(tn>0&&isfinite(en)&&en/tn<1e-11);
        if(rn/bn>maxres)maxres=rn/bn;
        if(en/tn>maxerr)maxerr=en/tn;
        s->precon=NULL;
    }
    printf("BENCH_RESULT model=%s n=%d nnz=%d md=%d reuse=%d fill=%llu setup_s=%.9g refresh_mean_s=%.9g solve_mean_s=%.9g residual=%.9g error=%.9g\n",name,(int)n,(int)nz,ordering,reuse,fill,setup,refresh/2,solve/3,maxres,maxerr);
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
    free(ptr);free(idx);free(val);
    if(init)lis_finalize();
    return ret;
}
