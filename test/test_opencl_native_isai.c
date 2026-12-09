/* Native experimental ISAI: independent physical residual, strict certification. */
#define _POSIX_C_SOURCE 200809L
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
extern unsigned long lis_opencl_certified_count(void);
static int trial(int m,int scaled,int rhs,int require,int changed)
{
    int n=m*m,i,j,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double a[100][100]={{0}},want[100],bv[100]={0},res=0.,norm=0.;
    unsigned long before=lis_opencl_certified_count(),delta;
    char opt[256];
    if(n>100)return 1;
    for(i=0;i<n;++i){
        a[i][i]=4.2+(changed && i==0?.125:0.);
        if(i%m)a[i][i-1]=-1.5;
        if(i%m!=m-1)a[i][i+1]=-.5;
        if(i>=m)a[i][i-m]=-1.;
        if(i+m<n)a[i][i+m]=-1.;
        want[i]=rhs==0?sin(.21*(i+1)):rhs==1?cos(.37*(i+1)):-sin(.21*(i+1));
    }
    if(scaled)for(i=0;i<n;++i)for(j=0;j<n;++j)a[i][j]*=(1.+.1*(i%7))*(1.+.2*(j%5));
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n))goto done;
    for(i=0;i<n;++i)for(j=0;j<n;++j)if(a[i][j]){
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A))goto done;
        bv[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<n;++i)if(lis_vector_set_value(LIS_INS_VALUE,i,bv[i],b))goto done;
    snprintf(opt,sizeof(opt),"-i fgmres -p ilut -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-8 -ilut_drop 0.005 -ilut_rate 8 -ilut_rcm %d -ilut_row_scale %d -ilut_equil %d -ilutp 0",scaled,scaled,scaled);
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver) || lis_solve(A,b,x,solver) ||
       solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-8)goto done;
    for(i=0;i<n;++i){
        double ax=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<n;++j)ax+=a[i][j]*x->value[j];
        res=hypot(res,bv[i]-ax);norm=hypot(norm,bv[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(norm>0. && res/norm<=1e-8) || delta!=(unsigned long)require)goto done;
    printf("NATIVE_ISAI rows=%d scaled=%d rhs=%d iterations=%d residual=%.17g certification=%lu\n",n,scaled,rhs,(int)solver->iter,res/norm,delta);
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(rc)fprintf(stderr,"FAIL native ISAI m=%d scaled=%d rhs=%d require=%d\n",m,scaled,rhs,require);
    return rc;
}
static int cache_sequence(void)
{
    int rc=0;
    /* Same factor bytes across independent solver/matrix allocations. */
    rc|=trial(8,0,0,1,0);rc|=trial(8,0,1,1,0);
    /* Change one diagonal value, then hold the new factors fixed. */
    rc|=trial(8,0,0,1,1);rc|=trial(8,0,1,1,1);
    /* Policy invalidation, including the packed scale buffer layout. */
    if(setenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE","fp16",1))return 1;
    rc|=trial(8,0,0,1,1);rc|=trial(8,0,1,1,1);
    if(setenv("LIS_OPENCL_ILU_NATIVE_ISAI_LANES","4",1))return 1;
    rc|=trial(8,0,0,1,1);rc|=trial(8,0,1,1,1);
    /* A rejected cached trial must not publish the inverse. */
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=trial(8,0,2,0,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=trial(8,0,2,1,1);
    /* Explicit disable must not hit or republish a prior key. */
    if(setenv("LIS_OPENCL_ISAI_CACHE","0",1))return 1;
    rc|=trial(8,0,0,1,1);
    if(setenv("LIS_OPENCL_ISAI_CACHE","1",1))return 1;
    rc|=trial(8,0,0,1,1);
    return rc;
}
static int refresh_sequence(void)
{
    int rc=0;
    if(setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","100",1))return 1;
    rc|=trial(8,0,0,1,0); /* fresh */
    rc|=trial(8,0,1,1,1); /* changed factors, frozen structure */
    rc|=trial(8,0,2,1,1); /* exact hit on refreshed values */
    if(setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","0",1))return 1;
    rc|=trial(8,0,0,1,1); /* same factors, tighter policy must reject and rebuild */
    rc|=trial(8,0,1,1,1); /* exact hit on rebuilt values */
    if(setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","100",1))return 1;
    rc|=trial(8,0,0,1,0); /* refreshed back to original factors */
    if(setenv("LIS_OPENCL_ISAI_REFRESH","0",1))return 1;
    rc|=trial(8,0,0,1,0); /* disabling refresh must rebuild even on numeric match */
    rc|=trial(8,0,1,1,0); /* exact hit on adaptive values */
    if(setenv("LIS_OPENCL_ISAI_REFRESH","1",1) || setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","0",1))return 1;
    rc|=trial(8,0,0,1,1); /* changed values, strict defect rejection and rebuild */
    rc|=trial(10,0,0,1,0); /* changed dimension, rebuild */
    return rc;
}
int main(int argc,char **argv)
{
    int require=1,rc=0,m,s,r,cache=0,refresh=0;
    if(argc>1 && !strcmp(argv[1],"--refresh")){refresh=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--cache")){cache=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--cpu")){require=0;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(lis_initialize(&argc,&argv))return 1;
    if(refresh)rc=refresh_sequence();
    else if(cache)rc=cache_sequence();
    else for(m=8;m<=10;m+=2)for(s=0;s<2;++s)for(r=0;r<3;++r)rc|=trial(m,s,r,require,0);
    lis_finalize();return rc;
}
