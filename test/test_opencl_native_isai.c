/* Native experimental ISAI: independent physical residual, strict certification. */
#define _POSIX_C_SOURCE 200809L
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "lis_esolver.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
/* This same fixture is also built against a true CPU-only library.
 * No OpenCL symbols are expected in that configuration. These private
 * test witnesses are identically zero; production code is unchanged. */
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
extern unsigned long lis_opencl_certified_count(void);
extern unsigned long lis_opencl_recycle_cache_hit_count(void);
#else
static unsigned long lis_opencl_certified_count(void) { return 0; }
static unsigned long lis_opencl_recycle_cache_hit_count(void) { return 0; }
#endif
/* Existing internal diagnostics, as in test_opencl_cg.c. */
extern LIS_INT lis_fgcrodr_get_stats(LIS_SOLVER,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *);
extern LIS_INT lis_fgcrodr_get_policy_stats(LIS_SOLVER,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *,LIS_UNSIGNED_INT *);
extern LIS_INT lis_fgcrodr_validate_recycle(LIS_SOLVER,LIS_REAL *,LIS_REAL *);
static int trial_mode(int m,int scaled,int rhs,int require,int changed,const char *method,const char *ras)
{
    int n=m*m,i,j,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;LIS_PRECON pc=NULL;
    double a[100][100]={{0}},want[100],bv[100]={0},res=0.,norm=0.;
    unsigned long before=lis_opencl_certified_count(),delta;
    char opt[512];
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
    snprintf(opt,sizeof(opt),"-i %s -p ilut -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-8 -ilut_drop 0.005 -ilut_rate 8 -ilut_rcm %d -ilut_row_scale %d -ilut_equil %d %s",method,scaled,scaled,scaled,ras?ras:"-ilutp 0");
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver))goto done;
    if(ras) {
        /* Prove that the tested object really contains native RAS,
         * rather than an accidental ordinary ILUT fallback. */
        if(lis_solver_set_matrix(A,solver) || lis_precon_create(solver,&pc) ||
           !pc || !pc->ilut_ras || lis_solve_kernel(A,b,x,solver,pc))goto done;
    }else if(lis_solve(A,b,x,solver))goto done;
    if(solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-8)goto done;
    for(i=0;i<n;++i){
        double ax=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<n;++j)ax+=a[i][j]*x->value[j];
        res=hypot(res,bv[i]-ax);norm=hypot(norm,bv[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(norm>0. && res/norm<=1e-8) || delta!=(unsigned long)require)goto done;
    if(ras)printf("RAS_GUARD method=%s options=%s residual=%.17g certification=%lu\n",method,ras,res/norm,delta);
    else printf("NATIVE_ISAI rows=%d scaled=%d rhs=%d iterations=%d residual=%.17g certification=%lu\n",n,scaled,rhs,(int)solver->iter,res/norm,delta);
    rc=0;
done:
    if(pc) {
        if(solver && solver->precon==pc)solver->precon=NULL;
        lis_precon_destroy(pc);
    }
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(rc)fprintf(stderr,"FAIL native ISAI m=%d scaled=%d rhs=%d require=%d\n",m,scaled,rhs,require);
    return rc;
}
static int trial(int m,int scaled,int rhs,int require,int changed)
{
    return trial_mode(m,scaled,rhs,require,changed,"fgmres",NULL);
}
static int ras_guard_sequence(void)
{
    int rc=0,k;
    const char *methods[]={"fgmres","fgcrodr"};
    for(k=0;k<2;++k) {
        const char *method=methods[k];
        rc|=trial_mode(8,0,0,0,0,method,
            "-ilutp 0 -ilut_ras_domains 3 -ilut_ras_overlap 0 -ilut_schur 0 -fgcrodr_k 1 -fgcrodr_intra 1");
        rc|=trial_mode(8,0,1,0,0,method,
            "-ilutp 0 -ilut_ras_domains 3 -ilut_ras_overlap 1 -ilut_schur 1 -fgcrodr_k 1 -fgcrodr_intra 1");
        rc|=trial_mode(8,0,2,0,0,method,
            "-ilutp 1 -ilutp_threshold 0.5 -ilut_ras_domains 3 -ilut_ras_overlap 2 -ilut_schur 0 -fgcrodr_k 1 -fgcrodr_intra 1");
    }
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
/* Same solver and matrix object, independently certified physical basis.
 * Change matrix values, inverse storage, and the actual preconditioner
 * (ISAI -> exact ILUT -> ISAI); historical Z remains physical. */
static int recycle_approx_sequence(int mode)
{
    enum { N=16 };
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    LIS_UNSIGNED_INT builds=0,uses=0,cross=0,previous=0;
    LIS_REAL orth=0,relation=0;
    double want[N],rhs,ax,rn,bn;
    int i,j,step,rc=1;
    const unsigned long expected_hits[]={0,1,0,1,1,1,1,0,0};
    const char *label=mode==2?"FSAI":mode==1?"TNS":"ISAI";
    if(lis_solver_create(&solver) || lis_solver_set_option(
        "-i fgcrodr -p ilut -restart 4 -fgcrodr_k 1 -fgcrodr_intra 1 "
        "-maxiter 300 -maxiter_noimp 0 -tol 1e-10 -scale none -print none "
        "-initx_zeros true -ilut_rate 1 -ilut_drop 0.05 -ilut_rcm 0 "
        "-ilut_row_scale 0 -ilut_equil 0 -ilutp 0",solver) ||
       lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    if(mode==2 && lis_solver_set_option("-p jacobi",solver))goto done;
    for(i=0;i<N;++i) {
        if(mode==2) {
            /* FSAI requires canonical sorted, exactly symmetric CSR.
             * RCO->CSR preserves insertion order; insert by column. */
            for(j=0;j<N;++j) {
                double v=0.;
                if(i==j)v=4.2+0.03*i;
                else if(i/4==j/4 && abs(i-j)==1)v=-1.;
                else if(abs(i-j)==4)v=-0.9;
                if(v && lis_matrix_set_value(LIS_INS_VALUE,i,j,v,A))goto done;
            }
        }else if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.2+0.03*i,A) ||
           (i%4 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,A)) ||
           (i%4!=3 && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.8,A)) ||
           (i>=4 && lis_matrix_set_value(LIS_INS_VALUE,i,i-4,-0.9,A)) ||
           (i<12 && lis_matrix_set_value(LIS_INS_VALUE,i,i+4,-0.7,A)))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x))goto done;
    if(mode==2) {
        for(i=0;i<N;++i)for(j=A->ptr[i]+1;j<A->ptr[i+1];++j)
            if(A->index[j-1]>=A->index[j]) {
                fprintf(stderr,"FAIL FSAI recycling fixture is not canonical CSR: row %d\n",i);
                goto done;
            }
    }
    for(step=0;step<9;++step) {
        unsigned long before=lis_opencl_certified_count(),hits=lis_opencl_recycle_cache_hit_count();
        unsigned long delta,hit_delta;
        if(step==2) {
            for(i=0;i<N;++i)for(j=A->ptr[i];j<A->ptr[i+1];++j)
                if(A->index[j]==i)A->value[j]+=0.01;
            if(lis_matrix_mark_values_changed(A))goto done;
        }
        if(mode==2) {
            if(step==4 && setenv("LIS_OPENCL_FSAI_CAP","1",1))goto done;
            if(step==5 && unsetenv("LIS_OPENCL_FSAI_CAP"))goto done;
            if(step==6 && setenv("LIS_OPENCL_FSAI_CAP","3",1))goto done;
        }else if(mode==1) {
            if(step==4 && setenv("LIS_OPENCL_ILU_TNS_DEGREE","4",1))goto done;
            if(step==5 && unsetenv("LIS_OPENCL_ILU_TNS_DEGREE"))goto done;
            if(step==6 && setenv("LIS_OPENCL_ILU_TNS_DEGREE","2",1))goto done;
        }else{
            if(step==4 && (setenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE","fp16",1) ||
                           setenv("LIS_OPENCL_ILU_NATIVE_ISAI_LANES","4",1)))goto done;
            if(step==5 && setenv("LIS_OPENCL_ILU_NATIVE_ISAI","0",1))goto done;
            if(step==6 && setenv("LIS_OPENCL_ILU_NATIVE_ISAI","1",1))goto done;
        }
        if(step==7 && setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))goto done;
        if(step==8 && setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))goto done;
        for(i=0;i<N;++i)want[i]=step>=7?cos(.63*(i+1))+.02*step*sin(i+1.):1.+.12*i+.01*step*(i%3);
        for(i=0;i<N;++i) {
            rhs=0.;
            for(j=A->ptr[i];j<A->ptr[i+1];++j)rhs+=A->value[j]*want[A->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs,b))goto done;
        }
        if(lis_vector_set_all(0.,x) || lis_solve(A,b,x,solver) ||
           solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) || solver->resid>1e-10)goto done;
        rn=bn=0.;
        for(i=0;i<N;++i) {
            if(!isfinite(x->value[i]) || fabs(x->value[i]-want[i])>1e-8)goto done;
            ax=0.;
            for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x->value[A->index[j]];
            rn=hypot(rn,b->value[i]-ax);bn=hypot(bn,b->value[i]);
        }
        if(!isfinite(rn) || !(bn>0.) || rn/bn>1e-10 ||
           lis_fgcrodr_get_stats(solver,&builds,NULL,&uses,NULL) || !builds || !uses ||
           lis_fgcrodr_get_policy_stats(solver,&cross,NULL,NULL,NULL) ||
           lis_fgcrodr_validate_recycle(solver,&orth,&relation) ||
           !isfinite(orth) || !isfinite(relation) || orth>1e-8 || relation>1e-8)goto done;
        delta=lis_opencl_certified_count()-before;hit_delta=lis_opencl_recycle_cache_hit_count()-hits;
        printf("RECYCLE_%s step=%d certification=%lu recycle_hits=%lu residual=%.17g orth=%.17g relation=%.17g\n",
            label,step,delta,hit_delta,rn/bn,(double)orth,(double)relation);
        if(delta!=(unsigned long)(step!=7) || hit_delta!=expected_hits[step] || (step==2 && cross<=previous))goto done;
        previous=cross;
    }
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(rc)fprintf(stderr,"FAIL combined %s recycling sequence\n",label);
    return rc;
}
static int auto_refresh_sequence(void)
{
    int rc=0;
    if(setenv("LIS_OPENCL_ISAI_REFRESH_MAX_PCT","100",1) ||
       setenv("LIS_OPENCL_ISAI_REFRESH_DRIFT_PCT","200",1) ||
       setenv("LIS_OPENCL_ISAI_REFRESH_MAX_AGE","1",1))return 1;
    rc|=trial(8,0,0,1,0); /* no cache */
    rc|=trial(8,0,1,1,1); /* accepted refresh */
    rc|=trial(8,0,2,1,1); /* exact hit, not a refresh generation */
    rc|=trial(8,0,0,1,0); /* age cap, rebuild */
    if(setenv("LIS_OPENCL_ISAI_REFRESH_DRIFT_PCT","0",1))return 1;
    rc|=trial(8,0,1,1,1); /* drift cap, rebuild */
    rc|=trial(8,0,2,1,1); /* exact hit */
    rc|=trial(10,0,0,1,0); /* structure mismatch */
    return rc;
}
/* Public block API, including partial tiles, empty row, dependent RHS,
 * numerical matrix change, and alias fallback. Independent CPU reference. */
static int block_spmm_sequence(void)
{
    enum { N=7,MAX=32 };
    LIS_MATRIX A=NULL;LIS_VECTOR X[MAX]={0},Y[MAX]={0},alias[2];
    const int widths[]={2,3,4,5,16,32,5};
    int i,j,k,t,rc=1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N))goto done;
    for(i=0;i<N;++i) {
        if(i==2)continue;
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,2.+.1*i,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+3)%N,-.7,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+1)%N,.4,A))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A))goto done;
    for(j=0;j<MAX;++j)
        if(lis_vector_duplicate(A,&X[j]) || lis_vector_duplicate(A,&Y[j]))goto done;
    for(t=0;t<(int)(sizeof(widths)/sizeof(widths[0]));++t) {
        int w=widths[t];
        if(t==6) {
            A->value[0]+=.125;
            if(lis_matrix_mark_values_changed(A))goto done;
        }
        for(j=0;j<w;++j)for(i=0;i<N;++i) {
            X[j]->value[i]=j==1?X[0]->value[i]:sin(.2*(i+1)*(j+1)+.1*t);
            Y[j]->value[i]=123.;
        }
        if(lis_matvec_block(A,w,X,Y))goto done;
        for(j=0;j<w;++j)for(i=0;i<N;++i) {
            double want=0.;
            for(k=A->ptr[i];k<A->ptr[i+1];++k)want+=A->value[k]*X[j]->value[A->index[k]];
            if(!isfinite(Y[j]->value[i]) || fabs(Y[j]->value[i]-want)>1e-12*fmax(1.,fabs(want)))goto done;
        }
        printf("BLOCK_SPMM rhs=%d PASS\n",w);
    }
    /* Duplicated output aliases must use original sequential semantics.
     * With two different inputs the second scalar result must win. */
    X[1]->value[0]+=.3;alias[0]=alias[1]=Y[0];
    if(lis_matvec_block(A,2,X,alias))goto done;
    for(i=0;i<N;++i) {
        double want=0.;
        for(k=A->ptr[i];k<A->ptr[i+1];++k)want+=A->value[k]*X[1]->value[A->index[k]];
        if(fabs(Y[0]->value[i]-want)>1e-12*fmax(1.,fabs(want)))goto done;
    }
    puts("BLOCK_SPMM alias fallback PASS");rc=0;
done:
    for(j=0;j<MAX;++j){if(X[j])lis_vector_destroy(X[j]);if(Y[j])lis_vector_destroy(Y[j]);}
    if(A)lis_matrix_destroy(A);return rc;
}
/* Full-space projected generalized eigenproblem witness. The metric is
 * positive diagonal; signed G is never used as an SPD metric. Products
 * go through the native B-Gram API; physical pencil checks use CPU data. */
static int pencil_sequence(void)
{
    enum { N=6 };
    const double frequency[N]={2.,3.,5.,8.,12.,16.};
    const double reciprocal[N]={.5,-.4,.25,-.2,.125,.0625};
    LIS_MATRIX K=NULL,B=NULL;
    LIS_VECTOR V[N]={0},W[N]={0},R[N]={0};
    double metric[N],Q[N*N],a[N*N],g[N*N],kmat[N*N],bmat[N*N];
    double eval[N],evec[N*N],err,maxres,maxorth;
    int i,j,k,mode,rc=1,used[N],positive;
    LIS_INT sweeps;
    for(mode=0;mode<2;++mode) {
        const double *spectrum=mode?reciprocal:frequency;
        memset(Q,0,sizeof(Q));memset(used,0,sizeof(used));positive=0;
        for(i=0;i<N;i+=2) {
            Q[i*N+i]=Q[(i+1)*N+i+1]=.8;
            Q[i*N+i+1]=-.6;Q[(i+1)*N+i]=.6;
        }
        for(i=0;i<N;++i)metric[i]=1.+.25*i;
        for(i=0;i<N;++i)for(j=0;j<N;++j) {
            double q=0.;
            for(k=0;k<N;++k)q+=Q[i*N+k]*spectrum[k]*Q[j*N+k];
            q*=sqrt(metric[i])*sqrt(metric[j]);
            kmat[i*N+j]=mode?(i==j?metric[i]:0.):q;
            bmat[i*N+j]=mode?q:(i==j?metric[i]:0.);
        }
        if(lis_matrix_create(LIS_COMM_WORLD,&K) || lis_matrix_create(LIS_COMM_WORLD,&B) ||
           lis_matrix_set_size(K,0,N) || lis_matrix_set_size(B,0,N))goto done;
        for(i=0;i<N;++i)for(j=0;j<N;++j) {
            if(kmat[i*N+j] && lis_matrix_set_value(LIS_INS_VALUE,i,j,kmat[i*N+j],K))goto done;
            if(bmat[i*N+j] && lis_matrix_set_value(LIS_INS_VALUE,i,j,bmat[i*N+j],B))goto done;
        }
        if(lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_set_type(B,LIS_MATRIX_CSR) ||
           lis_matrix_assemble(K) || lis_matrix_assemble(B))goto done;
        for(j=0;j<N;++j) {
            if(lis_vector_duplicate(K,&V[j]) || lis_vector_duplicate(K,&W[j]) ||
               lis_vector_duplicate(K,&R[j]))goto done;
            for(i=0;i<N;++i)V[j]->value[i]=i==j?1./sqrt(metric[i]):0.;
        }
        if(lis_eigen_block_bgram(mode?K:B,N,V,N,V,W,g) ||
           lis_eigen_block_bgram(mode?B:K,N,V,N,V,W,a))goto done;
        for(i=0;i<N;++i)for(j=0;j<N;++j)
            if(!isfinite(g[i*N+j]) || fabs(g[i*N+j]-(i==j?1.:0.))>1e-12 ||
               !isfinite(a[i*N+j]) || fabs(a[i*N+j]-a[j*N+i])>1e-12)goto done;
        if(lis_eigen_projected_solve(N,a,eval,evec,&sweeps,&err) ||
           lis_eigen_ritz_reconstruct(N,V,N,evec,N,R))goto done;
        maxres=maxorth=0.;
        for(j=0;j<N;++j) {
            int best=-1;
            double lambda=mode?1./eval[j]:eval[j],rn=0.,kn=0.,bn=0.;
            if(!isfinite(lambda))goto done;
            for(k=0;k<N;++k)if(!used[k] && fabs(eval[j]-spectrum[k])<1e-10){best=k;break;}
            if(best<0)goto done;
            used[best]=1;if(lambda>0.)++positive;
            for(i=0;i<N;++i) {
                double kv=0.,bv=0.;
                for(k=0;k<N;++k){kv+=kmat[i*N+k]*R[j]->value[k];bv+=bmat[i*N+k]*R[j]->value[k];}
                rn=hypot(rn,kv-lambda*bv);kn=hypot(kn,kv);bn=hypot(bn,bv);
            }
            if(!(kn+fabs(lambda)*bn>0.))goto done;
            rn/=kn+fabs(lambda)*bn;
            if(!isfinite(rn) || rn>1e-11)goto done;
            if(rn>maxres)maxres=rn;
            for(k=0;k<=j;++k) {
                double dot=0.;
                for(i=0;i<N;++i)dot+=metric[i]*R[j]->value[i]*R[k]->value[i];
                dot=fabs(dot-(j==k?1.:0.));
                if(!isfinite(dot) || dot>1e-11)goto done;
                if(dot>maxorth)maxorth=dot;
            }
        }
        if(positive!=(mode?4:N))goto done;
        printf("BLOCK_PENCIL kind=%s positive=%d residual=%.17g orth=%.17g PASS\n",
            mode?"buckling":"frequency",positive,maxres,maxorth);
        for(j=0;j<N;++j){lis_vector_destroy(V[j]);V[j]=NULL;lis_vector_destroy(W[j]);W[j]=NULL;lis_vector_destroy(R[j]);R[j]=NULL;}
        lis_matrix_destroy(K);K=NULL;lis_matrix_destroy(B);B=NULL;
    }
    rc=0;
done:
    for(j=0;j<N;++j){if(V[j])lis_vector_destroy(V[j]);if(W[j])lis_vector_destroy(W[j]);if(R[j])lis_vector_destroy(R[j]);}
    if(K)lis_matrix_destroy(K);if(B)lis_matrix_destroy(B);return rc;
}
/* Partial-space iterative pencil, not a full-space projection. K is
 * positive, B symmetric (signed for buckling); known separated leading
 * reciprocal eigenvalues. Independent physical residual and failure
 * publication guard for a one-cycle insufficient budget. */
static int iterative_pencil_sequence(void)
{
    enum {N=32,WIDTH=4,WANTED=2};
    LIS_MATRIX K=NULL,B=NULL;
    LIS_VECTOR V[WIDTH]={0},R[WANTED]={0};
    double metric[N],mu[N],lambda[WANTED],rel[WANTED],maxres,kn,bn,rn,kv,bv,dot;
    LIS_INT i,j,p,mode,steps=-1,rc=1,err;
    for(mode=0;mode<2;++mode){
        for(i=0;i<N;++i){
            metric[i]=1.+.025*i;
            mu[i]=i==0?.95:i==1?.75:i==2?.27:.1+.003*i;
            if(mode && i>=4 && i%3==0)mu[i]=-.4-.001*i;
        }
        if(lis_matrix_create(LIS_COMM_WORLD,&K) || lis_matrix_create(LIS_COMM_WORLD,&B) ||
           lis_matrix_set_size(K,0,N) || lis_matrix_set_size(B,0,N))goto done;
        for(i=0;i<N;++i){
            int mate=i^1,lo=i&~1;
            double v=metric[i]*(i%2?.36*mu[lo]+.64*mu[lo+1]:.64*mu[lo]+.36*mu[lo+1]);
            double off=.48*(mu[lo]-mu[lo+1])*sqrt(metric[lo]*metric[lo+1]);
            if(lis_matrix_set_value(LIS_INS_VALUE,i,i,metric[i],K))goto done;
            /* Preserve canonical ascending columns: odd rows have
             * their off-diagonal entry before the diagonal. */
            if(lis_matrix_set_value(LIS_INS_VALUE,i,mate<i?mate:i,mate<i?off:v,B) ||
               lis_matrix_set_value(LIS_INS_VALUE,i,mate<i?i:mate,mate<i?v:off,B))goto done;
        }
        if(lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_set_type(B,LIS_MATRIX_CSR) ||
           lis_matrix_assemble(K) || lis_matrix_assemble(B))goto done;
        for(j=0;j<WIDTH;++j){
            if(lis_vector_duplicate(K,&V[j]))goto done;
            for(i=0;i<N;++i)V[j]->value[i]=sin(.17*(i+1)*(j+1))+.1*cos(.31*(i+2)*(j+2));
        }
        for(j=0;j<WANTED;++j){
            if(lis_vector_duplicate(K,&R[j]) || lis_vector_set_all(17.,R[j]))goto done;
            lambda[j]=rel[j]=-7.;
        }
        steps=-1;
        err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,mode?.6:0.,
            1e-8,1,128,24,1e-12,&steps);
        if(err!=LIS_MAXITER || steps!=-1){
            fprintf(stderr,"ITERATIVE_PENCIL insufficient budget mode=%d status=%d steps=%d\n",(int)mode,(int)err,(int)steps);
            goto done;
        }
        for(j=0;j<WANTED;++j){
            if(lambda[j]!=-7. || rel[j]!=-7.)goto done;
            for(i=0;i<N;++i)if(R[j]->value[i]!=17.)goto done;
        }
        err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,mode?.6:0.,
            1e-8,128,128,24,1e-12,&steps);
        if(err || steps<=1){
            fprintf(stderr,"ITERATIVE_PENCIL solve mode=%d status=%d steps=%d\n",(int)mode,(int)err,(int)steps);
            goto done;
        }
        maxres=0.;
        for(j=0;j<WANTED;++j){
            if(fabs(lambda[j]-1./mu[j])>1e-7 || rel[j]>1e-8)goto done;
            rn=kn=bn=0.;
            for(i=0;i<N;++i){
                kv=metric[i]*R[j]->value[i];bv=0.;
                for(p=B->ptr[i];p<B->ptr[i+1];++p)bv+=B->value[p]*R[j]->value[B->index[p]];
                rn=hypot(rn,kv-lambda[j]*bv);kn=hypot(kn,kv);bn=hypot(bn,bv);
            }
            rn/=kn+fabs(lambda[j])*bn;
            if(!isfinite(rn) || rn>1e-8)goto done;
            if(rn>maxres)maxres=rn;
            for(p=0;p<=j;++p){
                dot=0.;for(i=0;i<N;++i)dot+=metric[i]*R[p]->value[i]*R[j]->value[i];
                if(fabs(dot-(p==j?1.:0.))>1e-8)goto done;
            }
        }
        printf("ITERATIVE_PENCIL kind=%s rows=%d width=%d wanted=%d steps=%d residual=%.17g PASS\n",
            mode?"buckling":"frequency",N,WIDTH,WANTED,(int)steps,maxres);
        for(j=0;j<WIDTH;++j){lis_vector_destroy(V[j]);V[j]=NULL;}
        for(j=0;j<WANTED;++j){lis_vector_destroy(R[j]);R[j]=NULL;}
        lis_matrix_destroy(K);K=NULL;lis_matrix_destroy(B);B=NULL;
    }
    puts("ITERATIVE_PENCIL insufficient budget preserves outputs PASS");rc=0;
done:
    for(j=0;j<WIDTH;++j)if(V[j])lis_vector_destroy(V[j]);
    for(j=0;j<WANTED;++j)if(R[j])lis_vector_destroy(R[j]);
    if(K)lis_matrix_destroy(K);if(B)lis_matrix_destroy(B);return rc;
}
/* Connected stiffness, analytic eigenpairs from Dirichlet sine modes.
 * B=I (frequency) or B=2.2I-.75K (indefinite signed buckling).
 * No full-space projection and no private eigensolver API required. */
static int iterative_pencil_connected(void)
{
    enum {N=16,WIDTH=4,WANTED=2};
    LIS_MATRIX K=NULL,B=NULL;
    LIS_VECTOR V[WIDTH]={0},R[WANTED]={0};
    double lambda[WANTED],rel[WANTED],expected,pi=acos(-1.),maxres,kn,bn,rn,kv,bv,dot;
    LIS_INT i,j,k,mode,steps=-1,rc=1,err;
    for(mode=0;mode<2;++mode){
        if(lis_matrix_create(LIS_COMM_WORLD,&K) || lis_matrix_create(LIS_COMM_WORLD,&B) ||
           lis_matrix_set_size(K,0,N) || lis_matrix_set_size(B,0,N))goto done;
        for(i=0;i<N;++i){
            for(k=i>0?i-1:i;k<=i+1 && k<N;++k){
                double a=k==i?4.:-1.;
                if(lis_matrix_set_value(LIS_INS_VALUE,i,k,a,K))goto done;
                if((mode || i==k) && lis_matrix_set_value(LIS_INS_VALUE,i,k,
                   mode?((i==k?2.2:0.)-.75*a):1.,B))goto done;
            }
        }
        if(lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_set_type(B,LIS_MATRIX_CSR) ||
           lis_matrix_assemble(K) || lis_matrix_assemble(B))goto done;
        for(j=0;j<WIDTH;++j){
            if(lis_vector_duplicate(K,&V[j]))goto done;
            for(i=0;i<N;++i){
                double theta=pi*(i+1)/(N+1);
                V[j]->value[i]=sin((j+1)*theta)+.3*sin((j+6)*theta)+.15*sin(12*theta);
            }
        }
        for(j=0;j<WANTED;++j){
            if(lis_vector_duplicate(K,&R[j]) || lis_vector_set_all(17.,R[j]))goto done;
            lambda[j]=rel[j]=-7.;
        }
        steps=-1;
        if(lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,lambda,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps)!=LIS_ERR_ILL_ARG)goto done;
        if(lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,R[0]->value,rel,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps)!=LIS_ERR_ILL_ARG)goto done;
        if(lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,K->value,rel,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps)!=LIS_ERR_ILL_ARG)goto done;
        {double save=V[0]->value[0];V[0]->value[0]=NAN;
         err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps);V[0]->value[0]=save;
         if(err!=LIS_ERR_ILL_ARG)goto done;}
        if(steps!=-1)goto done;
        for(j=0;j<WANTED;++j){
            if(lambda[j]!=-7. || rel[j]!=-7.)goto done;
            for(i=0;i<N;++i)if(R[j]->value[i]!=17.)goto done;
        }
        err=lis_eigen_block_inverse_pencil(K,B,WIDTH,WANTED,V,R,lambda,rel,mode?.5:0.,
            1e-8,128,256,32,1e-12,&steps);
        if(err || steps<=1){fprintf(stderr,"CONNECTED_PENCIL mode=%d status=%d steps=%d\n",(int)mode,(int)err,(int)steps);goto done;}
        maxres=0.;
        for(j=0;j<WANTED;++j){
            expected=4.-2.*cos(pi*(j+1)/(N+1));
            if(mode)expected/=2.2-.75*expected;
            if(fabs(lambda[j]-expected)>1e-6 || rel[j]>1e-8)goto done;
            rn=kn=bn=0.;
            for(i=0;i<N;++i){
                kv=bv=0.;
                for(k=K->ptr[i];k<K->ptr[i+1];++k)kv+=K->value[k]*R[j]->value[K->index[k]];
                for(k=B->ptr[i];k<B->ptr[i+1];++k)bv+=B->value[k]*R[j]->value[B->index[k]];
                rn=hypot(rn,kv-lambda[j]*bv);kn=hypot(kn,kv);bn=hypot(bn,bv);
            }
            rn/=kn+fabs(lambda[j])*bn;
            if(!isfinite(rn) || rn>1e-8)goto done;
            maxres=fmax(maxres,rn);
            for(k=0;k<=j;++k){
                dot=0.;
                for(i=0;i<N;++i){
                    kv=4.*R[j]->value[i];
                    if(i>0)kv-=R[j]->value[i-1];
                    if(i+1<N)kv-=R[j]->value[i+1];
                    dot+=R[k]->value[i]*kv;
                }
                if(fabs(dot-(k==j?1.:0.))>1e-8)goto done;
            }
        }
        printf("CONNECTED_PENCIL kind=%s rows=%d width=%d wanted=%d steps=%d residual=%.17g PASS\n",
            mode?"buckling":"frequency",N,WIDTH,WANTED,(int)steps,maxres);
        for(j=0;j<WIDTH;++j){lis_vector_destroy(V[j]);V[j]=NULL;}
        for(j=0;j<WANTED;++j){lis_vector_destroy(R[j]);R[j]=NULL;}
        lis_matrix_destroy(K);K=NULL;lis_matrix_destroy(B);B=NULL;
    }
    puts("CONNECTED_PENCIL public API alias and nonfinite guards PASS");rc=0;
done:
    for(j=0;j<WIDTH;++j)if(V[j])lis_vector_destroy(V[j]);
    for(j=0;j<WANTED;++j)if(R[j])lis_vector_destroy(R[j]);
    if(K)lis_matrix_destroy(K);if(B)lis_matrix_destroy(B);
    return rc;
}
/* Long exact triangular schedules, small off-diagonal entries. The
 * TNS quality gate should pass; actual timing still decides whether
 * to retain TNS. Independent full CSR certificate remains mandatory. */
/* Same matrix/RHS and device; only the execution policy changes.
 * Reverting an option is also a miss: a single decision is retained. */
static int adaptive_execution_policy_step(int pass)
{
    if(pass==0)return setenv("LIS_OPENCL_SPMV","scalar",1) ||
        unsetenv("LIS_OPENCL_GMRES_BATCH_UPDATE");
    if(pass==2)return setenv("LIS_OPENCL_GMRES_BATCH_UPDATE","1",1);
    if(pass==4)return unsetenv("LIS_OPENCL_GMRES_BATCH_UPDATE");
    if(pass==6)return setenv("LIS_OPENCL_SPMV","vector",1);
    return 0;
}
static int adaptive_quality_sequence(int cache_test,int require)
{
    enum {N=768,SIDE=16};
    int alternative_cache=cache_test==7 || cache_test==8;
    int execution_test=cache_test==9,cross_policy=cache_test==10,recovery_test=cache_test==11,multi_cache_test=cache_test==12,multi_cost_test=cache_test==13,multi_long_test=cache_test==14;
    static const char *const cross_policies[]={"tns-cache","isai-cache","parilut-cache","tns-revalidate","tns-cache"};
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    /* ParILUT's strict sparse builder rejects the stronger grid.
     * Use the qualified weak stencil and bound the native ILUT fill
     * rate (not the drop tolerance, which only drops new fill). */
    int parilut_recovery=recovery_test && policy && !strcmp(policy,"parilut-cache");
    int grid=cache_test==3 || cache_test==4 || (recovery_test && !parilut_recovery),n=grid?N:256;
    int weak=cache_test==5 || cache_test==6 || alternative_cache || execution_test || cross_policy || parilut_recovery || multi_cache_test || multi_cost_test || multi_long_test;
    int tiny=cache_test==6 || cache_test==8 || cross_policy || parilut_recovery || multi_cache_test || multi_cost_test || multi_long_test || (execution_test && policy && !strcmp(policy,"parilut-cache"));
    char options[512];
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double want[N],rhs[N],res,norm,ax,started,solve_s,check_s,err,wn;int i,j,pass,rc=1;
    unsigned long before;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n))goto done;
    for(i=0;i<n;++i){
        if(grid){
            int node=i/3,dof=i%3,other;
            /* Connected synthetic 2-D grid with three coupled scalar
             * unknowns per node, not an assembled elasticity matrix. */
            if(node%SIDE && lis_matrix_set_value(LIS_INS_VALUE,i,i-3,-1.5,A))goto done;
            if(node%SIDE!=SIDE-1 && lis_matrix_set_value(LIS_INS_VALUE,i,i+3,-.5,A))goto done;
            if(node>=SIDE && lis_matrix_set_value(LIS_INS_VALUE,i,i-3*SIDE,-1.,A))goto done;
            if(node<SIDE*(SIDE-1) && lis_matrix_set_value(LIS_INS_VALUE,i,i+3*SIDE,-1.,A))goto done;
            for(other=0;other<3;++other)if(other!=dof &&
                lis_matrix_set_value(LIS_INS_VALUE,i,3*node+other,-.12,A))goto done;
            if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.7+.05*(node%7)+.03*dof,A))goto done;
        }else{
            if(i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,tiny?-.0001:weak?-.0006:-.06,A))goto done;
            if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.+(i%7)*.125,A))goto done;
            if(i+1<n && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,tiny?-.00008:weak?-.0004:-.04,A))goto done;
        }
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x))goto done;
    for(pass=0;pass<(multi_long_test?20:multi_cache_test?15:multi_cost_test?6:cross_policy?10:recovery_test?5:execution_test?8:grid?6:alternative_cache?12:cache_test==2?12:cache_test==1?7:3);++pass){
        int rhs_id=multi_long_test?(pass<10?0:1):multi_cache_test?(pass<10?0:1):multi_cost_test?(pass<3?0:1):(alternative_cache || execution_test || cross_policy || recovery_test)?0:cache_test==1?(pass<2?0:1):pass;
        int expected=((cache_test==4 || recovery_test) && pass==2) || (multi_cache_test && pass==12)?0:require;
        if(multi_cache_test && pass==12 && setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))goto done;
        if(multi_cache_test && pass==13 && setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))goto done;
        if(execution_test && adaptive_execution_policy_step(pass))goto done;
        if(cross_policy && setenv("LIS_OPENCL_PRECON_AUTO",cross_policies[pass/2],1))goto done;
        if(recovery_test && pass==2 && setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))goto done;
        if(recovery_test && pass==3 && setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))goto done;
        if(cache_test==4 && pass==2 && setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))goto done;
        if(cache_test==4 && pass==3 && setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))goto done;
        if((cache_test==1 && pass==4) || (cache_test==2 && pass==10) || (grid && !recovery_test && pass==4) || (alternative_cache && pass==10) || (multi_cache_test && pass==10) || (multi_cost_test && pass==3) || (multi_long_test && pass==10)){
            for(j=A->ptr[0];j<A->ptr[1];++j)if(A->index[j]==0)A->value[j]+=.125;
        }
        if(cache_test==1 && pass==5 && setenv("LIS_OPENCL_PRECON_AUTO","tns",1))goto done;
        if(cache_test==1 && pass==6 && setenv("LIS_OPENCL_PRECON_AUTO","tns-cache",1))goto done;
        for(i=0;i<n;++i)want[i]=sin(.17*(i+1+rhs_id))+.25*cos(.31*(i+2));
        for(i=0;i<n;++i){
            rhs[i]=0.;for(j=A->ptr[i];j<A->ptr[i+1];++j)rhs[i]+=A->value[j]*want[A->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
        }
        if(snprintf(options,sizeof(options),"-i fgmres -p ilut -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-8 -ilut_drop %s -ilut_rate %s -ilut_rcm 0 -ilut_row_scale 0 -ilut_equil 0 -ilutp 0",weak?"1e-8":"0.005",parilut_recovery?"0.5":"8")>=(int)sizeof(options))goto done;
        if(lis_solver_create(&solver) || lis_vector_set_all(0.,x) ||
           lis_solver_set_option(options,solver))goto done;
        before=lis_opencl_certified_count();
        started=lis_wtime();
        if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
           lis_opencl_certified_count()-before!=(unsigned long)expected || !isfinite(solver->resid) ||
           solver->resid>1e-8)goto done;
        solve_s=lis_wtime()-started;
        started=lis_wtime();
        res=norm=err=wn=0.;
        for(i=0;i<n;++i){
            ax=0.;for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x->value[A->index[j]];
            res=hypot(res,rhs[i]-ax);norm=hypot(norm,rhs[i]);
            err=hypot(err,x->value[i]-want[i]);wn=hypot(wn,want[i]);
        }
        check_s=lis_wtime()-started;
        if(!(norm>0. && res/norm<=1e-8 && wn>0. && err/wn<=1e-7) ||
           !isfinite(solve_s) || solve_s<=0. || !isfinite(check_s) || check_s<0.)goto done;
        printf("ADAPTIVE_COST pass=%d solve_s=%.17g independent_check_s=%.17g forward_error=%.17g iterations=%d\n",
            pass,solve_s,check_s,err/wn,(int)solver->iter);
        if(grid || recovery_test)printf("ADAPTIVE_GRID rows=%d pass=%d iterations=%d original_residual=%.17g certification=%d PASS\n",n,pass,(int)solver->iter,res/norm,expected);
        else printf("ADAPTIVE_QUALITY rows=%d pass=%d iterations=%d original_residual=%.17g PASS\n",n,pass,(int)solver->iter,res/norm);
        /* Keep stdout records intact when verbose stderr shares the CI log. */
        if(fflush(stdout)==EOF)goto done;
        lis_solver_destroy(solver);solver=NULL;
    }
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);return rc;
}
static int parilut_sequence(int require)
{
    int rc=0,m,r;
    /* Connected nonsymmetric grid, independent original residual via
     * the existing strict FGMRES fixture. Ordered/scaled native ILUT,
     * fixed GMRES and exhausted trial budget must use CPU. */
    for(m=8;m<=10;m+=2)for(r=0;r<3;++r)rc|=trial(m,0,r,require,r==2);
    rc|=trial(8,1,0,0,0);
    rc|=trial_mode(8,0,1,0,0,"gmres",NULL);
    return rc;
}
static int tns_sequence(int require)
{
    int rc=0,m,r;
    for(m=8;m<=10;m+=2)for(r=0;r<3;++r)rc|=trial(m,0,r,require,0);
    /* Ordered/equilibrated native factors are not yet supported. */
    rc|=trial(8,1,0,0,0);
    rc|=trial_mode(8,0,1,0,0,"gmres",NULL);
    rc|=trial_mode(8,0,1,0,0,"fgcrodr",NULL);
    return rc;
}
static int fsai_trial(int n,int asymmetric,const char *method,int require,int variant)
{
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double a[64][64]={{0}},want[64],rhs[64]={0},rn=0.,bn=0.,err=0.,wn=0.,started,wall;
    char opt[256];int i,j,rc=1;
    unsigned long before=lis_opencl_certified_count(),delta;
    if(n>64 || n<3)goto done;
    for(i=0;i<n;++i){
        a[i][i]=4.+.01*i+.125*variant;
        for(j=0;j<n;++j)if(i!=j && abs(i-j)<=2)a[i][j]=-.65/(abs(i-j));
        want[i]=sin(.23*(i+1));
    }
    if(asymmetric)a[0][1]-=.1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n))goto done;
    for(i=0;i<n;++i)for(j=0;j<n;++j)if(a[i][j]){
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A))goto done;
        rhs[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<n;++i)if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
    snprintf(opt,sizeof(opt),"-i %s -p jacobi -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-10",method);
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver))goto done;
    started=lis_wtime();
    if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
       !isfinite(solver->resid) || solver->resid>1e-10)goto done;
    wall=lis_wtime()-started;
    for(i=0;i<n;++i){
        double v=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<n;++j)v+=a[i][j]*x->value[j];
        rn=hypot(rn,rhs[i]-v);bn=hypot(bn,rhs[i]);
        err=hypot(err,x->value[i]-want[i]);wn=hypot(wn,want[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(bn>0.) || !isfinite(rn) || rn/bn>1e-10 || delta!=(unsigned long)require ||
       !(wn>0.) || !isfinite(err) || err/wn>1e-8 || !isfinite(wall) || wall<=0.)goto done;
    printf("FSAI_COST rows=%d variant=%d wall_s=%.17g forward_error=%.17g iterations=%d certification=%lu\n",
        n,variant,wall,err/wn,(int)solver->iter,delta);
    printf("NATIVE_FSAI rows=%d asymmetric=%d method=%s iterations=%d residual=%.17g certification=%lu PASS\n",
        n,asymmetric,method,(int)solver->iter,rn/bn,delta);
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);if(b)lis_vector_destroy(b);if(A)lis_matrix_destroy(A);
    return rc;
}
static int fsai_sequence(int require)
{
    int rc=0;
    rc|=fsai_trial(24,0,"fgmres",require,0);
    rc|=fsai_trial(64,0,"fgmres",require,0);
    rc|=fsai_trial(24,1,"fgmres",0,0);
    rc|=fsai_trial(24,0,"gmres",0,0);
    return rc;
}
static int fsai_cost_sequence(int require)
{
    int rc=0,i;
    for(i=0;i<6;++i)rc|=fsai_trial(64,0,"fgmres",require,i<3?0:1);
    return rc;
}
static int fsai_execution_policy_sequence(void)
{
    int i,rc=0;
    for(i=0;i<8;++i){
        if(adaptive_execution_policy_step(i))return 1;
        rc|=fsai_trial(24,0,"fgmres",1,0);
    }
    return rc;
}
static int fsai_adaptive_cache_sequence(void)
{
    int rc=0,i;
    for(i=0;i<10;++i)rc|=fsai_trial(24,0,"fgmres",1,0);
    rc|=fsai_trial(24,0,"fgmres",1,1);
    rc|=fsai_trial(24,0,"fgmres",1,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",0,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",1,1);
    rc|=fsai_trial(24,0,"fgmres",1,1);
    return rc;
}
static int fsai_cache_sequence(void)
{
    int rc=0;
    if(setenv("LIS_OPENCL_FSAI_CAP","3",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",1,0);
    rc|=fsai_trial(24,0,"fgmres",1,0);
    rc|=fsai_trial(24,0,"fgmres",1,1);
    rc|=fsai_trial(24,0,"fgmres",1,1);
    if(setenv("LIS_OPENCL_FSAI_CAP","8",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",1,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",0,1);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",1,1);
    rc|=fsai_trial(24,0,"fgmres",1,1);
    return rc;
}
static int fsai_refresh_sequence(void)
{
    int rc=0;
    if(setenv("LIS_OPENCL_FSAI_CAP","3",1) ||
       setenv("LIS_OPENCL_FSAI_REFRESH_MAX_AGE","1",1) ||
       setenv("LIS_OPENCL_FSAI_REFRESH_DRIFT_PCT","10",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",1,0);
    rc|=fsai_trial(24,0,"fgmres",1,1);
    rc|=fsai_trial(24,0,"fgmres",1,1);
    rc|=fsai_trial(24,0,"fgmres",1,2);
    rc|=fsai_trial(24,0,"fgmres",1,100);
    rc|=fsai_trial(24,0,"fgmres",1,100);
    if(setenv("LIS_OPENCL_FSAI_CAP","8",1))return 1;
    rc|=fsai_trial(24,0,"fgmres",1,100);
    return rc;
}
static int block_jacobi_trial(int bs,int coupled,int extra,int asymmetric,const char *method,int require)
{
    enum {MAX=25};
    int size=24+extra,i,j,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double a[MAX][MAX]={{0}},want[MAX],rhs[MAX]={0},rn=0.,bn=0.,err=0.,wn=0.,started,elapsed;
    unsigned long before=lis_opencl_certified_count(),delta;
    char opt[256];
    for(i=0;i<size;++i){
        want[i]=sin(.23*(i+1))+.1*cos(.13*i);
        for(j=0;j<size;++j){
            if(i==j)a[i][j]=4.+.025*i;
            else if(i/bs==j/bs)a[i][j]=-.35/(1.+abs(i-j));
            else if(coupled && abs(i-j)==bs)a[i][j]=-.2;
        }
    }
    if(asymmetric==1)a[0][1]-=.1; /* invalid local symmetry */
    if(asymmetric==2){ /* valid SPD blocks, asymmetric coupling and missing local edge */
        a[0][bs]-=.3;a[0][1]=a[1][0]=0.;
    }
    if(asymmetric==3){ /* symmetric indefinite global system */
        double energy=0.;
        for(i=0;i<size;++i)for(j=0;j<size;++j){
            if(abs(i-j)==bs)a[i][j]=-4.5;
            energy+=a[i][j];
        }
        /* e_i^T A e_i > 0, ones^T A ones < 0: explicit witness. */
        if(!(a[0][0]>0. && energy<0.))goto done;
    }
    if(asymmetric==4)a[0][1]=a[1][0]=5.; /* invalid local SPD */
    if(asymmetric==5){ /* nonsymmetric pivoting blocks */
        for(i=0;i<size-1;i+=bs){a[i][i]=.125;a[i+1][i]=2.;a[i][i+1]=1.;}
    }
    if(asymmetric==6){ /* singular first local block, coupled original system */
        for(j=0;j<bs;++j)a[1][j]=a[0][j];
    }
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,size))goto done;
    for(i=0;i<size;++i)for(j=0;j<size;++j)if(a[i][j]){
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A))goto done;
        rhs[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<size;++i)if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
    snprintf(opt,sizeof(opt),"-i %s -p jacobi -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-10",method);
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver))goto done;
    started=lis_wtime();
    if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
       !isfinite(solver->resid) || solver->resid>1e-10)goto done;
    elapsed=lis_wtime()-started;
    for(i=0;i<size;++i){
        double v=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<size;++j)v+=a[i][j]*x->value[j];
        rn=hypot(rn,rhs[i]-v);bn=hypot(bn,rhs[i]);
        err=hypot(err,x->value[i]-want[i]);wn=hypot(wn,want[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(bn>0. && wn>0. && rn/bn<=1e-10 && err/wn<=1e-8) ||
       !isfinite(elapsed) || elapsed<=0. || delta!=(unsigned long)require ||
       (require && ((!coupled && solver->iter!=1) || (coupled && solver->iter<=1))))goto done;
    printf("BLOCK_JACOBI_SOLVE dof=%d rows=%d coupled=%d asymmetric=%d method=%s iterations=%d residual=%.17g forward_error=%.17g solve_s=%.17g certification=%lu PASS\n",
        bs,size,coupled,asymmetric,method,(int)solver->iter,rn/bn,err/wn,elapsed,delta);
    if(fflush(stdout)==EOF)goto done;
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);return rc;
}
static int block_jacobi_sequence(int require)
{
    int rc=0,bs;
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    if(!policy || (strcmp(policy,"block3") && strcmp(policy,"block6")))return 1;
    bs=!strcmp(policy,"block3")?3:6;
    rc|=block_jacobi_trial(bs,0,0,0,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,0,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,1,0,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,1,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,0,"gmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,0,"fgmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,0,"fgmres",require);
    return rc;
}
static int block_jacobi_local_sequence(int require)
{
    int rc=0,bs;
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    if(!policy || (strcmp(policy,"block3-local") && strcmp(policy,"block6-local")))return 1;
    bs=!strcmp(policy,"block3-local")?3:6;
    rc|=block_jacobi_trial(bs,1,0,2,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,3,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,1,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,4,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,1,2,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,2,"gmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,2,"fgmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,2,"fgmres",require);
    return rc;
}
static int block_lu_sequence(int require)
{
    int rc=0,bs;
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    if(!policy || (strcmp(policy,"block3-lu") && strcmp(policy,"block6-lu")))return 1;
    bs=!strcmp(policy,"block3-lu")?3:6;
    rc|=block_jacobi_trial(bs,0,0,5,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,5,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,4,"fgmres",require);
    rc|=block_jacobi_trial(bs,1,0,6,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,1,5,"fgmres",0);
    rc|=block_jacobi_trial(bs,1,0,5,"gmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,5,"fgmres",0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=block_jacobi_trial(bs,1,0,5,"fgmres",require);
    return rc;
}
/* Connected synthetic node-major SPD graph, not an assembled element
 * matrix. Stronger intra-node coupling and weaker inter-node edges.
 * All modes see the same CSR, starting iterate and manufactured RHS. */
static int block_jacobi_cost(int bs,int require)
{
    enum {SIDE=12,NODES=SIDE*SIDE,MAX=NODES*6};
    int n=NODES*bs,i,j,k,node,dof,pass,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double want[MAX],rhs[MAX],rn,bn,err,wn,ax,started,elapsed;
    unsigned long before,delta;
    const char *opt="-i fgmres -p jacobi -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-10";
    if(bs!=3 && bs!=6)return 1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n))goto done;
    for(i=0;i<n;++i){
        node=i/bs;dof=i%bs;
        /* Insert in ascending column order: the restricted-row
         * builders require canonical CSR, unlike scalar Jacobi. */
        if(node>=SIDE && lis_matrix_set_value(LIS_INS_VALUE,i,i-SIDE*bs,-.25,A))goto done;
        if(node%SIDE && lis_matrix_set_value(LIS_INS_VALUE,i,i-bs,-.25,A))goto done;
        for(k=0;k<bs;++k){
            double v=k==dof?1.8+.65*(bs-1)+.025*(node%7)+.02*dof:-.65+.02*abs(k-dof);
            if(lis_matrix_set_value(LIS_INS_VALUE,i,node*bs+k,v,A))goto done;
        }
        if(node%SIDE!=SIDE-1 && lis_matrix_set_value(LIS_INS_VALUE,i,i+bs,-.25,A))goto done;
        if(node<NODES-SIDE && lis_matrix_set_value(LIS_INS_VALUE,i,i+SIDE*bs,-.25,A))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x))goto done;
    for(i=0;i<n;++i)for(j=A->ptr[i]+1;j<A->ptr[i+1];++j)
        if(A->index[j]<=A->index[j-1]){
            fprintf(stderr,"BLOCK_COST noncanonical fixture row=%d\n",i);goto done;
        }
    for(pass=0;pass<6;++pass){
        if(pass==3)for(i=0;i<n;++i)for(j=A->ptr[i];j<A->ptr[i+1];++j)
            if(A->index[j]==i)A->value[j]+=.125;
        for(i=0;i<n;++i)want[i]=sin(.071*(i+1+(pass>=3)))+.25*cos(.13*(i+2));
        for(i=0;i<n;++i){
            rhs[i]=0.;
            for(j=A->ptr[i];j<A->ptr[i+1];++j)rhs[i]+=A->value[j]*want[A->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
        }
        if(lis_solver_create(&solver) || lis_vector_set_all(0.,x) ||
           lis_solver_set_option((char *)opt,solver))goto done;
        before=lis_opencl_certified_count();started=lis_wtime();
        if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
           !isfinite(solver->resid) || solver->resid>1e-10)goto done;
        elapsed=lis_wtime()-started;delta=lis_opencl_certified_count()-before;
        rn=bn=err=wn=0.;
        for(i=0;i<n;++i){
            ax=0.;
            for(j=A->ptr[i];j<A->ptr[i+1];++j)ax+=A->value[j]*x->value[A->index[j]];
            rn=hypot(rn,rhs[i]-ax);bn=hypot(bn,rhs[i]);
            err=hypot(err,x->value[i]-want[i]);wn=hypot(wn,want[i]);
        }
        if(!(bn>0. && wn>0. && rn/bn<=1e-10 && err/wn<=1e-8) ||
           !isfinite(elapsed) || elapsed<=0. || delta!=(unsigned long)require || solver->iter<=1)goto done;
        printf("BLOCK_COST dof=%d rows=%d pass=%d iterations=%d residual=%.17g forward_error=%.17g solve_s=%.17g certification=%lu PASS\n",
            bs,n,pass,(int)solver->iter,rn/bn,err/wn,elapsed,delta);
        if(fflush(stdout)==EOF)goto done;
        lis_solver_destroy(solver);solver=NULL;
    }
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(rc)fprintf(stderr,"BLOCK_COST fixture failed dof=%d expected_certification=%d\n",bs,require);
    if(A)lis_matrix_destroy(A);return rc;
}
static int block_ilu0_trial(int bs,int coupled,int extra,int asymmetric,const char *method,int require,int exact)
{
    enum {MAX=25};
    int size=24+extra,i,j,rc=1;
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER solver=NULL;
    double a[MAX][MAX]={{0}},want[MAX],rhs[MAX]={0},rn=0.,bn=0.,err=0.,wn=0.,started,elapsed;
    unsigned long before=lis_opencl_certified_count(),delta;
    char opt[256];
    for(i=0;i<size;++i){
        want[i]=sin(.23*(i+1))+.1*cos(.13*i);
        for(j=0;j<size;++j){
            if(i==j)a[i][j]=4.+.025*i;
            else if(i/bs==j/bs)a[i][j]=-.35/(1.+abs(i-j));
            else if(coupled && abs(i-j)==bs)a[i][j]=-.2;
        }
    }
    if(asymmetric==1)a[0][1]-=.1; /* invalid local symmetry */
    if(asymmetric==2){ /* valid SPD blocks, asymmetric coupling and missing local edge */
        a[0][bs]-=.3;a[0][1]=a[1][0]=0.;
    }
    if(asymmetric==3){ /* symmetric indefinite global system */
        double energy=0.;
        for(i=0;i<size;++i)for(j=0;j<size;++j){
            if(abs(i-j)==bs)a[i][j]=-4.5;
            energy+=a[i][j];
        }
        /* e_i^T A e_i > 0, ones^T A ones < 0: explicit witness. */
        if(!(a[0][0]>0. && energy<0.))goto done;
    }
    if(asymmetric==4)a[0][1]=a[1][0]=5.; /* invalid local SPD */
    if(asymmetric==5){ /* nonsymmetric pivoting blocks */
        for(i=0;i<size-1;i+=bs){a[i][i]=.125;a[i+1][i]=2.;a[i][i+1]=1.;}
    }
    if(asymmetric==6){ /* singular first local block, coupled original system */
        for(j=0;j<bs;++j)a[1][j]=a[0][j];
    }
    if(asymmetric==7){
        for(i=0;i<bs;++i){a[i][i]=.125+.03*i;a[i][size-bs+i]=-.2;a[size-bs+i][i]=.15;}
        a[0][1]=1.;a[1][0]=2.;a[1][1]=4.;
    }
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,size))goto done;
    for(i=0;i<size;++i)for(j=0;j<size;++j)if(a[i][j]){
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A))goto done;
        rhs[i]+=a[i][j]*want[j];
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) || lis_solver_create(&solver))goto done;
    for(i=0;i<size;++i)if(lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b))goto done;
    snprintf(opt,sizeof(opt),"-i %s -p jacobi -scale none -print none -initx_zeros true -restart 30 -maxiter 300 -maxiter_noimp 0 -tol 1e-10",method);
    if(lis_vector_set_all(0.,x) || lis_solver_set_option(opt,solver))goto done;
    started=lis_wtime();
    if(lis_solve(A,b,x,solver) || solver->retcode!=LIS_SUCCESS ||
       !isfinite(solver->resid) || solver->resid>1e-10)goto done;
    elapsed=lis_wtime()-started;
    for(i=0;i<size;++i){
        double v=0.;
        if(!isfinite(x->value[i]))goto done;
        for(j=0;j<size;++j)v+=a[i][j]*x->value[j];
        rn=hypot(rn,rhs[i]-v);bn=hypot(bn,rhs[i]);
        err=hypot(err,x->value[i]-want[i]);wn=hypot(wn,want[i]);
    }
    delta=lis_opencl_certified_count()-before;
    if(!(bn>0. && wn>0. && rn/bn<=1e-10 && err/wn<=1e-8) ||
       !isfinite(elapsed) || elapsed<=0. || delta!=(unsigned long)require ||
       (require && ((exact && solver->iter!=1) || (!exact && solver->iter<=1))))goto done;
    printf("BLOCK_ILU0_SOLVE dof=%d rows=%d coupled=%d asymmetric=%d method=%s iterations=%d residual=%.17g forward_error=%.17g solve_s=%.17g certification=%lu PASS\n",
        bs,size,coupled,asymmetric,method,(int)solver->iter,rn/bn,err/wn,elapsed,delta);
    if(fflush(stdout)==EOF)goto done;
    rc=0;
done:
    if(solver)lis_solver_destroy(solver);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);return rc;
}
static int block_ilu0_sequence(int require)
{
    int rc=0,bs;
    const char *policy=getenv("LIS_OPENCL_PRECON_AUTO");
    if(!policy || (strcmp(policy,"block3-ilu0") && strcmp(policy,"block6-ilu0")))return 1;
    bs=!strcmp(policy,"block3-ilu0")?3:6;
    rc|=block_ilu0_trial(bs,0,0,5,"fgmres",require,1);
    rc|=block_ilu0_trial(bs,1,0,5,"fgmres",require,1);
    rc|=block_ilu0_trial(bs,1,0,7,"fgmres",require,0);
    rc|=block_ilu0_trial(bs,1,0,6,"fgmres",0,0);
    rc|=block_ilu0_trial(bs,1,1,5,"fgmres",0,0);
    rc|=block_ilu0_trial(bs,1,0,7,"gmres",0,0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","1",1))return 1;
    rc|=block_ilu0_trial(bs,1,0,7,"fgmres",0,0);
    if(setenv("LIS_OPENCL_TRIAL_MAXITER","0",1))return 1;
    rc|=block_ilu0_trial(bs,1,0,7,"fgmres",require,0);
    if(setenv("LIS_OPENCL_FSAI_CACHE","0",1))return 1;
    rc|=block_ilu0_trial(bs,1,0,7,"fgmres",0,0);
    if(unsetenv("LIS_OPENCL_FSAI_CACHE"))return 1;
    return rc;
}
int main(int argc,char **argv)
{
    int require=1,rc=0,m,s,r,cache=0,refresh=0,recycle=0,ras=0,automatic=0,block=0,pencil=0,pencil_iter=0,tns=0,fsai=0,parilut=0,adaptive_quality=0;
    if(argc>1 && !strcmp(argv[1],"--auto-precon-multi-long")){adaptive_quality=15;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--block-cost3")){fsai=8;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--block-cost6")){fsai=9;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--block-ilu0")){fsai=12;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--block-lu")){fsai=11;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--block-jacobi-local")){fsai=10;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--block-jacobi")){fsai=7;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--fsai-execution-key")){fsai=6;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-cross-policy")){adaptive_quality=11;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-policy-recovery")){adaptive_quality=12;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-multi-cache")){adaptive_quality=13;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-multi-cost")){adaptive_quality=14;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-execution-key")){adaptive_quality=10;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--fsai-adaptive-cache")){fsai=4;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--fsai-cost")){fsai=5;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--fsai-refresh")){fsai=3;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--fsai-cache")){fsai=2;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--fsai")){fsai=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-grid-reject")){adaptive_quality=5;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-grid-cost")){adaptive_quality=4;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-isai-cache")){adaptive_quality=8;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-parilut-cache")){adaptive_quality=9;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-parilut-quality")){adaptive_quality=7;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-isai-quality")){adaptive_quality=6;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-revalidate")){adaptive_quality=3;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-cache")){adaptive_quality=2;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-precon-quality")){adaptive_quality=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && (!strcmp(argv[1],"--parilut") || !strcmp(argv[1],"--auto-precon"))){parilut=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--tns")){tns=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--pencil-iterative")){pencil_iter=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--pencil")){pencil=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--block-spmm")){block=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--auto-refresh")){automatic=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--ras-guard")){ras=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--recycle-fsai")){recycle=3;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--recycle-tns")){recycle=2;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--recycle-isai")){recycle=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--refresh")){refresh=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--cache")){cache=1;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(argc>1 && !strcmp(argv[1],"--cpu")){require=0;--argc;memmove(argv+1,argv+2,(size_t)argc*sizeof(*argv));}
    if(lis_initialize(&argc,&argv))return 1;
    if(fsai==12)rc=block_ilu0_sequence(require);
    else if(fsai==8 || fsai==9)rc=block_jacobi_cost(fsai==8?3:6,require);
    else if(fsai==11)rc=block_lu_sequence(require);
    else if(fsai==10)rc=block_jacobi_local_sequence(require);
    else if(fsai==7)rc=block_jacobi_sequence(require);
    else if(fsai==6)rc=fsai_execution_policy_sequence();
    else if(fsai==4)rc=fsai_adaptive_cache_sequence();
    else if(fsai==5)rc=fsai_cost_sequence(require);
    else if(fsai==3)rc=fsai_refresh_sequence();
    else if(fsai==2)rc=fsai_cache_sequence();
    else if(fsai)rc=fsai_sequence(require);
    else if(tns)rc=tns_sequence(require);
    else if(parilut)rc=parilut_sequence(require);
    else if(adaptive_quality)rc=adaptive_quality_sequence(adaptive_quality-1,require);
    else if(pencil)rc=pencil_sequence();
    else if(pencil_iter)rc=iterative_pencil_sequence() || iterative_pencil_connected();
    else if(block)rc=block_spmm_sequence();
    else if(automatic)rc=auto_refresh_sequence();
    else if(ras)rc=ras_guard_sequence();
    else if(recycle)rc=recycle_approx_sequence(recycle-1);
    else if(refresh)rc=refresh_sequence();
    else if(cache)rc=cache_sequence();
    else for(m=8;m<=10;m+=2)for(s=0;s<2;++s)for(r=0;r<3;++r)rc|=trial(m,s,r,require,0);
    lis_finalize();return rc;
}
