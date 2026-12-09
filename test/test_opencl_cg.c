/* End-to-end native LIS CG/PCG/BiCGSTAB/GMRES/FGMRES contract; native preconditioners.
 * A compatible GPU is not required: the CPU fallback must also pass.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define LIS_TEST_RESIDENT_AVAILABLE 1
extern unsigned long lis_opencl_certified_count(void);
extern void *lis_opencl_solve_begin(void);
extern void lis_opencl_solve_end(void *token);
#endif

static int solve_case(int method,int jacobi)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER solver=NULL;
    const int ptr[]={0,2,5,7}, idx[]={0,1,0,1,2,1,2};
    const double spd[]={4,-1,-1,4,-1,-1,3};
    const double nonsym[]={4,-2,1,4,-1,-1,3};
    const double rhs1[]={2,4,7}, rhs2[]={0,6,7};
    const double *val=method?nonsym:spd, *rhs=method?rhs2:rhs1;
    const char *names[]={"cg","bicgstab","gmres","fgmres"};
    const char *precons[]={"none","jacobi","ilu","ilut","ilut","ilut","ilut"};
    const char *suffix[]={"","","",""," -ilutp 1 -ilutp_full 1 -ilutp_threshold 0",
        " -ilutp 2 -ilutp_full 1 -ilutp_threshold 0"," -precon_half 2"};
    char options[256];
    LIS_INT i,j;
    int rc=1;
    if (lis_matrix_create(LIS_COMM_WORLD,&A) ||
        lis_matrix_set_size(A,0,3)) goto done;
    for (i=0;i<3;++i)
        for (j=ptr[i];j<ptr[i+1];++j)
            if (lis_matrix_set_value(LIS_INS_VALUE,i,idx[j],val[j],A))
                goto done;
    if (lis_matrix_set_type(A,LIS_MATRIX_CSR) ||
        lis_matrix_assemble(A) || lis_vector_duplicate(A,&b) ||
        lis_vector_duplicate(A,&x) || lis_solver_create(&solver)) goto done;
    for (i=0;i<3;++i)
        if (lis_vector_set_value(LIS_INS_VALUE,i,rhs[i],b)) goto done;
    snprintf(options,sizeof(options),"-i %s -p %s -scale none -print none "
        "-restart 2 -maxiter 100 -maxiter_noimp 0 -tol 1e-12%s",
        names[method],precons[jacobi],suffix[jacobi]);
    if (lis_vector_set_all(0.0,x) || lis_solver_set_option(options,solver) ||
        lis_solve(A,b,x,solver)) goto done;
    if (solver->retcode!=LIS_SUCCESS || !isfinite(solver->resid) ||
        solver->resid>1e-12) goto done;
    for (i=0;i<3;++i)
        if (!(fabs(x->value[i]-(double)(i+1))<=1e-10)) goto done;
    rc=0;
done:
    if (solver) lis_solver_destroy(solver);
    if (x) lis_vector_destroy(x);
    if (b) lis_vector_destroy(b);
    if (A) lis_matrix_destroy(A);
    if (rc) fprintf(stderr,"FAIL: %s/%s\n",names[method],jacobi==6?"ilut-fp16":jacobi==5?"ilutp-fp32":jacobi==4?"ilutp":precons[jacobi]);
    return rc;
}

#ifdef LIS_TEST_RESIDENT_AVAILABLE
/* Same-thread session tests: nested solves must not borrow the outer
 * cache, and each sequence step gets an independently certified result. */
static int test_session_matrix(LIS_MATRIX *A,int stride)
{
    enum { N=128 };
    int i;
    if(lis_matrix_create(LIS_COMM_WORLD,A) ||
       lis_matrix_set_size(*A,0,N)) return 0;
    for(i=0;i<N;++i)
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,8.0,*A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+stride)%N,-1.0,*A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+N-stride)%N,-1.0,*A))
            return 0;
    return !lis_matrix_set_type(*A,LIS_MATRIX_CSR) && !lis_matrix_assemble(*A);
}
static int test_session(int strict)
{
    enum { N=128 };
    LIS_MATRIX A=NULL,B=NULL,M;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER solver=NULL;
    void *outer=NULL,*nested=NULL;
    double exact[N],rhs,ax,norm,bnorm;
    uint64_t solves,uploads,builds,refreshes,launches,falls;
    unsigned long before;
    int i,j,step,opened=0,rc=1;
    const char *enabled=getenv("LIS_OPENCL"),*spmv=getenv("LIS_OPENCL_SPMV");
    if(!enabled || strcmp(enabled,"1") || !spmv || strcmp(spmv,"sell")) {
        fputs("FAIL: session test requires LIS_OPENCL=1 and LIS_OPENCL_SPMV=sell\n",stderr);
        goto done;
    }
    if(lis_opencl_session_begin()!=LIS_SUCCESS) goto done;
    opened=1;
    if(lis_opencl_session_begin()!=LIS_ERR_ILL_ARG) goto done;
    outer=lis_opencl_solve_begin();
    if(!outer || lis_opencl_session_end()!=LIS_ERR_ILL_ARG ||
       lis_opencl_session_get_stats(NULL,NULL,NULL,NULL,NULL,NULL)!=LIS_ERR_ILL_ARG)
        goto done;
    nested=lis_opencl_solve_begin();
    if(!nested || nested==outer) goto done;
    lis_opencl_solve_end(nested); nested=NULL;
    lis_opencl_solve_end(outer); outer=NULL;
    if(lis_opencl_session_get_stats(&solves,NULL,NULL,NULL,NULL,NULL) || solves!=1)
        goto done;
    if(lis_opencl_session_end()!=LIS_SUCCESS) goto done;
    opened=0;
    if(lis_opencl_session_end()!=LIS_ERR_ILL_ARG ||
       lis_opencl_session_get_stats(NULL,NULL,NULL,NULL,NULL,NULL)!=LIS_ERR_ILL_ARG)
        goto done;
    if(lis_opencl_session_begin()!=LIS_SUCCESS) goto done;
    opened=1;
    if(!test_session_matrix(&A,1) || !test_session_matrix(&B,3) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) ||
       lis_solver_create(&solver) ||
       lis_solver_set_option("-i cg -p jacobi -scale none -print none -maxiter 100 -maxiter_noimp 0 -tol 1e-12",solver))
        goto done;
    before=lis_opencl_certified_count();
    for(step=0;step<5;++step) {
        M=step<3?A:B;
        if(step==2 || step==4) {
            for(i=0;i<N;++i)
                for(j=M->ptr[i];j<M->ptr[i+1];++j)
                    if(M->index[j]==i) M->value[j]+=1.0;
            if(lis_matrix_mark_values_changed(M)) goto done;
        }
        for(i=0;i<N;++i) exact[i]=1.0+((i+step)%17)*0.125;
        for(i=0;i<N;++i) {
            rhs=0;
            for(j=M->ptr[i];j<M->ptr[i+1];++j)
                rhs+=M->value[j]*exact[M->index[j]];
            if(lis_vector_set_value(LIS_INS_VALUE,i,rhs,b)) goto done;
        }
        if(lis_vector_set_all(0.0,x) || lis_solve(M,b,x,solver) ||
           solver->retcode!=LIS_SUCCESS) goto done;
        norm=bnorm=0;
        for(i=0;i<N;++i) {
            if(!(fabs(x->value[i]-exact[i])<=1e-9)) goto done;
            ax=0;
            for(j=M->ptr[i];j<M->ptr[i+1];++j)
                ax+=M->value[j]*x->value[M->index[j]];
            norm=hypot(norm,b->value[i]-ax);
            bnorm=hypot(bnorm,b->value[i]);
        }
        if(!(bnorm>0 && norm/bnorm<=1e-12)) goto done;
        if(lis_opencl_session_get_stats(&solves,&uploads,&builds,&refreshes,&launches,&falls) ||
           solves!=(uint64_t)(step+1)) goto done;
        if(strict && (lis_opencl_certified_count()-before!=(unsigned long)(step+1) ||
           builds!=(uint64_t)(step>=3?2:1) ||
           refreshes!=(uint64_t)(step>=4?2:step>=2?1:0) ||
           uploads!=(uint64_t)(step>=4?7:step>=3?6:step>=2?4:3) ||
           !launches || falls)) {
            fprintf(stderr,"FAIL: session step %d unexpected cache counters\n",step);
            goto done;
        }
    }
    printf("Session completed: solves=%llu CSR uploads=%llu SELL builds=%llu refreshes=%llu launches=%llu fallback=%llu\n",
           (unsigned long long)solves,(unsigned long long)uploads,(unsigned long long)builds,
           (unsigned long long)refreshes,(unsigned long long)launches,(unsigned long long)falls);
    if(lis_opencl_session_end()!=LIS_SUCCESS) goto done;
    opened=0;
    rc=0;
done:
    if(nested) lis_opencl_solve_end(nested);
    if(outer) lis_opencl_solve_end(outer);
    if(opened) (void)lis_opencl_session_end();
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    if(B) lis_matrix_destroy(B);
    if(rc) fputs("FAIL: persistent OpenCL session\n",stderr);
    else puts(strict?"PASS: certified persistent SELL session":"PASS: session lifecycle and CPU/GPU numerical correctness");
    return rc;
}
#endif

int main(int argc,char **argv)
{
    int method,pc,rc=0,strict=0,session=0;
    unsigned int certified=0;
    if(argc>1 && (!strcmp(argv[1],"--session") || !strcmp(argv[1],"--require-session"))) {
        session=!strcmp(argv[1],"--require-session")?2:1;
        memmove(argv+1,argv+2,(size_t)(argc-1)*sizeof(*argv));
        --argc;
    }
    if(argc>1 && !strcmp(argv[1],"--require-resident")) {
        strict=1;
        memmove(argv+1,argv+2,(size_t)(argc-1)*sizeof(*argv));
        --argc; /* Preserve argv[0] and the terminating NULL. */
    }
#ifndef LIS_TEST_RESIDENT_AVAILABLE
    if(strict || session) {
        fputs("FAIL: --require-resident/--session needs a serial real FP64/int32 OpenCL-enabled build; regenerate configure first\n",stderr);
        return 1;
    }
#endif
#ifdef USE_HALF_PRECISION
    const int count=7;
#else
    const int count=6;
#endif
    if (lis_initialize(&argc,&argv)) return 1;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
    if(session) {
        rc=test_session(session==2);
        lis_finalize();
        return rc;
    }
#else
    if(lis_opencl_session_begin()!=LIS_ERR_NOT_IMPLEMENTED ||
       lis_opencl_session_end()!=LIS_ERR_NOT_IMPLEMENTED ||
       lis_opencl_session_get_stats(NULL,NULL,NULL,NULL,NULL,NULL)!=LIS_ERR_NOT_IMPLEMENTED) {
        lis_finalize();
        return 1;
    }
#endif
    for (method=0;method<4;++method) {
        for (pc=0;pc<(method?count:2);++pc) {
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            unsigned long before=lis_opencl_certified_count();
#endif
            int result=solve_case(method,pc);
            rc |= result;
#ifdef LIS_TEST_RESIDENT_AVAILABLE
            if(!result && lis_opencl_certified_count()-before==1ul) ++certified;
            else if(strict) {
                fprintf(stderr,"FAIL: resident OpenCL certification missing for method=%d preconditioner_case=%d\n",method,pc);
                rc=1;
            }
#endif
        }
    }
    lis_finalize();
    printf("Resident OpenCL certifications: %u/%d\n",certified,2+3*count);
    if (!rc) puts(strict?"PASS: every native case used certified resident OpenCL":"PASS: native solver correctness (CPU fallback allowed)");
    return rc;
}
