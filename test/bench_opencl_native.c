/* Minimal dependency-free benchmark for exported CalculiX/LIS matrices.
 * Separate processes are used for CPU and GPU to avoid warmed context bias.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL,csr=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SOLVER solver=NULL;
    LIS_REAL residual=0;
    LIS_INT i,j,iter=0,status;
    double elapsed,begin,time,itime,ptime,pc,pi,tol=1e-10;
    char options[256],*end;
    int rc=1;
    const char *enabled=getenv("LIS_OPENCL");
    if(argc<5 || argc>6) {
        fprintf(stderr,"usage: %s matrix.mtx rhs.mtx|known cg|bicgstab|gmres|fgmres none|jacobi|ilu|ilut|mfamg [tol]\n",argv[0]);
        return 2;
    }
    if(argc==6) {
        tol=strtod(argv[5],&end);
        if(*end || !isfinite(tol) || tol<=0) return 2;
    }
    if(lis_initialize(&argc,&argv)) return 1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_vector_create(LIS_COMM_WORLD,&b) ||
       lis_vector_create(LIS_COMM_WORLD,&x) || lis_input(A,b,x,argv[1])) goto done;
    if(A->nprocs!=1) { fprintf(stderr,"benchmark currently requires one rank\n"); goto done; }
    if(A->matrix_type!=LIS_MATRIX_CSR) {
        if(lis_matrix_duplicate(A,&csr) || lis_matrix_set_type(csr,LIS_MATRIX_CSR) ||
           lis_matrix_convert(A,csr)) goto done;
        lis_matrix_destroy(A); A=csr; csr=NULL;
    }
    if(A->is_splited || A->n!=A->np || !A->ptr) goto done;
    lis_vector_destroy(b);b=NULL;
    lis_vector_destroy(x);x=NULL;
    if(lis_vector_duplicate(A,&x)) goto done;
    if(!strcmp(argv[2],"known")) {
        if(lis_vector_duplicate(A,&b)) goto done;
        for(i=0;i<A->n;++i) {
            double sum=0;
            for(j=A->ptr[i];j<A->ptr[i+1];++j) sum+=A->value[j];
            b->value[i]=sum; /* exact x=ones, computed on CPU */
        }
    } else {
        if(lis_vector_create(LIS_COMM_WORLD,&b) || lis_input_vector(b,argv[2])) goto done;
    }
    if(b->n!=A->n || lis_vector_set_all(0,x) || lis_solver_create(&solver)) goto done;
    if(snprintf(options,sizeof(options),"-i %s -p %s -scale none -print none "
        "-maxiter_noimp 0 -maxiter 10000 -restart 40 -tol %.17g",
        argv[3],argv[4],tol)>=(int)sizeof(options)) goto done;
    if(lis_solver_set_option(options,solver)) goto done;
    begin=lis_wtime();
    status=lis_solve(A,b,x,solver);
    elapsed=lis_wtime()-begin;
    if(lis_solver_get_iter(solver,&iter) ||
       lis_solver_get_residualnorm(solver,&residual) ||
       lis_solver_get_timeex(solver,&time,&itime,&ptime,&pc,&pi)) goto done;
    puts("requested,solver,precon,rows,nnz,status,iterations,relative_residual,wall_s,lis_s,iteration_s,precon_s");
    printf("%s,%s,%s,%lld,%lld,%lld,%lld,%.17g,%.9g,%.9g,%.9g,%.9g\n",
           enabled&&!strcmp(enabled,"1")?"opencl":"cpu",argv[3],argv[4],
           (long long)A->n,(long long)A->nnz,(long long)status,(long long)iter,
           (double)residual,elapsed,time,itime,ptime);
    rc=(status!=LIS_SUCCESS || !isfinite((double)residual) || residual>tol);
done:
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(csr) lis_matrix_destroy(csr);
    if(A) lis_matrix_destroy(A);
    lis_finalize();
    return rc;
}
