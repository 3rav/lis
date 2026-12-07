/* Two-rank host-staged MPI CSR OpenCL regression.
 * Every local row references the neighboring rank through a ghost column.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <math.h>
#include <stdio.h>
#ifdef USE_MPI
#include <mpi.h>
#endif

int main(int argc,char **argv)
{
#ifndef USE_MPI
    (void)argc; (void)argv; return 77;
#else
    LIS_MATRIX A=NULL;
    LIS_VECTOR x=NULL,y=NULL;
    LIS_INT i,is,ie;
    int rank,size,fail=0,allfail=0;
    if(lis_initialize(&argc,&argv)) return 1;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&size);
    if(size!=2) { lis_finalize(); return 77; }
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_matrix_set_size(A,0,4) || lis_matrix_get_range(A,&is,&ie)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    for(i=is;i<ie;++i) {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,2,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,(i+2)%4,-1,A)) fail=1;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    if(lis_matrix_assemble(A)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    if(lis_vector_duplicate(A,&x) || lis_vector_duplicate(A,&y)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    for(i=is;i<ie;++i)
        if(lis_vector_set_value(LIS_INS_VALUE,i,(double)(i+1),x)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(allfail) goto done;
    if(A->np<=A->n) fail=1;
    if(lis_matvec(A,x,y)) fail=1;
    for(i=is;i<ie;++i)
        if(!(fabs(y->value[i-is]-(2.0*(i+1)-((i+2)%4+1)))<=1e-12)) fail=1;
    MPI_Allreduce(&fail,&allfail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
done:
    if(y) lis_vector_destroy(y);
    if(x) lis_vector_destroy(x);
    if(A) lis_matrix_destroy(A);
    if(!rank && !allfail) puts("PASS: MPI ghost-column CSR SpMV");
    lis_finalize();
    return allfail?1:0;
#endif
}
