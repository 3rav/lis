/* Native OOM tests exercising LIS ILU constructors and cleanup. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <stdint.h>
#include <stdio.h>

#ifndef LIS_TEST_OOM
#error "testoomilu requires --enable-oom-tests"
#endif

#define CHECK(expr) do { \
    if( !(expr) ) { \
        fprintf(stderr,"testoomilu:%d: %s failed\n",__LINE__,#expr); \
        return 1; \
    } \
} while(0)

static int test_create(size_t base)
{
    size_t i;
    LIS_MATRIX_ILU A;
    LIS_INT rc;
    for(i=1;i<=3;i++) {
        A=(LIS_MATRIX_ILU)(uintptr_t)1;
        lis_test_oom_begin(i);
        rc=lis_matrix_ilu_create(7,2,&A);
        lis_test_oom_end();
        CHECK(rc==LIS_OUT_OF_MEMORY && A==NULL);
        CHECK(lis_test_oom_calls()==i);
        CHECK(lis_test_oom_live()==base);
    }
    lis_test_oom_begin(0);
    rc=lis_matrix_ilu_create(7,2,&A);
    lis_test_oom_end();
    CHECK(rc==LIS_SUCCESS && A && A->nnz && A->index);
    CHECK(lis_test_oom_calls()==3);
    CHECK(A->n==7 && A->bs==2);
    CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
    CHECK(lis_test_oom_live()==base);
    puts("ILU constructor: three failure paths and success passed");
    return 0;
}

static int test_vr(size_t base)
{
    size_t i;
    LIS_MATRIX_ILU A;
    LIS_INT rc;
    for(i=1;i<=2;i++) {
        CHECK(lis_matrix_ilu_create(7,2,&A)==LIS_SUCCESS);
        lis_test_oom_begin(i);
        rc=lis_matrix_ilu_setVR(A);
        lis_test_oom_end();
        CHECK(rc==LIS_OUT_OF_MEMORY);
        CHECK(A->bsz==NULL && A->values==NULL);
        CHECK(lis_test_oom_calls()==i);
        CHECK(lis_test_oom_live()==base+3);
        CHECK(lis_matrix_ilu_setVR(A)==LIS_SUCCESS);
        CHECK(A->bsz && A->values);
        CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
        CHECK(lis_test_oom_live()==base);
    }
    puts("ILU variable blocks: two failure paths and retry passed");
    return 0;
}


static int test_arena(size_t base)
{
    LIS_MATRIX_ILU A=NULL;
    LIS_ILU_ARENA_CURSOR cursor={0};
    LIS_INT rc,i;
    size_t held;
    CHECK(lis_matrix_ilu_create(7,1,&A)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_setCR(A)==LIS_SUCCESS);
    held=lis_test_oom_live();
    cursor.target=3;
    lis_test_oom_begin(1);
    rc=lis_matrix_ilu_arena_row(A,&cursor,0,2);
    lis_test_oom_end();
    CHECK(rc==LIS_OUT_OF_MEMORY && A->chunk==NULL);
    CHECK(!A->nnz[0] && !A->index[0] && !A->value[0]);
    CHECK(lis_test_oom_live()==held);
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,0,2)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,1,1)==LIS_SUCCESS);
    CHECK(lis_test_oom_live()==held+1);
    CHECK(A->index[1]==A->index[0]+2 && A->value[1]==A->value[0]+2);
    A->index[0][0]=3; A->value[0][0]=(LIS_SCALAR)1.25;
    lis_test_oom_begin(1);
    rc=lis_matrix_ilu_arena_row(A,&cursor,2,4);
    lis_test_oom_end();
    CHECK(rc==LIS_OUT_OF_MEMORY && !A->nnz[2]);
    CHECK(lis_test_oom_live()==held+1);
    CHECK(A->index[0][0]==3 && A->value[0][0]==(LIS_SCALAR)1.25);
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,2,4)==LIS_SUCCESS);
    for(i=0;i<4;i++) {
        A->index[2][i]=i;
        A->value[2][i]=(LIS_SCALAR)(2+i);
    }
    CHECK(lis_test_oom_live()==held+2);
    CHECK(lis_matrix_ilu_realloc(2,5,A)==LIS_ERR_NOT_IMPLEMENTED);
    CHECK(lis_matrix_ilu_premalloc(2,A)==LIS_ERR_NOT_IMPLEMENTED);
    CHECK(A->index[0][0]==3 && A->value[0][0]==(LIS_SCALAR)1.25);
    CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
    CHECK(lis_test_oom_live()==base);
    puts("ILU scalar arena: rollover, OOM, retry and destruction passed");
    return 0;
}


#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int test_factor_export(size_t base)
{
    LIS_MATRIX_ILU A=NULL;
    LIS_ILU_ARENA_CURSOR cursor={0};
    LIS_ILU_CSR_EXPORT v={0};
    size_t i,held;
    LIS_INT rc;
    CHECK(lis_matrix_ilu_create(5,1,&A)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_setCR(A)==LIS_SUCCESS);
    cursor.target=3;
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,0,2)==LIS_SUCCESS);
    CHECK(lis_matrix_ilu_arena_row(A,&cursor,1,1)==LIS_SUCCESS);
    A->index[0][0]=4;A->index[0][1]=2;A->index[1][0]=3;
    A->value[0][0]=1.25;A->value[0][1]=-2.5;A->value[1][0]=3.0;
    held=lis_test_oom_live();
    for(i=1;i<=3;i++) {
        lis_test_oom_begin(i);
        rc=lis_matrix_ilu_export_csr(A,1,&v);
        lis_test_oom_end();
        CHECK(rc==LIS_OUT_OF_MEMORY && !v.n && !v.ptr && !v.index && !v.value);
        CHECK(lis_test_oom_live()==held);
    }
    CHECK(lis_matrix_ilu_export_csr(A,1,&v)==LIS_SUCCESS);
    CHECK(v.n==5 && v.nnz==3 && v.ptr[0]==0 && v.ptr[1]==2 && v.ptr[5]==3);
    CHECK(v.index[0]==4 && v.index[1]==2 && v.value[1]==-2.5);
    CHECK(lis_matrix_ilu_destroy(A)==LIS_SUCCESS);
    CHECK(v.index[2]==3 && v.value[0]==1.25);
    lis_matrix_ilu_export_destroy(&v);
    CHECK(lis_test_oom_live()==base);
    puts("ILU compact factor export: failure and independent ownership passed");
    return 0;
}
#endif

int main(int argc,char **argv)
{
    size_t base;
    if( lis_initialize(&argc,&argv)!=LIS_SUCCESS ) return 1;
    base=lis_test_oom_live();
    if( test_create(base)!=0 ) return 1;
    if( test_vr(base)!=0 ) return 1;
    if( test_arena(base)!=0 ) return 1;
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if( test_factor_export(base)!=0 ) return 1;
#endif
    puts("NATIVE_ILU_OOM_TESTS_PASSED");
    return lis_finalize()!=LIS_SUCCESS;
}
