/* Exercise the exact owned-CSR preparation path independently of
 * Matrix Market reader ordering. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#include "fea_symbolic_csr.h"
#define CHECK(c) do{if(!(c)){fprintf(stderr,"symbolic CSR line %d: %s\n",__LINE__,#c);goto done;}}while(0)
#define OK(c) CHECK((c)==LIS_SUCCESS)
int main(int argc,char **argv)
{
    LIS_MATRIX a=NULL;
    LIS_INT i,k,sorted=0,rc;
    int fail=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 77;
    if(lis_initialize(&argc,&argv))return 1;
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,3));
    for(i=0;i<3;i++)for(k=0;k<3;k++)
        OK(lis_matrix_set_value(LIS_INS_VALUE,i,k,10*(i+1)+k+1,a));
    OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_matrix_assemble(a));
    /* Force all three rows into reverse order regardless of assembler. */
    for(i=0;i<3;i++){
        CHECK(a->ptr[i+1]-a->ptr[i]==3);
        for(k=0;k<3;k++){
            a->index[a->ptr[i]+k]=2-k;
            a->value[a->ptr[i]+k]=10*(i+1)+3-k;
        }
    }
    OK(lis_matrix_mark_structure_changed(a));
    OK(prepare_symbolic_csr(a,&sorted));CHECK(sorted==3);
    CHECK(a->is_sorted);
    for(i=0;i<3;i++)for(k=0;k<3;k++){
        CHECK(a->index[a->ptr[i]+k]==k);
        CHECK(a->value[a->ptr[i]+k]==10*(i+1)+k+1);
    }
    OK(prepare_symbolic_csr(a,&sorted));CHECK(sorted==0);
    a->index[1]=a->index[0];
    OK(lis_matrix_mark_structure_changed(a));
    rc=prepare_symbolic_csr(a,&sorted);CHECK(rc==LIS_ERR_ILL_ARG);
    puts("Symbolic CSR: forced unsorted rows=3, sorted rows=0, duplicates rejected: PASS");
    fail=0;
done:
    if(a)lis_matrix_destroy(a);
    if(lis_finalize())return 1;
    return fail;
}
#else
int main(void){return 77;}
#endif
