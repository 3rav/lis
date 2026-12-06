#ifndef FEA_SYMBOLIC_CSR_H
#define FEA_SYMBOLIC_CSR_H
#include "lis.h"
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <math.h>

/* Matrix Market input need not arrive in sorted CSR order. Symbolic
 * ordering requires strictly increasing column indices. Canonicalize
 * only the driver's owned input, before setup or any reuse snapshot.
 * Duplicate entries are rejected (not silently dropped or changed). */
struct csr_entry { LIS_INT col; LIS_SCALAR value; };
static int csr_entry_cmp(const void *a,const void *b)
{
    LIS_INT i=((const struct csr_entry*)a)->col,j=((const struct csr_entry*)b)->col;
    return (i>j)-(i<j);
}
static inline LIS_INT prepare_symbolic_csr(LIS_MATRIX a,LIS_INT *sorted_rows)
{
    LIS_INT i,k,j,len,maxrow=0,rc=LIS_SUCCESS;
    struct csr_entry *work=NULL;
    if(sorted_rows)*sorted_rows=0;
    if(!a || a->matrix_type!=LIS_MATRIX_CSR || a->is_scaled || a->is_splited ||
       a->n<=0 || a->nnz<=0 || !a->ptr || !a->index || !a->value ||
       a->ptr[0]!=0 || a->ptr[a->n]!=a->nnz)return LIS_ERR_ILL_ARG;
    for(i=0;i<a->n;i++){
        int sorted=1;
        if(a->ptr[i]<0 || a->ptr[i+1]<a->ptr[i] || a->ptr[i+1]>a->nnz)
            return LIS_ERR_ILL_ARG;
        for(k=a->ptr[i];k<a->ptr[i+1];k++){
            if(a->index[k]<0 || a->index[k]>=a->n || !isfinite((double)a->value[k]))
                return LIS_ERR_ILL_ARG;
            if(k>a->ptr[i] && a->index[k-1]>=a->index[k])sorted=0;
        }
        len=a->ptr[i+1]-a->ptr[i];
        if(!sorted && len>maxrow)maxrow=len;
    }
    if(maxrow){
        if((uintmax_t)maxrow>SIZE_MAX/sizeof(*work))return LIS_OUT_OF_MEMORY;
        work=malloc((size_t)maxrow*sizeof(*work));
        if(!work)return LIS_OUT_OF_MEMORY;
    }
    for(i=0;i<a->n;i++){
        int sorted=1;
        for(k=a->ptr[i]+1;k<a->ptr[i+1];k++)
            if(a->index[k-1]>=a->index[k]){sorted=0;break;}
        if(sorted)continue;
        len=a->ptr[i+1]-a->ptr[i];
        for(j=0;j<len;j++){
            k=a->ptr[i]+j;work[j].col=a->index[k];work[j].value=a->value[k];
        }
        qsort(work,(size_t)len,sizeof(*work),csr_entry_cmp);
        for(j=1;j<len;j++)if(work[j-1].col==work[j].col){
            fprintf(stderr,"symbolic profile requires duplicate-free CSR (row %lld)\n",(long long)i);
            rc=LIS_ERR_ILL_ARG;goto done;
        }
        for(j=0;j<len;j++){
            k=a->ptr[i]+j;a->index[k]=work[j].col;a->value[k]=work[j].value;
        }
        if(sorted_rows)(*sorted_rows)++;
    }
    /* Notify LIS of physical CSR ordering changes before first solve. */
    if(maxrow)rc=lis_matrix_mark_structure_changed(a);
    if(!rc)a->is_sorted=LIS_TRUE;
done:
    free(work);
    return rc;
}

#endif
