/* Explicit overlapping local patches using the bounded dynamic BK kernel.
 * Weighted additive Schwarz: R_i^T W_i A_i^-1 W_i R_i.
 * No global factorization, graph partitioner or contact classification.
 */
#ifndef FEA_PATCH_BK_H
#define FEA_PATCH_BK_H
#include "fea_local_bk.h"
#include <limits.h>
typedef struct {
    LIS_MATRIX A; LIS_UNSIGNED_INT gs,gv;
    LIS_INT n,np,total,*ptr,*idx;
    fea_bk_factor **f;
    double *weight,*work;
    size_t packed_values;
    LIS_INT pairs,swaps;
} fea_patch_context;
static void fea_patch_free(fea_patch_context *p)
{
    LIS_INT i;
    if(!p)return;
    if(p->f)for(i=0;i<p->np;i++)fea_bk_free(p->f[i]);
    free(p->f);free(p->ptr);free(p->idx);free(p->weight);free(p->work);free(p);
}
/* Caller owns the patch map. Copy only on success. Patches contain sorted
 * unique indices, every global row is covered, overlap is explicit. */
static LIS_INT fea_patch_build(LIS_MATRIX A,LIS_INT np,const LIS_INT *ptr,
    const LIS_INT *idx,size_t total_limit,size_t packed_limit,fea_patch_context **out)
{
    fea_patch_context *p=NULL;double *a=NULL;LIS_INT rc,i,j,k,r,c,z,w,total;
    size_t packed=0;
    if(!out)return LIS_ERR_ILL_ARG;
    *out=NULL;
    rc=fea_pair_validate_csr(A);if(rc)return rc;
    if(A->n>INT_MAX/4||np<=0||np>INT_MAX/4||!ptr||!idx||ptr[0]!=0||ptr[np]<=0||
       (size_t)ptr[np]>total_limit||ptr[np]>INT_MAX/4||
       (size_t)ptr[np]>SIZE_MAX/sizeof(LIS_INT)||(size_t)np+1>SIZE_MAX/sizeof(LIS_INT)||
       (size_t)np>SIZE_MAX/sizeof(fea_bk_factor*))return LIS_ERR_ILL_ARG;
    total=ptr[np];
    for(k=0;k<np;k++) {
        if(ptr[k]<0||ptr[k+1]<=ptr[k]||ptr[k+1]>total)return LIS_ERR_ILL_ARG;
        w=ptr[k+1]-ptr[k];
        if(w>FEA_BK_MAX_WIDTH||(size_t)w*(w-1)/2>packed_limit-packed)return LIS_ERR_ILL_ARG;
        packed+=(size_t)w*(w-1)/2;
        for(i=ptr[k];i<ptr[k+1];i++)if(idx[i]<0||idx[i]>=A->n||(i>ptr[k]&&idx[i]<=idx[i-1]))return LIS_ERR_ILL_ARG;
    }
    rc=LIS_OUT_OF_MEMORY;
    p=calloc(1,sizeof *p);if(!p)goto done;
    p->A=A;p->n=A->n;p->np=np;p->total=total;p->packed_values=packed;
    p->ptr=malloc(((size_t)np+1)*sizeof *p->ptr);p->idx=malloc((size_t)total*sizeof *p->idx);
    p->f=calloc((size_t)np,sizeof *p->f);p->weight=calloc((size_t)p->n,sizeof *p->weight);
    p->work=malloc((size_t)p->n*sizeof *p->work);
    a=malloc(FEA_BK_MAX_WIDTH*FEA_BK_MAX_WIDTH*sizeof *a);
    if(!p->ptr||!p->idx||!p->f||!p->weight||!p->work||!a)goto done;
    memcpy(p->ptr,ptr,((size_t)np+1)*sizeof *ptr);memcpy(p->idx,idx,(size_t)total*sizeof *idx);
    for(i=0;i<total;i++)p->weight[idx[i]]++;
    for(i=0;i<p->n;i++) {
        if(p->weight[i]==0){rc=LIS_ERR_ILL_ARG;goto done;}
        p->weight[i]=1/sqrt(p->weight[i]);
    }
    for(k=0;k<np;k++) {
        w=ptr[k+1]-ptr[k];
        for(i=0;i<w;i++)for(j=0;j<w;j++) {
            r=idx[ptr[k]+i];c=idx[ptr[k]+j];z=fea_pair_find(A,r,c);
            a[i*w+j]=z<0?0:A->value[z];
        }
        rc=fea_bk_factorize((int)w,a,1e8,1e8,&p->f[k]);if(rc)goto done;
        p->pairs+=p->f[k]->pairs;p->swaps+=p->f[k]->swaps;
    }
    rc=lis_matrix_get_generation(A,&p->gs,&p->gv);if(rc)goto done;
    *out=p;p=NULL;rc=LIS_SUCCESS;
done:
    free(a);fea_patch_free(p);return rc;
}
static inline LIS_INT fea_patch_rebuild(LIS_MATRIX A,LIS_INT np,const LIS_INT *ptr,
    const LIS_INT *idx,size_t total_limit,size_t packed_limit,fea_patch_context **slot)
{
    fea_patch_context *next=NULL;LIS_INT rc;
    if(!slot)return LIS_ERR_ILL_ARG;
    rc=fea_patch_build(A,np,ptr,idx,total_limit,packed_limit,&next);if(rc)return rc;
    fea_patch_free(*slot);*slot=next;return LIS_SUCCESS;
}
static LIS_INT fea_patch_apply_context(fea_patch_context *p,LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x)
{
    LIS_UNSIGNED_INT gs,gv;LIS_INT i,k,j,r,w,rc;
    double rhs[FEA_BK_MAX_WIDTH],sol[FEA_BK_MAX_WIDTH];
    if(!p||A!=p->A||!b||!x||!b->value||!x->value||b->n!=p->n||x->n!=p->n||b->gn!=p->n||x->gn!=p->n||
       lis_matrix_get_generation(A,&gs,&gv)||gs!=p->gs||gv!=p->gv)return LIS_ERR_ILL_ARG;
    for(i=0;i<p->n;i++){if(!isfinite(b->value[i]))return LIS_BREAKDOWN;p->work[i]=0;}
    for(k=0;k<p->np;k++) {
        w=p->ptr[k+1]-p->ptr[k];
        for(j=0;j<w;j++){r=p->idx[p->ptr[k]+j];rhs[j]=p->weight[r]*b->value[r];}
        rc=fea_bk_solve(p->f[k],rhs,sol);if(rc)return rc;
        for(j=0;j<w;j++){r=p->idx[p->ptr[k]+j];p->work[r]+=p->weight[r]*sol[j];}
    }
    for(i=0;i<p->n;i++)if(!isfinite(p->work[i]))return LIS_BREAKDOWN;
    memcpy(x->value,p->work,(size_t)p->n*sizeof *p->work);return LIS_SUCCESS;
}
/* Example-only automatic layout: contiguous 32-row cores, overlap 8 on
 * either side. Host applications should supply real subdomain metadata. */
static LIS_INT fea_patch_create(LIS_SOLVER s,LIS_PRECON pc)
{
    LIS_INT *ptr=NULL,*idx=NULL,n,np,k,r,lo,hi,total=0,rc=LIS_ERR_ILL_ARG;
    fea_patch_context *p=NULL;
    if(!s||!pc||!s->A||s->A->n<=0||s->A->n>1000000||
       s->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE||s->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT||s->options[LIS_OPTIONS_ADDS]||
       (s->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGMRES&&s->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_GMRES))return rc;
    n=s->A->n;np=(n+31)/32;
    ptr=malloc(((size_t)np+1)*sizeof *ptr);idx=malloc((size_t)np*48*sizeof *idx);
    if(!ptr||!idx){rc=LIS_OUT_OF_MEMORY;goto done;}
    for(k=0;k<np;k++) {
        ptr[k]=total;lo=k*32-8;hi=k*32+40;if(lo<0)lo=0;if(hi>n)hi=n;
        for(r=lo;r<hi;r++)idx[total++]=r;
    }
    ptr[np]=total;
    rc=fea_patch_build(s->A,np,ptr,idx,1500000,UINT64_C(36000000),&p);if(rc)goto done;
    rc=lis_precon_set_user_data(pc,p);if(!rc)p=NULL;
done:free(ptr);free(idx);fea_patch_free(p);return rc;
}
static LIS_INT fea_patch_apply(LIS_SOLVER s,LIS_VECTOR b,LIS_VECTOR x)
{
    void *data=NULL;LIS_INT rc;
    if(!s||!s->precon)return LIS_ERR_ILL_ARG;
    rc=lis_precon_get_user_data(s->precon,&data);if(rc)return rc;
    return fea_patch_apply_context(data,s->A,b,x);
}
static LIS_INT fea_patch_destroy(LIS_PRECON pc)
{
    void *data=NULL;LIS_INT rc=lis_precon_get_user_data(pc,&data);if(rc)return rc;
    fea_patch_free(data);return lis_precon_set_user_data(pc,NULL);
}
static LIS_INT fea_patch_register(void)
{
    return lis_precon_register_ex("patchbk",fea_patch_create,fea_patch_apply,fea_patch_apply,fea_patch_destroy);
}
#endif
