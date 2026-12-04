/* Research-only numeric-aware ranking of a bounded structural pool.
 * Original CSR must be sorted, unique and structurally symmetric.
 * A is in original coordinates; perm/inv map elimination coordinates.
 * No numeric elimination or Schur values are computed here. */
#ifndef LIS_ILUT_NUMERIC_FILL_INC
#define LIS_ILUT_NUMERIC_FILL_INC
typedef struct { LIS_INT col; double score; } nf_entry;
typedef struct { double *scale; nf_entry *entries; } nf_plan;
static void nf_destroy(nf_plan *p)
{
    free(p->scale);free(p->entries);p->scale=NULL;p->entries=NULL;
}
static LIS_INT nf_build(LIS_MATRIX A,nf_plan *p)
{
    LIS_INT i,k,n=A->n;
    if((size_t)n>SIZE_MAX/sizeof(*p->entries)||(size_t)n>SIZE_MAX/sizeof(*p->scale))
        return LIS_OUT_OF_MEMORY;
    p->scale=malloc((size_t)n*sizeof(*p->scale));
    p->entries=malloc((size_t)n*sizeof(*p->entries));
    if(!p->scale||!p->entries){nf_destroy(p);return LIS_OUT_OF_MEMORY;}
    for(i=0;i<n;i++){
        double max=0;
        for(k=A->ptr[i];k<A->ptr[i+1];k++){
            double v=fabs((double)A->value[k]);
            if(!isfinite(v)){nf_destroy(p);return LIS_ERR_ILL_ARG;}
            if(v>max)max=v;
        }
        p->scale[i]=max?max:1.0;
    }
    return LIS_SUCCESS;
}
static double nf_value(LIS_MATRIX A,const nf_plan *p,LIS_INT i,LIS_INT j)
{
    LIS_INT lo=A->ptr[i],hi=A->ptr[i+1];
    while(lo<hi){LIS_INT mid=lo+(hi-lo)/2;if(A->index[mid]<j)lo=mid+1;else hi=mid;}
    if(lo==A->ptr[i+1]||A->index[lo]!=j)return 0;
    return fabs((double)A->value[lo])/p->scale[i];
}
static double nf_score(LIS_MATRIX A,const nf_plan *p,const LIS_INT *perm,
    const LIS_INT *inv,LIS_INT i,LIS_INT j)
{
    LIS_INT oi=perm?perm[i]:i,oj=perm?perm[j]:j;
    LIS_INT a=A->ptr[oi],b=A->ptr[oj],k,l;
    double best=0;
    /* Score both directions on the original nonsymmetric values.
     * Each normalized product is in [0,1], avoiding overflow from
     * multiplying two large coefficients or dividing by a tiny pivot. */
    while(a<A->ptr[oi+1]&&b<A->ptr[oj+1]){
        k=A->index[a];l=A->index[b];
        if(k<l){a++;continue;}
        if(l<k){b++;continue;}
        if((inv?inv[k]:k)<j){
            double x=(fabs((double)A->value[a])/p->scale[oi])*nf_value(A,p,k,oj);
            double y=(fabs((double)A->value[b])/p->scale[oj])*nf_value(A,p,k,oi);
            if(x>best)best=x;
            if(y>best)best=y;
        }
        a++;b++;
    }
    return best;
}
static int nf_cmp(const void *va,const void *vb)
{
    const nf_entry *a=va,*b=vb;
    if(a->score>b->score)return -1;
    if(a->score<b->score)return 1;
    return (b->col>a->col)-(b->col<a->col);
}
static LIS_INT nf_row(LIS_MATRIX A,nf_plan *p,const LIS_INT *perm,const LIS_INT *inv,
    lis_bounded_reach_plan *br,const LIS_INT *parent,const LIS_INT *ptr,
    const LIS_INT *idx,LIS_INT i,uint64_t quota,LIS_INT *mark,LIS_INT *out)
{
    LIS_INT m,k,mandatory=0,optional;
    /* br_row emits all mandatory entries first, then descending optional
     * candidates. A pool of up to 2q keeps work bounded by the quota.
     * Full-capacity and zero-quota rows retain the exact old pattern. */
    m=br_row(br,parent,ptr,idx,i,2*quota,mark,out);
    if(m<0||!quota)return m;
    for(k=ptr[i];k<ptr[i+1]&&idx[k]<i;k++)mandatory++;
    optional=m-mandatory;
    if((uint64_t)optional<=quota)return m;
    for(k=0;k<optional;k++){
        p->entries[k].col=out[mandatory+k];
        p->entries[k].score=nf_score(A,p,perm,inv,i,p->entries[k].col);
    }
    qsort(p->entries,(size_t)optional,sizeof(*p->entries),nf_cmp);
    for(k=0;(uint64_t)k<quota;k++)out[mandatory+k]=p->entries[k].col;
    return mandatory+(LIS_INT)quota;
}
#endif
