/* Copyright (C) 2005 The Scalable Software Infrastructure Project. All rights reserved.

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions are met:
   1. Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.
   2. Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in the
      documentation and/or other materials provided with the distribution.
   3. Neither the name of the project nor the names of its contributors 
      may be used to endorse or promote products derived from this software 
      without specific prior written permission.

   THIS SOFTWARE IS PROVIDED BY THE SCALABLE SOFTWARE INFRASTRUCTURE PROJECT
   ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
   PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE SCALABLE SOFTWARE INFRASTRUCTURE
   PROJECT BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY,
   OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
   POSSIBILITY OF SUCH DAMAGE.
*/

/* A forest has a fill-free ordering: repeatedly remove leaves and
 * isolated vertices. Use the output array as the queue. A graph with a
 * cycle may leave a nonempty core; in that case discard the candidate.
 * Allocation failure is not fatal because this is an optional shortcut. */
static int lis_ilut_nd_forest(LIS_MATRIX A, LIS_INT *perm)
{
    const LIS_INT n = A->n;
    LIS_INT *degree;
    LIS_INT i, k, v, u, head=0, tail=0;

    if((size_t)n>SIZE_MAX/sizeof(*degree)) return 0;
    degree=malloc((size_t)n*sizeof(*degree));
    if(!degree) return 0;
    for(i=0; i<n; i++) {
        degree[i]=0;
        for(k=A->ptr[i]; k<A->ptr[i+1]; k++)
            if(A->index[k]!=i) degree[i]++;
        if(degree[i]<=1) perm[tail++]=i;
    }
    while(head<tail) {
        v=perm[head++];
        degree[v]=-1;
        for(k=A->ptr[v]; k<A->ptr[v+1]; k++) {
            u=A->index[k];
            if(degree[u]>0 && --degree[u]==1) perm[tail++]=u;
        }
    }
    free(degree);
    return head==n;
}

/* Native ND is a candidate, not an unconditional replacement for MD.
 * Try the existing exact MD ordering with a strictly smaller fill cap.
 * Its OOM status can mean either a cap rejection or workspace allocation
 * failure. In either case keep an already valid ND candidate. If ND cannot
 * fit, try MD at the user's original cap. Propagate unsupported input and
 * other hard errors. No numerical factor rows are allocated here. */
static LIS_INT lis_ilut_nd_select(LIS_MATRIX A, LIS_INT *perm, uint64_t limit)
{
    const LIS_INT n = A->n;
    LIS_INT *md_perm = NULL;
    LIS_INT i, k, err;
    int groups, nd_err;
    uint64_t predicted, input_offdiag;

    if(sizeof(LIS_INT)!=sizeof(int) || n>=INT_MAX || A->nnz>INT_MAX)
        return LIS_ERR_NOT_IMPLEMENTED;
    if(n<=0 || A->nnz<0 || !perm) return LIS_ERR_ILL_ARG;
    nd_err=nd_validate((int)n,(int)A->nnz,(const int *)A->ptr,
        (const int *)A->index);
    if(nd_err==3) return LIS_ERR_NOT_IMPLEMENTED;
    if(nd_err) return LIS_ERR_ILL_ARG;

    /* No ordering can use fewer off-diagonal entries than the input. */
    input_offdiag = (uint64_t)A->nnz;
    for(i=0; i<n; i++)
        for(k=A->ptr[i]; k<A->ptr[i+1]; k++)
            if(A->index[k]==i) input_offdiag--;
    if(input_offdiag>limit) return LIS_OUT_OF_MEMORY;
    if(input_offdiag/2<(uint64_t)n && lis_ilut_nd_forest(A,perm))
        return LIS_SUCCESS;

    /* Detect a perfect natural elimination order, including band graphs.
     * Stop as soon as the original off-diagonal count is exceeded. */
    for(i=0; i<n; i++) perm[i]=i;
    nd_err=native_nd_count((int)n,(const int *)A->ptr,
        (const int *)A->index,(const int *)perm,input_offdiag,&predicted);
    if(!nd_err) return LIS_SUCCESS;
    if(nd_err!=1) return LIS_ERR_ILL_ARG;

    nd_err = native_nd_compressed_impl((int)n, (int)A->nnz,
        (const int *)A->ptr, (const int *)A->index, (int *)perm,
        NULL, &groups, 1);
    if(!nd_err)
        nd_err = native_nd_count((int)n, (const int *)A->ptr,
            (const int *)A->index, (const int *)perm, limit, &predicted);
    if(nd_err==1) return lis_ilut_min_degree(A, perm, limit);
    if(nd_err==3) return LIS_ERR_NOT_IMPLEMENTED;
    if(nd_err) return LIS_ERR_ILL_ARG;
    if(predicted<=input_offdiag) return LIS_SUCCESS;

    /* Preserve ND on ties. The count is even and is at least two here. */
    if((size_t)n>SIZE_MAX/sizeof(*md_perm)) return LIS_SUCCESS;
    md_perm = malloc((size_t)n*sizeof(*md_perm));
    if(!md_perm) return LIS_SUCCESS;
    err = lis_ilut_min_degree(A, md_perm, predicted-2);
    if(err==LIS_SUCCESS)
        memcpy(perm, md_perm, (size_t)n*sizeof(*perm));
    else if(err==LIS_OUT_OF_MEMORY)
        err = LIS_SUCCESS;
    free(md_perm);
    return err;
}

#if defined(LIS_ILUTP_EXPERIMENTAL_BUDGET_ORDER) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH)
typedef struct { uint64_t fill,work; LIS_INT levels; } bounded_order_score;

/* Score the actual quota-limited pattern, not full symbolic fill.
 * U is the transpose of retained L: the sum of squared U row lengths
 * counts potential inner updates exactly (before numeric zero skips).
 * Additional storage is O(n+input nnz), not O(full reach). */
static LIS_INT bounded_score(LIS_MATRIX A,const LIS_INT *perm,uint64_t extra,
    bounded_order_score *score)
{
    LIS_INT n=A->n,i,j,k,m,len,old,l,rc=LIS_OUT_OF_MEMORY;
    LIS_INT *ptr=NULL,*idx=NULL,*inv=NULL,*parent=NULL,*mark=NULL,*out=NULL,*upper=NULL,*levels=NULL;
    lis_bounded_reach_plan plan={0};
#ifdef LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL
    nf_plan numeric_fill={0};
#endif
#ifdef LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL
    LIS_INT *adaptive_quota=NULL;
#endif
    memset(score,0,sizeof(*score));
    if((size_t)n>=SIZE_MAX/sizeof(LIS_INT)||(size_t)A->nnz>SIZE_MAX/sizeof(LIS_INT))return LIS_OUT_OF_MEMORY;
    ptr=malloc(((size_t)n+1)*sizeof(*ptr));
    idx=malloc((size_t)(A->nnz?A->nnz:1)*sizeof(*idx));
    inv=malloc((size_t)n*sizeof(*inv));parent=malloc((size_t)n*sizeof(*parent));
    mark=malloc((size_t)n*sizeof(*mark));out=malloc((size_t)n*sizeof(*out));
    upper=calloc((size_t)n,sizeof(*upper));levels=malloc((size_t)n*sizeof(*levels));
    if(!ptr||!idx||!inv||!parent||!mark||!out||!upper||!levels)goto done;
    for(i=0;i<n;i++)inv[i]=-1;
    for(i=0;i<n;i++){
        old=perm[i];if(old<0||old>=n||inv[old]>=0){rc=LIS_ERR_ILL_ARG;goto done;}
        inv[old]=i;
    }
    ptr[0]=0;
    for(i=0;i<n;i++){
        old=perm[i];len=0;
        for(k=A->ptr[old];k<A->ptr[old+1];k++){
            j=inv[A->index[k]];if(j<i)idx[ptr[i]+len++]=j;
        }
        if(len)qsort(idx+ptr[i],(size_t)len,sizeof(*idx),lis_ilutp_cmp_index);
        ptr[i+1]=ptr[i]+len;
    }
    if(extra&&br_build(n,ptr,idx,parent,mark,&plan))goto done;
#ifdef LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL
    if(extra){rc=nf_build(A,&numeric_fill);if(rc)goto done;rc=LIS_OUT_OF_MEMORY;}
#endif
    for(i=0;i<n;i++)mark[i]=-1;
#ifdef LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL
    if(extra){
        adaptive_quota=malloc((size_t)n*sizeof(*adaptive_quota));
        if(!adaptive_quota)goto done;
        if(br_distribute(n,&plan,parent,ptr,idx,extra,mark,out,adaptive_quota)){
            rc=LIS_ERR_ILL_ARG;goto done;
        }
    }
#endif
    for(i=0;i<n;i++){
        uint64_t quota=extra/(uint64_t)n+((uint64_t)i<extra%(uint64_t)n);
#ifdef LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL
        if(adaptive_quota)quota=(uint64_t)adaptive_quota[i];
#endif
#ifdef LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL
        m=nf_row(A,&numeric_fill,perm,inv,&plan,parent,ptr,idx,i,quota,mark,out);
#else
        m=br_row(&plan,parent,ptr,idx,i,quota,mark,out);
#endif
        if(m<0){rc=LIS_ERR_ILL_ARG;goto done;}
        score->fill+=2*(uint64_t)m;
        l=1;
        for(k=0;k<m;k++){
            j=out[k];upper[j]++;
            if(levels[j]+1>l)l=levels[j]+1;
        }
        levels[i]=l;if(l>score->levels)score->levels=l;
    }
    score->work=score->fill;
    for(i=0;i<n;i++)score->work+=(uint64_t)upper[i]*(uint64_t)upper[i];
    rc=LIS_SUCCESS;
done:
    br_destroy(&plan);
#ifdef LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL
    nf_destroy(&numeric_fill);
#endif
#ifdef LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL
    free(adaptive_quota);
#endif
    free(ptr);free(idx);free(inv);free(parent);free(mark);free(out);free(upper);free(levels);
    return rc;
}
static int bounded_better(bounded_order_score a,bounded_order_score b)
{
    if(a.work!=b.work)return a.work<b.work;
    if(a.levels!=b.levels)return a.levels<b.levels;
    return a.fill<b.fill;
}

/* Mode 3 compares natural and raw native ND on retained structure only.
 * Never calls complete-fill counting or MD. This is a different policy
 * from guarded mode 2, not a guarantee of better convergence.
 * Natural is always an available permutation after validation. */
static LIS_INT lis_ilut_budget_order(LIS_MATRIX A,LIS_INT *perm,uint64_t limit)
{
    LIS_INT n=A->n,i,k,rc,other,*candidate=NULL;
    uint64_t mandatory=0,extra;
    bounded_order_score natural={0},nd={0};
    int groups,ndrc,selected=0;
#ifdef LIS_ILUTP_EXPERIMENTAL_REACH_TRACE
    double start=lis_wtime();
#endif
    if(sizeof(LIS_INT)!=4||sizeof(int)!=4||n<=0||n>=INT_MAX||A->nnz<0||!perm)return LIS_ERR_ILL_ARG;
    ndrc=nd_validate((int)n,(int)A->nnz,(const int*)A->ptr,(const int*)A->index);
    if(ndrc==3)return LIS_ERR_NOT_IMPLEMENTED;
    if(ndrc)return LIS_ERR_ILL_ARG;
    for(i=0;i<n;i++){
        perm[i]=i;
        for(k=A->ptr[i];k<A->ptr[i+1]&&A->index[k]<i;k++)mandatory++;
    }
    if(mandatory>limit/2)return LIS_OUT_OF_MEMORY;
    extra=limit/2-mandatory;
    rc=bounded_score(A,perm,extra,&natural);
    if(rc==LIS_OUT_OF_MEMORY)return LIS_SUCCESS;
    if(rc)return rc;
    candidate=malloc((size_t)n*sizeof(*candidate));
    if(!candidate)return LIS_SUCCESS;
    ndrc=native_nd_compressed_impl((int)n,(int)A->nnz,(const int*)A->ptr,
        (const int*)A->index,(int*)candidate,NULL,&groups,1);
    if(ndrc==1)goto done;
    if(ndrc){free(candidate);return ndrc==3?LIS_ERR_NOT_IMPLEMENTED:LIS_ERR_ILL_ARG;}
    other=bounded_score(A,candidate,extra,&nd);
    if(other==LIS_OUT_OF_MEMORY)goto done;
    if(other){free(candidate);return other;}
    if(bounded_better(nd,natural)){
        memcpy(perm,candidate,(size_t)n*sizeof(*perm));selected=1;
    }
#ifdef LIS_ILUTP_EXPERIMENTAL_REACH_TRACE
    printf("BUDGET_ORDER n=%d cap=%llu natural_fill=%llu natural_work=%llu natural_levels=%d nd_fill=%llu nd_work=%llu nd_levels=%d selected=%s seconds=%.9f\n",
        (int)n,(unsigned long long)limit,(unsigned long long)natural.fill,
        (unsigned long long)natural.work,(int)natural.levels,(unsigned long long)nd.fill,
        (unsigned long long)nd.work,(int)nd.levels,selected?"native":"natural",lis_wtime()-start);
#else
    (void)selected;
#endif
done:
    free(candidate);return LIS_SUCCESS;
}
#endif
