/*
 * Opt-in serial real-double ILUTP with dynamic COLUMN pivoting.
 *
 * The active permutation maps factor-space columns to source columns.
 * U stores source-column labels while factors are constructed.  This
 * avoids O(nnz(U)) rewrites for each pivot.  Upon completion U indices
 * are remapped once to final factor-space positions.
 *
 * L U approximates A Q, where Q maps factor-space coordinates to
 * original columns (precon->ilutp_colperm).
 *
 * Keep this implementation separate from the existing ILUT kernels;
 * no legacy behavior is changed when -ilutp 0.
 */

typedef struct
{
    LIS_INT col;
    LIS_SCALAR value;
    LIS_REAL magnitude;
} LIS_ILUTP_ENTRY;

static int
lis_ilutp_compare_desc(const void *va,const void *vb)
{
    const LIS_ILUTP_ENTRY *a=(const LIS_ILUTP_ENTRY *)va;
    const LIS_ILUTP_ENTRY *b=(const LIS_ILUTP_ENTRY *)vb;
    if(a->magnitude>b->magnitude) return -1;
    if(a->magnitude<b->magnitude) return 1;
    if(a->col<b->col) return -1;
    if(a->col>b->col) return 1;
    return 0;
}

/* Maintain the cap strongest entries using a worst-at-root heap.
 * Deterministic tie-break (column ascending) matches the old full qsort.
 * Sorting only retained entries reduces limited-fill selection to
 * O(m log(cap) + cap log(cap)), instead of O(m log(m)).
 */
static void
lis_ilutp_worst_heap_down(LIS_ILUTP_ENTRY *entry,LIS_INT pos,LIS_INT n)
{
    LIS_ILUTP_ENTRY held=entry[pos];
    while(pos<n/2)
    {
        LIS_INT child=2*pos+1;
        if(child>=n) break;
        if(child+1<n &&
           lis_ilutp_compare_desc(&entry[child+1],&entry[child])>0)
            child++;
        if(lis_ilutp_compare_desc(&entry[child],&held)<=0) break;
        entry[pos]=entry[child];
        pos=child;
    }
    entry[pos]=held;
}
static LIS_INT
lis_ilutp_keep_largest(LIS_ILUTP_ENTRY *entry,LIS_INT m,LIS_INT cap)
{
    LIS_INT i,kept;
    kept=m<cap?m:cap;
    if(kept<=0) return 0;
    if(m>kept)
    {
        for(i=kept/2;i>0;i--)
            lis_ilutp_worst_heap_down(entry,i-1,kept);
        for(i=kept;i<m;i++)
        {
            if(lis_ilutp_compare_desc(&entry[i],&entry[0])<0)
            {
                entry[0]=entry[i];
                lis_ilutp_worst_heap_down(entry,0,kept);
            }
        }
    }
    qsort(entry,(size_t)kept,sizeof(entry[0]),lis_ilutp_compare_desc);
    return kept;
}

/* A min-heap avoids O(lower_fill^2) selection scans. Lower column fill
 * may appear during elimination, so a fixed initial sort is insufficient. */
static void lis_ilutp_heap_push(LIS_INT *a,LIS_INT *count,LIS_INT col)
{
    size_t i=(size_t)(*count);
    (*count)++;
    while(i>0 && a[(i-1)/2]>col)
    {
        a[i]=a[(i-1)/2];
        i=(i-1)/2;
    }
    a[i]=col;
}
static LIS_INT lis_ilutp_heap_pop(LIS_INT *a,LIS_INT *count)
{
    LIS_INT first=a[0],last;
    size_t i=0,n,c;
    (*count)--;
    if(*count==0) return first;
    last=a[*count];
    n=(size_t)(*count);
    while(2*i+1<n)
    {
        c=2*i+1;
        if(c+1<n && a[c+1]<a[c]) c++;
        if(last<=a[c]) break;
        a[i]=a[c];
        i=c;
    }
    a[i]=last;
    return first;
}

/* Experimental fixed-pattern full LU for symmetric CSR structure.
 * Numeric values need not be symmetric. No pivoting or dropping.
 * Separate symbolic reach allows a marker-free numeric scatter.
 */
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int lis_ilutp_cmp_index(const void *a,const void *b)
{
    LIS_INT x=*(const LIS_INT*)a,y=*(const LIS_INT*)b;
    return (x>y)-(x<y);
}
/* Each row writes its own factors, reads only completed dependency rows. */
static LIS_INT lis_ilutp_numeric_row(LIS_MATRIX A,LIS_MATRIX_ILU L,LIS_MATRIX_ILU U,LIS_VECTOR D,
  LIS_INT i,LIS_SCALAR *w,const LIS_INT *perm,const LIS_INT *inv)
{
    LIS_INT j,k,t,c; LIS_SCALAR f,pivot;
        if(perm) {
            LIS_INT old=perm[i];
            for(k=A->ptr[old];k<A->ptr[old+1];k++) {
                LIS_SCALAR v=A->value[k];
                if(!isfinite((double)v))return LIS_ERR_ILL_ARG;
                w[inv[A->index[k]]]=v;
            }
        } else {
            for(k=A->ptr[i];k<A->ptr[i+1];k++) w[A->index[k]]=A->value[k];
        }
        for(t=0;t<L->nnz[i];t++) {
            j=L->index[i][t]; f=w[j]*D->value[j];
            if(!isfinite((double)f)) {return LIS_BREAKDOWN;}
            L->value[i][t]=f; w[j]=0;
            if(f!=0) {
                LIS_INT len=U->nnz[j]; const LIS_INT *idx=U->index[j]; const LIS_SCALAR *val=U->value[j];
                for(c=0;c<len;c++) w[idx[c]]-=f*val[c];
            }
        }
        pivot=w[i]; w[i]=0;
        if(!isfinite((double)pivot)||pivot==0||!isfinite(1.0/(double)pivot)) {return LIS_BREAKDOWN;}
        D->value[i]=1.0/pivot;
        for(t=0;t<U->nnz[i];t++) {
            j=U->index[i][t]; f=w[j]; w[j]=0;
            if(!isfinite((double)f)) {return LIS_BREAKDOWN;}
            U->value[i][t]=f;
        }
    return LIS_SUCCESS;
}
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH)
#include "lis_ilut_bounded_reach.inc"
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH) && defined(LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL)
#include "lis_ilut_numeric_fill.inc"
#endif
#ifdef LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN
/* A fixed incomplete pattern requires masked updates. The complete-fill
 * kernel assumes closure, so using it here would leave stale workspace.
 * Every original off-diagonal position is retained. */
static LIS_INT lis_ilutp_bounded_numeric(LIS_MATRIX A,LIS_MATRIX_ILU L,
    LIS_MATRIX_ILU U,LIS_VECTOR D,LIS_SCALAR *w,LIS_INT *mask)
{
    LIS_INT i,j,k,t,c,n=A->n;
    for(i=0;i<n;i++)mask[i]=-1;
    for(i=0;i<n;i++) {
        LIS_SCALAR f,pivot;
        mask[i]=i;
        for(k=0;k<L->nnz[i];k++)mask[L->index[i][k]]=i;
        for(k=0;k<U->nnz[i];k++)mask[U->index[i][k]]=i;
        for(k=A->ptr[i];k<A->ptr[i+1];k++) {
            j=A->index[k];
            if(mask[j]!=i)return LIS_ERR_ILL_ARG;
            w[j]=A->value[k];
        }
        for(t=0;t<L->nnz[i];t++) {
            j=L->index[i][t];f=w[j]*D->value[j];
            if(!isfinite((double)f))return LIS_BREAKDOWN;
            L->value[i][t]=f;w[j]=0;
            if(f!=0)for(c=0;c<U->nnz[j];c++) {
                k=U->index[j][c];
                if(mask[k]==i)w[k]-=f*U->value[j][c];
            }
        }
        pivot=w[i];w[i]=0;
        if(!isfinite((double)pivot)||pivot==0||!isfinite(1.0/(double)pivot)||
           1.0/(double)pivot==0)return LIS_BREAKDOWN;
        D->value[i]=1.0/pivot;
        for(t=0;t<U->nnz[i];t++) {
            j=U->index[i][t];f=w[j];w[j]=0;
            if(!isfinite((double)f))return LIS_BREAKDOWN;
            U->value[i][t]=f;
        }
    }
    return LIS_SUCCESS;
}

/* The input lower entries are mandatory. Keep the highest-index
 * optional entries of the exact reach, up to the per-row quota.
 * This is a deterministic structural heuristic, not numerical ILUT. */
static LIS_INT lis_ilutp_bounded_trim(LIS_MATRIX A,LIS_INT i,
    LIS_INT *reach,LIS_INT m,uint64_t extra)
{
    LIS_INT k,t,out=0,mandatory=0,begin=A->ptr[i],end=A->ptr[i+1];
    LIS_INT skip;
    for(k=begin;k<end && A->index[k]<i;k++)mandatory++;
    if((uint64_t)(m-mandatory)<=extra)return m;
    skip=m-mandatory-(LIS_INT)extra;
    k=begin;
    for(t=0;t<m;t++) {
        if(k<end && A->index[k]==reach[t]){reach[out++]=reach[t];k++;}
        else if(skip)skip--;
        else reach[out++]=reach[t];
    }
    return out;
}
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && !defined(USE_MPI)
/* Store factors directly in packed binary32 buffers. Work row and
 * reciprocal diagonal stay binary64. Each eliminated row reads only
 * previously published rounded U coefficients. Use the rounded L
 * multiplier for the update, matching the stored L coefficient. */
static LIS_INT lis_ilutp_symbolic_fp32_row(LIS_MATRIX A,LIS_MATRIX_ILU L,
    LIS_MATRIX_ILU U,LIS_VECTOR D,LIS_SCALAR *w,float *lv,float *uv,
    const size_t *up,LIS_INT *mask,LIS_INT i,size_t pos,
    const LIS_INT *perm,const LIS_INT *inv)
{
    LIS_INT j,k,t,c,old=perm?perm[i]:i;
    {
        LIS_SCALAR f,pivot;
        if(mask) {
            mask[i]=i;
            for(k=0;k<L->nnz[i];k++)mask[L->index[i][k]]=i;
            for(k=0;k<U->nnz[i];k++)mask[U->index[i][k]]=i;
        }
        for(k=A->ptr[old];k<A->ptr[old+1];k++) {
            j=inv?inv[A->index[k]]:A->index[k];
            if(mask && mask[j]!=i)return LIS_ERR_ILL_ARG;
            w[j]=A->value[k];
        }
        for(t=0;t<L->nnz[i];t++) {
            j=L->index[i][t];f=w[j]*D->value[j];
            if(!isfinite((double)f)||fabs((double)f)>FLT_MAX)return LIS_BREAKDOWN;
            lv[pos]=(float)f;f=(LIS_SCALAR)lv[pos++];w[j]=0;
            if(f!=0)for(c=0;c<U->nnz[j];c++) {
                k=U->index[j][c];
                if(!mask || mask[k]==i)w[k]-=f*(LIS_SCALAR)uv[up[j]+(size_t)c];
            }
        }
        pivot=w[i];w[i]=0;
        if(!isfinite((double)pivot)||pivot==0||!isfinite(1.0/(double)pivot)||
           1.0/(double)pivot==0)return LIS_BREAKDOWN;
        D->value[i]=1.0/pivot;
        for(t=0;t<U->nnz[i];t++) {
            j=U->index[i][t];f=w[j];w[j]=0;
            if(!isfinite((double)f)||fabs((double)f)>FLT_MAX)return LIS_BREAKDOWN;
            uv[up[i]+(size_t)t]=(float)f;
        }
    }
    return LIS_SUCCESS;
}
static LIS_INT lis_ilutp_symbolic_fp32_numeric(LIS_MATRIX A,LIS_MATRIX_ILU L,
    LIS_MATRIX_ILU U,LIS_VECTOR D,LIS_SCALAR *w,float *lv,float *uv,
    const size_t *up,LIS_INT *mask,const LIS_INT *perm,const LIS_INT *inv)
{
    LIS_INT i,rc;
    size_t pos=0;
    if(mask)for(i=0;i<A->n;i++)mask[i]=-1;
    for(i=0;i<A->n;i++){
        rc=lis_ilutp_symbolic_fp32_row(A,L,U,D,w,lv,uv,up,mask,i,pos,perm,inv);
        if(rc)return rc;
        pos+=(size_t)L->nnz[i];
    }
    return LIS_SUCCESS;
}
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED)
typedef struct {
    double work,largest;
} packed_level_cost;

static double packed_gain(packed_level_cost c,LIS_INT width,int team)
{
    double ideal;
    if(team<2||width<team)return 0;
    ideal=c.work/team;
    if(ideal<c.largest)ideal=c.largest;
    return c.work-ideal-(2048.0+256.0*team);
}

typedef struct {
    LIS_INT *offset,*rows,count;
    size_t *lp;
    packed_level_cost *cost;
    int team_cap,best;
} packed_numeric_plan;

static void packed_numeric_destroy(packed_numeric_plan *p)
{
    free(p->offset);free(p->rows);free(p->lp);free(p->cost);
    memset(p,0,sizeof(*p));
}

/* Only immutable structural data are cached. Scratch and error slots
 * remain per call. A failed optional allocation must precede writes. */
static LIS_INT lis_ilutp_parallel_packed(LIS_MATRIX A,LIS_MATRIX_ILU L,
    LIS_MATRIX_ILU U,LIS_VECTOR D,float *lv,float *uv,const size_t *up,int *ran,const LIS_INT *perm,const LIS_INT *inv,packed_numeric_plan *cache)
{
    LIS_INT n=A->n,i,j,k,l,count=0,rc=LIS_SUCCESS;
    LIS_INT *level=NULL,*offset=NULL,*rows=NULL,*cursor=NULL,*errors=NULL,*mask=NULL;
    size_t *lp=NULL,max_team;
    LIS_SCALAR *scratch=NULL;
    packed_level_cost *cost=NULL;
    int requested=omp_get_max_threads(),team=requested,best=1,t,actual=0,parallel_levels=0;
    double best_gain=0;
    int cached=0,cached_team=0;
    packed_numeric_plan local={0},*plan=cache?cache:&local;
    *ran=0;
    if(n<=0||team<2||team>64||omp_in_parallel())return LIS_SUCCESS;
    if(team>omp_get_num_procs())team=omp_get_num_procs();
    max_team=(size_t)64*1024*1024/(sizeof(*scratch)+sizeof(*mask))/(size_t)n;
    if((size_t)team>max_team)team=(int)max_team;
    if(team<2||(size_t)n>=SIZE_MAX/sizeof(*lp)||(size_t)n>=SIZE_MAX/sizeof(*offset))return LIS_SUCCESS;
    if(plan->offset){
        cached=1;offset=plan->offset;rows=plan->rows;lp=plan->lp;
        cost=plan->cost;count=plan->count;
        if(lp[n]!=up[n]){rc=LIS_ERR_ILL_ARG;goto done;}
    }else{
    level=malloc((size_t)n*sizeof(*level));offset=calloc((size_t)n+1,sizeof(*offset));
    rows=malloc((size_t)n*sizeof(*rows));cursor=malloc((size_t)n*sizeof(*cursor));
    lp=malloc(((size_t)n+1)*sizeof(*lp));
    if(!level||!offset||!rows||!cursor||!lp)goto done;
    lp[0]=0;
    for(i=0;i<n;i++){
        l=0;
        for(k=0;k<L->nnz[i];k++){
            j=L->index[i][k];
            if(j<0||j>=i){rc=LIS_ERR_ILL_ARG;goto done;}
            if(level[j]+1>l)l=level[j]+1;
        }
        level[i]=l;offset[l+1]++;
        if(l+1>count)count=l+1;
        lp[i+1]=lp[i]+(size_t)L->nnz[i];
    }
    if(lp[n]!=up[n]){rc=LIS_ERR_ILL_ARG;goto done;}
    for(l=0;l<count;l++){offset[l+1]+=offset[l];cursor[l]=offset[l];}
    for(i=0;i<n;i++)rows[cursor[level[i]]++]=i;
    if((size_t)count>SIZE_MAX/sizeof(*cost))goto done;
    cost=calloc((size_t)count,sizeof(*cost));
    if(!cost)goto done;
    for(i=0;i<n;i++){
        LIS_INT old=perm?perm[i]:i;
        double work=1.0+L->nnz[i]+U->nnz[i]+(A->ptr[old+1]-A->ptr[old]);
        for(k=0;k<L->nnz[i];k++)work+=(double)U->nnz[L->index[i][k]];
        l=level[i];cost[l].work+=work;
        if(work>cost[l].largest)cost[l].largest=work;
    }
    plan->offset=offset;plan->rows=rows;plan->lp=lp;
    plan->cost=cost;plan->count=count;
    }
    if(plan->team_cap==team){
        cached_team=1;best=plan->best;
    }else{
    for(t=2;t<=team;t++){
        double gain=-8192.0*t;
        for(l=0;l<count;l++){
            double g=packed_gain(cost[l],offset[l+1]-offset[l],t);
            if(g>0)gain+=g;
        }
        if(gain>best_gain){best_gain=gain;best=t;}
    }
    plan->team_cap=team;plan->best=best;
    }
    if(best<2)goto done;
    for(l=0;l<count;l++)if(packed_gain(cost[l],offset[l+1]-offset[l],best)>0)parallel_levels++;
    errors=calloc((size_t)count,sizeof(*errors));
    scratch=calloc((size_t)n*(size_t)best,sizeof(*scratch));
    mask=malloc((size_t)n*(size_t)best*sizeof(*mask));
    if(!errors||!scratch||!mask)goto done;
    *ran=1;
#pragma omp parallel num_threads(best) shared(actual)
    {
        LIS_INT lev=0,group,begin,end,pos,row,err,failed,z;
        int workers=omp_get_num_threads();
        size_t shift=(size_t)omp_get_thread_num()*(size_t)n;
        LIS_SCALAR *w=scratch+shift;
        LIS_INT *marks=mask+shift;
        for(z=0;z<n;z++)marks[z]=-1;
#pragma omp single nowait
        {actual=workers;}
        while(lev<count){
            group=lev;begin=offset[lev];end=offset[lev+1];
            if(packed_gain(cost[lev],end-begin,workers)<=0){
                do {lev++;end=offset[lev];}
                while(lev<count&&packed_gain(cost[lev],offset[lev+1]-end,workers)<=0);
#pragma omp single
                {
                    for(pos=begin;pos<end;pos++){
                        row=rows[pos];
                        err=lis_ilutp_symbolic_fp32_row(A,L,U,D,w,lv,uv,up,marks,row,lp[row],perm,inv);
                        if(err){errors[group]=err;break;}
                    }
                }
            }else{
                int skew=cost[lev].largest*(end-begin)>4.0*cost[lev].work;
                lev++;failed=0;
                if(skew){
#pragma omp for schedule(dynamic,1)
                    for(pos=begin;pos<end;pos++){
                        if(failed)continue;
                        row=rows[pos];
                        err=lis_ilutp_symbolic_fp32_row(A,L,U,D,w,lv,uv,up,marks,row,lp[row],perm,inv);
                        if(err){
                            failed=1;
#pragma omp critical(lis_ilutp_packed_error)
                            {if(!errors[group])errors[group]=err;}
                        }
                    }
                }else{
#pragma omp for schedule(static)
                    for(pos=begin;pos<end;pos++){
                        if(failed)continue;
                        row=rows[pos];
                        err=lis_ilutp_symbolic_fp32_row(A,L,U,D,w,lv,uv,up,marks,row,lp[row],perm,inv);
                        if(err){
                            failed=1;
#pragma omp critical(lis_ilutp_packed_error)
                            {if(!errors[group])errors[group]=err;}
                        }
                    }
                }
            }
            if(errors[group])break;
        }
    }
    for(l=0;l<count;l++)if(errors[l]){rc=errors[l];break;}
 done:
#ifdef LIS_ILUTP_EXPERIMENTAL_PACKED_TRACE
    printf("PACKED_PLAN n=%d requested=%d selected=%d actual=%d levels=%d parallel_levels=%d ran=%d rc=%d cached=%d cached_team=%d\n",
        (int)n,requested,best,actual,(int)count,parallel_levels,*ran,(int)rc,cached,cached_team);
#else
    (void)actual;(void)parallel_levels;(void)cached;(void)cached_team;
#endif
    free(level);free(cursor);
    if(!plan->offset){free(offset);free(rows);free(lp);free(cost);}
    if(!cache)packed_numeric_destroy(&local);
    free(errors);free(scratch);free(mask);
    return rc;
}
#endif

#endif
static LIS_INT lis_ilutp_full_symbolic(LIS_MATRIX A,LIS_PRECON precon,uint64_t limit,int bounded,int packed32)
{
    LIS_INT n=A->n,i,j,k,t,m,lo,hi,mid,err=LIS_SUCCESS;
    LIS_INT *parent=NULL,*mark=NULL,*reach=NULL,*count=NULL,*perm=NULL;
    LIS_MATRIX_ILU L=NULL,U=NULL;
    LIS_VECTOR D=NULL;
    LIS_SCALAR *w=NULL;
    uint64_t used=0;
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH)
    lis_bounded_reach_plan fast_plan={0};
    int fast_reach=0;
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH) && defined(LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL)
    LIS_INT *adaptive_quota=NULL;
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH) && defined(LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL)
    nf_plan numeric_fill={0};
#endif
#ifdef LIS_ILUTP_EXPERIMENTAL_REACH_TRACE
    uint64_t full_visits=0;
    double symbolic_start=lis_wtime();
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && !defined(USE_MPI)
    float *lv=NULL,*uv=NULL;
    size_t *up=NULL,half;
#endif
#ifdef LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN
    uint64_t mandatory=0,extra=0;
#else
    if(bounded)return LIS_ERR_NOT_IMPLEMENTED;
#endif
#if !defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) || defined(USE_MPI)
    if(packed32)return LIS_ERR_NOT_IMPLEMENTED;
#endif
    /* Only sorted, duplicate-free, structurally symmetric CSR is supported.
     * Validate all rows before binary-searching transposed entries. */
    for(i=0;i<n;i++) {
        if(A->ptr[i]<0 || A->ptr[i+1]<A->ptr[i] || A->ptr[i+1]>A->nnz)
            return LIS_ERR_ILL_ARG;
        for(k=A->ptr[i];k<A->ptr[i+1];k++) {
            j=A->index[k];
            if(j<0 || j>=n || !isfinite((double)A->value[k])) return LIS_ERR_ILL_ARG;
            if(k>A->ptr[i] && A->index[k-1]>=j) return LIS_ERR_NOT_IMPLEMENTED;
        }
    }
    for(i=0;i<n;i++) for(k=A->ptr[i];k<A->ptr[i+1];k++) {
        j=A->index[k]; if(j==i) continue;
        lo=A->ptr[j]; hi=A->ptr[j+1];
        while(lo<hi) {mid=lo+(hi-lo)/2; if(A->index[mid]<i) lo=mid+1; else hi=mid;}
        if(lo==A->ptr[j+1] || A->index[lo]!=i) return LIS_ERR_NOT_IMPLEMENTED;
    }
#ifdef LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN
    if(bounded) {
        for(i=0;i<n;i++)for(k=A->ptr[i];k<A->ptr[i+1] && A->index[k]<i;k++)mandatory++;
        if(mandatory>limit/2)return LIS_OUT_OF_MEMORY;
        extra=limit/2-mandatory;
    }
#endif
    parent=lis_malloc((size_t)n*sizeof(*parent),"symbolic LU parent");
    mark=lis_malloc((size_t)n*sizeof(*mark),"symbolic LU mark");
    reach=lis_malloc((size_t)n*sizeof(*reach),"symbolic LU reach");
    count=lis_malloc((size_t)n*sizeof(*count),"symbolic LU count");
    perm=lis_malloc((size_t)n*sizeof(*perm),"symbolic LU identity");
    w=lis_malloc((size_t)n*sizeof(*w),"symbolic LU workspace");
    if(!parent||!mark||!reach||!count||!perm||!w) {err=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<n;i++) {parent[i]=-1; mark[i]=-1; count[i]=0; perm[i]=i; w[i]=0;}
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH)
    if(bounded) {
        /* Zero optional budget needs no elimination tree at all. */
        fast_reach=!extra || !br_build(n,A->ptr,A->index,parent,mark,&fast_plan);
        /* br_build borrows mark for ancestor compression. Reset it
         * before row selection, and reset parent on allocation fallback. */
        for(i=0;i<n;i++){mark[i]=-1;if(!fast_reach)parent[i]=-1;}
#if defined(LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL)
        if(extra){
            if(!fast_reach){err=LIS_OUT_OF_MEMORY;goto done;}
            err=nf_build(A,&numeric_fill);if(err)goto done;
        }
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL)
        /* Never silently substitute a different distribution policy on
         * optional plan OOM: the ordering score must match actual factors. */
        if(extra){
            if(!fast_reach){err=LIS_OUT_OF_MEMORY;goto done;}
            adaptive_quota=malloc((size_t)n*sizeof(*adaptive_quota));
            if(!adaptive_quota){err=LIS_OUT_OF_MEMORY;goto done;}
            if(br_distribute(n,&fast_plan,parent,A->ptr,A->index,extra,mark,reach,adaptive_quota)){
                err=LIS_ERR_ILL_ARG;goto done;
            }
        }
#endif
    }
#endif
    if((err=lis_matrix_ilu_create(n,1,&L)) || (err=lis_matrix_ilu_create(n,1,&U)) ||
       (err=lis_matrix_ilu_setCR(L)) || (err=lis_matrix_ilu_setCR(U)) ||
       (err=lis_vector_duplicate(A,&D))) goto done;
    /* ILU row arrays are owned by lis_matrix_ilu_destroy(), which uses
     * free() for rows and lis_free() for tracked outer arrays. */
    /* Compute elimination tree and each lower row pattern. Every visited
     * node is a structural lower entry. Parent always exceeds child. */
    for(i=0;i<n;i++) {
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH)
        if(fast_reach) {
            uint64_t quota=extra/(uint64_t)n+((uint64_t)i<extra%(uint64_t)n);
#ifdef LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL
            if(adaptive_quota)quota=(uint64_t)adaptive_quota[i];
#endif
#ifdef LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL
            m=nf_row(A,&numeric_fill,NULL,NULL,&fast_plan,parent,A->ptr,A->index,i,quota,mark,reach);
#else
            m=br_row(&fast_plan,parent,A->ptr,A->index,i,quota,mark,reach);
#endif
            if(m<0){err=LIS_ERR_ILL_ARG;goto done;}
            if(m)qsort(reach,(size_t)m,sizeof(*reach),lis_ilutp_cmp_index);
        } else
#endif
        {
        m=0; mark[i]=i;
        for(k=A->ptr[i];k<A->ptr[i+1] && A->index[k]<i;k++) {
            j=A->index[k];
            while(mark[j]!=i) {
                mark[j]=i; reach[m++]=j;
                if(parent[j]<0) parent[j]=i;
                j=parent[j];
            }
        }
#ifdef LIS_ILUTP_EXPERIMENTAL_REACH_TRACE
        full_visits+=(uint64_t)m;
#endif
        if(m)qsort(reach,(size_t)m,sizeof(*reach),lis_ilutp_cmp_index);
#ifdef LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN
        if(bounded) {
            uint64_t quota=extra/(uint64_t)n+((uint64_t)i<extra%(uint64_t)n);
            m=lis_ilutp_bounded_trim(A,i,reach,m,quota);
        }
#endif
        }
        if((uint64_t)m>(limit-used)/2) {err=LIS_OUT_OF_MEMORY;goto done;}
        used+=2*(uint64_t)m;
        if(m) {
            L->index[i]=malloc((size_t)m*sizeof(LIS_INT));
            if(!packed32)L->value[i]=malloc((size_t)m*sizeof(LIS_SCALAR));
            if(!L->index[i]||(!packed32&&!L->value[i])) {L->nnz[i]=m;err=LIS_OUT_OF_MEMORY;goto done;}
            L->nnz[i]=m;
            memcpy(L->index[i],reach,(size_t)m*sizeof(*reach));
            for(t=0;t<m;t++) count[reach[t]]++;
        }
    }
    for(i=0;i<n;i++) if(count[i]) {
        U->index[i]=malloc((size_t)count[i]*sizeof(LIS_INT));
        if(!packed32)U->value[i]=malloc((size_t)count[i]*sizeof(LIS_SCALAR));
        U->nnz[i]=count[i];
        if(!U->index[i]||(!packed32&&!U->value[i])) {err=LIS_OUT_OF_MEMORY;goto done;}
    }
    memset(count,0,(size_t)n*sizeof(*count));
    for(i=0;i<n;i++) for(t=0;t<L->nnz[i];t++) {
        j=L->index[i][t]; U->index[j][count[j]++]=i;
    }
#ifdef LIS_ILUTP_EXPERIMENTAL_REACH_TRACE
    printf("REACH_PHASE n=%d fill=%llu full_visits=%llu seconds=%.9f",
        (int)n,(unsigned long long)used,(unsigned long long)full_visits,lis_wtime()-symbolic_start);
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH)
    printf(" fast=%d segments=%llu heap_pops=%llu",fast_reach,
        (unsigned long long)fast_plan.segments,(unsigned long long)fast_plan.pops);
#else
    printf(" fast=0 segments=0 heap_pops=0");
#endif
    putchar('\n');
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH)
    br_destroy(&fast_plan);
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH) && defined(LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL)
    free(adaptive_quota);adaptive_quota=NULL;
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH) && defined(LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL)
    nf_destroy(&numeric_fill);
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && !defined(USE_MPI)
    if(packed32) {
        if(used/2>SIZE_MAX/sizeof(float)||(size_t)n>=SIZE_MAX/sizeof(*up)) {
            err=LIS_OUT_OF_MEMORY;goto done;
        }
        half=(size_t)(used/2);
        lv=lis_malloc((half?half:1)*sizeof(*lv),"symbolic FP32 L values");
        uv=lis_malloc((half?half:1)*sizeof(*uv),"symbolic FP32 U values");
        up=lis_malloc(((size_t)n+1)*sizeof(*up),"symbolic FP32 U offsets");
        if(!lv||!uv||!up){err=LIS_OUT_OF_MEMORY;goto done;}
        up[0]=0;
        for(i=0;i<n;i++)up[i+1]=up[i]+(size_t)U->nnz[i];
        if(up[n]!=half){err=LIS_ERR_ILL_ARG;goto done;}
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED)
        if(bounded) {
            int ran=0;
            err=lis_ilutp_parallel_packed(A,L,U,D,lv,uv,up,&ran,NULL,NULL,NULL);
            if(err)goto done;
            if(!ran)err=lis_ilutp_symbolic_fp32_numeric(A,L,U,D,w,lv,uv,up,mark,NULL,NULL);
        } else
#endif
        err=lis_ilutp_symbolic_fp32_numeric(A,L,U,D,w,lv,uv,up,bounded?mark:NULL,NULL,NULL);
        if(err)goto done;
        precon->ilutp_fp32_l=lv;lv=NULL;precon->ilutp_fp32_u=uv;uv=NULL;
    } else
#endif
#ifdef LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN
    if(bounded) {
        err=lis_ilutp_bounded_numeric(A,L,U,D,w,mark);
        if(err)goto done;
    } else
#endif
    /* Recovered scalar numerical row kernel, shared with refactorization. */
    for(i=0;i<n;i++) {
        err=lis_ilutp_numeric_row(A,L,U,D,i,w,NULL,NULL);
        if(err) goto done;
    }
    precon->L=L;L=NULL;precon->U=U;U=NULL;precon->D=D;D=NULL;
    precon->ilutp_colperm=perm;perm=NULL;precon->ilutp_swap_count=0;
    precon->ilutp_symbolic_factor=1;
    precon->ilutp_symbolic_valid=1;
 done:
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH) && defined(LIS_ILUTP_EXPERIMENTAL_NUMERIC_FILL)
    nf_destroy(&numeric_fill);
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH) && defined(LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL)
    free(adaptive_quota);
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_FAST_REACH)
    br_destroy(&fast_plan);
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && !defined(USE_MPI)
    lis_free(lv);lis_free(uv);lis_free(up);
#endif
    lis_matrix_ilu_destroy(L);lis_matrix_ilu_destroy(U);lis_vector_destroy(D);
    lis_free(parent);lis_free(mark);lis_free(reach);lis_free(count);lis_free(perm);lis_free(w);
    return err;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_precon_create_ilutp_csr"
static LIS_INT
lis_precon_create_ilutp_csr(LIS_SOLVER solver,LIS_PRECON precon)
{
#if defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)solver; (void)precon;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX A=solver->A;
    LIS_MATRIX_ILU L=NULL,U=NULL;
    LIS_VECTOR D=NULL;
    LIS_INT n=A->n,i,j,k,orig,stamp,nlo,nup,processed;
    LIS_INT best,t,col,cap,nnz,m,err=LIS_SUCCESS,kept;
    LIS_INT *perm=NULL,*inv=NULL,*seen=NULL,*lower=NULL,*finished=NULL,*upper=NULL;
    LIS_SCALAR *w=NULL,fact,delta,pivot,swapval;
    LIS_ILUTP_ENTRY *entries=NULL;
    LIS_REAL drop,rate,tau,pivot_tol,rowmax,rowsum,tolnorm,maxval,v;
    LIS_INT swapcol,swaps=0;
    LIS_INT full=solver->ilutp_full;
    int bounded=0;
#ifdef LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN
    bounded=solver->ilutp_symbolic==2;
#endif
    uint64_t fill_used=0,fill_limit=0;
#ifdef _OPENMP
    /* Existing ILU triangular kernels partition factors by OpenMP rank. */
    if(omp_get_max_threads()!=1 && !((full || bounded) && solver->ilutp_symbolic))
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUTP requires one solver OpenMP thread");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
#endif
    if(A->matrix_type!=LIS_MATRIX_CSR || A->nprocs!=1 ||
       A->n!=A->gn || A->is!=0 || n<1 ||
       A->ptr==NULL || A->index==NULL || A->value==NULL ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE ||
       solver->precon_half_mode!=LIS_PRECON_HALF_OFF)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUTP supports serial real-double CSR with FP16 disabled");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if((size_t)n>SIZE_MAX/sizeof(LIS_ILUTP_ENTRY) ||
       (size_t)n>SIZE_MAX/sizeof(LIS_SCALAR) ||
       (size_t)n>SIZE_MAX/sizeof(LIS_INT))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"ILUTP temporary allocation size overflow");
        return LIS_ERR_ILL_ARG;
    }
    if(A->ptr[0]!=0 || A->ptr[n]!=A->nnz)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"ILUTP CSR row pointers are inconsistent");
        return LIS_ERR_ILL_ARG;
    }

    drop=(LIS_REAL)solver->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN];
    rate=(LIS_REAL)solver->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN];
    pivot_tol=(LIS_REAL)solver->params[
        LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN];
    tau=solver->ilutp_threshold;
    if(!isfinite((double)drop) || drop<0.0 ||
       !isfinite((double)rate) || rate<0.0 ||
       !isfinite((double)pivot_tol) || pivot_tol<0.0 ||
       !isfinite((double)tau) || tau<0.0 || tau>1.0)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "ILUTP requires finite nonnegative drop/rate/pivot tolerance and threshold in [0,1]");
        return LIS_ERR_ILL_ARG;
    }
    {
        double budget=((double)A->nnz/(2.0*(double)n))*rate;
        cap=(budget>=(double)(n-1)) ? n-1 : (LIS_INT)budget;
    }
    if(full || bounded)
    {
        /* No dropping or diagonal perturbation. Pivot against the
         * surviving Schur-complement column when the requested
         * -ilutp_threshold deems the current pivot insufficient.
         * A*Q=L*U in exact arithmetic; Q is carried by LIS ILUTP.
         * Factor nnz is bounded independently of sparse pivot fill. */
        uint64_t imax=sizeof(LIS_INT)==4 ? INT32_MAX : INT64_MAX;
        uint64_t auto_limit=(uint64_t)A->nnz;
        if(auto_limit>imax/20) auto_limit=imax;
        else auto_limit*=20;
        if(auto_limit<(uint64_t)n*4) auto_limit=(uint64_t)n*4;
        fill_limit=solver->ilutp_full_limit ?
            (uint64_t)solver->ilutp_full_limit : auto_limit;
        drop=0.0;
        pivot_tol=0.0;
        /* Respect -ilutp_threshold also in complete-fill mode.
         * A strongest-column pivot at every row can introduce
         * unnecessary permutations and sparse factor fill. */
        cap=n-1;
    }

    /* Never overwrite live factor/permutation pointers on a reused object. */
    if(precon->L || precon->U || precon->D ||
       precon->ilutp_colperm || precon->ilut_perm)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"ILUTP requires a fresh preconditioner");
        return LIS_ERR_ILL_ARG;
    }
    if((full || bounded) && tau==0.0 && solver->ilutp_symbolic)
    {
        err=lis_ilutp_full_symbolic(A,precon,fill_limit,bounded,solver->ilutp_enabled==LIS_ILUTP_FP32);
        /* Explicit symbolic selection never silently falls back to dynamic LU. */
        return err;
    }
#ifdef _OPENMP
    /* Only the fixed-pattern no-pivot path is extended to multi-thread
     * outer solvers. Never enter a legacy block factorization here. */
    if(omp_get_max_threads()!=1) return LIS_ERR_NOT_IMPLEMENTED;
#endif
    /* The no-pivot case is precisely legacy ILUT, including drop/fill
     * selection and floating-point evaluation order. */
    if(tau==0.0 && !full)
    {
        err=lis_precon_create_ilut_csr(solver,precon);
        if(err) return err;
        perm=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                                    "ILUTP identity permutation");
        if(!perm)
        {
            /* Legacy ILUT succeeded but the identity-permutation
             * allocation failed. Do not expose incomplete setup state. */
            lis_matrix_ilu_destroy(precon->L);
            lis_matrix_ilu_destroy(precon->U);
            lis_vector_destroy(precon->D);
            precon->L=NULL;
            precon->U=NULL;
            precon->D=NULL;
            LIS_SETERR_MEM((size_t)n*sizeof(LIS_INT));
            return LIS_OUT_OF_MEMORY;
        }
        for(i=0;i<n;i++) perm[i]=i;
        precon->ilutp_colperm=perm;
        return LIS_SUCCESS;
    }
    perm=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                               "ILUTP column permutation");
    inv=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                              "ILUTP inverse permutation");
    seen=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                               "ILUTP sparse row markers");
    lower=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                                "ILUTP lower min-heap");
    finished=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                                   "ILUTP processed lower entries");
    upper=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),
                                "ILUTP upper queue");
    w=(LIS_SCALAR *)lis_malloc((size_t)n*sizeof(LIS_SCALAR),
                               "ILUTP row coefficients");
    entries=(LIS_ILUTP_ENTRY *)lis_malloc(
        (size_t)n*sizeof(LIS_ILUTP_ENTRY),"ILUTP fill ranking");
    if(!perm || !inv || !seen || !lower || !finished || !upper ||
       !w || !entries)
    {
        err=LIS_OUT_OF_MEMORY;
        goto cleanup;
    }
    memset(seen,0,(size_t)n*sizeof(LIS_INT));
    for(i=0;i<n;i++) perm[i]=inv[i]=i;

    err=lis_matrix_ilu_create(n,1,&L);
    if(err) goto cleanup;
    err=lis_matrix_ilu_create(n,1,&U);
    if(err) goto cleanup;
    err=lis_matrix_ilu_setCR(L);
    if(err) goto cleanup;
    err=lis_matrix_ilu_setCR(U);
    if(err) goto cleanup;
    err=lis_vector_duplicate(A,&D);
    if(err) goto cleanup;

    for(i=0;i<n;i++)
    {
        stamp=i+1;
        nlo=nup=processed=0;
        rowmax=rowsum=0.0;
        nnz=A->ptr[i+1]-A->ptr[i];
        seen[i]=stamp;
        w[i]=(LIS_SCALAR)0.0;

        for(k=A->ptr[i];k<A->ptr[i+1];k++)
        {
            orig=A->index[k];
            if(orig<0 || orig>=n ||
               !isfinite((double)A->value[k]))
            {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                    "ILUTP CSR contains invalid column indices or nonfinite values");
                err=LIS_ERR_ILL_ARG;
                goto cleanup;
            }
            col=inv[orig];
            if(seen[col]!=stamp)
            {
                seen[col]=stamp;
                w[col]=(LIS_SCALAR)0.0;
                if(col<i) lis_ilutp_heap_push(lower,&nlo,col);
                else if(col>i) upper[nup++]=col;
            }
            w[col]+=A->value[k];
            v=fabs(A->value[k]);
            rowsum+=v;
            if(v>rowmax) rowmax=v;
        }
        tolnorm=nnz>0 ? drop*rowsum/(LIS_REAL)nnz : 0.0;

        /* Lower fill enters the min-heap as it is discovered; pop the
         * smallest remaining column each time. */
        while(nlo>0)
        {
            j=lis_ilutp_heap_pop(lower,&nlo);
            /* Explicit CSR zeros and exact cancellation must not
             * propagate zero multipliers or introduce fake fill. */
            if(w[j]==0.0) continue;
            finished[processed++]=j;
            fact=w[j]*D->value[j];
            if(!isfinite((double)fact))
            {
                LIS_SETERR1(LIS_BREAKDOWN,
                    "ILUTP lower multiplier became nonfinite at local factor row %D (0-based)\n",i);
                err=LIS_BREAKDOWN;
                goto cleanup;
            }
            w[j]=fact;

            for(k=0;k<U->nnz[j];k++)
            {
                /* Earlier U entries retain source-column labels until
                   all column pivot swaps are finished. */
                col=inv[U->index[j][k]];
                delta=-fact*U->value[j][k];
                if(!isfinite((double)delta))
                {
                    LIS_SETERR1(LIS_BREAKDOWN,
                        "ILUTP elimination became nonfinite at local factor row %D (0-based)\n",i);
                    err=LIS_BREAKDOWN;
                    goto cleanup;
                }
                if(delta==0.0) continue;
                if(seen[col]!=stamp)
                {
                    if(fabs(delta)<tolnorm) continue;
                    seen[col]=stamp;
                    w[col]=(LIS_SCALAR)0.0;
                    if(col<i) lis_ilutp_heap_push(lower,&nlo,col);
                    else if(col>i) upper[nup++]=col;
                }
                w[col]+=delta;
            }
        }

        /* Select the largest surviving upper entry as column pivot when
           the current diagonal fails the relative threshold. */
        best=i;
        maxval=fabs(w[i]);
        for(t=0;t<nup;t++)
        {
            col=upper[t];
            v=fabs(w[col]);
            if(v>maxval)
            {
                maxval=v;
                best=col;
            }
        }
        if(best!=i && fabs(w[i])<tau*maxval)
        {
            swapcol=perm[i];
            perm[i]=perm[best];
            perm[best]=swapcol;
            inv[perm[i]]=i;
            inv[perm[best]]=best;
            swapval=w[i];
            w[i]=w[best];
            w[best]=swapval;
            ++swaps;
        }

        pivot=w[i];
        if(pivot_tol>0.0)
            pivot=lis_precon_regularize_ilu_pivot(
                pivot,rowmax,pivot_tol);
        if(!isfinite((double)pivot) || pivot==0.0 ||
           !isfinite(1.0/(double)pivot))
        {
            /* A nonzero input diagonal does not guarantee a usable
             * pivot after sparse dropping and column swaps.
             * This is the local, zero-based factorization-order row,
             * not the original/global (or Fortran 1-based) matrix row. */
            LIS_SETERR1(LIS_BREAKDOWN,
                "ILUTP found no usable pivot at local factor row %D (0-based); "
                "consider fill/drop and explicit pivot regularization\n",i);
            err=LIS_BREAKDOWN;
            goto cleanup;
        }
        D->value[i]=(LIS_SCALAR)(1.0/pivot);

        /* Guard actual L+U storage before allocating the current row.
         * The full mode fails cleanly rather than silently dropping fill
         * or exceeding its explicit/automatic memory budget. */
        if(full)
        {
            uint64_t next=fill_used;
            if(!isfinite((double)w[i]))
            {
                err=LIS_BREAKDOWN;
                goto cleanup;
            }
            for(t=0;t<processed;t++)
            {
                if(!isfinite((double)w[finished[t]]))
                { err=LIS_BREAKDOWN; goto cleanup; }
                if(w[finished[t]]!=0.0) next++;
            }
            for(t=0;t<nup;t++)
            {
                if(!isfinite((double)w[upper[t]]))
                { err=LIS_BREAKDOWN; goto cleanup; }
                if(w[upper[t]]!=0.0) next++;
            }
            if(next>fill_limit)
            {
                LIS_SETERR(LIS_OUT_OF_MEMORY,
                    "ILUTP full factor exceeds L+U nonzero safety limit");
                err=LIS_OUT_OF_MEMORY;
                goto cleanup;
            }
            fill_used=next;
        }
        /* Keep the largest lower multipliers (existing ILUT fill budget). */
        m=0;
        for(t=0;t<processed;t++)
        {
            col=finished[t];
            if(w[col]==0.0) continue;
            entries[m].col=col;
            entries[m].value=w[col];
            entries[m].magnitude=fabs(w[col]);
            m++;
        }
        kept=full ? m : lis_ilutp_keep_largest(entries,m,cap);
        L->nnz[i]=kept;
        if(kept)
        {
            L->index[i]=(LIS_INT *)malloc((size_t)kept*sizeof(LIS_INT));
            L->value[i]=(LIS_SCALAR *)malloc((size_t)kept*sizeof(LIS_SCALAR));
            if(!L->index[i] || !L->value[i])
            {
                err=LIS_OUT_OF_MEMORY;
                goto cleanup;
            }
            for(t=0;t<kept;t++)
            {
                L->index[i][t]=entries[t].col;
                L->value[i][t]=entries[t].value;
            }
        }

        /* Store original upper column labels for future pivot changes. */
        m=0;
        for(t=0;t<nup;t++)
        {
            col=upper[t];
            if(w[col]==0.0) continue;
            entries[m].col=perm[col];
            entries[m].value=w[col];
            entries[m].magnitude=fabs(w[col]);
            m++;
        }
        kept=full ? m : lis_ilutp_keep_largest(entries,m,cap);
        U->nnz[i]=kept;
        if(kept)
        {
            U->index[i]=(LIS_INT *)malloc((size_t)kept*sizeof(LIS_INT));
            U->value[i]=(LIS_SCALAR *)malloc((size_t)kept*sizeof(LIS_SCALAR));
            if(!U->index[i] || !U->value[i])
            {
                err=LIS_OUT_OF_MEMORY;
                goto cleanup;
            }
            for(t=0;t<kept;t++)
            {
                U->index[i][t]=entries[t].col;
                U->value[i][t]=entries[t].value;
            }
        }
    }
    /* Convert stored original column IDs into final upper positions. */
    for(i=0;i<n;i++)
        for(j=0;j<U->nnz[i];j++)
        {
            col=inv[U->index[i][j]];
            if(col<=i)
            {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                    "ILUTP upper index mapping violates triangular structure");
                err=LIS_ERR_ILL_ARG;
                goto cleanup;
            }
            U->index[i][j]=col;
        }

    precon->L=L; L=NULL;
    precon->U=U; U=NULL;
    precon->D=D; D=NULL;
    precon->ilutp_colperm=perm; perm=NULL;
    precon->ilutp_swap_count=swaps;

cleanup:
    lis_matrix_ilu_destroy(L);
    lis_matrix_ilu_destroy(U);
    lis_vector_destroy(D);
    lis_free(perm);
    lis_free(inv);
    lis_free(seen);
    lis_free(lower);
    lis_free(finished);
    lis_free(upper);
    lis_free(w);
    lis_free(entries);
    return err;
#endif
}
