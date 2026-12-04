/* Research-only exact quota-limited elimination reach.
 * Caller supplies validated sorted symmetric CSR and an n-entry
 * parent array. LIS_INT is supplied by the including translation unit.
 * Parent indices strictly increase. Heavy chains are stored root first
 * so each chain is strictly decreasing in original elimination index. */
#ifndef LIS_ILUT_BOUNDED_REACH_INC
#define LIS_ILUT_BOUNDED_REACH_INC
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef struct {
    LIS_INT *head,*pos,*node,*stamp,*end,*next,*heap;
    uint64_t segments,pops;
} lis_bounded_reach_plan;

static void br_destroy(lis_bounded_reach_plan *p)
{
    free(p->head);free(p->pos);free(p->node);free(p->stamp);
    free(p->end);free(p->next);free(p->heap);
    memset(p,0,sizeof(*p));
}

/* Standard ancestor-compressed symmetric elimination tree, followed by
 * a nonrecursive heavy-light decomposition. All temporary storage O(n).
 * Return 0 on success; optional allocation failure permits old reach. */
static int br_build(LIS_INT n,const LIS_INT *ptr,const LIS_INT *idx,
    LIS_INT *parent,LIS_INT *anc,lis_bounded_reach_plan *p)
{
    LIS_INT i,j,k,next,h,z=0,*size=NULL,*heavy=NULL;
    size_t bytes;
    if(n<=0||(size_t)n>SIZE_MAX/sizeof(LIS_INT))return 1;
    bytes=(size_t)n*sizeof(LIS_INT);
    p->head=malloc(bytes);p->pos=malloc(bytes);p->node=malloc(bytes);
    p->stamp=malloc(bytes);p->end=malloc(bytes);p->next=malloc(bytes);p->heap=malloc(bytes);
    size=malloc(bytes);heavy=malloc(bytes);
    if(!p->head||!p->pos||!p->node||!p->stamp||!p->end||!p->next||!p->heap||!size||!heavy)goto fail;
    for(i=0;i<n;i++){parent[i]=-1;anc[i]=-1;size[i]=1;heavy[i]=-1;p->stamp[i]=-1;}
    for(i=0;i<n;i++)for(k=ptr[i];k<ptr[i+1]&&idx[k]<i;k++){
        j=idx[k];
        while(j>=0&&j<i){
            next=anc[j];anc[j]=i;
            if(next<0)parent[j]=i;
            j=next;
        }
    }
    for(i=0;i<n;i++)if(parent[i]>=0){
        j=parent[i];size[j]+=size[i];
        if(heavy[j]<0||size[i]>size[heavy[j]])heavy[j]=i;
    }
    for(i=n;i-->0;)if(parent[i]<0||heavy[parent[i]]!=i){
        h=i;
        for(j=h;j>=0;j=heavy[j]){
            p->head[j]=h;p->pos[j]=z;p->node[z++]=j;
        }
    }
    if(z!=n)goto fail;
    free(size);free(heavy);return 0;
fail:
    free(size);free(heavy);br_destroy(p);return 1;
}

static int br_larger(const lis_bounded_reach_plan *p,LIS_INT a,LIS_INT b)
{
    return p->node[p->next[a]]>p->node[p->next[b]];
}
static void br_down(lis_bounded_reach_plan *p,LIS_INT i,LIS_INT n)
{
    LIS_INT h=p->heap[i];
    while(i<n/2){
        LIS_INT c=2*i+1;
        if(c+1<n&&br_larger(p,p->heap[c+1],p->heap[c]))c++;
        if(!br_larger(p,p->heap[c],h))break;
        p->heap[i]=p->heap[c];i=c;
    }
    p->heap[i]=h;
}

/* Return mandatory lower entries plus exactly the highest-index optional
 * reach entries, at most quota. Each path from an input lower neighbor
 * to row i splits into O(log n) heavy-chain intervals. Intervals in a
 * chain share their start (head, or just below i); merge by largest end.
 * Heap enumerates the merged intervals in decreasing index order and
 * stops immediately at quota. No optional entry below that cutoff is
 * visited. Caller sorts the retained row before allocating factors.
 * Return -1 on impossible internal path (not an allocation failure). */
static LIS_INT br_row_impl(lis_bounded_reach_plan *p,const LIS_INT *parent,
    const LIS_INT *ptr,const LIS_INT *idx,LIS_INT i,uint64_t quota,
    LIS_INT *mark,LIS_INT *out,int count_only)
{
    LIS_INT k,j,h,b,e,m=0,mandatory,nheap=0;
    for(k=ptr[i];k<ptr[i+1]&&idx[k]<i;k++){
        j=idx[k];out[m++]=j;mark[j]=i;
    }
    if(!quota||!m)return m;
    mandatory=m;
    for(k=0;k<mandatory;k++){
        j=out[k];
        while(j!=i){
            if(j<0||j>=i)return -1;
            h=p->head[j];b=h==p->head[i]?p->pos[i]+1:p->pos[h];e=p->pos[j];
            if(b>e)return -1;
            if(p->stamp[h]==i){
                if(e>p->end[h])p->end[h]=e;
                break; /* Higher chain intervals already represented. */
            }
            p->stamp[h]=i;p->next[h]=b;p->end[h]=e;
            p->heap[nheap++]=h;p->segments++;
            if(h==p->head[i])break;
            j=parent[h];
        }
    }
    if(count_only){
        m=0;
        for(k=0;k<nheap;k++){
            h=p->heap[k];m+=p->end[h]-p->next[h]+1;
        }
        return m;
    }
    for(k=nheap/2;k>0;k--)br_down(p,k-1,nheap);
    while(nheap&&quota){
        h=p->heap[0];j=p->node[p->next[h]++];p->pops++;
        if(mark[j]!=i){out[m++]=j;quota--;}
        if(p->next[h]>p->end[h])p->heap[0]=p->heap[--nheap];
        if(nheap)br_down(p,0,nheap);
    }
    return m;
}
static LIS_INT br_row(lis_bounded_reach_plan *p,const LIS_INT *parent,
    const LIS_INT *ptr,const LIS_INT *idx,LIS_INT i,uint64_t quota,
    LIS_INT *mark,LIS_INT *out)
{
    return br_row_impl(p,parent,ptr,idx,i,quota,mark,out,0);
}

#ifdef LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_FILL
/* Exact max-min fair allocation over the available optional entries.
 * Counts use disjoint merged chain lengths, not full enumeration.
 * In-place capacity -> quota conversion. Ties use elimination index.
 * Return -1 for an inconsistent path, 0 otherwise. No allocations. */
static int br_distribute(LIS_INT n,lis_bounded_reach_plan *p,
    const LIS_INT *parent,const LIS_INT *ptr,const LIS_INT *idx,
    uint64_t extra,LIS_INT *mark,LIS_INT *out,LIS_INT *quota)
{
    LIS_INT i,k,mandatory,m,lo=0,hi=0,mid;
    uint64_t total=0,target,sum,left;
    if(!extra){
        for(i=0;i<n;i++)quota[i]=0;
        return 0;
    }
    for(i=0;i<n;i++){mark[i]=-1;p->stamp[i]=-1;}
    for(i=0;i<n;i++){
        mandatory=0;
        for(k=ptr[i];k<ptr[i+1]&&idx[k]<i;k++)mandatory++;
        m=br_row_impl(p,parent,ptr,idx,i,1,mark,out,1);
        if(m<mandatory||m>i)return -1;
        quota[i]=m-mandatory;
        total+=(uint64_t)quota[i];
        if(quota[i]>hi)hi=quota[i];
    }
    target=extra<total?extra:total;
    while(lo<hi){
        mid=lo+(hi-lo)/2+1;
        sum=0;
        for(i=0;i<n;i++)sum+=(uint64_t)(quota[i]<mid?quota[i]:mid);
        if(sum<=target)lo=mid;else hi=mid-1;
    }
    sum=0;
    for(i=0;i<n;i++)sum+=(uint64_t)(quota[i]<lo?quota[i]:lo);
    left=target-sum;
    for(i=0;i<n;i++){
        if(quota[i]>lo){
            quota[i]=lo;
            if(left){quota[i]++;left--;}
        }
        mark[i]=-1;p->stamp[i]=-1;
    }
    return left?-1:0;
}
#endif
#endif
