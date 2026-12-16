#include "fea_signed_normal.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static int cmp(const void *a,const void *b)
{
    int x=*(const int *)a,y=*(const int *)b;
    return (x>y)-(x<y);
}
static int find(const fsr_csr *s,int i,int j)
{
    int lo=s->p[i],hi=s->p[i+1];
    while(lo<hi){int m=lo+(hi-lo)/2;if(s->j[m]<j)lo=m+1;else hi=m;}
    return lo<s->p[i+1]&&s->j[lo]==j?lo:-1;
}
int fsn_build(const fsr_csr *s,fsr_csr *h)
{
    fsr_csr t={0};int *mark=NULL,*ids=NULL;double *acc=NULL;
    uint64_t work=0,cap;int n,rc=1;
    if(!s||!h||s==h||h->p||h->j||h->a||s->n<1||s->n>250000||
       s->nnz<1||s->nnz>6000000||!s->p||!s->j||!s->a||s->p[0]||s->p[s->n]!=s->nnz)return 1;
    n=s->n;cap=8*(uint64_t)s->nnz;if(cap>6000000)cap=6000000;
    for(int i=0;i<n;i++){
        if(s->p[i]<0||s->p[i+1]<=s->p[i]||s->p[i+1]>s->nnz)return 1;
        int last=-1;uint64_t d=(uint64_t)(s->p[i+1]-s->p[i]);
        work+=d*d;
        if(work>64*(uint64_t)s->nnz||work>UINT64_C(100000000))return 1;
        for(int k=s->p[i];k<s->p[i+1];k++){
            if(s->j[k]<=last||s->j[k]>=n||!isfinite(s->a[k]))return 1;
            last=s->j[k];
        }
    }
    /* Require symmetric storage, even for explicit zero entries. */
    for(int i=0;i<n;i++)for(int k=s->p[i];k<s->p[i+1];k++){
        int j=find(s,s->j[k],i);if(j<0||s->a[j]!=s->a[k])return 1;
    }
    t.n=n;t.p=malloc(((size_t)n+1)*sizeof *t.p);
    mark=malloc((size_t)n*sizeof *mark);ids=malloc((size_t)n*sizeof *ids);
    acc=malloc((size_t)n*sizeof *acc);
    if(!t.p||!mark||!ids||!acc){rc=2;goto done;}
    /* Two passes: count first, then allocate exactly the bounded payload. */
    for(int pass=0;pass<2;pass++){
        int z=0;for(int i=0;i<n;i++)mark[i]=-1;
        for(int i=0;i<n;i++){
            int m=0;
            if(pass==0)t.p[i]=z;
            for(int k=s->p[i];k<s->p[i+1];k++){
                int row=s->j[k];double a=s->a[k];
                for(int l=s->p[row];l<s->p[row+1];l++){
                    int j=s->j[l];double b=s->a[l],v=a*b;
                    if(!isfinite(v)||(a!=0&&b!=0&&v==0))goto done;
                    if(mark[j]!=i){mark[j]=i;ids[m++]=j;acc[j]=0;}
                    acc[j]+=v;if(!isfinite(acc[j]))goto done;
                }
            }
            if(mark[i]!=i||!(acc[i]>0))goto done;
            double diag=acc[i],reg=1e-5*diag;
            acc[i]+=reg;if(!isfinite(acc[i])||!(acc[i]>diag))goto done;
            if(pass==1)qsort(ids,(size_t)m,sizeof *ids,cmp);
            for(int k=0;k<m;k++){
                int j=ids[k];if(acc[j]==0)continue;
                if((uint64_t)z>=cap)goto done;
                if(pass==1){if(z>=t.nnz)goto done;t.j[z]=j;t.a[z]=acc[j];}
                z++;
            }
            if(pass==1&&z!=t.p[i+1])goto done;
        }
        if(pass==0){
            t.p[n]=z;t.nnz=z;
            t.j=malloc((size_t)z*sizeof *t.j);t.a=malloc((size_t)z*sizeof *t.a);
            if(!t.j||!t.a){rc=2;goto done;}
        }
    }
    for(int i=0;i<n;i++)for(int k=t.p[i];k<t.p[i+1];k++){
        int j=find(&t,t.j[k],i);if(j<0||t.a[j]!=t.a[k])goto done;
    }
    *h=t;memset(&t,0,sizeof t);rc=0;
done:
    fsr_csr_free(&t);free(mark);free(ids);free(acc);return rc;
}
