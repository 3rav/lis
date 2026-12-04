/* Exact reach validation independent of LIS. Small dense elimination
 * reference plus large natural-grid comparison against the old traversal. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <string.h>
#include <time.h>
typedef int LIS_INT;
static int allocation,fail_at;
static void *br_test_malloc(size_t n)
{
    allocation++;
    if(fail_at==allocation)return NULL;
    return malloc(n);
}
#define malloc br_test_malloc
#include "lis_ilut_bounded_reach.inc"
#undef malloc
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#q);exit(1);}}while(0)
static uint32_t seed=UINT32_C(196613);
static uint32_t rnd(void)
{
    seed^=seed<<13;seed^=seed>>17;seed^=seed<<5;return seed;
}
static int cmp(const void *a,const void *b)
{
    int x=*(const int*)a,y=*(const int*)b;return (x>y)-(x<y);
}
static uint64_t mix(uint64_t h,int v){return (h^(uint32_t)v)*UINT64_C(1099511628211);}
static double now(void){return (double)clock()/CLOCKS_PER_SEC;}

static unsigned long long small(void)
{
    enum {N=96};
    unsigned char *a=calloc(N*N,1),*f=calloc(N*N,1);
    int *idx=malloc(N*N*sizeof(int)),ptr[N+1],parent[N],mark[N],out[N],expected[N];
    unsigned long long checks=0,distribution_checks=0;
    int capacity[N],actual[N],reference[N];
    int n,trial,i,j,k,l,q,z,quota,m,expect;
    int quotas[]={0,1,2,4,9,24,96};
    CK(a&&f&&idx);
    for(n=1;n<=N;n++)for(trial=0;trial<20;trial++){
        lis_bounded_reach_plan plan={0};
        memset(a,0,N*N);
        for(i=0;i<n;i++)for(j=0;j<i;j++)
            if((int)(rnd()%100)<trial*5)a[i*N+j]=a[j*N+i]=1;
        memcpy(f,a,N*N);
        /* Explicit clique fill under natural elimination. */
        for(k=0;k<n;k++)for(i=k+1;i<n;i++)if(f[i*N+k])
            for(j=i+1;j<n;j++)if(f[j*N+k])f[i*N+j]=f[j*N+i]=1;
        z=0;ptr[0]=0;
        for(i=0;i<n;i++){for(j=0;j<n;j++)if(a[i*N+j]||i==j)idx[z++]=j;ptr[i+1]=z;}
        CK(!br_build(n,ptr,idx,parent,mark,&plan));
        for(q=0;q<7;q++){
            quota=quotas[q];
            for(i=0;i<n;i++){mark[i]=-1;plan.stamp[i]=-1;}
            for(i=0;i<n;i++){
                expect=0;l=quota;
                for(j=0;j<i;j++)if(a[i*N+j])expected[expect++]=j;
                for(j=i;j-->0&&l;)if(f[i*N+j]&&!a[i*N+j]){expected[expect++]=j;l--;}
                qsort(expected,(size_t)expect,sizeof(int),cmp);
                m=br_row(&plan,parent,ptr,idx,i,(uint64_t)quota,mark,out);
                CK(m==expect);
                qsort(out,(size_t)m,sizeof(int),cmp);
                CK(!memcmp(out,expected,(size_t)m*sizeof(int)));checks++;
            }
        }
        /* Independent round-robin max-min reference, using explicit
         * clique fill counts. Verify every quota and every retained row. */
        for(i=0;i<n;i++){
            capacity[i]=0;
            for(j=0;j<i;j++)if(f[i*N+j]&&!a[i*N+j])capacity[i]++;
        }
        for(q=0;q<7;q++){
            uint64_t budget=(uint64_t)quotas[q]*(uint64_t)n,left=budget;
            int progress=1;
            memset(reference,0,(size_t)n*sizeof(int));
            while(left&&progress){
                progress=0;
                for(i=0;i<n&&left;i++)if(reference[i]<capacity[i]){
                    reference[i]++;left--;progress=1;
                }
            }
            CK(!br_distribute(n,&plan,parent,ptr,idx,budget,mark,out,actual));
            CK(!memcmp(reference,actual,(size_t)n*sizeof(int)));
            for(i=0;i<n;i++){mark[i]=-1;plan.stamp[i]=-1;}
            for(i=0;i<n;i++){
                expect=0;l=actual[i];
                for(j=0;j<i;j++)if(a[i*N+j])expected[expect++]=j;
                for(j=i;j-->0&&l;)if(f[i*N+j]&&!a[i*N+j]){expected[expect++]=j;l--;}
                CK(!l);
                qsort(expected,(size_t)expect,sizeof(int),cmp);
                m=br_row(&plan,parent,ptr,idx,i,(uint64_t)actual[i],mark,out);
                CK(m==expect);
                qsort(out,(size_t)m,sizeof(int),cmp);
                CK(!memcmp(out,expected,(size_t)m*sizeof(int)));distribution_checks++;
            }
        }
        br_destroy(&plan);
    }
    printf("PASS exact adaptive quotas and retained rows=%llu\n",distribution_checks);
    free(a);free(f);free(idx);return checks;
}
static void grid(int w)
{
    int n=w*w*w,*ptr=malloc(((size_t)n+1)*sizeof(int)),*idx=malloc((size_t)n*7*sizeof(int));
    int *parent=malloc((size_t)n*sizeof(int)),*mark=malloc((size_t)n*sizeof(int));
    int *out=malloc((size_t)n*sizeof(int));
    int i,j,k,m,z=0,q,quota,pass;
    const int quotas[]={0,4,24,128};
    CK(ptr&&idx&&parent&&mark&&out);
    ptr[0]=0;
    for(i=0;i<n;i++){
        if(i>=w*w)idx[z++]=i-w*w;
        if(i/w%w)idx[z++]=i-w;
        if(i%w)idx[z++]=i-1;
        idx[z++]=i;
        if(i%w!=w-1)idx[z++]=i+1;
        if(i/w%w!=w-1)idx[z++]=i+w;
        if(i<n-w*w)idx[z++]=i+w*w;
        ptr[i+1]=z;
    }
    /* Every plan allocation failure must be recoverable and leak-free. */
    for(fail_at=1;fail_at<=9;fail_at++){
        lis_bounded_reach_plan plan={0};allocation=0;
        CK(br_build(n,ptr,idx,parent,mark,&plan)==1);
        br_destroy(&plan);
    }
    fail_at=0;
    for(q=0;q<4;q++){
        uint64_t refhash=0,reffill=0,full=0;
        double baseline=0;
        quota=quotas[q];
        for(pass=0;pass<2;pass++){
            lis_bounded_reach_plan plan={0};
            uint64_t hash=UINT64_C(14695981039346656037),fill=0;
            double start=now(),elapsed;
            if(pass&&quota)CK(!br_build(n,ptr,idx,parent,mark,&plan));
            for(i=0;i<n;i++){mark[i]=-1;if(!pass)parent[i]=-1;}
            for(i=0;i<n;i++){
                if(pass){
                    m=br_row(&plan,parent,ptr,idx,i,(uint64_t)quota,mark,out);CK(m>=0);
                    qsort(out,(size_t)m,sizeof(int),cmp);
                }else{
                    int mandatory=0,skip,t,dst=0;
                    m=0;mark[i]=i;
                    for(k=ptr[i];k<ptr[i+1]&&idx[k]<i;k++){
                        j=idx[k];mandatory++;
                        while(mark[j]!=i){
                            mark[j]=i;out[m++]=j;
                            if(parent[j]<0)parent[j]=i;
                            j=parent[j];
                        }
                    }
                    full+=(uint64_t)m;
                    qsort(out,(size_t)m,sizeof(int),cmp);
                    skip=m-mandatory-quota;k=ptr[i];
                    for(t=0;t<m;t++){
                        if(k<ptr[i+1]&&idx[k]==out[t]){out[dst++]=out[t];k++;}
                        else if(skip>0)skip--;
                        else out[dst++]=out[t];
                    }
                    m=dst;
                }
                fill+=(uint64_t)m;hash=mix(hash,m);
                for(k=0;k<m;k++)hash=mix(hash,out[k]);
            }
            elapsed=now()-start;
            if(!pass){refhash=hash;reffill=fill;baseline=elapsed;}
            else {
                CK(hash==refhash&&fill==reffill);
                printf("REACH_BENCH w=%d quota=%d fill=%" PRIu64 " full_visits=%" PRIu64
                    " segments=%" PRIu64 " heap_pops=%" PRIu64 " reference_s=%.9g fast_s=%.9g hash=%016" PRIx64 "\n",
                    w,quota,2*fill,full,plan.segments,plan.pops,baseline,elapsed,hash);
            }
            br_destroy(&plan);
        }
    }
    free(ptr);free(idx);free(parent);free(mark);free(out);
}
int main(int argc,char **argv)
{
    unsigned long long checks=small();
    printf("PASS exact reach against explicit clique fill rows=%llu\n",checks);
    grid(argc>1?atoi(argv[1]):20);
    puts("PASS exact reach grid hashes and nine allocation failures");
    return 0;
}
