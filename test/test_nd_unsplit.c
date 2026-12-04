/* Unbalanced graphs must not eliminate high-degree hubs first. */
#define ND_VERIFY_SPLITS 1
#include "lis_ilut_nested_dissection.inc"
#include <stdio.h>
#include <inttypes.h>
static int test(int n,int hubs,int reverse)
{
    int i,j,nz=0,rc=1,groups;
    int *p=malloc(((size_t)n+1)*sizeof(*p));
    int *a=malloc((size_t)2*hubs*(n-hubs)*sizeof(*a));
    int *perm=malloc((size_t)n*sizeof(*perm));
    uint64_t count=0,expected=(uint64_t)2*hubs*(n-hubs)+(uint64_t)hubs*(hubs-1);
    nd_ctx stats;
    if(!p||!a||!perm)goto done;
    for(i=0;i<n;i++){
        int hub=reverse?i>=n-hubs:i<hubs;
        p[i]=nz;
        for(j=0;j<n;j++)if(hub!=(reverse?j>=n-hubs:j<hubs))a[nz++]=j;
    }
    p[n]=nz;
    if(native_nd_compressed(n,nz,p,a,perm,&stats,&groups))goto done;
    if(native_nd_count(n,p,a,perm,UINT64_MAX,&count))goto done;
    printf("%s n=%d hubs=%d reverse=%d unsplit=%" PRIu64 " count=%" PRIu64 " expected=%" PRIu64 "\n",count==expected?"PASS":"FAIL",n,hubs,reverse,stats.unsplit,count,expected);
    rc=count!=expected;
done:
    free(p);free(a);free(perm);return rc;
}
int main(void)
{
    int rc=0;
    rc|=test(192,1,0);rc|=test(192,1,1);
    rc|=test(192,2,0);rc|=test(192,2,1);
    rc|=test(4096,1,0);rc|=test(4096,4,0);
    return rc;
}
