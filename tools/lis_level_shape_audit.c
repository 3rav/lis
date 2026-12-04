/* Standalone dependency-level audit of trusted canonical CSR graphs.
 * Permutation is new->old; no filled factor arrays are allocated.
 * The row-level recurrence is the same as fixed-pattern LU scheduling.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <string.h>

int main(int argc,char **argv){
 int n,nz,i,k,v,c,l,lo,hi,mid,levels=0,rc=2,maxwidth=0;
 int *p=NULL,*j=NULL,*perm=NULL,*inv=NULL,*parent=NULL,*mark=NULL,*level=NULL,*width=NULL;
 uint64_t lower=0,wide2=0,wide4=0;
 FILE *f=NULL;
 if(argc!=3||sizeof(int)!=4)return 2;
 f=fopen(argv[1],"rb");if(!f||fread(&n,4,1,f)!=1||fread(&nz,4,1,f)!=1||n<=0||n>=INT32_MAX||nz<0)goto done;
 p=malloc(((size_t)n+1)*4);j=malloc((size_t)(nz?nz:1)*4);perm=malloc((size_t)n*4);inv=malloc((size_t)n*4);
 parent=malloc((size_t)n*4);mark=malloc((size_t)n*4);level=malloc((size_t)n*4);width=calloc((size_t)n,4);
 if(!p||!j||!perm||!inv||!parent||!mark||!level||!width||fread(p,4,(size_t)n+1,f)!=(size_t)n+1||fread(j,4,nz,f)!=(size_t)nz||p[0]||p[n]!=nz)goto done;
 fclose(f);f=NULL;
 for(i=0;i<n;i++){
  if(p[i]<0||p[i+1]<p[i]||p[i+1]>nz)goto done;
  for(k=p[i];k<p[i+1];k++)if(j[k]<0||j[k]>=n||j[k]==i||(k>p[i]&&j[k-1]>=j[k]))goto done;
 }
 for(i=0;i<n;i++)for(k=p[i];k<p[i+1];k++){
  v=j[k];lo=p[v];hi=p[v+1];while(lo<hi){mid=lo+(hi-lo)/2;if(j[mid]<i)lo=mid+1;else hi=mid;}
  if(lo==p[v+1]||j[lo]!=i)goto done;
 }
 f=fopen(argv[2],"rb");if(!f||fread(perm,4,n,f)!=(size_t)n||fgetc(f)!=EOF)goto done;
 fclose(f);f=NULL;
 for(i=0;i<n;i++){inv[i]=-1;parent[i]=-1;mark[i]=-1;}
 for(i=0;i<n;i++){v=perm[i];if(v<0||v>=n||inv[v]>=0)goto done;inv[v]=i;}
 for(i=0;i<n;i++){
  mark[i]=i;c=perm[i];l=0;
  for(k=p[c];k<p[c+1];k++){
   v=inv[j[k]];if(v>=i)continue;
   while(mark[v]!=i){mark[v]=i;lower++;if(level[v]+1>l)l=level[v]+1;if(parent[v]<0)parent[v]=i;v=parent[v];}
  }
  level[i]=l;if(l+1>levels)levels=l+1;width[l]++;
 }
 for(i=0;i<levels;i++){
  if(width[i]>maxwidth)maxwidth=width[i];
  if(width[i]>=4)wide2+=(uint64_t)width[i];
  if(width[i]>=8)wide4+=(uint64_t)width[i];
 }
 printf("LEVELS n=%d factor_offdiag=%" PRIu64 " levels=%d max_width=%d rows_width_ge4=%" PRIu64 " rows_width_ge8=%" PRIu64 "\n",n,2*lower,levels,maxwidth,wide2,wide4);
 rc=0;
done:
 if(f)fclose(f);
 free(p);free(j);free(perm);free(inv);free(parent);free(mark);free(level);free(width);
 return rc;
}
