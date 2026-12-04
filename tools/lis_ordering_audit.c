/* Standalone symbolic fill audit for trusted symmetric int32 CSR graph files.
 * METIS 4.x (optional) is only a benchmark dependency, not a LIS dependency.
 * Permutations are new->old; both triangular off-diagonals are counted.
 */
#define _POSIX_C_SOURCE 200809L
#include "lis.h"
#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <inttypes.h>
#include <time.h>
#include "lis_ilut_min_degree.inc"
#ifdef HAVE_METIS4
extern void METIS_NodeND(int *,int *,int *,int *,int *,int *,int *);
#endif
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
/* Count symbolic reach, using the same parent/marker recurrence as LIS.
 * No factor values or fill indices are stored; stop at the specified cap. */
static int count_fill(int n,const int *p,const int *j,const int *perm,uint64_t cap,uint64_t *total,uint64_t *work,int *rows){
 int *inv=malloc((size_t)n*sizeof(int)),*parent=malloc((size_t)n*sizeof(int)),*mark=malloc((size_t)n*sizeof(int));
 int i,k,v,c;uint64_t lower=0;int rc=2;
 *total=0;*work=0;*rows=0;if(!inv||!parent||!mark)goto done;
 for(i=0;i<n;i++){inv[i]=-1;parent[i]=-1;mark[i]=-1;}
 for(i=0;i<n;i++){v=perm[i];if(v<0||v>=n||inv[v]>=0)goto done;inv[v]=i;}
 for(i=0;i<n;i++){
  mark[i]=i;c=perm[i];
  for(k=p[c];k<p[c+1];k++){
   v=inv[j[k]];if(v>=i)continue;
   while(mark[v]!=i){mark[v]=i;++lower;if(lower>cap/2){rc=1;goto done;}if(parent[v]<0)parent[v]=i;v=parent[v];}
  }
  *rows=i+1;
 }
 rc=0;
done:*total=2*lower;free(inv);free(parent);free(mark);return rc;
}
int main(int argc,char **argv){
 int n,nz,i,k,rc=2,rows=0,mode_rc=0;int *p=NULL,*j=NULL,*perm=NULL,*inv=NULL;uint64_t cap,total=0,work;double t,ordering=0,analysis=0;FILE*f=NULL;struct LIS_MATRIX_STRUCT A={0};
 if(argc<4||argc>5||sizeof(LIS_INT)!=4)return 2;
 cap=strtoull(argv[3],NULL,10);if(cap<2||cap>INT64_MAX)return 2;
 f=fopen(argv[1],"rb");if(!f||fread(&n,4,1,f)!=1||fread(&nz,4,1,f)!=1||n<=0||n>=INT32_MAX||nz<0)goto done;
 p=malloc(((size_t)n+1)*4);j=malloc((size_t)(nz?nz:1)*4);perm=malloc((size_t)n*4);inv=malloc((size_t)n*4);
 if(!p||!j||!perm||!inv||fread(p,4,(size_t)n+1,f)!=(size_t)n+1||fread(j,4,nz,f)!=(size_t)nz||p[0]||p[n]!=nz)goto done;fclose(f);f=NULL;
 for(i=0;i<n;i++){if(p[i]<0||p[i+1]<p[i]||p[i+1]>nz)goto done;for(k=p[i];k<p[i+1];k++)if(j[k]<0||j[k]>=n||j[k]==i||(k>p[i]&&j[k-1]>=j[k]))goto done;}
 t=now();
 if(!strcmp(argv[2],"natural")){for(i=0;i<n;i++)perm[i]=i;}
 else if(!strcmp(argv[2],"rcm")){if(argc!=5||(f=fopen(argv[4],"rb"))==NULL||fread(perm,4,n,f)!=(size_t)n)goto done;fclose(f);f=NULL;}
 else if(!strcmp(argv[2],"md")){A.n=n;A.nnz=nz;A.ptr=p;A.index=j;mode_rc=lis_ilut_min_degree(&A,perm,cap);if(mode_rc){printf("ORDER mode=md n=%d input=%d status=ordering_failed rc=%d cap=%" PRIu64 " seconds=%.6f\n",n,nz,mode_rc,cap,now()-t);rc=1;goto done;}}
#ifdef HAVE_METIS4
 else if(!strcmp(argv[2],"nd")){int numflag=0,options[8]={0};METIS_NodeND(&n,p,j,&numflag,options,perm,inv);for(i=0;i<n;i++)if(perm[i]<0||perm[i]>=n||inv[perm[i]]!=i)goto done;}
#endif
 else goto done;
 ordering=now()-t;t=now();rc=count_fill(n,p,j,perm,cap,&total,&work,&rows);analysis=now()-t;
 printf("RESULT mode=%s n=%d graph_offdiag=%d status=%s factor_offdiag=%" PRIu64 " cap=%" PRIu64 " rows=%d ordering_s=%.6f analysis_s=%.6f\n",argv[2],n,nz,rc==0?"exact":rc==1?"over_cap":"error",total,cap,rows,ordering,analysis);
 if(rc==0&&strcmp(argv[2],"rcm")&&argc==5){f=fopen(argv[4],"wb");if(!f||fwrite(perm,4,n,f)!=(size_t)n)rc=2;}
done:if(f)fclose(f);free(p);free(j);free(perm);free(inv);return rc;
}
