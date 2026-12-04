/* Standalone symbolic fill audit for trusted symmetric int32 CSR graph files.
 * Optional METIS 4.x or 5.x is a benchmark dependency only.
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
#include <errno.h>
#include "lis_ilut_min_degree.inc"
#include "lis_ilut_nested_dissection.inc"
#include "lis_ilut_order_select.inc"
#if defined(HAVE_METIS4) && defined(HAVE_METIS5)
#error Select exactly one METIS ABI
#endif
#ifdef HAVE_METIS5
#include <metis.h>
#if IDXTYPEWIDTH != 32
#error The audit requires int32 METIS indices
#endif
#elif defined(HAVE_METIS4)
extern void METIS_NodeND(int *,int *,int *,int *,int *,int *,int *);
#endif
/* Validate symmetry before symbolic reach (not merely row syntax). */
static int symmetric(int n,const int *p,const int *j){
 int i,k,v,l,r,m;
 for(i=0;i<n;i++)for(k=p[i];k<p[i+1];k++){
  v=j[k];l=p[v];r=p[v+1];
  while(l<r){m=l+(r-l)/2;if(j[m]<i)l=m+1;else r=m;}
  if(l==p[v+1]||j[l]!=i)return 0;
 }
 return 1;
}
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
 char *end=NULL;int n,nz,i,k,rc=2,rows=0,mode_rc=0,groups=0;int *p=NULL,*j=NULL,*perm=NULL,*inv=NULL;uint64_t cap,total=0,work;double t,ordering=0,analysis=0;FILE*f=NULL;struct LIS_MATRIX_STRUCT A={0};
 (void)lis_ilut_md_permute;
 if(argc<4||argc>5||sizeof(LIS_INT)!=4||sizeof(int)!=4)return 2;
 errno=0;cap=strtoull(argv[3],&end,10);if(errno||end==argv[3]||*end||cap<2||cap>INT64_MAX)return 2;
 f=fopen(argv[1],"rb");if(!f||fread(&n,4,1,f)!=1||fread(&nz,4,1,f)!=1||n<=0||n>=INT32_MAX||nz<0)goto done;
 p=malloc(((size_t)n+1)*4);j=malloc((size_t)(nz?nz:1)*4);perm=malloc((size_t)n*4);inv=malloc((size_t)n*4);
 if(!p||!j||!perm||!inv||fread(p,4,(size_t)n+1,f)!=(size_t)n+1||fread(j,4,nz,f)!=(size_t)nz||p[0]||p[n]!=nz)goto done;fclose(f);f=NULL;
 for(i=0;i<n;i++){if(p[i]<0||p[i+1]<p[i]||p[i+1]>nz)goto done;for(k=p[i];k<p[i+1];k++)if(j[k]<0||j[k]>=n||j[k]==i||(k>p[i]&&j[k-1]>=j[k]))goto done;}
 if(!symmetric(n,p,j)){fprintf(stderr,"Graph must be structurally symmetric\n");goto done;}
 A.n=n;A.nnz=nz;A.ptr=p;A.index=j;
 t=now();
 if(!strcmp(argv[2],"natural")){for(i=0;i<n;i++)perm[i]=i;}
 else if(!strcmp(argv[2],"rcm")){if(argc!=5||(f=fopen(argv[4],"rb"))==NULL||fread(perm,4,n,f)!=(size_t)n)goto done;fclose(f);f=NULL;}
 else if(!strcmp(argv[2],"md")){A.n=n;A.nnz=nz;A.ptr=p;A.index=j;mode_rc=lis_ilut_min_degree(&A,perm,cap);if(mode_rc){printf("ORDER mode=md n=%d input=%d status=ordering_failed rc=%d cap=%" PRIu64 " seconds=%.6f\n",n,nz,mode_rc,cap,now()-t);rc=1;goto done;}}
 else if(!strcmp(argv[2],"native")){
  mode_rc=native_nd_compressed(n,nz,p,j,perm,NULL,&groups);
  if(mode_rc){printf("ORDER mode=native n=%d input=%d status=ordering_failed rc=%d cap=%" PRIu64 " seconds=%.6f\n",n,nz,mode_rc,cap,now()-t);rc=mode_rc==1?1:2;goto done;}
 }
 else if(!strcmp(argv[2],"guarded")){
  mode_rc=lis_ilut_nd_select(&A,perm,cap);
  if(mode_rc){printf("ORDER mode=guarded n=%d input=%d status=ordering_failed rc=%d cap=%" PRIu64 " seconds=%.6f\n",n,nz,mode_rc,cap,now()-t);rc=mode_rc==LIS_OUT_OF_MEMORY?1:2;goto done;}
 }
#if defined(HAVE_METIS4) || defined(HAVE_METIS5)
 else if(!strcmp(argv[2],"nd")){
  if(!nz){for(i=0;i<n;i++)perm[i]=inv[i]=i;}
  else {
#ifdef HAVE_METIS5
   idx_t nv=n,options[METIS_NOPTIONS];
   if(METIS_SetDefaultOptions(options)!=METIS_OK)goto done;
   options[METIS_OPTION_NUMBERING]=0;options[METIS_OPTION_SEED]=42;
   if(METIS_NodeND(&nv,p,j,NULL,options,perm,inv)!=METIS_OK)goto done;
#else
   int numflag=0,options[8]={0};METIS_NodeND(&n,p,j,&numflag,options,perm,inv);
#endif
  }
  for(i=0;i<n;i++)if(perm[i]<0||perm[i]>=n||inv[perm[i]]!=i)goto done;
 }
#endif
 else goto done;
 ordering=now()-t;t=now();rc=count_fill(n,p,j,perm,cap,&total,&work,&rows);analysis=now()-t;
 printf("RESULT mode=%s n=%d graph_offdiag=%d status=%s factor_offdiag=%" PRIu64 " cap=%" PRIu64 " rows=%d ordering_s=%.6f analysis_s=%.6f\n",argv[2],n,nz,rc==0?"exact":rc==1?"over_cap":"error",total,cap,rows,ordering,analysis);
 if(rc==0||rc==1)printf("PAYLOAD mode=%s kind=%s factor_gib=%.9f\n",argv[2],rc==0?"exact":"lower_bound",12.0*(double)total/1073741824.0);
 if(rc==0&&strcmp(argv[2],"rcm")&&argc==5){f=fopen(argv[4],"wb");if(!f||fwrite(perm,4,n,f)!=(size_t)n)rc=2;}
done:if(f)fclose(f);free(p);free(j);free(perm);free(inv);return rc;
}
