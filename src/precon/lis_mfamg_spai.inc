#ifndef LIS_MFAMG_SPAI_PRIVATE_H
#define LIS_MFAMG_SPAI_PRIVATE_H
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#ifndef SPAI101_MALLOC
#define SPAI101_MALLOC malloc
#define SPAI101_CALLOC calloc
#define SPAI101_FREE free
#endif
#define K95 16
/* Strict local CSR and bounded additional memory. 64 MiB conservative
 * payload ceiling for setup + optional five-vector correction workspace. */
static int spai101_valid(const int n,const int nnz,const int *p,const int *j,const double *a,int cap){
 if(n<=0||nnz<=0||cap<1||cap>K95||n>INT_MAX/cap||!p||!j||!a)return 0;
 uint64_t bytes=UINT64_C(24)*(uint64_t)nnz+(UINT64_C(128)+UINT64_C(48)*cap)*(uint64_t)n+256;
 if(bytes>UINT64_C(64)*1024*1024||p[0]!=0||p[n]!=nnz)return 0;
 for(int i=0;i<n;i++){if(p[i]<0||p[i+1]<p[i]||p[i+1]>nnz)return 0;int last=-1;for(int z=p[i];z<p[i+1];z++){if(j[z]<=last||j[z]>=n||!isfinite(a[z]))return 0;last=j[z];}}
 return 1;
}
typedef struct {int n,nnz,*p,*j;double *a;} Spai95;
static void free95(Spai95 *m){SPAI101_FREE(m->p);SPAI101_FREE(m->j);SPAI101_FREE(m->a);memset(m,0,sizeof *m);}
/* CSR transpose, requires valid strictly sorted rows. */
static int trans95(const Spai95 *m,Spai95 *t){if(!m||!t||m==t||m->n<=0||m->nnz<=0||!m->p||!m->j||!m->a||m->p[0]!=0||m->p[m->n]!=m->nnz)return 1;int n=m->n,k=m->nnz;for(int i=0;i<n;i++)if(m->p[i]<0||m->p[i+1]<m->p[i]||m->p[i+1]>k)return 1;t->n=n;t->nnz=k;t->p=SPAI101_CALLOC((size_t)n+1,sizeof(int));t->j=SPAI101_MALLOC((size_t)k*sizeof(int));t->a=SPAI101_MALLOC((size_t)k*sizeof(double));int *next=SPAI101_MALLOC((size_t)n*sizeof(int));if(!t->p||!t->j||!t->a||!next){SPAI101_FREE(next);free95(t);return 1;}for(int i=0;i<n;i++){int prev=-1;for(int z=m->p[i];z<m->p[i+1];z++){int j=m->j[z];if(j<=prev||j>=n||!isfinite(m->a[z])){SPAI101_FREE(next);free95(t);return 1;}prev=j;t->p[j+1]++;}}for(int i=0;i<n;i++){t->p[i+1]+=t->p[i];next[i]=t->p[i];}for(int i=0;i<n;i++)for(int z=m->p[i];z<m->p[i+1];z++){int p=next[m->j[z]]++;t->j[p]=i;t->a[p]=m->a[z];}SPAI101_FREE(next);return 0;}
static double dot95(const Spai95 *t,const double *norm,int i,int j){int a=t->p[i],b=t->p[j],ae=t->p[i+1],be=t->p[j+1];double s=0;while(a<ae&&b<be){int x=t->j[a],y=t->j[b];if(x==y){s+=(t->a[a]/norm[i])*(t->a[b]/norm[j]);a++;b++;}else if(x<y)a++;else b++;}return s;}
/* Cholesky of normalized local Gram + ridge; explicit unregularized squared residual. */
static int fit95(int k,double G[K95][K95],const double *h,double *c,double *def){double L[K95][K95]={{0}},z[K95];for(int i=0;i<k;i++){for(int j=0;j<=i;j++){double q=G[i][j];for(int l=0;l<j;l++)q-=L[i][l]*L[j][l];if(i==j){q+=1e-10;if(!(q>0)||!isfinite(q))return 1;L[i][j]=sqrt(q);}else L[i][j]=q/L[j][j];}double q=h[i];for(int j=0;j<i;j++)q-=L[i][j]*z[j];z[i]=q/L[i][i];}double cn=0;for(int i=k-1;i>=0;i--){double q=z[i];for(int j=i+1;j<k;j++)q-=L[j][i]*c[j];c[i]=q/L[i][i];cn+=c[i]*c[i];}if(!isfinite(cn)||cn>1e8)return 1;long double e=1;for(int i=0;i<k;i++){e-=2*(long double)c[i]*h[i];for(int j=0;j<k;j++)e+=(long double)c[i]*G[i][j]*c[j];}if(!isfinite((double)e)||e< -1e-6||e>1+1e-9)return 1;*def=fmax(0,(double)e);return 0;}
/* Fit columns of M to S M ~= I. Candidate support: strongest normalized coefficients in row i, plus i. Prefix 1,4,8,16; retain smallest prefix with <=.01 additional squared-defect improvement if adaptive. */
static int build95(const Spai95 *s,int cap,int adaptive,Spai95 *m,double *mean,double *worst,int *used){if(!s||!m||!mean||!worst||!used||m->p||m->j||m->a||!spai101_valid(s->n,s->nnz,s->p,s->j,s->a,cap))return 1;int n=s->n;Spai95 t={0},cols={0};double *norm=SPAI101_CALLOC(n,sizeof(double));int *count=SPAI101_CALLOC(n,sizeof(int));int *idx=SPAI101_MALLOC((size_t)n*cap*sizeof(int));double *val=SPAI101_MALLOC((size_t)n*cap*sizeof(double));if(!norm||!count||!idx||!val||cap<1||cap>K95||n>INT_MAX/cap||trans95(s,&t))goto fail;
 for(int j=0;j<n;j++){double v=0;for(int z=t.p[j];z<t.p[j+1];z++)v=hypot(v,t.a[z]);norm[j]=v;}
 double sum=0,mx=0;int nz=0,empty=0;
 for(int i=0;i<n;i++){int js[K95],k=0;double score[K95],h[K95],G[K95][K95],c[K95],best[K95]={0},bd=1;int bk=0;
  if(norm[i]>1e-150&&isfinite(norm[i])){js[k]=i;score[k]=INFINITY;k++;}
  for(int z=s->p[i];z<s->p[i+1];z++){int j=s->j[z];if(j==i||!(norm[j]>1e-150)||!isfinite(norm[j]))continue;double a=fabs(s->a[z])/norm[j];if(a<=0)continue;int q=k;while(q>0&&(a>score[q-1]||(a==score[q-1]&&j<js[q-1])))q--;if(q>=cap)continue;int end=k<cap?k:cap-1;for(int l=end;l>q;l--){js[l]=js[l-1];score[l]=score[l-1];}js[q]=j;score[q]=a;if(k<cap)k++;}
  for(int a=0;a<k;a++){int j=js[a];h[a]=0;for(int z=s->p[i];z<s->p[i+1];z++)if(s->j[z]==j){h[a]=s->a[z]/norm[j];break;}for(int b=0;b<=a;b++)G[a][b]=G[b][a]=dot95(&t,norm,j,js[b]);}
  for(int a=1;a<=k;a++){if(a!=1&&a!=4&&a!=8&&a!=k)continue;double e;if(fit95(a,G,h,c,&e))continue;if(e<bd-1e-14){if(adaptive&&bk>=4&&bd-e<.01)break;bd=e;bk=a;memcpy(best,c,(size_t)a*sizeof(double));}if(adaptive&&bd<.01)break;}
  for(int a=0;a<bk;a++){idx[(size_t)i*cap+a]=js[a];val[(size_t)i*cap+a]=best[a]/norm[js[a]];}count[i]=bk;nz+=bk;empty+=bk==0;sum+=bd;mx=fmax(mx,bd);
 }
 cols.n=n;cols.nnz=nz;cols.p=SPAI101_MALLOC(((size_t)n+1)*sizeof(int));cols.j=SPAI101_MALLOC((size_t)nz*sizeof(int));cols.a=SPAI101_MALLOC((size_t)nz*sizeof(double));if(!cols.p||!cols.j||!cols.a||!nz)goto fail;int z=0;for(int i=0;i<n;i++){cols.p[i]=z;int k=count[i];int *j=idx+(size_t)i*cap;double *a=val+(size_t)i*cap;for(int l=1;l<k;l++){int jj=j[l],p=l;double aa=a[l];while(p&&j[p-1]>jj){j[p]=j[p-1];a[p]=a[p-1];p--;}j[p]=jj;a[p]=aa;}for(int l=0;l<k;l++){cols.j[z]=j[l];cols.a[z++]=a[l];}}cols.p[n]=z;if(trans95(&cols,m))goto fail;*mean=sum/n;*worst=mx;*used=n-empty;free95(&t);free95(&cols);SPAI101_FREE(norm);SPAI101_FREE(count);SPAI101_FREE(idx);SPAI101_FREE(val);return 0;
 fail:free95(&t);free95(&cols);SPAI101_FREE(norm);SPAI101_FREE(count);SPAI101_FREE(idx);SPAI101_FREE(val);return 1;}
static void apply95(const Spai95*m,const double*r,double*d){
 for(int i=0;i<m->n;i++){double q=0;for(int z=m->p[i];z<m->p[i+1];z++)q+=m->a[z]*r[m->j[z]];d[i]=q;}}
/* Build transaction: output stays empty on all failure paths, including
 * a rejected quality score and failure to allocate the apply workspace. */
static int spai101_setup(const Spai95 *a,Spai95 *m,double **work,double *mean){
 double worst=1;int used=0;*mean=1;*work=NULL;
 if(build95(a,8,0,m,mean,&worst,&used))return 0;
 if(isfinite(*mean)&&*mean>=0&&*mean<=.25)
    *work=SPAI101_MALLOC((size_t)5*a->n*sizeof(double));
 if(!*work){free95(m);return 0;}
 return 1;
}
/* Transactional MR correction to an existing terminal approximation x.
 * Only commit if recomputed residual is smaller. Scratch is 5*n doubles.
 * Return 1 accepted, 0 unchanged. Nonlinear: use flexible outer solver. */
static int spai101_correct(const Spai95 *a,const Spai95 *m,const double *b,double *x,double *work){
 int n=a->n;double *r=work,*d=r+n,*h=d+n,*trial=h+n,*ax=trial+n;
 apply95(a,x,ax);long double old=0,num=0,den=0,after=0;
 for(int i=0;i<n;i++){r[i]=b[i]-ax[i];if(!isfinite(r[i]))return 0;old+=(long double)r[i]*r[i];}
 if(!(old>0)||!isfinite(old))return 0;
 apply95(m,r,d);apply95(a,d,h);
 for(int i=0;i<n;i++){if(!isfinite(d[i])||!isfinite(h[i]))return 0;num+=(long double)r[i]*h[i];den+=(long double)h[i]*h[i];}
 if(!(den>0)||!isfinite(num)||!isfinite(den))return 0;
 double alpha=(double)(num/den);if(!isfinite(alpha))return 0;
 for(int i=0;i<n;i++){trial[i]=x[i]+alpha*d[i];if(!isfinite(trial[i]))return 0;}
 apply95(a,trial,ax);for(int i=0;i<n;i++){double v=b[i]-ax[i];if(!isfinite(v))return 0;after+=(long double)v*v;}
 if(!isfinite(after)||!(after<old*(1-1e-4L)))return 0;
 memcpy(x,trial,(size_t)n*sizeof(double));return 1;
}
#endif
