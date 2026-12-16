#include "fea_pair_enrich.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
static int valid(const fsr_csr *A)
{
    if(!A||A->n<1||A->n>250000||A->nnz<1||A->nnz>6000000||
       !A->p||!A->j||!A->a||A->p[0]||A->p[A->n]!=A->nnz)return 0;
    for(int i=0;i<A->n;i++){
        if(A->p[i]<0||A->p[i+1]<A->p[i]||A->p[i+1]>A->nnz)return 0;
        int last=-1;for(int k=A->p[i];k<A->p[i+1];k++){
            if(A->j[k]<=last||A->j[k]>=A->n||!isfinite(A->a[k]))return 0;
            last=A->j[k];
        }
    }
    return 1;
}
static long double norm(int n,const double *v)
{
    long double s=0;for(int i=0;i<n;i++)s=hypotl(s,v[i]);return s;
}
static long double dot(int n,const double *v,const double *w)
{
    long double s=0;for(int i=0;i<n;i++)s+=(long double)v[i]*w[i];return s;
}
static int image(const fsr_csr *A,const double *p,double *q)
{
    for(int i=0;i<A->n;i++){
        long double v=0;
        for(int k=A->p[i];k<A->p[i+1];k++)v+=(long double)A->a[k]*p[A->j[k]];
        q[i]=(double)v;if(!isfinite(q[i]))return 0;
    }
    return 1;
}
/* Independently certify the actual rounded trial (not the QR estimate).
 * Compare candidates by physical residual; retain the best single if joint
 * projection is rank deficient, nonfinite or suffers cancellation. */
static void candidate(const fsr_csr *A,const double *r,const double *p,const double *q,
                      long double a,long double b,int which,double *trial,double *best,
                      long double *bestnorm,fpe_info *info)
{
    if(!isfinite(a)||!isfinite(b))return;
    for(int i=0;i<A->n;i++){
        trial[i]=(double)((p?a*p[i]:0)+(q?b*q[i]:0));
        if(!isfinite(trial[i]))return;
    }
    long double s=0;info->products++;
    for(int i=0;i<A->n;i++){
        long double e=r[i];for(int k=A->p[i];k<A->p[i+1];k++)e-=(long double)A->a[k]*trial[A->j[k]];
        s=hypotl(s,e);
    }
    if(isfinite(s)&&s<*bestnorm){*bestnorm=s;info->selected=which;memcpy(best,trial,(size_t)A->n*sizeof *best);}
}
int fpe_enrich(const fsr_csr *A,const double *r,const double *p,const double *q,
               double *d,fpe_info *info)
{
    if(!info||!valid(A)||!r||!d||d==r||d==p||d==q||(!p&&!q))return 1;
    *info=(fpe_info){0,0,0,1};int n=A->n;
    for(int i=0;i<n;i++)if(!isfinite(r[i])||(p&&!isfinite(p[i]))||(q&&!isfinite(q[i])))return 1;
    long double nr=norm(n,r);if(!isfinite(nr))return 1;
    if(nr==0){info->relative=0;return 0;}
    double *buf=malloc((size_t)4*n*sizeof *buf);if(!buf)return 2;
    double *u=buf,*v=u+n,*trial=v+n,*best=trial+n;
    long double nu=0,nv=0,du=0,dv=0,bestnorm=nr;
    if(p){info->products++;if(image(A,p,u))nu=norm(n,u);}
    if(q){info->products++;if(image(A,q,v))nv=norm(n,v);}
    if(nu>0&&isfinite(nu)){
        for(int i=0;i<n;i++)u[i]=(double)(u[i]/nu);
        du=dot(n,u,r);info->rank=1;
        candidate(A,r,p,NULL,du/nu,0,1,trial,best,&bestnorm,info);
    }else nu=0;
    if(nv>0&&isfinite(nv)){
        for(int i=0;i<n;i++)v[i]=(double)(v[i]/nv);
        dv=dot(n,v,r);info->rank=1;
        candidate(A,r,NULL,q,0,dv/nv,2,trial,best,&bestnorm,info);
    }else nv=0;
    if(nu>0&&nv>0){
        long double cross=0;
        for(int pass=0;pass<2;pass++){
            long double a=dot(n,u,v);cross+=a;
            for(int i=0;i<n;i++)v[i]=(double)((long double)v[i]-a*u[i]);
        }
        long double h=norm(n,v);
        if(isfinite(h)&&h>1e-12L){
            info->rank=2;for(int i=0;i<n;i++)v[i]=(double)(v[i]/h);
            long double beta=dot(n,v,r)/h;
            candidate(A,r,p,q,(du-cross*beta)/nu,beta/nv,3,trial,best,&bestnorm,info);
        }
    }
    info->relative=(double)(bestnorm/nr);
    if(info->selected&&bestnorm<nr*(1-1e-12L))memcpy(d,best,(size_t)n*sizeof *d);
    else{info->selected=0;info->relative=1;}
    free(buf);return 0;
}
