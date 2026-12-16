#include "fea_pair_enrich.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);return 1;}}while(0)
#define N 32
static long double res(const fsr_csr *A,const double *r,const double *d)
{
    long double s=0;for(int i=0;i<A->n;i++){
        long double e=r[i];for(int k=A->p[i];k<A->p[i+1];k++)e-=(long double)A->a[k]*d[A->j[k]];
        s=hypotl(s,e);
    }return s;
}
int main(void)
{
    int ptr[N+1],col[3*N],nz=0;double a[3*N],p[N],q[N],r[N],d[N],d1[N],d2[N],ap[N],aq[N];
    int joint=0;double worst=0;
    for(int seed=0;seed<256;seed++){
        nz=0;for(int i=0;i<N;i++){
            ptr[i]=nz;if(i){col[nz]=i-1;a[nz++]=.1;}
            col[nz]=i;a[nz++]=(i%2?-1:1)*(1+.01*i+.001*seed);
            if(i+1<N){col[nz]=i+1;a[nz++]=.1;}
            p[i]=sin(i+.02*seed);q[i]=cos(.7*i+.03*seed);
        }ptr[N]=nz;fsr_csr A={N,nz,ptr,col,a};
        for(int i=0;i<N;i++){
            ap[i]=aq[i]=0;for(int k=ptr[i];k<ptr[i+1];k++){ap[i]+=a[k]*p[col[k]];aq[i]+=a[k]*q[col[k]];}
            r[i]=2*ap[i]-.7*aq[i];
        }
        memset(d,0,sizeof d);memset(d1,0,sizeof d1);memset(d2,0,sizeof d2);
        fpe_info b,s,t;CHECK(!fpe_enrich(&A,r,p,NULL,d1,&s));CHECK(!fpe_enrich(&A,r,NULL,q,d2,&t));
        CHECK(!fpe_enrich(&A,r,p,q,d,&b));CHECK(b.rank==2&&b.selected==3&&b.products==5);joint++;
        CHECK(s.products==2&&t.products==2);CHECK(res(&A,r,d)<=fminl(res(&A,r,d1),res(&A,r,d2)));
        CHECK(b.relative<1e-12);worst=fmax(worst,b.relative);
        /* Dependent images: no false rank two. */
        CHECK(!fpe_enrich(&A,r,p,p,d,&b)&&b.rank==1&&b.products==4&&b.selected!=3);
        for(int i=0;i<N;i++){q[i]=0;d[i]=7;r[i]=0;}
        CHECK(!fpe_enrich(&A,r,p,q,d,&b)&&b.products==0&&b.selected==0);
        for(int i=0;i<N;i++)CHECK(d[i]==7);
        r[0]=1;CHECK(!fpe_enrich(&A,r,q,q,d,&b)&&b.rank==0&&b.selected==0&&b.products==2);
        for(int i=0;i<N;i++)CHECK(d[i]==7);
        r[0]=NAN;CHECK(fpe_enrich(&A,r,p,q,d,&b)!=0);for(int i=0;i<N;i++)CHECK(d[i]==7);
    }
    printf("PAIR_ENRICH PASS joint=%d dependent=256 zero_rhs=256 zero_direction=256 nonfinite=256 max_relative=%.17g\n",joint,worst);return 0;
}
