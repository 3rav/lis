/* Portable independent SPAI direction and admission tests. */
#include <stdio.h>
#include "../../src/precon/lis_mfamg_spai.inc"
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);return 1;}}while(0)
int main(void)
{
    enum{N=24};
    int p[N+1],j[3*N];double a[3*N],r[N],d[N],h[N],q[N];
    double worst=0;unsigned long total=0;
    for(int seed=0;seed<64;seed++){
        int z=0;lis_spai_csr m={0};double mean=1,def=1;int used=0;
        for(int i=0;i<N;i++){
            p[i]=z;if(i){j[z]=i-1;a[z++]=.03;}
            j[z]=i;a[z++]=(i%2?-1:1)*(1+.02*seed+.1*i);
            if(i+1<N){j[z]=i+1;a[z++]=.03;}
            r[i]=sin(i+.02*seed)+.25;
        }
        p[N]=z;lis_spai_csr s={N,z,p,j,a};
        CHECK(!lis_spai_build(&s,8,0,&m,&mean,&def,&used));
        CHECK(isfinite(mean)&&mean<=.25&&used==N);
        unsigned long products=0;
        CHECK(lis_spai_flexible_direction(&s,&m,r,d,h,&products,NULL)&&products==1);
        lis_spai_apply(&s,d,q);long double before=0,after=0;
        for(int i=0;i<N;i++){long double e=(long double)r[i]-q[i];before+=(long double)r[i]*r[i];after+=e*e;}
        double rr=(double)sqrtl(after/before);worst=fmax(worst,rr);
        CHECK(rr<.9999);total+=products;
        /* Zero input: no product. Invalid input: no product. */
        memset(r,0,sizeof r);CHECK(!lis_spai_flexible_direction(&s,&m,r,d,h,&products,NULL)&&products==1);
        r[0]=NAN;CHECK(!lis_spai_flexible_direction(&s,&m,r,d,h,&products,NULL)&&products==1);
        /* Force a zero direction, which consumes one trial product. */
        for(int i=0;i<N;i++)r[i]=1;
        for(int k=0;k<m.nnz;k++)m.a[k]=0;
        CHECK(!lis_spai_flexible_direction(&s,&m,r,d,h,&products,NULL)&&products==2);
        lis_spai_free(&m);
    }
    printf("SIGNED_FLEX_SPAI PASS cases=64 accepted_products=%lu rejections=192 worst_relative_residual=%.17g\n",total,worst);
    return 0;
}
