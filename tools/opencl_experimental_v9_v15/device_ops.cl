/* Experimental real FP64 arithmetic with compact stored coefficients.
 * Requires validated CSR, nonaliasing buffers, finite coefficient decode,
 * and bounded launch sizes. No native LIS dispatch is changed. */
#if defined(cl_khr_fp64)
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#elif defined(cl_amd_fp64)
#pragma OPENCL EXTENSION cl_amd_fp64 : enable
#endif
static inline double decode_half_bits(ushort h) {
    uint e=(h>>10)&31u,m=h&1023u;
    double x=e==0?ldexp((double)m,-24):e==31?(m?NAN:INFINITY):ldexp((double)(1024u+m),(int)e-25);
    return (h&32768u)?-x:x;
}
__kernel void packed_isai_spmv(int n,int mode,__global const int *p,
    __global const int *j,__global const uchar *v,__global const short *ex,
    __global const double *x,__global double *y) {
    size_t i=get_global_id(0);if(i>=(size_t)n)return;
    double sum=0.;
    for(int k=p[i];k<p[i+1];++k){
        double a=mode==16?decode_half_bits(((__global const ushort*)v)[k]):(double)((__global const float*)v)[k];
        sum+=ldexp(a,(int)ex[i])*x[j[k]];
    }
    y[i]=sum;
}
/* Four RHS columns per work item, sharing the CSR traversal. */
__kernel void block_csr_spmm4(int n,int nrhs,__global const int *p,
    __global const int *j,__global const double *a,__global const double *X,
    __global double *Y) {
    size_t tiles=((size_t)nrhs+3)/4,g=get_global_id(0),i=g/tiles,c=(g%tiles)*4;
    if(i>=(size_t)n)return;
    double s[4]={0.,0.,0.,0.};
    for(int k=p[i];k<p[i+1];++k){
        size_t b=(size_t)j[k]*(size_t)nrhs+c;double v=a[k];
        for(int t=0;t<4;++t)if(c+(size_t)t<(size_t)nrhs)s[t]+=v*X[b+t];
    }
    for(int t=0;t<4;++t)if(c+(size_t)t<(size_t)nrhs)Y[i*(size_t)nrhs+c+t]=s[t];
}
/* C and V row-major n x dim, 1<=dim<=16. Partial dot products are
 * independent; in-order queue separates these three launches. */
#define RECYCLE_TILE 256
__kernel void recycle_dot(int n,int dim,int chunks,__global const double *C,
    __global const double *y,__global double *partial) {
    size_t g=get_global_id(0),c=g%(size_t)dim,t=g/(size_t)dim;
    if(t>=(size_t)chunks)return;
    size_t start=t*RECYCLE_TILE,end=start+RECYCLE_TILE;if(end>(size_t)n)end=n;
    double sum=0.;for(size_t i=start;i<end;++i)sum+=C[i*(size_t)dim+c]*y[i];
    partial[t*(size_t)dim+c]=sum;
}
__kernel void recycle_reduce(int dim,int chunks,__global const double *partial,
    __global double *alpha) {
    size_t c=get_global_id(0);if(c>=(size_t)dim)return;
    double sum=0.;for(int i=0;i<chunks;++i)sum+=partial[(size_t)i*dim+c];alpha[c]=sum;
}
__kernel void recycle_update(int n,int dim,__global const double *V,__global const double *C,
    __global const double *z,__global const double *y,__global const double *alpha,
    __global double *zp,__global double *yp) {
    size_t i=get_global_id(0);if(i>=(size_t)n)return;
    double a=0.,b=0.;
    for(int c=0;c<dim;++c){a+=V[i*(size_t)dim+c]*alpha[c];b+=C[i*(size_t)dim+c]*alpha[c];}
    zp[i]=z[i]-a;yp[i]=y[i]-b;
}
