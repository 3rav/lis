/* v12 frozen-pattern numeric ISAI, v15 block sparse multiplication.
 * Host must validate all CSR pointers/indices, finite values, diagonal,
 * matching triangular structure, capacities, n>0 and non-aliasing buffers.
 * Row status is initialized to a sentinel by host; reject whole result on
 * any nonzero/unwritten status. No dynamic pattern selection on device.
 */
#if defined(cl_khr_fp64)
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#elif defined(cl_amd_fp64)
#pragma OPENCL EXTENSION cl_amd_fp64 : enable
#endif
__kernel void isai_refresh(const int n,const int upper,
    __global const int *tp,__global const int *tj,__global const double *tv,
    __global const int *mp,__global const int *mj,
    __global double *out,__global int *status) {
    size_t i=get_global_id(0);
    if(i>=(size_t)n)return;
    int start=mp[i],count=mp[i+1]-start,diag=-1;
    double x[64];
    status[i]=1;
    if(count<1 || count>64)return;
    for(int q=0;q<count;++q){
        int col=mj[start+q];
        if(col<0 || col>=n || (q && col<=mj[start+q-1]) || (upper?col<(int)i:col>(int)i))return;
        x[q]=0.;if(col==(int)i)diag=q;
    }
    if(diag<0)return;
    x[diag]=1.;
    for(int t=0;t<count;++t){
        int k=upper?t:count-1-t,row=mj[start+k];double d=0.;
        for(int p=tp[row];p<tp[row+1];++p)if(tj[p]==row)d=tv[p];
        if(d==0. || !isfinite(d))return;
        x[k]/=d;if(!isfinite(x[k]))return;
        for(int p=tp[row];p<tp[row+1];++p){
            int c=tj[p];if(c==row)continue;
            int lo=0,hi=count;
            while(lo<hi){int m=lo+(hi-lo)/2;if(mj[start+m]<c)lo=m+1;else hi=m;}
            if(lo<count && mj[start+lo]==c){x[lo]-=x[k]*tv[p];if(!isfinite(x[lo]))return;}
        }
    }
    for(int q=0;q<count;++q)out[start+q]=x[q];
    status[i]=0;
}

/* Row-major X,Y, non-aliasing. RHS columns at most 32. */
__kernel void block_csr_spmm(const int n,const int nrhs,
    __global const int *ptr,__global const int *idx,__global const double *val,
    __global const double *X,__global double *Y) {
    size_t gid=get_global_id(0),row=gid/(size_t)nrhs,col=gid%(size_t)nrhs;
    if(row>=(size_t)n)return;
    double sum=0.;
    for(int p=ptr[row];p<ptr[row+1];++p)sum+=val[p]*X[(size_t)idx[p]*nrhs+col];
    Y[gid]=sum;
}
