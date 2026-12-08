/* Private FP32 baseline. Included after shared runtime/state helpers.
 * Separate typed ownership prevents accidental FP32/FP64 buffer mixing.
 * No public solver dispatch until a CPU-FP64-certified trial is available.
 */
#ifndef LIS_OPENCL_FP32_H
#define LIS_OPENCL_FP32_H

static const char lis_opencl_fp32_source[] =
    "__kernel void csr_spmv(const int n, __global const int *ptr,\n"
    "  __global const int *idx, __global const float *val,\n"
    "  __global const float *x, __global float *y) {\n"
    "  size_t row = get_global_id(0);\n"
    "  if (row >= (size_t)n) return;\n"
    "  float sum = 0.0f;\n"
    "  for (int j = ptr[row]; j < ptr[row+1]; ++j)\n"
    "    sum += val[j] * x[idx[j]];\n"
    "  y[row] = sum;\n"
    "}\n";

typedef struct { lis_opencl_state inner; } lis_opencl_fp32_state;

static inline void lis_opencl_fp32_destroy(lis_opencl_fp32_state *s)
{
    lis_opencl_state_destroy(&s->inner);
}

/* Check all input before conversion. Reject underflow to zero, overflow
 * and nonfinite data. Subnormals are not guaranteed on every device;
 * a future solver must independently certify the FP64 residual.
 * Caller supplies distinct input/output arrays. */
static inline int lis_opencl_fp32_convert(const double *src,float *dst,size_t n)
{
    size_t i;
    if(!src || !dst) return 0;
    for(i=0;i<n;++i) {
        float v;
        if(!isfinite(src[i]) || fabs(src[i])>FLT_MAX) return 0;
        v=(float)src[i];
        if(!isfinite(v) || (src[i]!=0.0 && v==0.0f)) return 0;
    }
    for(i=0;i<n;++i) dst[i]=(float)src[i];
    return 1;
}

/* Raw binary32 SpMV. Reject invalid CSR and nonfinite input/output;
 * result publication is transactional. Exact byte shadows detect mutations.
 * This is not a double-precision replacement for native solver SpMV. */
static inline int lis_opencl_fp32_spmv_cached(lis_opencl_fp32_state *owner,
    int n,int nnz,const int *ptr,const int *idx,const float *val,
    const float *x,float *y)
{
    lis_opencl_state *s;
    size_t sizes[5];
    int i;
    if(!owner || n<=0 || nnz<=0 || !ptr || !idx || !val || !x || !y) return 0;
    s=&owner->inner;
    if(s->disabled || !lis_opencl_size_mul((uintmax_t)n+1,sizeof(cl_int),&sizes[0]) ||
       !lis_opencl_size_mul((uintmax_t)nnz,sizeof(cl_int),&sizes[1]) ||
       !lis_opencl_size_mul((uintmax_t)nnz,sizeof(cl_float),&sizes[2]) ||
       !lis_opencl_size_mul((uintmax_t)n,sizeof(cl_float),&sizes[3])) return 0;
    sizes[4]=sizes[3];
    if(ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for(i=0;i<n;++i)
        if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz || !isfinite(x[i])) return 0;
    for(i=0;i<nnz;++i)
        if(idx[i]<0 || idx[i]>=n || !isfinite(val[i])) return 0;
    if(!lis_opencl_state_init_precision(s,1,lis_opencl_fp32_source)) goto fail;
    for(i=0;i<5;++i) if(!lis_opencl_reserve(s,i,sizes[i])) goto fail;
    if(!lis_opencl_upload_matrix(s,0,ptr) || !lis_opencl_upload_matrix(s,1,idx) ||
       !lis_opencl_upload_matrix(s,2,val)) goto fail;
    if(s->cl.clEnqueueWriteBuffer(s->queue,s->buffers[3],CL_TRUE,
        0,sizes[3],x,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_spmv_device(s,n,s->buffers[3],s->buffers[4]) ||
       s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,
        0,sizes[4],s->result,0,NULL,NULL)!=CL_SUCCESS) goto fail;
    for(i=0;i<n;++i) if(!isfinite(((const float *)s->result)[i])) goto fail;
    memcpy(y,s->result,sizes[4]);
    return 1;
fail:
    lis_opencl_fp32_destroy(owner);
    s->disabled=1;
    return 0;
}
#endif
