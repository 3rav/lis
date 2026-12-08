/* Experimental OpenCL 3.1 CSR SpMV backend (specification revision 3.1.2).
 * A solve-scoped state reuses device resources; host CSR bytes remain authoritative.
 * Return 1 only after a complete result has been copied to y; otherwise 0.
 */
#ifndef LIS_MATVEC_OPENCL_H
#define LIS_MATVEC_OPENCL_H

#ifndef CL_TARGET_OPENCL_VERSION
#define CL_TARGET_OPENCL_VERSION 310
#endif
/* Legacy queue creation is used only for a 1.2 runtime. */
#ifndef CL_USE_DEPRECATED_OPENCL_1_2_APIS
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#endif
#include <CL/cl.h>
#if !defined(CL_VERSION_3_1) || CL_TARGET_OPENCL_VERSION < 310
#error "LIS requires Khronos OpenCL 3.1 headers"
#endif
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <limits.h>
#include <float.h>
#include <errno.h>
#include <stdint.h>
#include <time.h>
#if !defined(USE_MPI) && defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_ATOMICS__)
#include <stdatomic.h>
#define LIS_CL_CONTEXT_CACHE 1
#endif
#include "lis_opencl_loader.h"
#include "lis_opencl_mfamg_view.h"

/* A trial is speculative: bound additional Krylov iterations, without
 * modifying the native solver's maxiter or its original initial guess.
 * NULL uses a conservative default; "0" explicitly permits the full
 * native budget. Invalid settings disable the trial (fail closed). */
static inline int lis_opencl_trial_budget(int native_max,const char *policy)
{
    int cap=256;
    const unsigned char *p;
    if(native_max<=0 || native_max==INT_MAX) return 0;
    if(policy) {
        cap=0;
        p=(const unsigned char *)policy;
        if(!*p) return 0;
        for(;*p;++p) {
            int digit;
            if(*p<'0' || *p>'9') return 0;
            digit=*p-'0';
            if(cap>(INT_MAX-digit)/10) return 0;
            cap=10*cap+digit;
        }
    }
    return cap && cap<native_max?cap:native_max;
}

static const char lis_opencl_csr_source[] =
    "#ifdef cl_khr_fp64\n"
    "#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n"
    "#elif defined(cl_amd_fp64)\n"
    "#pragma OPENCL EXTENSION cl_amd_fp64 : enable\n"
    "#endif\n"
    "__kernel void csr_spmv(const int n, __global const int *ptr,\n"
    "  __global const int *idx, __global const double *val,\n"
    "  __global const double *x, __global double *y) {\n"
    "  size_t row = get_global_id(0);\n"
    "  if (row >= (size_t)n) return;\n"
    "  double sum = 0.0;\n"
    "  for (int j = ptr[row]; j < ptr[row+1]; ++j)\n"
    "    sum += val[j] * x[idx[j]];\n"
    "  y[row] = sum;\n"
    "}\n"
    "#ifdef LIS_OPENCL_OPTIONAL_KERNELS\n"
    "/* Scalar CSR and p^T Ap in one pass; keep q for the CG update. */\n"
    "static inline double lis_cg_row_dot(size_t row,__global const int *ptr,\n"
    "    __global const int *idx,__global const double *val,\n"
    "    __global const double *p,__global double *q) {\n"
    "    double sum=0.0;\n"
    "    for(int j=ptr[row];j<ptr[row+1];++j) sum+=val[j]*p[idx[j]];\n"
    "    q[row]=sum;\n"
    "    return p[row]*sum;\n"
    "}\n"
    "__kernel void lis_cg_spmv_dot(const int n,const int partial,\n"
    "    __global const int *ptr,__global const int *idx,\n"
    "    __global const double *val,__global const double *p,__global double *q,\n"
    "    __global const double *in,__global double *out,__local double *tmp) {\n"
    "    size_t lid=get_local_id(0),width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    double a=0.0,b=0.0;\n"
    "    if(i<(size_t)n) a=partial?in[i]:lis_cg_row_dot(i,ptr,idx,val,p,q);\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) b=partial?in[i]:lis_cg_row_dot(i,ptr,idx,val,p,q);\n"
    "    tmp[lid]=a+b;\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for(size_t step=width/2;step>0;step/=2) {\n"
    "        if(lid<step) tmp[lid]+=tmp[lid+step];\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if(lid==0) out[get_group_id(0)]=tmp[0];\n"
    "}\n"
    "/* BiCGSTAB: q=A*z and shadow^T q; or t=A*h and (r^T t,t^T t). */\n"
    "static inline double2 lis_bicg_row_dot(size_t row,__global const int *ptr,\n"
    "    __global const int *idx,__global const double *val,\n"
    "    __global const double *x,__global const double *left,__global double *y,\n"
    "    int omega_step) {\n"
    "    double sum=0.0;\n"
    "    for(int j=ptr[row];j<ptr[row+1];++j) sum+=val[j]*x[idx[j]];\n"
    "    y[row]=sum;\n"
    "    return (double2)(left[row]*sum,omega_step?sum*sum:0.0);\n"
    "}\n"
    "__kernel void lis_bicg_spmv_dots(const int n,const int partial,const int omega_step,\n"
    "    __global const int *ptr,__global const int *idx,__global const double *val,\n"
    "    __global const double *x,__global const double *left,__global double *y,\n"
    "    __global const double2 *in,__global double2 *out,__local double2 *tmp) {\n"
    "    size_t lid=get_local_id(0),width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    double2 a=(double2)(0.0),b=(double2)(0.0);\n"
    "    if(i<(size_t)n) a=partial?in[i]:lis_bicg_row_dot(i,ptr,idx,val,x,left,y,omega_step);\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) b=partial?in[i]:lis_bicg_row_dot(i,ptr,idx,val,x,left,y,omega_step);\n"
    "    tmp[lid]=a+b;\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for(size_t step=width/2;step>0;step/=2) {\n"
    "        if(lid<step) tmp[lid]+=tmp[lid+step];\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if(lid==0) out[get_group_id(0)]=tmp[0];\n"
    "}\n"
    "#endif\n"
    "#ifdef LIS_OPENCL_OPTIONAL_KERNELS\n"
    "/* Multiple independent rows per group; every lane reaches each barrier. */\n"
    "__kernel void csr_spmv_vector(const int n,__global const int *ptr,\n"
    "  __global const int *idx,__global const double *val,__global const double *x,\n"
    "  __global double *y,const int lanes,__local double *tmp) {\n"
    "  size_t lid=get_local_id(0),lane=lid%(size_t)lanes;\n"
    "  size_t row=get_global_id(0)/(size_t)lanes;\n"
    "  double sum=0.0;\n"
    "  if(row<(size_t)n) {\n"
    "    for(size_t j=(size_t)ptr[row]+lane;j<(size_t)ptr[row+1];j+=(size_t)lanes)\n"
    "      sum+=val[j]*x[idx[j]];\n"
    "  }\n"
    "  tmp[lid]=sum; barrier(CLK_LOCAL_MEM_FENCE);\n"
    "  for(size_t step=(size_t)lanes/2;step>0;step/=2) {\n"
    "    if(lane<step) tmp[lid]+=tmp[lid+step];\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "  }\n"
    "  if(!lane && row<(size_t)n) y[row]=tmp[lid];\n"
    "}\n"
    "#endif\n"
    "/* One work-group per row, cooperative reduction for long rows. */\n"
    "__kernel void csr_spmv_group(const int n, __global const int *ptr,\n"
    "  __global const int *idx, __global const double *val,\n"
    "  __global const double *x, __global double *y, __local double *tmp) {\n"
    "  size_t row=get_group_id(0), lane=get_local_id(0), width=get_local_size(0);\n"
    "  if(row >= (size_t)n) return;\n"
    "  size_t start=(size_t)ptr[row], end=(size_t)ptr[row+1];\n"
    "  double sum=0.0;\n"
    "  for(size_t j=start+lane;j<end;j+=width) sum+=val[j]*x[idx[j]];\n"
    "  tmp[lane]=sum; barrier(CLK_LOCAL_MEM_FENCE);\n"
    "  for(size_t step=width/2;step>0;step/=2) {\n"
    "    if(lane<step) tmp[lane]+=tmp[lane+step];\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "  }\n"
    "  if(lane==0) y[row]=tmp[0];\n"
    "}\n"
    "/* Native LIS FP64 BLAS primitives. All operands remain on the device. */\n"
    "__kernel void lis_vec_update(const int n, const int mode, const double a,\n"
    "                             __global const double *x, __global double *y) {\n"
    "    size_t i = get_global_id(0);\n"
    "    if (i >= (size_t)n) return;\n"
    "    if (mode == 0) y[i] = x[i];\n"
    "    else if (mode == 1) y[i] = a * y[i];\n"
    "    else y[i] += a * x[i];\n"
    "}\n"
    "/* MPI host-staged halo: pack owned exports and scatter imported ghosts. */\n"
    "/* Split local and remote contributions. Only owned columns are\n"
    " * accessed while the nonblocking host halo exchange is in flight. */\n"
    "__kernel void lis_halo_spmv(const int n,const int owned,const int remote,\n"
    "    __global const int *ptr,__global const int *idx,\n"
    "    __global const double *val,__global const double *x,__global double *y) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)n) return;\n"
    "    double sum=remote?y[i]:0;\n"
    "    for(int j=ptr[i];j<ptr[i+1];++j)\n"
    "        if((idx[j]>=owned)==remote) sum+=val[j]*x[idx[j]];\n"
    "    y[i]=sum;\n"
    "}\n"
    "__kernel void lis_halo_gather(const int n,__global const int *index,\n"
    "    __global const double *x,__global double *packed) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i<(size_t)n) packed[i]=x[index[i]];\n"
    "}\n"
    "__kernel void lis_halo_scatter(const int n,__global const int *index,\n"
    "    __global const double *packed,__global double *x) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i<(size_t)n) x[index[i]]=packed[i];\n"
    "}\n"
    "__kernel void lis_vec_xpay(const int n,const double beta,\n"
    "  __global const double *x,__global double *y) {\n"
    "  size_t i=get_global_id(0);\n"
    "  if(i<(size_t)n) y[i]=x[i]+beta*y[i];\n"
    "}\n"
    "__kernel void lis_vec_pair(const int n,const double alpha,\n"
    "  __global const double *p,__global const double *q,\n"
    "  __global double *x,__global double *r) {\n"
    "  size_t i=get_global_id(0);\n"
    "  if(i<(size_t)n) { x[i]+=alpha*p[i]; r[i]-=alpha*q[i]; }\n"
    "}\n"
    "#ifdef LIS_OPENCL_OPTIONAL_KERNELS\n"
    "__kernel void lis_cg_pair_jacobi(const int n,const double alpha,\n"
    "    __global const double *p,__global const double *q,\n"
    "    __global double *x,__global double *r,\n"
    "    __global const double *d,__global double *z) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i<(size_t)n) {\n"
    "        double ri=r[i]-alpha*q[i];\n"
    "        x[i]+=alpha*p[i];\n"
    "        r[i]=ri;\n"
    "        z[i]=d[i]*ri;\n"
    "    }\n"
    "}\n"
    "#endif\n"
    "__kernel void lis_bicg_direction(const int n,const double beta,const double omega,\n"
    "  __global const double *r,__global const double *q,__global double *p) {\n"
    "  size_t i=get_global_id(0);\n"
    "  if(i<(size_t)n) p[i]=r[i]+beta*(p[i]-omega*q[i]);\n"
    "}\n"
    "#ifdef LIS_OPENCL_OPTIONAL_KERNELS\n"
    "__kernel void lis_bicg_direction_jacobi(const int n,const int first,\n"
    "  const double beta,const double omega,__global const double *r,\n"
    "  __global const double *q,__global double *p,\n"
    "  __global const double *d,__global double *z) {\n"
    "  size_t i=get_global_id(0);\n"
    "  if(i<(size_t)n) {\n"
    "    double pi=r[i];\n"
    "    if(!first) pi+=beta*(p[i]-omega*q[i]);\n"
    "    p[i]=pi; z[i]=d[i]*pi;\n"
    "  }\n"
    "}\n"
    "#endif\n"
    "/* mode 0: dot products; 1: norm inputs; 2: sum partials; 3: norm partials.\n"
    " * hypot avoids overflow/underflow from squaring large or tiny values.\n"
    " */\n"
    "__kernel void lis_vec_reduce(const int n, const int mode,\n"
    "                             __global const double *x,\n"
    "                             __global const double *y,\n"
    "                             __global double *out, __local double *tmp) {\n"
    "    size_t lid = get_local_id(0), width = get_local_size(0);\n"
    "    size_t i = get_group_id(0) * (2 * width) + lid;\n"
    "    double a = 0.0, b = 0.0;\n"
    "    if (i < (size_t)n) a = mode == 0 ? x[i]*y[i] : x[i];\n"
    "    i += width;\n"
    "    if (i < (size_t)n) b = mode == 0 ? x[i]*y[i] : x[i];\n"
    "    int norm = (mode & 1);\n"
    "    tmp[lid] = norm ? hypot(a,b) : a+b;\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for (size_t step = width/2; step > 0; step /= 2) {\n"
    "        if (lid < step)\n"
    "            tmp[lid] = norm ? hypot(tmp[lid],tmp[lid+step])\n"
    "                            : tmp[lid]+tmp[lid+step];\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if (lid == 0) out[get_group_id(0)] = tmp[0];\n"
    "}\n"
    "#ifdef LIS_OPENCL_OPTIONAL_KERNELS\n"
    "/* Last MGS projection and the stable first norm pass. */\n"
    "__kernel void lis_axpy_norm(const int n,const double alpha,\n"
    "    __global const double *x,__global double *y,\n"
    "    __global double *out,__local double *tmp) {\n"
    "    size_t lid=get_local_id(0),width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    double a=0.0,b=0.0;\n"
    "    if(i<(size_t)n) { a=y[i]+alpha*x[i]; y[i]=a; }\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) { b=y[i]+alpha*x[i]; y[i]=b; }\n"
    "    tmp[lid]=hypot(a,b);\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for(size_t step=width/2;step>0;step/=2) {\n"
    "        if(lid<step) tmp[lid]=hypot(tmp[lid],tmp[lid+step]);\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if(lid==0) out[get_group_id(0)]=tmp[0];\n"
    "}\n"
    "/* Four simultaneous projections, with one final reduction per batch. */\n"
    "static inline double4 lis_cgs4_row(size_t i,int count,__global const double *w,\n"
    "    __global const double *v0,__global const double *v1,\n"
    "    __global const double *v2,__global const double *v3) {\n"
    "    double x=w[i];\n"
    "    return (double4)(x*v0[i],count>1?x*v1[i]:0.0,\n"
    "                     count>2?x*v2[i]:0.0,count>3?x*v3[i]:0.0);\n"
    "}\n"
    "__kernel void lis_cgs4_dot(int n,int count,int batch,__global const double *w,\n"
    "    __global const double *v0,__global const double *v1,\n"
    "    __global const double *v2,__global const double *v3,\n"
    "    __global double4 *out,__local double4 *tmp) {\n"
    "    size_t lid=get_local_id(0),width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    double4 a=(double4)(0.0);\n"
    "    if(i<(size_t)n) a=lis_cgs4_row(i,count,w,v0,v1,v2,v3);\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) a+=lis_cgs4_row(i,count,w,v0,v1,v2,v3);\n"
    "    tmp[lid]=a;\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for(size_t step=width/2;step>0;step/=2) {\n"
    "        if(lid<step) tmp[lid]+=tmp[lid+step];\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if(lid==0) out[(size_t)batch*get_num_groups(0)+get_group_id(0)]=tmp[0];\n"
    "}\n"
    "__kernel void lis_cgs4_finish(int groups,__global const double4 *in,\n"
    "    __global double4 *out,__local double4 *tmp) {\n"
    "    size_t lid=get_local_id(0),width=get_local_size(0),batch=get_group_id(0);\n"
    "    double4 a=(double4)(0.0);\n"
    "    for(size_t i=lid;i<(size_t)groups;i+=width) a+=in[batch*(size_t)groups+i];\n"
    "    tmp[lid]=a;\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for(size_t step=width/2;step>0;step/=2) {\n"
    "        if(lid<step) tmp[lid]+=tmp[lid+step];\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if(lid==0) out[batch]=tmp[0];\n"
    "}\n"
    "__kernel void lis_cgs4_update(int n,int count,double a,double b,double c,double d,\n"
    "    __global double *w,__global const double *v0,__global const double *v1,\n"
    "    __global const double *v2,__global const double *v3) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i<(size_t)n) {\n"
    "        double x=w[i]-a*v0[i];\n"
    "        if(count>1) x-=b*v1[i];\n"
    "        if(count>2) x-=c*v2[i];\n"
    "        if(count>3) x-=d*v3[i];\n"
    "        w[i]=x;\n"
    "    }\n"
    "}\n"
    "#endif\n"
    "__kernel void lis_dot_pair(const int n,const int partial,\n"
    "    __global const double *x,__global const double *y,\n"
    "    __global const double *z,__global const double2 *in,\n"
    "    __global double2 *out,__local double2 *tmp) {\n"
    "    size_t lid=get_local_id(0), width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    double2 a=(double2)(0.0,0.0), b=(double2)(0.0,0.0);\n"
    "    if(i<(size_t)n) a=partial?in[i]:(double2)(x[i]*y[i],x[i]*z[i]);\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) b=partial?in[i]:(double2)(x[i]*y[i],x[i]*z[i]);\n"
    "    tmp[lid]=a+b;\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for(size_t step=width/2;step>0;step/=2) {\n"
    "        if(lid<step) tmp[lid]+=tmp[lid+step];\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if(lid==0) out[get_group_id(0)]=tmp[0];\n"
    "}\n"
    "#ifdef LIS_OPENCL_OPTIONAL_KERNELS\n"
    "__kernel void lis_dot_norm(const int n,const int partial,\n"
    "    __global const double *x,__global const double *y,\n"
    "    __global const double *z,__global const double2 *in,\n"
    "    __global double2 *out,__local double2 *tmp) {\n"
    "    size_t lid=get_local_id(0), width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    double2 a=(double2)(0.0,0.0), b=(double2)(0.0,0.0);\n"
    "    if(i<(size_t)n) a=partial?in[i]:(double2)(x[i]*y[i],z[i]);\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) b=partial?in[i]:(double2)(x[i]*y[i],z[i]);\n"
    "    tmp[lid]=(double2)(a.x+b.x,hypot(a.y,b.y));\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for(size_t step=width/2;step>0;step/=2) {\n"
    "        if(lid<step) {\n"
    "            a=tmp[lid]; b=tmp[lid+step];\n"
    "            tmp[lid]=(double2)(a.x+b.x,hypot(a.y,b.y));\n"
    "        }\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if(lid==0) out[get_group_id(0)]=tmp[0];\n"
    "}\n"
    "/* DOT plus a scaled sum of squares. A partial is (dot,scale,ssq,0).\n"
    " * Keep the scale through every pass; only the host takes a square root.\n"
    " * Inf dominates NaN as in hypot; zero is the neutral norm element. */\n"
    "static inline double4 lis_scaled_merge(double4 a,double4 b) {\n"
    "    double dot=a.x+b.x;\n"
    "    if(isinf(a.y) || isinf(b.y)) return (double4)(dot,INFINITY,1.0,0.0);\n"
    "    if(isnan(a.y) || isnan(b.y)) return (double4)(dot,NAN,1.0,0.0);\n"
    "    if(a.y<b.y) { double4 t=a; a=b; b=t; }\n"
    "    if(b.y==0.0) return (double4)(dot,a.y,a.z,0.0);\n"
    "    double ratio=b.y/a.y;\n"
    "    return (double4)(dot,a.y,a.z+b.z*(ratio*ratio),0.0);\n"
    "}\n"
    "static inline double4 lis_scaled_leaf(double x,double y,double z) {\n"
    "    double scale=fabs(z);\n"
    "    return (double4)(x*y,scale,scale==0.0?0.0:1.0,0.0);\n"
    "}\n"
    "__kernel void lis_dot_norm_scaled(const int n,const int partial,\n"
    "    __global const double *x,__global const double *y,\n"
    "    __global const double *z,__global const double4 *in,\n"
    "    __global double4 *out,__local double4 *tmp) {\n"
    "    size_t lid=get_local_id(0), width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    double4 a=(double4)(0.0), b=(double4)(0.0);\n"
    "    if(i<(size_t)n) a=partial?in[i]:lis_scaled_leaf(x[i],y[i],z[i]);\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) b=partial?in[i]:lis_scaled_leaf(x[i],y[i],z[i]);\n"
    "    tmp[lid]=lis_scaled_merge(a,b);\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    for(size_t step=width/2;step>0;step/=2) {\n"
    "        if(lid<step) tmp[lid]=lis_scaled_merge(tmp[lid],tmp[lid+step]);\n"
    "        barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    }\n"
    "    if(lid==0) out[get_group_id(0)]=tmp[0];\n"
    "}\n"
    "#endif\n"
    "__kernel void lis_jacobi(const int n, __global const double *d,\n"
    "                         __global const double *r, __global double *z) {\n"
    "    size_t i = get_global_id(0);\n"
    "    if (i < (size_t)n) z[i] = d[i] * r[i];\n"
    "}\n"
    "/* Integer decoding preserves binary32 subnormals even on devices\n"
    " * that flush single-precision arithmetic. All substitutions use FP64. */\n"
    "static inline double lis_ilu_coeff(__global const uchar *v,int mode,int j,int scale) {\n"
    "    if(mode==0) return ((__global const double *)v)[j];\n"
    "    if(mode==1) {\n"
    "        uint h=((__global const uint *)v)[j],e=(h>>23)&255u,m=h&0x7fffffu;\n"
    "        double a=e==255u?(m?NAN:INFINITY):(e?ldexp((double)(0x800000u+m),(int)e-150):ldexp((double)m,-149));\n"
    "        return (h&0x80000000u)?-a:a;\n"
    "    }\n"
    "    ushort h=((__global const ushort *)v)[j];\n"
    "    uint e=(h>>10)&31u,m=h&1023u;\n"
    "    double a=e==31u?(m?NAN:INFINITY):(e?ldexp((double)(1024u+m),(int)e-25+scale):ldexp((double)m,-24+scale));\n"
    "    return (h&0x8000u)?-a:a;\n"
    "}\n"
    "/* One kernel launch per independent triangular dependency level. */\n"
    "__kernel void lis_ilu_level(const int first, const int upper,\n"
    "   __global const int *order, __global const int *ptr,\n"
    "   __global const int *idx, __global const uchar *val,\n"
    "   __global const double *d, __global double *x, const int mode,\n"
    "   __global const short *scale) {\n"
    "    int i=order[(size_t)first+get_global_id(0)];\n"
    "    double t=x[i];\n"
    "    int e=mode==2?(int)scale[i]:0;\n"
    "    for(int j=ptr[i];j<ptr[i+1];++j) t-=lis_ilu_coeff(val,mode,j,e)*x[idx[j]];\n"
    "    x[i]=upper?d[i]*t:t;\n"
    "}\n"
    "#ifdef LIS_OPENCL_OPTIONAL_KERNELS\n"
    "/* A single work-group processes consecutive independent levels. */\n"
    "__kernel void lis_ilu_batch(const int first,const int upper,\n"
    "    __global const int *order,__global const int *ptr,\n"
    "    __global const int *idx,__global const uchar *val,\n"
    "    __global const double *d,__global double *x,const int mode,\n"
    "    __global const short *scale,const int end,__global const int *offset) {\n"
    "    size_t lane=get_local_id(0);\n"
    "    for(int l=first;l<end;++l) {\n"
    "        size_t pos=(size_t)offset[l]+lane;\n"
    "        if(pos<(size_t)offset[l+1]) {\n"
    "            int i=order[pos]; double t=x[i];\n"
    "            int e=mode==2?(int)scale[i]:0;\n"
    "            for(int j=ptr[i];j<ptr[i+1];++j) t-=lis_ilu_coeff(val,mode,j,e)*x[idx[j]];\n"
    "            x[i]=upper?d[i]*t:t;\n"
    "        }\n"
    "        barrier(CLK_GLOBAL_MEM_FENCE);\n"
    "    }\n"
    "}\n"
    "/* Cooperative row dot products within an exact dependency level. */\n"
    "__kernel void lis_ilu_batch_vector(const int first,const int upper,\n"
    "    __global const int *order,__global const int *ptr,\n"
    "    __global const int *idx,__global const uchar *val,\n"
    "    __global const double *d,__global double *x,const int mode,\n"
    "    __global const short *scale,const int end,__global const int *offset,\n"
    "    const int max_lanes,__local double *scratch) {\n"
    "    size_t lane=get_local_id(0),local_size=get_local_size(0);\n"
    "    for(int l=first;l<end;++l) {\n"
    "        size_t width=(size_t)(offset[l+1]-offset[l]),lanes=1;\n"
    "        while(width && lanes<(size_t)max_lanes && lanes<=local_size/2 && width<=local_size/(2*lanes)) lanes*=2;\n"
    "        size_t pos=(size_t)offset[l]+lane/lanes,sub=lane%lanes;\n"
    "        int active=pos<(size_t)offset[l+1],i=active?order[pos]:0;\n"
    "        double t=active && lanes==1?x[i]:0.0;\n"
    "        if(active) {\n"
    "            int e=mode==2?(int)scale[i]:0;\n"
    "            for(size_t j=(size_t)ptr[i]+sub;j<(size_t)ptr[i+1];j+=lanes)\n"
    "                t-=lis_ilu_coeff(val,mode,(int)j,e)*x[idx[j]];\n"
    "        }\n"
    "        scratch[lane]=t;barrier(CLK_LOCAL_MEM_FENCE);\n"
    "        for(size_t stride=lanes/2;stride;stride/=2) {\n"
    "            if(sub<stride) scratch[lane]+=scratch[lane+stride];\n"
    "            barrier(CLK_LOCAL_MEM_FENCE);\n"
    "        }\n"
    "        if(active && sub==0) {\n"
    "            t=lanes==1?scratch[lane]:x[i]+scratch[lane];\n"
    "            x[i]=upper?d[i]*t:t;\n"
    "        }\n"
    "        barrier(CLK_LOCAL_MEM_FENCE|CLK_GLOBAL_MEM_FENCE);\n"
    "    }\n"
    "}\n"
    "#endif\n"
    "__kernel void lis_ilu_map(const int n,const int scatter,\n"
    "    __global const int *map,__global const double *scale,\n"
    "    __global const double *x,__global double *y) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)n) return;\n"
    "    if(scatter) y[map[i]]=scale[i]*x[i];\n"
    "    else y[i]=scale[i]*x[map[i]];\n"
    "}\n"
    "/* IEEE binary16 storage, FP64 arithmetic, no cl_khr_fp16 required. */\n"
    "static inline double lis_amg_coeff(__global const uchar *p,int packed,size_t i) {\n"
    "    if(!packed) return ((__global const double *)p)[i];\n"
    "    ushort h=((__global const ushort *)p)[i];\n"
    "    uint e=(h>>10)&31u,m=h&1023u;\n"
    "    double v=e==31u?(m?NAN:INFINITY):(e?ldexp((double)(1024u+m),(int)e-25):ldexp((double)m,-24));\n"
    "    return (h&0x8000u)?-v:v;\n"
    "}\n"
    "__kernel void lis_amg_smooth(const int n,const int initial,const double w,\n"
    "    __global const uchar *d,__global const double *b,\n"
    "    __global const double *ax,__global double *x,const int packed) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)n) return;\n"
    "    double diag=lis_amg_coeff(d,packed,i);\n"
    "    if(initial) x[i]=w*b[i]/diag;\n"
    "    else x[i]+=w*(b[i]-ax[i])/diag;\n"
    "}\n"
    "#ifdef LIS_OPENCL_OPTIONAL_KERNELS\n"
    "/* Out-of-place weighted Jacobi: input remains immutable for all rows. */\n"
    "__kernel void lis_amg_smooth_spmv(const int n,const double w,\n"
    "    __global const int *ptr,__global const int *idx,__global const double *val,\n"
    "    __global const uchar *d,__global const double *b,\n"
    "    __global const double *x,__global double *y,const int packed) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)n) return;\n"
    "    double sum=0.0;\n"
    "    for(int j=ptr[i];j<ptr[i+1];++j) sum+=val[j]*x[idx[j]];\n"
    "    y[i]=x[i]+w*(b[i]-sum)/lis_amg_coeff(d,packed,i);\n"
    "}\n"
    "#endif\n"
    "/* One independent work-item per native diagonal block. LU factors and\n"
    " * pivot sequence are taken from the CPU setup, never recomputed. */\n"
    "__kernel void lis_amg_block(const int n,const int bs,const int initial,\n"
    "    const double w,__global const uchar *d,__global const double *b,\n"
    "    __global const double *ax,__global double *x,\n"
    "    __global const uchar *lu,__global const int *piv,__global const int *valid,\n"
    "    const int dp,const int lp) {\n"
    "    size_t block=get_global_id(0),start=block*(size_t)bs;\n"
    "    if(start>=(size_t)n) return;\n"
    "    int width=(int)min((size_t)bs,(size_t)n-start);\n"
    "    size_t base=block*(size_t)bs*(size_t)bs, pb=block*(size_t)bs;\n"
    "    double work[16];\n"
    "    for(int i=0;i<width;++i) work[i]=initial?b[start+i]:b[start+i]-ax[start+i];\n"
    "    if(valid[block]) {\n"
    "        for(int i=0;i<width;++i) {\n"
    "            int p=piv[pb+i];double t=work[i];work[i]=work[p];work[p]=t;\n"
    "        }\n"
    "        for(int i=1;i<width;++i)\n"
    "            for(int j=0;j<i;++j) work[i]-=lis_amg_coeff(lu,lp,base+i*bs+j)*work[j];\n"
    "        for(int i=width-1;i>=0;--i) {\n"
    "            for(int j=i+1;j<width;++j) work[i]-=lis_amg_coeff(lu,lp,base+i*bs+j)*work[j];\n"
    "            work[i]/=lis_amg_coeff(lu,lp,base+i*bs+i);\n"
    "        }\n"
    "    }\n"
    "    for(int i=0;i<width;++i) {\n"
    "        double c=w*work[i];\n"
    "        if(!valid[block]) c/=lis_amg_coeff(d,dp,start+i);\n"
    "        if(initial) x[start+i]=c; else x[start+i]+=c;\n"
    "    }\n"
    "}\n"
    "/* Small dense terminal: same pivot order and triangular substitution as LIS.\n"
    " * A sticky error flag is checked once before accepting a Krylov result.\n"
    " * Poison x on arithmetic failure so subsequent reductions also detect it. */\n"
    "__kernel void lis_amg_coarse_lu(const int n,__global const double *lu,\n"
    "    __global const int *piv,__global const double *b,__global double *x,\n"
    "    __global int *failed) {\n"
    "    if(get_global_id(0)!=0) return;\n"
    "    double w[64];\n"
    "    if(n<=0 || n>64) { failed[0]=1; return; }\n"
    "    for(int i=0;i<n;++i) {\n"
    "        w[i]=b[i];\n"
    "        if(!isfinite(w[i])) goto bad;\n"
    "    }\n"
    "    for(int i=0;i<n;++i) {\n"
    "        int p=piv[i];\n"
    "        if(p<0 || p>=n) goto bad;\n"
    "        double t=w[i];w[i]=w[p];w[p]=t;\n"
    "    }\n"
    "    for(int i=1;i<n;++i) {\n"
    "        double sum=w[i];\n"
    "        for(int j=0;j<i;++j) sum-=lu[i*n+j]*w[j];\n"
    "        if(!isfinite(sum)) goto bad;\n"
    "        w[i]=sum;\n"
    "    }\n"
    "    for(int i=n-1;i>=0;--i) {\n"
    "        double sum=w[i],d=lu[i*n+i];\n"
    "        for(int j=i+1;j<n;++j) sum-=lu[i*n+j]*w[j];\n"
    "        if(!isfinite(sum) || !isfinite(d) || d==0) goto bad;\n"
    "        w[i]=sum/d;\n"
    "        if(!isfinite(w[i])) goto bad;\n"
    "    }\n"
    "    for(int i=0;i<n;++i) x[i]=w[i];\n"
    "    return;\n"
    "bad:\n"
    "    failed[0]=1;\n"
    "    for(int i=0;i<n;++i) x[i]=NAN;\n"
    "}\n"
    "/* Native arrowhead Schur application; one work-item per leaf/core row.\n"
    " * Separate launches provide global ordering between dependent stages. */\n"
    "__kernel void lis_star_leaf(const int l,const int inverse,\n"
    "    __global const int *rows,__global const int *partner,\n"
    "    __global const double *di,__global const double *dc,\n"
    "    __global const double *b,__global const double *work,__global double *out) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)l) return;\n"
    "    int p=partner[i];\n"
    "    double t=di[i]*(inverse?work[i]:b[rows[i]]);\n"
    "    if(p>=0) t+=dc[i]*(inverse?work[p]:b[rows[p]]);\n"
    "    out[inverse?rows[i]:(int)i]=t;\n"
    "}\n"
    "__kernel void lis_star_core_rhs(const int c,const int l,\n"
    "    __global const int *rows,__global const double *f,\n"
    "    __global const double *b,__global const double *leaf,__global double *rhs) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)c) return;\n"
    "    double t=b[rows[i]];\n"
    "    for(int k=0;k<l;++k) if(f[i*(size_t)l+k]!=0) t-=f[i*(size_t)l+k]*leaf[k];\n"
    "    rhs[i]=t;\n"
    "}\n"
    "__kernel void lis_star_leaf_rhs(const int l,const int c,\n"
    "    __global const int *rows,__global const double *g,\n"
    "    __global const double *b,__global const double *sol,__global double *work) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)l) return;\n"
    "    double t=b[rows[i]];\n"
    "    for(int j=0;j<c;++j) if(g[i*(size_t)c+j]!=0) t-=g[i*(size_t)c+j]*sol[j];\n"
    "    work[i]=t;\n"
    "}\n"
    "__kernel void lis_star_scatter(const int c,__global const int *rows,\n"
    "    __global const double *sol,__global double *x) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i<(size_t)c) x[rows[i]]=sol[i];\n"
    "}\n"
    "/* Preserve the native componentwise backward-error guard. Multiple\n"
    " * failing rows only set the same sticky flag, never clear it. */\n"
    "__kernel void lis_star_check(const int n,__global const int *ptr,\n"
    "    __global const int *idx,__global const double *val,\n"
    "    __global const double *b,__global const double *x,volatile __global int *failed) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)n) return;\n"
    "    double ax=0,scale=fabs(b[i]);\n"
    "    for(int p=ptr[i];p<ptr[i+1];++p) {\n"
    "        double a=val[p],v=x[idx[p]];\n"
    "        ax+=a*v;scale+=fabs(a)*fabs(v);\n"
    "    }\n"
    "    double discrepancy=fabs(b[i]-ax);\n"
    "    if(!isfinite(scale)||!isfinite(discrepancy)||\n"
    "       (scale==0?discrepancy!=0:discrepancy>1e-9*scale))\n"
    "        atomic_or(failed,1);\n"
    "}\n"
    "__kernel void lis_amg_restrict(const int nc,__global const int *ptr,\n"
    "    __global const int *rows,__global const uchar *p,\n"
    "    __global const double *b,__global const double *ax,__global double *bc,\n"
    "    const int packed) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)nc) return;\n"
    "    double sum=0;\n"
    "    for(int j=ptr[i];j<ptr[i+1];++j) {\n"
    "        int row=rows[j];sum+=lis_amg_coeff(p,packed,j)*(b[row]-ax[row]);\n"
    "    }\n"
    "    bc[i]=sum;\n"
    "}\n"
    "#ifdef LIS_OPENCL_OPTIONAL_KERNELS\n"
    "/* Rank-one interpolation: each fine row belongs to one restriction row. */\n"
    "__kernel void lis_amg_restrict_spmv(const int nc,__global const int *rp,\n"
    "    __global const int *rows,__global const uchar *p,\n"
    "    __global const int *ap,__global const int *ai,__global const double *av,\n"
    "    __global const double *b,__global const double *x,__global double *bc,\n"
    "    const int packed) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)nc) return;\n"
    "    double sum=0;\n"
    "    for(int j=rp[i];j<rp[i+1];++j) {\n"
    "        int row=rows[j]; double ax=0;\n"
    "        for(int k=ap[row];k<ap[row+1];++k) ax+=av[k]*x[ai[k]];\n"
    "        sum+=lis_amg_coeff(p,packed,j)*(b[row]-ax);\n"
    "    }\n"
    "    bc[i]=sum;\n"
    "}\n"
    "#endif\n"
    "__kernel void lis_amg_prolong(const int n,__global const int *ptr,\n"
    "    __global const int *cols,__global const uchar *p,\n"
    "    __global const double *xc,__global double *x,const int packed) {\n"
    "    size_t i=get_global_id(0);\n"
    "    if(i>=(size_t)n) return;\n"
    "    double value=x[i];\n"
    "    for(int j=ptr[i];j<ptr[i+1];++j) value+=lis_amg_coeff(p,packed,j)*xc[cols[j]];\n"
    "    x[i]=value;\n"
    "}\n";

/* Separate optional program: a subgroup compiler error cannot break CSR. */
static const char lis_opencl_subgroup_source[] =
    "#ifdef cl_khr_fp64\n"
    "#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n"
    "#elif defined(cl_amd_fp64)\n"
    "#pragma OPENCL EXTENSION cl_amd_fp64 : enable\n"
    "#endif\n"
    "#if defined(cl_khr_subgroups)\n"
    "#pragma OPENCL EXTENSION cl_khr_subgroups : enable\n"
    "#elif !defined(__opencl_c_subgroups) && __OPENCL_C_VERSION__ < 310\n"
    "#error Subgroups unavailable\n"
    "#endif\n"
    "/* Every lane participates, even when its input index is outside n.\n"
    " * The leader sums subgroup partials in local memory without assuming\n"
    " * a subgroup size, subgroup count or vendor-specific warp layout. */\n"
    "__kernel void lis_dot_subgroup(const int n,const int mode,\n"
    "    __global const double *x,__global const double *y,\n"
    "    __global double *out,__local double *tmp) {\n"
    "    size_t lid=get_local_id(0),width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    double a=0,b=0;\n"
    "    if(i<(size_t)n) a=mode==0?x[i]*y[i]:x[i];\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) b=mode==0?x[i]*y[i]:x[i];\n"
    "    double v=sub_group_reduce_add(a+b);\n"
    "    if(get_sub_group_local_id()==0) tmp[get_sub_group_id()]=v;\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    if(lid==0) {\n"
    "        double sum=0;\n"
    "        for(uint j=0;j<get_num_sub_groups();++j) sum+=tmp[j];\n"
    "        out[get_group_id(0)]=sum;\n"
    "    }\n"
    "}\n"
    "__kernel void lis_pair_subgroup(const int n,const int partial,\n"
    "    __global const double *x,__global const double *y,\n"
    "    __global const double *z,__global const double2 *in,\n"
    "    __global double2 *out,__local double2 *tmp) {\n"
    "    size_t lid=get_local_id(0),width=get_local_size(0);\n"
    "    size_t i=get_group_id(0)*(2*width)+lid;\n"
    "    double2 a=(double2)(0.0),b=(double2)(0.0);\n"
    "    if(i<(size_t)n) a=partial?in[i]:(double2)(x[i]*y[i],x[i]*z[i]);\n"
    "    i+=width;\n"
    "    if(i<(size_t)n) b=partial?in[i]:(double2)(x[i]*y[i],x[i]*z[i]);\n"
    "    double u=sub_group_reduce_add(a.x+b.x);\n"
    "    double v=sub_group_reduce_add(a.y+b.y);\n"
    "    if(get_sub_group_local_id()==0) tmp[get_sub_group_id()]=(double2)(u,v);\n"
    "    barrier(CLK_LOCAL_MEM_FENCE);\n"
    "    if(lid==0) {\n"
    "        double2 sum=(double2)(0.0);\n"
    "        for(uint j=0;j<get_num_sub_groups();++j) sum+=tmp[j];\n"
    "        out[get_group_id(0)]=sum;\n"
    "    }\n"
    "}\n";

/* Language versions are not inferred from the runtime's version string.
 * OpenCL 3.x reports a list; 1.2/2.x use the legacy compiler version query.
 * The patch revision of the specification is not a -cl-std argument.
 */
#define LIS_CL_C12 1u
#define LIS_CL_C20 2u
#define LIS_CL_C30 4u
#define LIS_CL_C31 8u

typedef struct {
    cl_device_id device;
    int api_version;
    int c_version;
} lis_opencl_device;

static unsigned lis_opencl_language_bit(unsigned major, unsigned minor)
{
    if (major == 3 && minor == 1) return LIS_CL_C31;
    if (major == 3 && minor == 0) return LIS_CL_C30;
    if (major == 2 && minor == 0) return LIS_CL_C20;
    if (major == 1 && minor == 2) return LIS_CL_C12;
    return 0;
}

static int lis_opencl_choose_language(unsigned mask, int minimum)
{
    if ((mask & LIS_CL_C31) && minimum <= 310) return 310;
    if ((mask & LIS_CL_C30) && minimum <= 300) return 300;
    if ((mask & LIS_CL_C20) && minimum <= 200) return 200;
    if ((mask & LIS_CL_C12) && minimum <= 120) return 120;
    return 0;
}

static int lis_opencl_minimum(void)
{
    const char *v = getenv("LIS_OPENCL_MIN_VERSION");
    if (!v || !strcmp(v, "auto") || !strcmp(v, "1.2")) return 120;
    if (!strcmp(v, "2.0")) return 200;
    if (!strcmp(v, "3.0")) return 300;
    if (!strcmp(v, "3.1")) return 310;
    return 0; /* Invalid policy must not silently enable a legacy device. */
}

static int lis_opencl_verbose(void)
{
    const char *v = getenv("LIS_OPENCL_VERBOSE");
    return v && !strcmp(v, "1");
}

/* Generic host-staged SpMV is not the resident solver. Keep the costly
 * path explicitly opt-in, and never create a one-shot production context
 * outside a solve. The software-device CI build retains its old probe. */
static inline int lis_opencl_generic_allowed(int scoped,int cpu_only,
    const char *policy,int multi,int software_test)
{
    if(cpu_only) return 0;
    if(software_test) return 1;
    return scoped && (multi || (policy && !strcmp(policy,"1")));
}

/* Capability first, then reported compute units only as a tie-breaker.
 * CU counts are not comparable performance measurements across vendors. */
static inline int lis_opencl_device_better(int language,int api,cl_uint cu,
    int old_language,int old_api,cl_uint old_cu)
{
    return language>old_language || (language==old_language &&
        (api>old_api || (api==old_api && cu>old_cu)));
}

static const char *lis_opencl_build_option(int version)
{
    switch (version) {
    case 310: return "-cl-std=CL3.1";
    case 300: return "-cl-std=CL3.0";
    case 200: return "-cl-std=CL2.0";
    case 120: return "-cl-std=CL1.2";
    default: return NULL;
    }
}

static int lis_opencl_version_string(const lis_cl_api *cl, cl_device_id device, cl_device_info key)
{
    size_t bytes = 0;
    char *value;
    unsigned major, minor;
    int result = 0;
    if (cl->clGetDeviceInfo(device, key, 0, NULL, &bytes) != CL_SUCCESS || !bytes)
        return 0;
    value = malloc(bytes);
    if (!value) return 0;
    if (cl->clGetDeviceInfo(device, key, bytes, value, NULL) == CL_SUCCESS &&
        value[bytes-1] == '\0' &&
        sscanf(value, key == CL_DEVICE_VERSION ? "OpenCL %u.%u" :
               "OpenCL C %u.%u", &major, &minor) == 2 &&
        major <= 99 && minor <= 9)
        result = (int)(100 * major + 10 * minor);
    free(value);
    return result;
}

static int lis_opencl_api_version(const lis_cl_api *cl, cl_device_id device)
{
    cl_version version = 0;
    int text = lis_opencl_version_string(cl, device, CL_DEVICE_VERSION);
    /* The numeric query was introduced in 3.0 (or extended versioning).
     * Legacy runtimes may return success with an unrelated integer.
     * Prefer their required version string; never promote an inconsistent
     * numeric report above the version advertised in that string. */
    if (text > 0 && text < 300) return text;
    if (cl->clGetDeviceInfo(device, CL_DEVICE_NUMERIC_VERSION, sizeof(version),
                        &version, NULL) == CL_SUCCESS) {
        unsigned major=CL_VERSION_MAJOR(version), minor=CL_VERSION_MINOR(version);
        if (major>=3 && major<=99 && minor<=9) {
            int numeric=(int)(100*major+10*minor);
            if (!text || numeric==text) return numeric;
        }
    }
    return text;
}

static unsigned lis_opencl_languages(const lis_cl_api *cl, cl_device_id device, int api)
{
    unsigned mask = 0;
    size_t bytes = 0, i;
    cl_name_version *versions;
    int legacy;
    if (api >= 300) {
        if (cl->clGetDeviceInfo(device, CL_DEVICE_OPENCL_C_ALL_VERSIONS,
                            0, NULL, &bytes) != CL_SUCCESS || !bytes ||
            bytes % sizeof(*versions) != 0)
            return 0;
        versions = malloc(bytes);
        if (!versions) return 0;
        if (cl->clGetDeviceInfo(device, CL_DEVICE_OPENCL_C_ALL_VERSIONS,
                            bytes, versions, NULL) == CL_SUCCESS) {
            for (i = 0; i < bytes / sizeof(*versions); ++i) {
                if (strncmp(versions[i].name, "OpenCL C",
                            sizeof(versions[i].name)) == 0)
                    mask |= lis_opencl_language_bit(
                        CL_VERSION_MAJOR(versions[i].version),
                        CL_VERSION_MINOR(versions[i].version));
            }
        }
        free(versions);
        return mask;
    }
    legacy = lis_opencl_version_string(cl, device, CL_DEVICE_OPENCL_C_VERSION);
    if (legacy >= 120) mask |= LIS_CL_C12;
    if (legacy >= 200) mask |= LIS_CL_C20;
    return mask;
}

/* Explicit ordinal among compatible devices in ICD enumeration order.
 * No MPI calls or collectives: ranks can set this independently. */
static int lis_opencl_device_ordinal(long *ordinal)
{
    const char *v=getenv("LIS_OPENCL_DEVICE");
    char *end;
    *ordinal=-1;
    if(!v || !strcmp(v,"auto")) return 1;
    if(!strcmp(v,"local-rank")) {
        v=getenv("OMPI_COMM_WORLD_LOCAL_RANK");
        if(!v) v=getenv("MPI_LOCALRANKID");
        if(!v) v=getenv("SLURM_LOCALID");
    }
    if(!v || *v<'0' || *v>'9') return 0;
    errno=0;
    *ordinal=strtol(v,&end,10);
    return !errno && !*end && *ordinal>=0;
}

/* Buffer uploads copy native scalar/index bytes. Reject unsupported host
 * layouts and devices of opposite endianness instead of silently
 * interpreting CSR indices or packed factors incorrectly. */
static inline int lis_opencl_host_layout(cl_bool *little)
{
    uint32_t marker=UINT32_C(0x01020304);
    uint64_t bits=0;
    double one=1.0;
    unsigned char bytes[4];
    if(CHAR_BIT!=8 || sizeof(int)!=sizeof(cl_int) || sizeof(int)!=4 ||
       sizeof(double)!=sizeof(cl_double) || sizeof(double)!=8 ||
       FLT_RADIX!=2 || DBL_MANT_DIG!=53 || DBL_MAX_EXP!=1024) return 0;
    memcpy(bytes,&marker,sizeof(bytes));
    memcpy(&bits,&one,sizeof(bits));
    if(bits!=UINT64_C(0x3ff0000000000000)) return 0;
    if(bytes[0]==4 && bytes[1]==3 && bytes[2]==2 && bytes[3]==1)
        *little=CL_TRUE;
    else if(bytes[0]==1 && bytes[1]==2 && bytes[2]==3 && bytes[3]==4)
        *little=CL_FALSE;
    else return 0;
    return 1;
}

/* Check allocation sizes before multiplying, without assuming the width of
 * size_t relative to cl_uint. Leave the output unchanged on overflow. */
static inline int lis_opencl_size_mul(uintmax_t count,size_t item_bytes,size_t *bytes)
{
    if(!bytes || (item_bytes && count>SIZE_MAX/item_bytes)) return 0;
    *bytes=item_bytes?(size_t)count*item_bytes:0;
    return 1;
}

static lis_opencl_device lis_opencl_select_gpu_ordinal(const lis_cl_api *cl,long requested)
{
    cl_uint np = 0, nd = 0, i, j, selected_cu=0;
    size_t bytes;
    cl_platform_id *platforms = NULL;
    cl_device_id *devices = NULL;
    lis_opencl_device selected = {0};
    /* CI-only build flag: use a CPU OpenCL device to exercise actual kernels
     * on hosted runners. Production builds always select a GPU. */
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
    const cl_device_type device_type = CL_DEVICE_TYPE_CPU;
#else
    const cl_device_type device_type = CL_DEVICE_TYPE_GPU;
#endif
    cl_device_fp_config fp64;
    cl_bool available, compiler, host_little, device_little;
    int minimum = lis_opencl_minimum(), api, language;
    long ordinal, seen=0;
    if (!cl->handle || !lis_opencl_host_layout(&host_little)) return selected;
    ordinal=requested;
    if (requested==-2 && !lis_opencl_device_ordinal(&ordinal)) {
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid device selection\n");
        return selected;
    }
    if (!minimum) {
        if (lis_opencl_verbose())
            fprintf(stderr, "LIS OpenCL: invalid LIS_OPENCL_MIN_VERSION\n");
        return selected;
    }
    if (cl->clGetPlatformIDs(0, NULL, &np) != CL_SUCCESS || !np)
        return selected;
    if (!lis_opencl_size_mul(np,sizeof(*platforms),&bytes))
        return selected;
    platforms = malloc(bytes);
    if (!platforms)
        return selected;
    if (cl->clGetPlatformIDs(np, platforms, NULL) != CL_SUCCESS)
        goto done;

    for (i = 0; i < np; ++i) {
        if (cl->clGetDeviceIDs(platforms[i], device_type, 0,
                           NULL, &nd) != CL_SUCCESS || !nd)
            continue;
        if (!lis_opencl_size_mul(nd,sizeof(*devices),&bytes))
            continue;
        devices = malloc(bytes);
        if (!devices)
            break;
        if (cl->clGetDeviceIDs(platforms[i], device_type,
                           nd, devices, NULL) == CL_SUCCESS) {
            for (j = 0; j < nd; ++j) {
                if (cl->clGetDeviceInfo(devices[j], CL_DEVICE_AVAILABLE,
                                    sizeof(available), &available, NULL) != CL_SUCCESS ||
                    !available ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_COMPILER_AVAILABLE,
                                    sizeof(compiler), &compiler, NULL) != CL_SUCCESS ||
                    !compiler ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_DOUBLE_FP_CONFIG,
                                    sizeof(fp64), &fp64, NULL) != CL_SUCCESS || !fp64 ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_ENDIAN_LITTLE,
                                    sizeof(device_little), &device_little, NULL) != CL_SUCCESS ||
                    device_little!=host_little)
                    continue;
                api = lis_opencl_api_version(cl, devices[j]);
                if (api < minimum) continue;
                language = lis_opencl_choose_language(
                    lis_opencl_languages(cl, devices[j], api), minimum);
                if (!language) continue;
                if (ordinal>=0) {
                    if (seen==ordinal) {
                        selected.device=devices[j];
                        selected.api_version=api;
                        selected.c_version=language;
                        free(devices);
                        devices=NULL;
                        goto done;
                    }
                    if(seen<LONG_MAX) ++seen;
                    continue;
                }
                {
                    cl_uint cu=0;
                    if(cl->clGetDeviceInfo(devices[j],CL_DEVICE_MAX_COMPUTE_UNITS,
                        sizeof(cu),&cu,NULL)!=CL_SUCCESS) cu=0;
                    if(lis_opencl_device_better(language,api,cu,
                        selected.c_version,selected.api_version,selected_cu)) {
                        selected.device=devices[j];
                        selected.api_version=api;
                        selected.c_version=language;
                        selected_cu=cu;
                    }
                }
            }
        }
        free(devices);
        devices = NULL;
    }
done:
    free(platforms);
    return selected;
}

static lis_opencl_device lis_opencl_select_gpu(const lis_cl_api *cl)
{
    return lis_opencl_select_gpu_ordinal(cl,-2);
}

typedef struct {
    cl_mem ptr,idx,val,order,scale;
    int *offset;
    int levels,mode;
    size_t coeff_bytes;
    cl_mem batch_offset;
    size_t batch_local;
    int batch_hybrid;
} lis_opencl_tri;
typedef struct {
    lis_opencl_tri tri[2];
    cl_mem diag, in_map, out_map, in_scale, out_scale, work;
    cl_kernel level, map, batch, cooperative;
    int n, ready, batch_hybrid, batch_auto, batch_decided, cooperative_enabled;
    size_t full_local[2],hybrid_local[2],cooperative_local,cooperative_launches;
    size_t direct_applies,direct_level_launches;
    size_t direct_batch_launches,direct_batched_levels;
    lis_cl_command_api cmd_api;
    lis_cl_command_buffer cmd;
    lis_cl_sync_point cmd_last;
    cl_event cmd_event;
    cl_mem cmd_in,cmd_out;
    int cmd_policy,cmd_checked,cmd_recording,cmd_has_sync;
    size_t cmd_records,cmd_replays,cmd_fallbacks,cmd_busy,cmd_kernels;
} lis_opencl_ilu;

typedef struct {
    int n,nc;
    int diag_packed,prolong_packed,block_packed,block_size,block_count;
    int restrict_rank_one;
    size_t coeff_bytes;
    double omega;
    cl_mem ptr,idx,val,diag,prolong_ptr,prolong_cols,prolong;
    cl_mem restrict_ptr,restrict_rows,restrict_val;
    cl_mem rhs,x,ax,block_lu,block_pivots,block_valid;
} lis_opencl_amg_level;
typedef struct {
    int ready,nlevels,smooth_steps;
    lis_opencl_amg_level level[LIS_OPENCL_MFAMG_MAX_LEVELS];
    cl_kernel smooth,restrict_kernel,prolong,block,coarse_kernel;
    cl_kernel restrict_fused,smooth_fused;
    size_t smooth_fused_calls;
    size_t restrict_direct_calls,restrict_fused_calls;
    cl_mem coarse_lu,coarse_pivots,coarse_failed;
    size_t coarse_gpu_calls,coarse_cpu_calls;
    int sparse_passes,star_core,star_leaves;
    size_t sparse_calls,star_calls;
    lis_cl_command_api cmd_api;
    lis_cl_command_buffer cmd;
    lis_cl_sync_point cmd_last;
    cl_event cmd_event;
    cl_mem cmd_in,cmd_out;
    int cmd_policy,cmd_checked,cmd_recording,cmd_has_sync;
    size_t cmd_records,cmd_replays,cmd_fallbacks,cmd_busy,cmd_kernels;
    cl_kernel star_leaf,star_core_rhs,star_leaf_rhs,star_scatter,star_check;
    cl_mem star_core_rows,star_leaf_rows,star_partner,star_di,star_dc,star_f,star_g;
    cl_mem star_work,star_rhs,star_sol;
    double *coarse_rhs,*coarse_x;
    void *context;
    lis_opencl_mfamg_coarse_fn coarse;
} lis_opencl_amg;

/* Host elapsed times, not device event times. Inclusive nested phases are
 * intentionally reported separately; no extra queue synchronization. */
static inline double lis_opencl_spmv_tune_now(void);
enum {
    LIS_CL_PROF_DISCOVERY, LIS_CL_PROF_CONTEXT, LIS_CL_PROF_BASE_PROGRAM,
    LIS_CL_PROF_OPTIONAL_PROGRAM, LIS_CL_PROF_PRECON, LIS_CL_PROF_TRIAL,
    LIS_CL_PROF_BUFFERS, LIS_CL_PROF_PREPARE, LIS_CL_PROF_ITERATIONS,
    LIS_CL_PROF_TUNE, LIS_CL_PROF_READBACK, LIS_CL_PROF_CERTIFY,
    LIS_CL_PROF_TRIAL_CLEANUP, LIS_CL_PROF_DESTROY, LIS_CL_PROF_COUNT
};
typedef struct {
    int enabled, accepted, init_phase;
    double started, init_started, seconds[LIS_CL_PROF_COUNT];
    unsigned char invalid[LIS_CL_PROF_COUNT];
} lis_opencl_profile;

static inline double lis_opencl_profile_now(const lis_opencl_profile *p)
{
    return p->enabled ? lis_opencl_spmv_tune_now() : -1.0;
}

static inline void lis_opencl_profile_add(lis_opencl_profile *p,int phase,
                                         double start,double end)
{
    if(!p->enabled) return;
    if(!isfinite(start) || !isfinite(end) || start<0 || end<start ||
       !isfinite(p->seconds[phase]+(end-start))) p->invalid[phase]=1;
    else p->seconds[phase]+=end-start;
}

static inline void lis_opencl_profile_stop(lis_opencl_profile *p,int phase,double start)
{
    if(p->enabled) lis_opencl_profile_add(p,phase,start,lis_opencl_profile_now(p));
}

static inline void lis_opencl_profile_begin(lis_opencl_profile *p)
{
    const char *enabled;
    if(p->enabled) return;
    enabled=getenv("LIS_OPENCL_PROFILE");
    if(!enabled || strcmp(enabled,"1")) return;
    p->enabled=1;p->init_phase=-1;
    p->started=lis_opencl_profile_now(p);
}

static inline void lis_opencl_profile_switch(lis_opencl_profile *p,int *phase,
                                              double *start,int next)
{
    double now;
    if(!p->enabled) return;
    now=lis_opencl_profile_now(p);
    if(*phase>=0) lis_opencl_profile_add(p,*phase,*start,now);
    *phase=next;*start=now;
}

static inline void lis_opencl_profile_report(const lis_opencl_profile *p,double end)
{
    static const char *names[LIS_CL_PROF_COUNT]={
        "discovery_s","context_queue_s","base_program_s","optional_program_s",
        "gpu_precon_setup_s","trial_s","buffers_s","optional_prepare_s",
        "iterations_s","tune_s","readback_s","cpu_certify_s",
        "trial_cleanup_s","destroy_s"
    };
    int i;
    double total;
    if(!p->enabled) return;
    total=isfinite(p->started) && isfinite(end) && p->started>=0 && end>=p->started?
          end-p->started:-1.0;
    fprintf(stderr,"LIS OpenCL: profile status=%s total_s=%.9g",
            p->accepted?"accepted":"rejected",total);
    for(i=0;i<LIS_CL_PROF_COUNT;++i)
        fprintf(stderr," %s=%.9g",names[i],p->invalid[i]?-1.0:p->seconds[i]);
    fputc('\n',stderr);
}

/* Zero-initialize before first use; destroy once at end of the scope.
 * Each state belongs to one calling thread. No borrowed host pointers are
 * retained: byte-for-byte snapshots allow safe reuse even with mutable CSR.
 */
/* A cached tuning result owns exact CSR snapshots, never borrowed pointers.
 * Structure-only mode caches a performance choice, not numerical data. */
static inline int lis_opencl_tune_key_mode(const char *policy)
{
    if(!policy) return 0;
    if(!strcmp(policy,"1")) return 1;
    return !strcmp(policy,"structure")?2:0;
}
typedef struct {
    unsigned char *shadow[3];
    size_t sizes[3];
    int valid, fused, subgroup, mode, key_mode;
} lis_opencl_tune_snapshot;

static inline void lis_opencl_tune_snapshot_free(lis_opencl_tune_snapshot *t)
{
    int i;
    for(i=0;i<3;++i) free(t->shadow[i]);
    memset(t,0,sizeof(*t));
}

typedef struct {
    lis_cl_api cl;
    lis_opencl_profile profile;
    int cache_allowed;
    lis_opencl_tune_snapshot prior_tune;
    lis_opencl_ilu ilu;
    lis_opencl_amg amg;
    cl_device_id device;
    cl_context context;
    cl_command_queue queue;
    cl_program program, optional_program;
    int optional_checked,optional_enqueued;
    cl_kernel kernel, spmv_group, spmv_vector;
    size_t spmv_local,spmv_vector_local,spmv_vector_lanes,spmv_vector_calls;
    int spmv_vector_checked,spmv_vector_rows;
    int tune_cached,tune_cached_fused,tune_cached_mode,tune_cached_n;
    size_t tune_cached_uploads;
    int spmv_policy, spmv_group_checked;
    size_t spmv_scalar_calls, spmv_group_calls;
    cl_kernel vec_update, vec_reduce, jacobi, vec_xpay, vec_pair, bicg_direction;
    cl_kernel cg_pair_jacobi, bicg_direction_jacobi;
    size_t bicg_jacobi_calls;
    cl_kernel cg_spmv_dot;
    size_t cg_spmv_dot_local;
    cl_kernel bicg_spmv_dots;
    size_t bicg_spmv_dots_local,bicg_spmv_dots_calls;
    cl_mem reduction[2];
    size_t reduction_bytes, reduction_local;
    cl_kernel axpy_norm;
    cl_kernel cgs4_dot,cgs4_finish,cgs4_update;
    size_t cgs4_dot_local,cgs4_finish_local,cgs2_reads,gmres_update_launches,gmres_reused_norm_reads;
    size_t axpy_norm_local,axpy_norm_calls;
    cl_kernel dot_pair;
    size_t dot_pair_local, dot_pair_calls;
    cl_kernel dot_norm;
    size_t dot_norm_local;
    cl_kernel dot_norm_scaled;
    size_t dot_norm_scaled_local, dot_norm_scaled_calls;
    int subgroup_policy, subgroup_checked;
    cl_program subgroup_program;
    cl_kernel subgroup_dot, subgroup_pair;
    size_t subgroup_dot_local, subgroup_pair_local;
    size_t subgroup_dot_calls, subgroup_pair_calls, subgroup_fallbacks;
    cl_mem buffers[5];
    size_t sizes[5];
    unsigned char *shadow[3];
    int valid[3];
    double *result;
    int disabled;
    int api_version, c_version;
    size_t matrix_uploads;
} lis_opencl_state;

/* One idle entry for the process. A solver exclusively owns the context
 * while using it; no queue, kernels, factors or mutable device buffers are
 * cached. A try-lock never waits behind a driver call. */
#ifdef LIS_CL_CONTEXT_CACHE
typedef struct {
    lis_cl_api cl;
    cl_device_id device;
    cl_context context;
    cl_program program, optional_program;
    int api_version,c_version;
    lis_opencl_tune_snapshot tune;
} lis_opencl_idle_context;
static lis_opencl_idle_context lis_opencl_idle;
static atomic_flag lis_opencl_idle_lock=ATOMIC_FLAG_INIT;

static inline int lis_opencl_cache_lock(void)
{ return !atomic_flag_test_and_set_explicit(&lis_opencl_idle_lock,memory_order_acquire); }
static inline void lis_opencl_cache_unlock(void)
{ atomic_flag_clear_explicit(&lis_opencl_idle_lock,memory_order_release); }

static inline void lis_opencl_idle_release(lis_opencl_idle_context *c)
{
    if(c->optional_program) c->cl.clReleaseProgram(c->optional_program);
    if(c->program) c->cl.clReleaseProgram(c->program);
    if(c->context) c->cl.clReleaseContext(c->context);
    lis_opencl_tune_snapshot_free(&c->tune);
    lis_cl_unload(&c->cl);
    memset(c,0,sizeof(*c));
}

static inline void lis_opencl_cache_clear(void)
{
    lis_opencl_idle_context old;
    if(!lis_opencl_cache_lock()) return;
    old=lis_opencl_idle;memset(&lis_opencl_idle,0,sizeof(lis_opencl_idle));
    lis_opencl_cache_unlock();
    lis_opencl_idle_release(&old);
}

static inline int lis_opencl_cache_enabled(const lis_opencl_state *s)
{
    const char *on=getenv("LIS_OPENCL_CONTEXT_CACHE"),*il=getenv("LIS_OPENCL_SPIRV");
    return s->cache_allowed && on && !strcmp(on,"1") && (!il || !*il);
}

static inline int lis_opencl_cache_take_impl(lis_opencl_state *s,int enabled)
{
    lis_opencl_idle_context c;
    if(!enabled || !lis_opencl_cache_lock()) return 0;
    if(!lis_opencl_idle.context || lis_opencl_idle.device!=s->device ||
       lis_opencl_idle.cl.handle!=s->cl.handle ||
       lis_opencl_idle.api_version!=s->api_version || lis_opencl_idle.c_version!=s->c_version) {
        lis_opencl_cache_unlock();return 0;
    }
    c=lis_opencl_idle;memset(&lis_opencl_idle,0,sizeof(lis_opencl_idle));
    lis_opencl_cache_unlock();
    lis_cl_unload(&s->cl);s->cl=c.cl;
    s->context=c.context;s->program=c.program;s->optional_program=c.optional_program;
    s->optional_checked=c.optional_program!=NULL;s->prior_tune=c.tune;
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: context cache hit\n");
    return 1;
}

static inline int lis_opencl_cache_take(lis_opencl_state *s)
{ return lis_opencl_cache_take_impl(s,lis_opencl_cache_enabled(s)); }

static inline void lis_opencl_cache_put_impl(lis_opencl_state *s,int enabled,int save_tune)
{
    lis_opencl_idle_context old,c={0};
    size_t bytes=0;
    int i,slots=save_tune==2?2:3,save=save_tune && s->tune_cached &&
               s->tune_cached_uploads==s->matrix_uploads;
    if(!enabled || !s->profile.accepted || !s->context ||
       !s->program || !lis_opencl_cache_lock()) return;
    c.cl=s->cl;c.device=s->device;c.context=s->context;c.program=s->program;
    c.optional_program=s->optional_program;c.api_version=s->api_version;c.c_version=s->c_version;
    /* Exact cache key; cap retained host memory at 128 MiB. No hash collision. */
    for(i=0;i<slots && save;++i) {
        if(!s->valid[i] || !s->shadow[i] || s->sizes[i]>128u*1024u*1024u-bytes) save=0;
        else bytes+=s->sizes[i];
    }
    if(save) {
        c.tune.valid=1;c.tune.key_mode=save_tune;c.tune.fused=s->tune_cached_fused;
        c.tune.subgroup=s->subgroup_policy;c.tune.mode=s->tune_cached_mode;
        for(i=0;i<3;++i) c.tune.sizes[i]=s->sizes[i];
        for(i=0;i<slots;++i) {
            c.tune.shadow[i]=s->shadow[i];s->shadow[i]=NULL;
        }
    }
    old=lis_opencl_idle;lis_opencl_idle=c;
    memset(&s->cl,0,sizeof(s->cl));s->context=NULL;s->program=s->optional_program=NULL;
    lis_opencl_cache_unlock();
    lis_opencl_idle_release(&old);
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: context cache stored\n");
}
static inline void lis_opencl_cache_put(lis_opencl_state *s)
{
    const char *tune=getenv("LIS_OPENCL_TUNE_CACHE");
    lis_opencl_cache_put_impl(s,lis_opencl_cache_enabled(s),lis_opencl_tune_key_mode(tune));
}
#else
static inline void lis_opencl_cache_clear(void) {}
static inline int lis_opencl_cache_take(lis_opencl_state *s) { (void)s;return 0; }
static inline void lis_opencl_cache_put(lis_opencl_state *s) { (void)s; }
#endif

static inline int lis_opencl_tune_snapshot_match(const lis_opencl_state *s,int fused,int key_mode)
{
    const lis_opencl_tune_snapshot *t=&s->prior_tune;
    int i,slots=key_mode==2?2:3;
    if(!key_mode || !t->valid || t->key_mode!=key_mode || t->fused!=fused ||
       t->subgroup!=s->subgroup_policy) return 0;
    for(i=0;i<3;++i)
        if(!s->valid[i] || !s->shadow[i] || t->sizes[i]!=s->sizes[i]) return 0;
    for(i=0;i<slots;++i)
        if(!t->shadow[i] || memcmp(t->shadow[i],s->shadow[i],s->sizes[i])) return 0;
    return 1;
}

static void lis_opencl_ilu_cmd_release(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;
    if(p->cmd_event) s->cl.clReleaseEvent(p->cmd_event);
    if(p->cmd) p->cmd_api.release(p->cmd);
    if(p->cmd_in) s->cl.clReleaseMemObject(p->cmd_in);
    if(p->cmd_out) s->cl.clReleaseMemObject(p->cmd_out);
    p->cmd_event=NULL;p->cmd=NULL;p->cmd_in=p->cmd_out=NULL;
    p->cmd_recording=p->cmd_has_sync=0;
}

static void lis_opencl_ilu_destroy(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;
    int k;
    lis_opencl_ilu_cmd_release(s);
    for(k=0;k<2;++k) {
        lis_opencl_tri *t=&p->tri[k];
        if(t->ptr) s->cl.clReleaseMemObject(t->ptr);
        if(t->idx) s->cl.clReleaseMemObject(t->idx);
        if(t->val) s->cl.clReleaseMemObject(t->val);
        if(t->order) s->cl.clReleaseMemObject(t->order);
        if(t->scale) s->cl.clReleaseMemObject(t->scale);
        if(t->batch_offset) s->cl.clReleaseMemObject(t->batch_offset);
        free(t->offset);
    }
    if(p->diag) s->cl.clReleaseMemObject(p->diag);
    if(p->in_map) s->cl.clReleaseMemObject(p->in_map);
    if(p->out_map) s->cl.clReleaseMemObject(p->out_map);
    if(p->in_scale) s->cl.clReleaseMemObject(p->in_scale);
    if(p->out_scale) s->cl.clReleaseMemObject(p->out_scale);
    if(p->work) s->cl.clReleaseMemObject(p->work);
    if(p->level) s->cl.clReleaseKernel(p->level);
    if(p->map) s->cl.clReleaseKernel(p->map);
    if(p->batch) s->cl.clReleaseKernel(p->batch);
    if(p->cooperative) s->cl.clReleaseKernel(p->cooperative);
    memset(p,0,sizeof(*p));
}

/* The command buffer holds references to its recorded kernels and memory.
 * Release it before releasing any hierarchy buffer. */
static void lis_opencl_amg_cmd_release(lis_opencl_state *s)
{
    lis_opencl_amg *p=&s->amg;
    if(p->cmd_event) s->cl.clReleaseEvent(p->cmd_event);
    if(p->cmd) p->cmd_api.release(p->cmd);
    if(p->cmd_in) s->cl.clReleaseMemObject(p->cmd_in);
    if(p->cmd_out) s->cl.clReleaseMemObject(p->cmd_out);
    p->cmd_event=NULL;p->cmd=NULL;p->cmd_in=p->cmd_out=NULL;
    p->cmd_recording=p->cmd_has_sync=0;
}

static void lis_opencl_amg_destroy(lis_opencl_state *s)
{
    lis_opencl_amg *p=&s->amg;
    int i,j;
    lis_opencl_amg_cmd_release(s);
    for(i=0;i<p->nlevels;++i) {
        lis_opencl_amg_level *l=&p->level[i];
        cl_mem mem[]={l->ptr,l->idx,l->val,l->diag,l->prolong_ptr,l->prolong_cols,
            l->prolong,l->restrict_ptr,l->restrict_rows,l->restrict_val,l->rhs,l->x,l->ax,
            l->block_lu,l->block_pivots,l->block_valid};
        for(j=0;j<(int)(sizeof(mem)/sizeof(mem[0]));++j)
            if(mem[j]) s->cl.clReleaseMemObject(mem[j]);
    }
    if(p->smooth) s->cl.clReleaseKernel(p->smooth);
    if(p->smooth_fused) s->cl.clReleaseKernel(p->smooth_fused);
    if(p->block) s->cl.clReleaseKernel(p->block);
    if(p->restrict_kernel) s->cl.clReleaseKernel(p->restrict_kernel);
    if(p->restrict_fused) s->cl.clReleaseKernel(p->restrict_fused);
    if(p->prolong) s->cl.clReleaseKernel(p->prolong);
    if(p->coarse_kernel) s->cl.clReleaseKernel(p->coarse_kernel);
    if(p->coarse_lu) s->cl.clReleaseMemObject(p->coarse_lu);
    if(p->coarse_pivots) s->cl.clReleaseMemObject(p->coarse_pivots);
    if(p->coarse_failed) s->cl.clReleaseMemObject(p->coarse_failed);
    {
        cl_kernel kernels[]={p->star_leaf,p->star_core_rhs,p->star_leaf_rhs,p->star_scatter,p->star_check};
        cl_mem buffers[]={p->star_core_rows,p->star_leaf_rows,p->star_partner,p->star_di,p->star_dc,
            p->star_f,p->star_g,p->star_work,p->star_rhs,p->star_sol};
        for(j=0;j<(int)(sizeof(kernels)/sizeof(kernels[0]));++j)
            if(kernels[j]) s->cl.clReleaseKernel(kernels[j]);
        for(j=0;j<(int)(sizeof(buffers)/sizeof(buffers[0]));++j)
            if(buffers[j]) s->cl.clReleaseMemObject(buffers[j]);
    }
    free(p->coarse_rhs);free(p->coarse_x);
    memset(p,0,sizeof(*p));
}

static void lis_opencl_state_destroy(lis_opencl_state *s)
{
    int i,finished=1;
    double started=lis_opencl_profile_now(&s->profile);
    if (s->queue) finished=s->cl.clFinish(s->queue)==CL_SUCCESS;
    lis_opencl_ilu_destroy(s);
    lis_opencl_amg_destroy(s);
    for (i = 0; i < 5; ++i)
        if (s->buffers[i]) s->cl.clReleaseMemObject(s->buffers[i]);
    for (i = 0; i < 2; ++i)
        if (s->reduction[i]) s->cl.clReleaseMemObject(s->reduction[i]);
    if (s->jacobi) s->cl.clReleaseKernel(s->jacobi);
    if (s->vec_xpay) s->cl.clReleaseKernel(s->vec_xpay);
    if (s->vec_pair) s->cl.clReleaseKernel(s->vec_pair);
    if (s->cg_pair_jacobi) s->cl.clReleaseKernel(s->cg_pair_jacobi);
    if (s->cg_spmv_dot) s->cl.clReleaseKernel(s->cg_spmv_dot);
    if (s->bicg_spmv_dots) s->cl.clReleaseKernel(s->bicg_spmv_dots);
    if (s->bicg_direction) s->cl.clReleaseKernel(s->bicg_direction);
    if (s->bicg_direction_jacobi) s->cl.clReleaseKernel(s->bicg_direction_jacobi);
    if (s->vec_update) s->cl.clReleaseKernel(s->vec_update);
    if (s->subgroup_dot) s->cl.clReleaseKernel(s->subgroup_dot);
    if (s->subgroup_pair) s->cl.clReleaseKernel(s->subgroup_pair);
    if (s->subgroup_program) s->cl.clReleaseProgram(s->subgroup_program);
    if (s->dot_pair) s->cl.clReleaseKernel(s->dot_pair);
    if (s->dot_norm) s->cl.clReleaseKernel(s->dot_norm);
    if (s->dot_norm_scaled) s->cl.clReleaseKernel(s->dot_norm_scaled);
    if (s->axpy_norm) s->cl.clReleaseKernel(s->axpy_norm);
    if (s->cgs4_dot) s->cl.clReleaseKernel(s->cgs4_dot);
    if (s->cgs4_finish) s->cl.clReleaseKernel(s->cgs4_finish);
    if (s->cgs4_update) s->cl.clReleaseKernel(s->cgs4_update);
    if (s->vec_reduce) s->cl.clReleaseKernel(s->vec_reduce);
    if (s->spmv_vector) s->cl.clReleaseKernel(s->spmv_vector);
    if (s->spmv_group) s->cl.clReleaseKernel(s->spmv_group);
    if (s->kernel) s->cl.clReleaseKernel(s->kernel);
    if (s->queue && s->cl.clReleaseCommandQueue(s->queue)!=CL_SUCCESS) finished=0;
    if(finished) lis_opencl_cache_put(s);
    if (s->optional_program) s->cl.clReleaseProgram(s->optional_program);
    if (s->program) s->cl.clReleaseProgram(s->program);
    if (s->context) s->cl.clReleaseContext(s->context);
    for (i = 0; i < 3; ++i) free(s->shadow[i]);
    free(s->result);
    lis_opencl_tune_snapshot_free(&s->prior_tune);
    lis_cl_unload(&s->cl);
    if(s->profile.enabled) {
        double end=lis_opencl_profile_now(&s->profile);
        lis_opencl_profile_add(&s->profile,LIS_CL_PROF_DESTROY,started,end);
        lis_opencl_profile_report(&s->profile,end);
    }
    memset(s, 0, sizeof(*s));
}

/* Optional offline module is explicitly supplied by the user. Header
 * carries a source-revision fingerprint (not a signature or trust proof).
 * Never load an untrusted module. Default remains embedded OpenCL C. */
static inline uint32_t lis_opencl_source_fingerprint(void)
{
    const unsigned char *p=(const unsigned char *)lis_opencl_csr_source;
    uint32_t hash=UINT32_C(2166136261);
    while(*p) { hash^=*p++;hash*=UINT32_C(16777619); }
    return hash;
}

static cl_program lis_opencl_try_il(lis_opencl_state *s,const char *path)
{
    static const struct { const char *name;cl_uint args; } required[]={
        {"csr_spmv",6},
        {"csr_spmv_group",7},
        {"lis_vec_update",5},
        {"lis_halo_spmv",8},
        {"lis_halo_gather",4},
        {"lis_halo_scatter",4},
        {"lis_vec_xpay",4},
        {"lis_vec_pair",6},
        {"lis_bicg_direction",6},
        {"lis_vec_reduce",6},
        {"lis_dot_pair",8},
        {"lis_jacobi",4},
        {"lis_ilu_level",10},
        {"lis_ilu_map",6},
        {"lis_amg_smooth",8},
        {"lis_amg_block",13},
        {"lis_amg_coarse_lu",6},
        {"lis_star_leaf",9},
        {"lis_star_core_rhs",7},
        {"lis_star_leaf_rhs",7},
        {"lis_star_scatter",4},
        {"lis_star_check",7},
        {"lis_amg_restrict",8},
        {"lis_amg_prolong",7}
    };
    FILE *f=NULL;
    unsigned char *data=NULL;
    char versions[4096]={0};
    long length;
    uint32_t hash;
    cl_uint bits=0,args;
    cl_program program=NULL;
    cl_kernel k=NULL;
    cl_int err;
    size_t i;
    if(!path || !*path || s->api_version<210 ||
       !s->cl.clCreateProgramWithIL || !s->cl.clGetKernelInfo ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_ADDRESS_BITS,sizeof(bits),&bits,NULL)!=CL_SUCCESS ||
       bits!=64 ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_IL_VERSION,sizeof(versions)-1,versions,NULL)!=CL_SUCCESS ||
       !strstr(versions,"SPIR-V_1.")) return NULL;
    f=fopen(path,"rb");
    if(!f) goto fail;
    if(fseek(f,0,SEEK_END) || (length=ftell(f))<32 || length>16*1024*1024 ||
       (length-12)%4 || fseek(f,0,SEEK_SET)) goto fail;
    data=malloc((size_t)length);
    if(!data || fread(data,1,(size_t)length,f)!=(size_t)length) goto fail;
    if(memcmp(data,"LISSPV1",8)) goto fail;
    hash=(uint32_t)data[8]|((uint32_t)data[9]<<8)|((uint32_t)data[10]<<16)|((uint32_t)data[11]<<24);
    if(hash!=lis_opencl_source_fingerprint() ||
       memcmp(data+12,"\x03\x02\x23\x07",4)) goto fail;
    program=s->cl.clCreateProgramWithIL(s->context,data+12,(size_t)length-12,&err);
    if(err!=CL_SUCCESS || !program ||
       s->cl.clBuildProgram(program,1,&s->device,NULL,NULL,NULL)!=CL_SUCCESS) goto fail;
    for(i=0;i<sizeof(required)/sizeof(required[0]);++i) {
        k=s->cl.clCreateKernel(program,required[i].name,&err);
        if(err!=CL_SUCCESS || !k ||
           s->cl.clGetKernelInfo(k,CL_KERNEL_NUM_ARGS,sizeof(args),&args,NULL)!=CL_SUCCESS ||
           args!=required[i].args) goto fail;
        s->cl.clReleaseKernel(k);k=NULL;
    }
    fclose(f);free(data);
    return program;
fail:
    if(k) s->cl.clReleaseKernel(k);
    if(program) s->cl.clReleaseProgram(program);
    if(f) fclose(f);
    free(data);
    return NULL;
}

/* Bounded diagnostic strings: no driver string is a format string, and
 * control characters cannot create false certification records. */
static void lis_opencl_device_text(lis_opencl_state *s,cl_device_info param,char *out,size_t cap)
{
    size_t i;
    if(!cap) return;
    memset(out,0,cap);
    if(s->cl.clGetDeviceInfo(s->device,param,cap-1,out,NULL)!=CL_SUCCESS || !out[0]) {
        snprintf(out,cap,"unknown");
        return;
    }
    out[cap-1]='\0';
    for(i=0;out[i];++i)
        if((unsigned char)out[i]<32 || (unsigned char)out[i]==127) out[i]=' ';
}

static void lis_opencl_report_device(lis_opencl_state *s)
{
    char vendor[256],name[256],driver[256];
    cl_device_type type=0;
    if(s->cl.clGetDeviceInfo(s->device,CL_DEVICE_TYPE,sizeof(type),&type,NULL)!=CL_SUCCESS)
        type=0;
    lis_opencl_device_text(s,CL_DEVICE_VENDOR,vendor,sizeof(vendor));
    lis_opencl_device_text(s,CL_DEVICE_NAME,name,sizeof(name));
    lis_opencl_device_text(s,CL_DRIVER_VERSION,driver,sizeof(driver));
    fprintf(stderr,"LIS OpenCL: device type=%s vendor=%s name=%s driver=%s\n",
            (type&CL_DEVICE_TYPE_GPU)?"GPU":(type&CL_DEVICE_TYPE_CPU)?"CPU":"other",
            vendor,name,driver);
}

/* Keep failed discovery local to this state. A new solve or device slot
 * can still retry, so no process-wide negative cache is needed. The two
 * discovery callbacks also allow tests without an installed runtime. */
static int lis_opencl_state_init_ordinal_impl(lis_opencl_state *s,long requested,
    int (*load)(lis_cl_api *),
    lis_opencl_device (*select_device)(const lis_cl_api *,long))
{
    lis_opencl_device selected;
    cl_device_id device;
    cl_int err;
    const char *source = lis_opencl_csr_source;
    const char *option;
    if (s->disabled) return 0;
    if (s->context) return s->queue && s->program && s->kernel;
    {
        const char *policy=getenv("LIS_OPENCL_SPMV");
        const char *reduce=getenv("LIS_OPENCL_REDUCE");
        s->subgroup_policy=0;
        if(reduce && (!strcmp(reduce,"subgroup") || !strcmp(reduce,"auto"))) s->subgroup_policy=1;
        else if(reduce && strcmp(reduce,"portable")) {
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid reduction policy; using portable\n");
        }
        /* Scalar remains the default until real hardware tuning is available. */
        s->spmv_policy=0;
        if(policy && !strcmp(policy,"group")) s->spmv_policy=1;
        else if(policy && !strcmp(policy,"auto")) s->spmv_policy=2;
        else if(policy && !strcmp(policy,"vector")) s->spmv_policy=3;
        else if(policy && strcmp(policy,"scalar")) {
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid SpMV policy\n");
            return 0;
        }
    }
    lis_opencl_profile_switch(&s->profile,&s->profile.init_phase,
        &s->profile.init_started,LIS_CL_PROF_DISCOVERY);
    if (!load(&s->cl)) {
        if (lis_opencl_verbose()) fprintf(stderr, "LIS OpenCL: runtime unavailable\n");
        goto unavailable;
    }
    selected = select_device(&s->cl,requested);
    device = selected.device;
    if (!device) goto unavailable;
    s->device = device;
    s->api_version = selected.api_version;
    s->c_version = selected.c_version;
    option = lis_opencl_build_option(s->c_version);
    if (!option) return 0;
    if (lis_opencl_verbose()) {
        fprintf(stderr, "LIS OpenCL: API %d.%d, compiler %s, FP64\n",
                s->api_version / 100, (s->api_version % 100) / 10, option);
        lis_opencl_report_device(s);
    }
    lis_opencl_profile_switch(&s->profile,&s->profile.init_phase,
        &s->profile.init_started,LIS_CL_PROF_CONTEXT);
    if(!lis_opencl_cache_take(s)) {
        s->context = s->cl.clCreateContext(NULL, 1, &device, NULL, NULL, &err);
        if (err != CL_SUCCESS || !s->context) return 0;
    }
    if (s->api_version >= 200) {
        if (!s->cl.clCreateCommandQueueWithProperties) return 0;
        s->queue = s->cl.clCreateCommandQueueWithProperties(s->context, device,
                                                       NULL, &err);
    }
    else
        s->queue = s->cl.clCreateCommandQueue(s->context, device, 0, &err);
    if (err != CL_SUCCESS || !s->queue) return 0;
    lis_opencl_profile_switch(&s->profile,&s->profile.init_phase,
        &s->profile.init_started,LIS_CL_PROF_BASE_PROGRAM);
    if(s->program) {
        s->kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
        return err==CL_SUCCESS && s->kernel!=NULL;
    }
    {
        const char *il=getenv("LIS_OPENCL_SPIRV");
        if(il && *il) {
            s->program=lis_opencl_try_il(s,il);
            if(s->program) {
                s->kernel=s->cl.clCreateKernel(s->program,"csr_spmv",&err);
                if(err==CL_SUCCESS && s->kernel) {
                    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: trusted offline SPIR-V module selected\n");
                    return 1;
                }
                if(s->kernel) s->cl.clReleaseKernel(s->kernel);
                s->cl.clReleaseProgram(s->program);
                s->kernel=NULL;s->program=NULL;
            }
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: SPIR-V unavailable or rejected; building source\n");
        }
    }
    s->program = s->cl.clCreateProgramWithSource(s->context, 1, &source, NULL, &err);
    if (err != CL_SUCCESS || !s->program) return 0;
    err = s->cl.clBuildProgram(s->program, 1, &device, option, NULL, NULL);
    if (err != CL_SUCCESS) {
        if (lis_opencl_verbose()) {
            size_t bytes = 0;
            fprintf(stderr, "LIS OpenCL: build failed (%d), %s\n", err, option);
            if (s->cl.clGetProgramBuildInfo(s->program, device, CL_PROGRAM_BUILD_LOG,
                                      0, NULL, &bytes) == CL_SUCCESS &&
                bytes && bytes <= 65536) {
                char *log = malloc(bytes);
                if (log) {
                    if (s->cl.clGetProgramBuildInfo(s->program, device, CL_PROGRAM_BUILD_LOG,
                                              bytes, log, NULL) == CL_SUCCESS) {
                        log[bytes-1] = '\0';
                        fprintf(stderr, "%s\n", log);
                    }
                    free(log);
                }
            }
        }
        return 0;
    }
    s->kernel = s->cl.clCreateKernel(s->program, "csr_spmv", &err);
    return err == CL_SUCCESS && s->kernel != NULL;

unavailable:
    /* No context or queue has been created. Drop the loader reference
     * now; the normal state destructor remains safe and resets disabled. */
    lis_cl_unload(&s->cl);
    s->disabled=1;
    return 0;
}

static int lis_opencl_state_init_ordinal(lis_opencl_state *s,long requested)
{
    int ok=lis_opencl_state_init_ordinal_impl(s,requested,lis_cl_load,
                                              lis_opencl_select_gpu_ordinal);
    if(s->profile.enabled && s->profile.init_phase>=0)
        lis_opencl_profile_switch(&s->profile,&s->profile.init_phase,
            &s->profile.init_started,-1);
    return ok;
}

static int lis_opencl_state_init(lis_opencl_state *s)
{
    return lis_opencl_state_init_ordinal(s,-2);
}

/* Compile experimental kernels only on demand. A compiler failure is cached
 * for this solve-scoped context and must not invalidate the baseline program.
 * The offline module is baseline-only; optional kernels use embedded source. */
static inline int lis_opencl_optional_init(lis_opencl_state *s)
{
    const char *source=lis_opencl_csr_source;
    const char *standard;
    char options[96];
    cl_program p;
    cl_int err;
    double started;
    if(s->optional_checked) return s->optional_program!=NULL;
    s->optional_checked=1;
    standard=lis_opencl_build_option(s->c_version);
    if(!s->context || !standard || !s->cl.clCreateProgramWithSource ||
       !s->cl.clBuildProgram || !s->cl.clReleaseProgram) return 0;
    if(snprintf(options,sizeof(options),"%s -DLIS_OPENCL_OPTIONAL_KERNELS=1",standard)>=(int)sizeof(options)) return 0;
    started=lis_opencl_profile_now(&s->profile);
    p=s->cl.clCreateProgramWithSource(s->context,1,&source,NULL,&err);
    if(err==CL_SUCCESS && p &&
       s->cl.clBuildProgram(p,1,&s->device,options,NULL,NULL)==CL_SUCCESS) {
        lis_opencl_profile_stop(&s->profile,LIS_CL_PROF_OPTIONAL_PROGRAM,started);
        s->optional_program=p;
        return 1;
    }
    if(p) s->cl.clReleaseProgram(p);
    lis_opencl_profile_stop(&s->profile,LIS_CL_PROF_OPTIONAL_PROGRAM,started);
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: optional program unavailable; using baseline kernels\n");
    return 0;
}

static inline cl_kernel lis_opencl_optional_kernel(lis_opencl_state *s,const char *name,cl_int *err)
{
    cl_kernel k;
    if(!lis_opencl_optional_init(s)) { *err=CL_INVALID_PROGRAM; return NULL; }
    k=s->cl.clCreateKernel(s->optional_program,name,err);
    if(*err!=CL_SUCCESS) { if(k) s->cl.clReleaseKernel(k); return NULL; }
    return k;
}

/* Mark an attempted enqueue conservatively, even if the driver returns
 * an error. Never retry a mutating operation after this boundary. */
static inline cl_int lis_opencl_optional_enqueue(lis_opencl_state *s,cl_kernel k,
    const size_t *global,const size_t *local)
{
    s->optional_enqueued=1;
    return s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,global,local,0,NULL,NULL);
}

static inline int lis_opencl_optional_fallback(lis_opencl_state *s,const char *name)
{
    if(s->optional_enqueued) return 0;
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: %s preparation failed; using baseline\n",name);
    return 1;
}

static int lis_opencl_reserve(lis_opencl_state *s, int slot, size_t bytes)
{
    cl_int err;
    cl_mem buffer;
    void *host = NULL;
    if (s->buffers[slot] && s->sizes[slot] == bytes) return 1;
    if (slot < 3 || slot == 4) {
        host = malloc(bytes);
        if (!host) return 0;
    }
    buffer = s->cl.clCreateBuffer(s->context,
        slot == 4 ? CL_MEM_WRITE_ONLY : CL_MEM_READ_ONLY,
        bytes, NULL, &err);
    if (err != CL_SUCCESS || !buffer) {
        if (buffer) s->cl.clReleaseMemObject(buffer);
        free(host);
        return 0;
    }
    if (s->buffers[slot]) s->cl.clReleaseMemObject(s->buffers[slot]);
    s->buffers[slot] = buffer;
    s->sizes[slot] = bytes;
    if (slot < 3) {
        free(s->shadow[slot]);
        s->shadow[slot] = host;
        s->valid[slot] = 0;
    } else if (slot == 4) {
        free(s->result);
        s->result = host;
    }
    return 1;
}

static int lis_opencl_upload_matrix(lis_opencl_state *s, int slot,
                                    const void *host)
{
    size_t bytes = s->sizes[slot];
    if (s->valid[slot] && memcmp(s->shadow[slot], host, bytes) == 0)
        return 1;
    if (s->cl.clEnqueueWriteBuffer(s->queue, s->buffers[slot], CL_TRUE,
                            0, bytes, host, 0, NULL, NULL) != CL_SUCCESS)
        return 0;
    memcpy(s->shadow[slot], host, bytes);
    if(slot==0) s->spmv_vector_rows=0;
    s->valid[slot] = 1;
    ++s->matrix_uploads;
    return 1;
}

/* Enqueue SpMV directly between device vectors. The caller has already
 * uploaded a valid CSR matrix into slots 0..2. Vectors are distinct buffers
 * in this context, each containing at least n doubles. No host transfer.
 */
/* Pick a power-of-two local size within the kernel, dimension and
 * local-memory limits. No vendor-specific subgroup assumption. */
static inline size_t lis_opencl_local_width(lis_opencl_state *s,cl_kernel kernel,size_t cap,size_t item_bytes)
{
    size_t maximum,local=1,*items=NULL,bytes;
    cl_uint dims;
    cl_ulong memory,used;
    cl_int err;
    if(s->cl.clGetKernelWorkGroupInfo(kernel,s->device,CL_KERNEL_WORK_GROUP_SIZE,
          sizeof(maximum),&maximum,NULL)!=CL_SUCCESS || !maximum ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_DIMENSIONS,
          sizeof(dims),&dims,NULL)!=CL_SUCCESS || !dims ||
       !lis_opencl_size_mul(dims,sizeof(*items),&bytes) ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_LOCAL_MEM_SIZE,
          sizeof(memory),&memory,NULL)!=CL_SUCCESS ||
       s->cl.clGetKernelWorkGroupInfo(kernel,s->device,CL_KERNEL_LOCAL_MEM_SIZE,
          sizeof(used),&used,NULL)!=CL_SUCCESS || used>=memory)
        return 0;
    items=malloc(bytes);
    if(!items) return 0;
    err=s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_SIZES,
                                bytes,items,NULL);
    if(err==CL_SUCCESS && items[0]<maximum) maximum=items[0];
    free(items);
    if(err!=CL_SUCCESS || !maximum || !item_bytes || memory-used<item_bytes) return 0;
    if((memory-used)/item_bytes<maximum)
        maximum=(size_t)((memory-used)/item_bytes);
    while(local<=cap/2 && local<=maximum/2) local*=2;
    return local;
}

static inline int lis_opencl_spmv_group_init(lis_opencl_state *s)
{
    cl_int err;
    if(s->spmv_group_checked) return s->spmv_local>=2;
    s->spmv_group_checked=1;
    s->spmv_group=s->cl.clCreateKernel(s->program,"csr_spmv_group",&err);
    if(err!=CL_SUCCESS || !s->spmv_group) return 0;
    s->spmv_local=lis_opencl_local_width(s,s->spmv_group,128,sizeof(cl_double));
    return s->spmv_local>=2;
}

/* Single policy decision shared by the standalone SpMV and fused CG path.
 * Auto retains the existing conservative mean-row-length threshold. */
static inline int lis_opencl_spmv_wants_group(const lis_opencl_state *s,int n)
{
    return s && n>0 && (s->spmv_policy==1 || (s->spmv_policy==2 &&
           s->sizes[1]/sizeof(cl_int)/(size_t)n>=64));
}

/* Select a power-of-two lane count from the row-length distribution.
 * Median nonempty row length limits wasted lanes for highly skewed CSR.
 * Long rows are still handled by a strided loop. This is a conservative
 * candidate heuristic, not a measured performance guarantee. */
static inline size_t lis_opencl_spmv_vector_width(const int *ptr,int n,size_t local)
{
    size_t hist[sizeof(size_t)*CHAR_BIT]={0},seen=0,cumulative=0,width=1;
    int i;
    unsigned b;
    if(!ptr || n<=0 || !local) return 1;
    for(i=0;i<n;++i) {
        size_t count;
        if(ptr[i]<0 || ptr[i+1]<ptr[i]) return 1;
        count=(size_t)(ptr[i+1]-ptr[i]);
        if(!count) continue;
        b=0;
        while(count>1) { count>>=1; ++b; }
        ++hist[b]; ++seen;
    }
    if(!seen) return 1;
    for(b=0;b<sizeof(hist)/sizeof(hist[0]);++b) {
        cumulative+=hist[b];
        if(cumulative>=seen/2+seen%2) break;
        if(width<=local/2) width*=2;
    }
    return width;
}

static inline int lis_opencl_spmv_vector_init(lis_opencl_state *s,int n)
{
    cl_int err;
    size_t preferred=0,cap=128;
    if(!s->spmv_vector_checked) {
        s->spmv_vector_checked=1;
        s->spmv_vector=lis_opencl_optional_kernel(s,"csr_spmv_vector",&err);
        if(!s->spmv_vector) return 0;
        if(s->cl.clGetKernelWorkGroupInfo(s->spmv_vector,s->device,
           CL_KERNEL_PREFERRED_WORK_GROUP_SIZE_MULTIPLE,sizeof(preferred),&preferred,NULL)==CL_SUCCESS &&
           preferred && preferred<=SIZE_MAX/4) cap=4*preferred;
        s->spmv_vector_local=lis_opencl_local_width(s,s->spmv_vector,cap,sizeof(cl_double));
    }
    if(s->spmv_vector_local<2) return 0;
    if(s->spmv_vector_rows!=n) {
        s->spmv_vector_lanes=lis_opencl_spmv_vector_width((const int *)s->shadow[0],n,s->spmv_vector_local);
        s->spmv_vector_rows=n;
    }
    return s->spmv_vector_lanes>=2;
}

static inline int lis_opencl_spmv_allows_fusion(const lis_opencl_state *s,int n)
{
    return s && s->spmv_policy!=3 && !lis_opencl_spmv_wants_group(s,n);
}

static inline int lis_opencl_spmv_device(lis_opencl_state *s, int n,
                                         cl_mem x, cl_mem y)
{
    cl_int rows = (cl_int)n;
    size_t global, local=0;
    cl_kernel kernel;
    int i, group=0,vector=0;
    size_t lanes=1;
    if (!s || s->disabled || n <= 0 || !x || !y || x == y ||
        !s->kernel || !s->queue ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        s->sizes[0] != ((size_t)n + 1) * sizeof(cl_int))
        return 0;
    for (i = 0; i < 3; ++i)
        if (!s->buffers[i] || !s->valid[i]) return 0;
    /* In auto mode use a conservative mean-row-length threshold; no speedup is assumed. */
    if(lis_opencl_spmv_wants_group(s,n)) {
        if(lis_opencl_spmv_group_init(s) && (size_t)n<=(size_t)-1/s->spmv_local) {
            group=1; local=s->spmv_local;
        } else if(s->spmv_policy==1) return 0;
    }
    if(s->spmv_policy==3 && lis_opencl_spmv_vector_init(s,n)) {
        lanes=s->spmv_vector_lanes;local=s->spmv_vector_local;
        if((size_t)n<=(SIZE_MAX-(local-1))/lanes) vector=1;
    }
    kernel=vector?s->spmv_vector:group?s->spmv_group:s->kernel;
    if (s->cl.clSetKernelArg(kernel, 0, sizeof(rows), &rows) != CL_SUCCESS)
        return 0;
    for (i = 0; i < 3; ++i)
        if (s->cl.clSetKernelArg(kernel, (cl_uint)i + 1,
                                 sizeof(cl_mem), &s->buffers[i]) != CL_SUCCESS)
            return 0;
    if (s->cl.clSetKernelArg(kernel, 4, sizeof(x), &x) != CL_SUCCESS ||
        s->cl.clSetKernelArg(kernel, 5, sizeof(y), &y) != CL_SUCCESS)
        return 0;
    global=(size_t)n*(group?local:1);
    if(vector) {
        cl_int width=(cl_int)lanes;
        global=(((size_t)n*lanes+local-1)/local)*local;
        if(s->cl.clSetKernelArg(kernel,6,sizeof(width),&width)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,7,local*sizeof(cl_double),NULL)!=CL_SUCCESS) return 0;
    } else if(group && s->cl.clSetKernelArg(kernel,6,local*sizeof(cl_double),NULL)!=CL_SUCCESS)
        return 0;
    if(s->cl.clEnqueueNDRangeKernel(s->queue,kernel,1,NULL,&global,
                      (group || vector)?&local:NULL,0,NULL,NULL)!=CL_SUCCESS) return 0;
    if(vector) ++s->spmv_vector_calls;
    else if(group) ++s->spmv_group_calls;
    else ++s->spmv_scalar_calls;
    return 1;
}

/* Requires valid unsplit local CSR (zero-based indices, n rows, np columns).
 * The host int and double representations must match OpenCL int/double.
 * An OpenCL failure disables this state until destroyed, leaving y intact.
 */
static int lis_opencl_csr_spmv_local(lis_opencl_state *s, int n, int np, int nnz,
                                     const int *ptr, const int *idx,
                                     const double *val, const double *x,
                                     double *y)
{
    size_t sizes[5];
    int i;
    if (s->disabled || n <= 0 || np < n || nnz <= 0 ||
        !ptr || !idx || !val || !x || !y ||
        sizeof(int) != sizeof(cl_int) || sizeof(double) != sizeof(cl_double))
        return 0;
    if ((size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)np > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double))
        return 0;

    /* A valid local CSR may reference imported MPI ghost columns. */
    if (ptr[0] != 0 || ptr[n] != nnz) return 0;
    for (i=0;i<n;++i) if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz) return 0;
    for (i=0;i<nnz;++i) if(idx[i]<0 || idx[i]>=np) return 0;
    if (!lis_opencl_state_init(s)) goto fail;
    sizes[0] = ((size_t)n + 1) * sizeof(cl_int);
    sizes[1] = (size_t)nnz * sizeof(cl_int);
    sizes[2] = (size_t)nnz * sizeof(cl_double);
    sizes[3] = (size_t)np * sizeof(cl_double);
    sizes[4] = (size_t)n * sizeof(cl_double);

    for (i = 0; i < 5; ++i)
        if (!lis_opencl_reserve(s, i, sizes[i])) goto fail;
    if (!lis_opencl_upload_matrix(s, 0, ptr) ||
        !lis_opencl_upload_matrix(s, 1, idx) ||
        !lis_opencl_upload_matrix(s, 2, val))
        goto fail;
    if (s->cl.clEnqueueWriteBuffer(s->queue, s->buffers[3], CL_TRUE,
                            0, sizes[3], x, 0, NULL, NULL) != CL_SUCCESS)
        goto fail;
    if (!lis_opencl_spmv_device(s, n, s->buffers[3], s->buffers[4]))
        goto fail;
    if (s->cl.clEnqueueReadBuffer(s->queue, s->buffers[4], CL_TRUE, 0, sizes[4],
                            s->result, 0, NULL, NULL) != CL_SUCCESS)
        goto fail;
    memcpy(y, s->result, sizes[4]);
    return 1;

fail:
    lis_opencl_state_destroy(s);
    s->disabled = 1;
    return 0;
}
static inline int lis_opencl_csr_spmv_cached(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *x,double *y)
{
    return lis_opencl_csr_spmv_local(s,n,n,nnz,ptr,idx,val,x,y);
}
/* Internal device-resident BLAS API. A future GPU solver owns vector cl_mem
 * objects (CL_MEM_READ_WRITE, at least n doubles), releases them before
 * destroying the state, and abandons its GPU solve on any failed operation.
 * Host vectors are never modified by these routines.
 */
static inline int lis_opencl_vec_update(lis_opencl_state *s, int n, int mode,
                                        double alpha, cl_mem x, cl_mem y)
{
    cl_int err, rows = (cl_int)n, op = (cl_int)mode;
    cl_double a = alpha;
    size_t global;
    if (!s || s->disabled || n < 0 || mode < 0 || mode > 2) return 0;
    if (!n) return 1;
    if (!x || !y || !lis_opencl_state_init(s)) return 0;
    if (!s->vec_update) {
        s->vec_update = s->cl.clCreateKernel(s->program, "lis_vec_update", &err);
        if (err != CL_SUCCESS || !s->vec_update) return 0;
    }
    global = (size_t)n;
    return s->cl.clSetKernelArg(s->vec_update, 0, sizeof(rows), &rows) == CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_update, 1, sizeof(op), &op) == CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_update, 2, sizeof(a), &a) == CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_update, 3, sizeof(x), &x) == CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_update, 4, sizeof(y), &y) == CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue, s->vec_update, 1, NULL,
                                      &global, NULL, 0, NULL, NULL) == CL_SUCCESS;
}

static inline int lis_opencl_vec_copy(lis_opencl_state *s, int n, cl_mem x, cl_mem y)
{
    return lis_opencl_vec_update(s, n, 0, 0.0, x, y);
}

static inline int lis_opencl_vec_scale(lis_opencl_state *s, int n, double a, cl_mem y)
{
    return lis_opencl_vec_update(s, n, 1, a, y, y);
}

static inline int lis_opencl_vec_axpy(lis_opencl_state *s, int n, double a,
                                      cl_mem x, cl_mem y)
{
    return lis_opencl_vec_update(s, n, 2, a, x, y);
}

/* Fused device-only updates reduce global-memory passes and queue launches.
 * Only used with disjoint solver-owned vectors. */
static inline int lis_opencl_vec_xpay(lis_opencl_state *s,int n,double beta,cl_mem x,cl_mem y)
{
    cl_int rows=n,err;
    cl_double b=beta;
    size_t global=(size_t)n;
    if(!s || s->disabled || n<0 || !isfinite(beta)) return 0;
    if(!n) return 1;
    if(!x || !y || x==y || !lis_opencl_state_init(s)) return 0;
    if(!s->vec_xpay) {
        s->vec_xpay=s->cl.clCreateKernel(s->program,"lis_vec_xpay",&err);
        if(err!=CL_SUCCESS || !s->vec_xpay) return 0;
    }
    return s->cl.clSetKernelArg(s->vec_xpay,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_xpay,1,sizeof(b),&b)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_xpay,2,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_xpay,3,sizeof(y),&y)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,s->vec_xpay,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_vec_pair(lis_opencl_state *s,int n,double alpha,
                                     cl_mem p,cl_mem q,cl_mem x,cl_mem r)
{
    cl_int rows=n,err;
    cl_double a=alpha;
    size_t global=(size_t)n;
    if(!s || s->disabled || n<0 || !isfinite(alpha)) return 0;
    if(!n) return 1;
    if(!p || !q || !x || !r || p==q || p==x || p==r || q==x || q==r ||
       x==r || !lis_opencl_state_init(s)) return 0;
    if(!s->vec_pair) {
        s->vec_pair=s->cl.clCreateKernel(s->program,"lis_vec_pair",&err);
        if(err!=CL_SUCCESS || !s->vec_pair) return 0;
    }
    return s->cl.clSetKernelArg(s->vec_pair,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,1,sizeof(a),&a)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,2,sizeof(p),&p)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,3,sizeof(q),&q)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,4,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->vec_pair,5,sizeof(r),&r)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,s->vec_pair,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

/* Fuse the CG solution/residual update with the exact native Jacobi
 * reciprocal. Only independent, solver-owned vectors are accepted. */
static inline int lis_opencl_cg_pair_jacobi(lis_opencl_state *s,int n,double alpha,
    cl_mem p,cl_mem q,cl_mem x,cl_mem r,cl_mem d,cl_mem z)
{
    cl_int rows=n,err;
    cl_double a=alpha;
    cl_mem v[]={p,q,x,r,d,z};
    size_t global=(size_t)n;
    int i,j;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || !isfinite(alpha)) return 0;
    if(!n) return 1;
    for(i=0;i<6;++i) {
        if(!v[i]) return 0;
        for(j=0;j<i;++j) if(v[i]==v[j]) return 0;
    }
    if(!lis_opencl_state_init(s)) return 0;
    if(!s->cg_pair_jacobi) {
        s->cg_pair_jacobi=lis_opencl_optional_kernel(s,"lis_cg_pair_jacobi",&err);
        if(err!=CL_SUCCESS || !s->cg_pair_jacobi) return 0;
    }
    if(s->cl.clSetKernelArg(s->cg_pair_jacobi,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->cg_pair_jacobi,1,sizeof(a),&a)!=CL_SUCCESS) return 0;
    for(i=0;i<6;++i)
        if(s->cl.clSetKernelArg(s->cg_pair_jacobi,(cl_uint)(i+2),sizeof(v[i]),&v[i])!=CL_SUCCESS) return 0;
    return lis_opencl_optional_enqueue(s,s->cg_pair_jacobi,&global,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_bicg_direction(lis_opencl_state *s,int n,
    double beta,double omega,cl_mem r,cl_mem q,cl_mem p)
{
    cl_int rows=n,err;
    cl_double b=beta,w=omega;
    size_t global=(size_t)n;
    if(!s || s->disabled || n<0 || !isfinite(beta) || !isfinite(omega)) return 0;
    if(!n) return 1;
    if(!r || !q || !p || r==q || r==p || q==p || !lis_opencl_state_init(s)) return 0;
    if(!s->bicg_direction) {
        s->bicg_direction=s->cl.clCreateKernel(s->program,"lis_bicg_direction",&err);
        if(err!=CL_SUCCESS || !s->bicg_direction) return 0;
    }
    return s->cl.clSetKernelArg(s->bicg_direction,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,1,sizeof(b),&b)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,2,sizeof(w),&w)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,3,sizeof(r),&r)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,4,sizeof(q),&q)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->bicg_direction,5,sizeof(p),&p)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,s->bicg_direction,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

/* Fuse the search-direction update (or first-iteration copy) with Jacobi.
 * First iteration must not read the uninitialized p or q buffers. */
static inline int lis_opencl_bicg_direction_jacobi(lis_opencl_state *s,int n,
    int first,double beta,double omega,cl_mem r,cl_mem q,cl_mem p,cl_mem d,cl_mem z)
{
    cl_int rows=n,initial=first,err;
    cl_double b=beta,w=omega;
    cl_mem v[]={r,q,p,d,z};
    size_t global=(size_t)n;
    int i,j;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || (first!=0 && first!=1) ||
       !isfinite(beta) || !isfinite(omega)) return 0;
    if(!n) return 1;
    for(i=0;i<5;++i) {
        if(!v[i]) return 0;
        for(j=0;j<i;++j) if(v[i]==v[j]) return 0;
    }
    if(!lis_opencl_state_init(s)) return 0;
    if(!s->bicg_direction_jacobi) {
        s->bicg_direction_jacobi=lis_opencl_optional_kernel(s,"lis_bicg_direction_jacobi",&err);
        if(err!=CL_SUCCESS || !s->bicg_direction_jacobi) return 0;
    }
    if(s->cl.clSetKernelArg(s->bicg_direction_jacobi,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->bicg_direction_jacobi,1,sizeof(initial),&initial)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->bicg_direction_jacobi,2,sizeof(b),&b)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->bicg_direction_jacobi,3,sizeof(w),&w)!=CL_SUCCESS) return 0;
    for(i=0;i<5;++i)
        if(s->cl.clSetKernelArg(s->bicg_direction_jacobi,(cl_uint)(i+4),sizeof(v[i]),&v[i])!=CL_SUCCESS) return 0;
    if(lis_opencl_optional_enqueue(s,s->bicg_direction_jacobi,&global,NULL)!=CL_SUCCESS) return 0;
    ++s->bicg_jacobi_calls;
    return 1;
}

/* Probe the optional compiler in an isolated program once per solve.
 * Restrict this first implementation to selected OpenCL C 3.x.
 * Portable DOT and stable hypot NRM2 never depend on this program. */
static inline void lis_opencl_subgroup_disable(lis_opencl_state *s)
{
    if(s->subgroup_dot) s->cl.clReleaseKernel(s->subgroup_dot);
    if(s->subgroup_pair) s->cl.clReleaseKernel(s->subgroup_pair);
    if(s->subgroup_program) s->cl.clReleaseProgram(s->subgroup_program);
    s->subgroup_dot=NULL;s->subgroup_pair=NULL;s->subgroup_program=NULL;
    s->subgroup_dot_local=s->subgroup_pair_local=0;
    s->subgroup_checked=1;
    ++s->subgroup_fallbacks;
}

static inline int lis_opencl_subgroup_init(lis_opencl_state *s)
{
    const char *source=lis_opencl_subgroup_source;
    cl_int err;
    if(!s->subgroup_policy) return 0;
    if(s->subgroup_checked) return s->subgroup_dot_local && s->subgroup_pair_local;
    s->subgroup_checked=1;
    if(s->c_version<300) goto fail;
    s->subgroup_program=s->cl.clCreateProgramWithSource(s->context,1,&source,NULL,&err);
    if(err!=CL_SUCCESS || !s->subgroup_program) goto fail;
    if(s->cl.clBuildProgram(s->subgroup_program,1,&s->device,
                           lis_opencl_build_option(s->c_version),NULL,NULL)!=CL_SUCCESS) goto fail;
    s->subgroup_dot=s->cl.clCreateKernel(s->subgroup_program,"lis_dot_subgroup",&err);
    if(err!=CL_SUCCESS || !s->subgroup_dot) goto fail;
    s->subgroup_pair=s->cl.clCreateKernel(s->subgroup_program,"lis_pair_subgroup",&err);
    if(err!=CL_SUCCESS || !s->subgroup_pair) goto fail;
    s->subgroup_dot_local=lis_opencl_local_width(s,s->subgroup_dot,128,sizeof(cl_double));
    s->subgroup_pair_local=lis_opencl_local_width(s,s->subgroup_pair,128,2*sizeof(cl_double));
    if(!s->subgroup_dot_local || !s->subgroup_pair_local) goto fail;
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: optional subgroup reductions enabled\n");
    return 1;
fail:
    lis_opencl_subgroup_disable(s);
    if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: subgroup reductions unavailable; using portable\n");
    return 0;
}

static inline int lis_opencl_reduction_init(lis_opencl_state *s)
{
    cl_int err;
    if(s->reduction_local) return 1;
    if(!s->vec_reduce) {
        s->vec_reduce=s->cl.clCreateKernel(s->program,"lis_vec_reduce",&err);
        if(err!=CL_SUCCESS || !s->vec_reduce) return 0;
    }
    s->reduction_local=lis_opencl_local_width(s,s->vec_reduce,128,sizeof(cl_double));
    return s->reduction_local!=0;
}

static inline int lis_opencl_reduction_reserve(lis_opencl_state *s, size_t groups)
{
    cl_mem a, b;
    cl_int err;
    size_t bytes;
    if (groups > (size_t)-1 / sizeof(cl_double)) return 0;
    bytes = groups * sizeof(cl_double);
    if (s->reduction_bytes >= bytes) return 1;
    a = s->cl.clCreateBuffer(s->context, CL_MEM_READ_WRITE, bytes, NULL, &err);
    if (err != CL_SUCCESS || !a) {
        if (a) s->cl.clReleaseMemObject(a);
        return 0;
    }
    b = s->cl.clCreateBuffer(s->context, CL_MEM_READ_WRITE, bytes, NULL, &err);
    if (err != CL_SUCCESS || !b) {
        if (b) s->cl.clReleaseMemObject(b);
        s->cl.clReleaseMemObject(a);
        return 0;
    }
    if (s->reduction[0]) s->cl.clReleaseMemObject(s->reduction[0]);
    if (s->reduction[1]) s->cl.clReleaseMemObject(s->reduction[1]);
    s->reduction[0] = a;
    s->reduction[1] = b;
    s->reduction_bytes = bytes;
    return 1;
}

/* No enqueue here: failures can safely disable an optimization before a
 * trial changes its recurrence. Reserve scratch before the first iteration. */
static inline int lis_opencl_optional_prepare(lis_opencl_state *s,cl_kernel *kernel,
    const char *name,size_t *local,size_t cap,size_t components,int n,size_t batches)
{
    cl_int err;
    size_t groups;
    if(!*kernel) *kernel=lis_opencl_optional_kernel(s,name,&err);
    if(!*kernel) return 0;
    if(!local) return 1;
    if(!*local) *local=lis_opencl_local_width(s,*kernel,cap,components*sizeof(cl_double));
    if(!*local || n<=0 || !components || !batches) return 0;
    groups=((size_t)n+2*(*local)-1)/(2*(*local));
    if(groups>(size_t)-1/components || groups*components>(size_t)-1/batches) return 0;
    return lis_opencl_reduction_reserve(s,groups*components*batches);
}

/* Every reduction pass is queued on GPU; only one scalar is read to host. */
static inline int lis_opencl_vec_reduce_impl(lis_opencl_state *s,int n,int norm,
    cl_mem x,cl_mem y,double *result,cl_kernel kernel,size_t local)
{
    cl_int count, mode;
    cl_double scalar;
    cl_mem inx = x, iny = y, out;
    size_t groups, global, block;
    int slot = 0;
    if (!s || s->disabled || n < 0 || !result || (norm != 0 && norm != 1))
        return 0;
    if (!n) { *result = 0.0; return 1; }
    if (!x || !y || !kernel || !local) return 0;
    block = 2 * local;
    groups = ((size_t)n + block - 1) / block;
    if (!lis_opencl_reduction_reserve(s, groups)) return 0;
    count = (cl_int)n;
    mode = (cl_int)norm;
    for (;;) {
        out = s->reduction[slot];
        global = groups * local;
        if (s->cl.clSetKernelArg(kernel, 0, sizeof(count), &count) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 1, sizeof(mode), &mode) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 2, sizeof(inx), &inx) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 3, sizeof(iny), &iny) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 4, sizeof(out), &out) != CL_SUCCESS ||
            s->cl.clSetKernelArg(kernel, 5, local * sizeof(cl_double), NULL) != CL_SUCCESS ||
            s->cl.clEnqueueNDRangeKernel(s->queue, kernel, 1, NULL,
                                        &global, &local, 0, NULL, NULL) != CL_SUCCESS)
            return 0;
        if (groups == 1) break;
        count = (cl_int)groups;
        groups = (groups + block - 1) / block;
        inx = iny = out;
        mode = (cl_int)(norm ? 3 : 2);
        slot = 1 - slot;
    }
    if (s->cl.clEnqueueReadBuffer(s->queue, out, CL_TRUE, 0, sizeof(scalar),
                                 &scalar, 0, NULL, NULL) != CL_SUCCESS) return 0;
    *result = scalar;
    return 1;
}

static inline int lis_opencl_vec_reduce(lis_opencl_state *s,int n,int norm,
    cl_mem x,cl_mem y,double *result)
{
    if(!s || s->disabled || n<0 || !result || (norm!=0 && norm!=1)) return 0;
    if(!n) { *result=0; return 1; }
    if(!x || !y || !lis_opencl_state_init(s)) return 0;
    /* NRM2 stays on the overflow-safe hypot tree. */
    if(!norm && lis_opencl_subgroup_init(s)) {
        if(lis_opencl_vec_reduce_impl(s,n,norm,x,y,result,s->subgroup_dot,s->subgroup_dot_local)) {
            ++s->subgroup_dot_calls;return 1;
        }
        /* Only scratch has been written; restart with original input. */
        lis_opencl_subgroup_disable(s);
    }
    return lis_opencl_reduction_init(s) &&
        lis_opencl_vec_reduce_impl(s,n,norm,x,y,result,s->vec_reduce,s->reduction_local);
}

static inline int lis_opencl_vec_dot(lis_opencl_state *s, int n, cl_mem x,
                                     cl_mem y, double *result)
{
    return lis_opencl_vec_reduce(s, n, 0, x, y, result);
}

static inline int lis_opencl_vec_nrm2(lis_opencl_state *s, int n, cl_mem x,
                                      double *result)
{
    return lis_opencl_vec_reduce(s, n, 1, x, x, result);
}
/* Fused update and norm. After enqueueing an update, any failure must
 * reject the enclosing transactional trial; never replay the update. */
static inline int lis_opencl_vec_axpy_norm(lis_opencl_state *s,int n,double alpha,
    cl_mem x,cl_mem y,double *norm)
{
    cl_int count=n,err;
    cl_double a=alpha,scalar;
    cl_mem out;
    size_t local,block,groups,global;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || !norm || !isfinite(alpha)) return 0;
    if(!n) { *norm=0; return 1; }
    if(!x || !y || x==y || !lis_opencl_state_init(s) ||
       !lis_opencl_reduction_init(s)) return 0;
    if(!s->axpy_norm) {
        s->axpy_norm=lis_opencl_optional_kernel(s,"lis_axpy_norm",&err);
        if(err!=CL_SUCCESS || !s->axpy_norm) return 0;
    }
    if(!s->axpy_norm_local)
        s->axpy_norm_local=lis_opencl_local_width(s,s->axpy_norm,s->reduction_local,sizeof(cl_double));
    local=s->axpy_norm_local;
    if(!local) return 0;
    block=2*local; groups=((size_t)n+block-1)/block; global=groups*local;
    if(!lis_opencl_reduction_reserve(s,groups)) return 0;
    /* Existing reduction starts in slot zero, so first pass writes slot one. */
    out=s->reduction[1];
    if(s->cl.clSetKernelArg(s->axpy_norm,0,sizeof(count),&count)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,1,sizeof(a),&a)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,2,sizeof(x),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,3,sizeof(y),&y)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,4,sizeof(out),&out)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(s->axpy_norm,5,local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
       lis_opencl_optional_enqueue(s,s->axpy_norm,&global,&local)!=CL_SUCCESS) return 0;
    if(groups==1) {
        if(s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,sizeof(scalar),&scalar,0,NULL,NULL)!=CL_SUCCESS) return 0;
        *norm=scalar;
    } else if(!lis_opencl_vec_reduce_impl(s,(int)groups,1,out,out,norm,
                                          s->vec_reduce,s->reduction_local)) return 0;
    ++s->axpy_norm_calls;
    return 1;
}

/* Two or four components, one device traversal and one blocking read. */
static inline int lis_opencl_vec_pair_reduce_impl(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,cl_mem z,cl_double *scalar,cl_kernel kernel,size_t local,size_t components)
{
    cl_int count,partial=0;
    cl_mem in,out;
    size_t block,groups,global;
    int slot=0;
    if(!s || s->disabled || n<=0 || !scalar || (components!=2 && components!=4)) return 0;
    if(!x || !y || !z || !kernel || !local) return 0;
    block=2*local;
    groups=((size_t)n+block-1)/block;
    if(groups>(size_t)-1/components || !lis_opencl_reduction_reserve(s,components*groups)) return 0;
    count=(cl_int)n;
    in=s->reduction[1];
    for(;;) {
        out=s->reduction[slot];global=groups*local;
        if(s->cl.clSetKernelArg(kernel,0,sizeof(count),&count)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,1,sizeof(partial),&partial)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,2,sizeof(x),&x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,3,sizeof(y),&y)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,4,sizeof(z),&z)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,5,sizeof(in),&in)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,6,sizeof(out),&out)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,7,components*local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
           lis_opencl_optional_enqueue(s,kernel,&global,&local)!=CL_SUCCESS)
            return 0;
        if(groups==1) break;
        count=(cl_int)groups;groups=(groups+block-1)/block;
        in=out;partial=1;slot=1-slot;
    }
    return s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,components*sizeof(*scalar),
                                      scalar,0,NULL,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_vec_dot_pair_impl(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,cl_mem z,double *first,double *second,cl_kernel kernel,size_t local)
{
    cl_double scalar[2];
    if(!s || s->disabled || n<0 || !first || !second || first==second) return 0;
    if(!n) { *first=*second=0; return 1; }
    if(!lis_opencl_vec_pair_reduce_impl(s,n,x,y,z,scalar,kernel,local,2)) return 0;
    *first=scalar[0];*second=scalar[1];
    return 1;
}

static inline int lis_opencl_vec_dot_pair(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,cl_mem z,double *first,double *second)
{
    cl_int err;
    if(!s || s->disabled || n<0 || !first || !second || first==second) return 0;
    if(!n) { *first=*second=0; return 1; }
    if(!x || !y || !z || !lis_opencl_state_init(s)) return 0;
    if(lis_opencl_subgroup_init(s)) {
        if(lis_opencl_vec_dot_pair_impl(s,n,x,y,z,first,second,s->subgroup_pair,s->subgroup_pair_local)) {
            ++s->subgroup_pair_calls;++s->dot_pair_calls;return 1;
        }
        lis_opencl_subgroup_disable(s);
    }
    if(!s->dot_pair) {
        s->dot_pair=s->cl.clCreateKernel(s->program,"lis_dot_pair",&err);
        if(err!=CL_SUCCESS || !s->dot_pair) return 0;
    }
    if(!s->dot_pair_local)
        s->dot_pair_local=lis_opencl_local_width(s,s->dot_pair,128,2*sizeof(cl_double));
    if(!lis_opencl_vec_dot_pair_impl(s,n,x,y,z,first,second,s->dot_pair,s->dot_pair_local)) return 0;
    ++s->dot_pair_calls;return 1;
}

/* Fused scalar SpMV + DOT, with a scratch-only reduction tree.
 * On failure the enclosing transactional CG trial is abandoned. */
static inline int lis_opencl_cg_spmv_dot(lis_opencl_state *s,int n,
    cl_mem p,cl_mem q,double *result)
{
    cl_int err,count=n,partial=0;
    cl_double scalar;
    cl_mem in,out;
    size_t local,block,groups,global;
    int i,slot=0;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<=0 || !p || !q || p==q || !result ||
       !s->kernel || !s->queue || !lis_opencl_spmv_allows_fusion(s,n) ||
       (size_t)n>=(size_t)-1/sizeof(cl_int) ||
       s->sizes[0]!=((size_t)n+1)*sizeof(cl_int)) return 0;
    for(i=0;i<3;++i) if(!s->buffers[i] || !s->valid[i]) return 0;
    if(!s->cg_spmv_dot) {
        s->cg_spmv_dot=lis_opencl_optional_kernel(s,"lis_cg_spmv_dot",&err);
        if(err!=CL_SUCCESS || !s->cg_spmv_dot) return 0;
    }
    if(!s->cg_spmv_dot_local)
        s->cg_spmv_dot_local=lis_opencl_local_width(s,s->cg_spmv_dot,128,sizeof(cl_double));
    local=s->cg_spmv_dot_local;
    if(!local) return 0;
    block=2*local;
    groups=((size_t)n+block-1)/block;
    if(!lis_opencl_reduction_reserve(s,groups)) return 0;
    in=s->reduction[1];
    for(;;) {
        out=s->reduction[slot];global=groups*local;
        if(s->cl.clSetKernelArg(s->cg_spmv_dot,0,sizeof(count),&count)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,1,sizeof(partial),&partial)!=CL_SUCCESS) return 0;
        for(i=0;i<3;++i)
            if(s->cl.clSetKernelArg(s->cg_spmv_dot,(cl_uint)(i+2),sizeof(cl_mem),&s->buffers[i])!=CL_SUCCESS) return 0;
        if(s->cl.clSetKernelArg(s->cg_spmv_dot,5,sizeof(p),&p)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,6,sizeof(q),&q)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,7,sizeof(in),&in)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,8,sizeof(out),&out)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(s->cg_spmv_dot,9,local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
           lis_opencl_optional_enqueue(s,s->cg_spmv_dot,&global,&local)!=CL_SUCCESS) return 0;
        if(groups==1) break;
        count=(cl_int)groups;groups=(groups+block-1)/block;
        in=out;partial=1;slot=1-slot;
    }
    if(s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,sizeof(scalar),&scalar,0,NULL,NULL)!=CL_SUCCESS) return 0;
    *result=scalar;
    ++s->spmv_scalar_calls;
    return 1;
}

/* Scalar SpMV with a distinct left vector. In the alpha step no squared
 * norm is needed; in the omega step both ordinary DOTs are reduced.
 * As in the separate DOT path, nonfinite results are rejected by the solver.
 * The caller owns distinct vectors and discards a failed transactional trial. */
static inline int lis_opencl_bicg_spmv_dots(lis_opencl_state *s,int n,int omega_step,
    cl_mem x,cl_mem left,cl_mem y,double *first,double *second)
{
    cl_int err,count=n,partial=0,mode=omega_step;
    cl_double scalar[2];
    cl_mem in,out,kargs[3]={x,left,y};
    size_t local,block,groups,global;
    int i,slot=0;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<=0 || (omega_step!=0 && omega_step!=1) ||
       !x || !left || !y || x==y || left==y || !first || !second || first==second ||
       !s->kernel || !s->queue || !lis_opencl_spmv_allows_fusion(s,n) ||
       (size_t)n>=(size_t)-1/sizeof(cl_int) ||
       s->sizes[0]!=((size_t)n+1)*sizeof(cl_int)) return 0;
    for(i=0;i<3;++i) if(!s->buffers[i] || !s->valid[i]) return 0;
    if(!s->bicg_spmv_dots) {
        s->bicg_spmv_dots=lis_opencl_optional_kernel(s,"lis_bicg_spmv_dots",&err);
        if(err!=CL_SUCCESS || !s->bicg_spmv_dots) return 0;
    }
    if(!s->bicg_spmv_dots_local)
        s->bicg_spmv_dots_local=lis_opencl_local_width(s,s->bicg_spmv_dots,128,2*sizeof(cl_double));
    local=s->bicg_spmv_dots_local;
    if(!local) return 0;
    block=2*local;
    groups=((size_t)n+block-1)/block;
    if(groups>(size_t)-1/2 || !lis_opencl_reduction_reserve(s,2*groups)) return 0;
    in=s->reduction[1];
    for(;;) {
        cl_kernel k=s->bicg_spmv_dots;
        out=s->reduction[slot];global=groups*local;
        if(s->cl.clSetKernelArg(k,0,sizeof(count),&count)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,1,sizeof(partial),&partial)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(mode),&mode)!=CL_SUCCESS) return 0;
        for(i=0;i<3;++i)
            if(s->cl.clSetKernelArg(k,(cl_uint)(i+3),sizeof(cl_mem),&s->buffers[i])!=CL_SUCCESS ||
               s->cl.clSetKernelArg(k,(cl_uint)(i+6),sizeof(cl_mem),&kargs[i])!=CL_SUCCESS) return 0;
        if(s->cl.clSetKernelArg(k,9,sizeof(in),&in)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,10,sizeof(out),&out)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,11,2*local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
           lis_opencl_optional_enqueue(s,k,&global,&local)!=CL_SUCCESS) return 0;
        if(groups==1) break;
        count=(cl_int)groups;groups=(groups+block-1)/block;
        in=out;partial=1;slot=1-slot;
    }
    if(s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,sizeof(scalar),scalar,0,NULL,NULL)!=CL_SUCCESS) return 0;
    *first=scalar[0];*second=scalar[1];
    ++s->spmv_scalar_calls;++s->bicg_spmv_dots_calls;
    return 1;
}

/* Optional CG-only, solve-local tuning of the complete p^T A p path.
 * No vendor IDs, profiling queue, persistent cache or extra vector allocation.
 * Every probe reads the same p, overwrites only q and reduction scratch,
 * and completes via the usual blocking scalar read. */
static inline double lis_opencl_spmv_tune_now(void)
{
#ifdef _WIN32
    LARGE_INTEGER counter,frequency;
    if(!QueryPerformanceFrequency(&frequency) || frequency.QuadPart<=0 ||
       !QueryPerformanceCounter(&counter)) return -1;
    return (double)counter.QuadPart/(double)frequency.QuadPart;
#else
    struct timespec ts;
#ifdef CLOCK_MONOTONIC
    if(clock_gettime(CLOCK_MONOTONIC,&ts)!=0) return -1;
#else
    if(timespec_get(&ts,TIME_UTC)!=TIME_UTC) return -1;
#endif
    return (double)ts.tv_sec+1e-9*(double)ts.tv_nsec;
#endif
}

/* A time budget is opt-in. Invalid values fail closed; zero preserves the
 * existing iteration budget. A blocking driver call cannot be preempted. */
static inline double lis_opencl_trial_deadline(const char *policy,double now)
{
    char *end;
    double seconds;
    if(!policy) return 0;
    errno=0;seconds=strtod(policy,&end);
    if(end==policy || *end || errno || !isfinite(seconds) || seconds<0) return -1;
    if(seconds==0) return 0;
    if(now<0 || !isfinite(now) || !isfinite(now+seconds)) return -1;
    return now+seconds;
}

static inline int lis_opencl_trial_expired(double deadline)
{
    double now;
    if(deadline<0) return 1;
    if(deadline==0) return 0;
    now=lis_opencl_spmv_tune_now();
    if(now>=0 && now<deadline) return 0;
    if(lis_opencl_verbose()) {
        fprintf(stderr,"LIS OpenCL: trial time budget exhausted; rejecting candidate\n");
        fflush(stderr);
    }
    return 1;
}

/* Modes: 0 scalar+DOT, 1 group+DOT, 2 fused scalar+DOT, 3 vector+DOT.
 * Keep the heuristic unless a measured candidate is at least 5% faster.
 * Invalid measurements cannot win. */
static inline int lis_opencl_spmv_tune_choice(const double t[4],int baseline)
{
    int i,best=baseline;
    if(baseline<0 || baseline>3) return 0;
    if(!(t[baseline]>0) || !isfinite(t[baseline])) return baseline;
    for(i=0;i<4;++i)
        if(t[i]>0 && isfinite(t[i]) && t[i]<t[best]) best=i;
    return t[best]<0.95*t[baseline]?best:baseline;
}

static inline double lis_opencl_spmv_tune_median(double a,double b,double c)
{
    if(!(a>0) || !(b>0) || !(c>0) ||
       !isfinite(a) || !isfinite(b) || !isfinite(c)) return -1;
    if(a>b) { double t=a;a=b;b=t; }
    if(b>c) { double t=b;b=c;c=t; }
    return a>b?a:b;
}

/* Both pilot proxies now measure the same operations. A factor-of-two
 * margin is deliberately conservative; omitted Krylov work and differing
 * convergence may still change the preferred device. */
static inline int lis_opencl_ilu_cpu_choice(double cpu,double gpu)
{
    return isfinite(cpu) && isfinite(gpu) && cpu>0 && gpu>0 && gpu/cpu>2.0;
}

static inline int lis_opencl_spmv_tune_probe(lis_opencl_state *s,int n,
    cl_mem p,cl_mem q,int mode,double *pq)
{
    s->spmv_policy=mode==1?1:mode==3?3:0;
    if(mode==2) return lis_opencl_cg_spmv_dot(s,n,p,q,pq);
    return lis_opencl_spmv_device(s,n,p,q) && lis_opencl_vec_dot(s,n,p,q,pq);
}

static inline int lis_opencl_cg_spmv_tune(lis_opencl_state *s,int n,
    cl_mem p,cl_mem q,int allow_fused,int *chosen)
{
    int previous=s->spmv_policy,baseline,mode,round,j,ok=0,probes=0;
    int requested_fused=allow_fused;
    int available[4]={1,0,allow_fused,0};
    double samples[4][3]={{-1,-1,-1},{-1,-1,-1},{-1,-1,-1},{-1,-1,-1}};
    double med[4],pq,start,end,total_start,total_end,deadline;
    size_t scalar=s->spmv_scalar_calls,group=s->spmv_group_calls,vector=s->spmv_vector_calls;
    const char *cache=getenv("LIS_OPENCL_TUNE_CACHE");
    size_t subgroup=s->subgroup_dot_calls;
    if(s->tune_cached && s->tune_cached_n==n && s->tune_cached_uploads==s->matrix_uploads &&
       s->tune_cached_fused==allow_fused) {
        *chosen=s->tune_cached_mode;
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: CG SpMV tune cached selected=%d\n",*chosen);
        return 1;
    }
    total_start=lis_opencl_spmv_tune_now();
    deadline=lis_opencl_trial_deadline(getenv("LIS_OPENCL_CG_SPMV_TUNE_MAX_SECONDS"),total_start);
    if(allow_fused && !lis_opencl_optional_prepare(s,&s->cg_spmv_dot,"lis_cg_spmv_dot",
            &s->cg_spmv_dot_local,128,1,n,1)) available[2]=allow_fused=0;
    available[1]=lis_opencl_spmv_group_init(s) && (size_t)n<=(size_t)-1/s->spmv_local;
    baseline=available[1] && lis_opencl_spmv_wants_group(s,n)?1:(allow_fused?2:0);
    *chosen=baseline;
    /* Do not pay for a full group-per-row probe when most nonempty rows
     * are very short relative to that device's chosen group width.
     * Never prune the existing baseline. */
    if(available[1] && baseline!=1 &&
       lis_opencl_spmv_vector_width((const int *)s->shadow[0],n,s->spmv_local)<s->spmv_local/4)
        available[1]=0;
    /* Prune a one-lane vector candidate and the equivalent
     * group-per-row geometry. */
    if(deadline>=0 && (deadline==0 || lis_opencl_spmv_tune_now()<deadline) &&
       lis_opencl_spmv_vector_init(s,n) && s->spmv_vector_lanes<s->spmv_vector_local &&
       (size_t)n<=(SIZE_MAX-(s->spmv_vector_local-1))/s->spmv_vector_lanes)
        available[3]=1;
    if(lis_opencl_tune_snapshot_match(s,requested_fused,lis_opencl_tune_key_mode(cache)) &&
       s->prior_tune.mode>=0 && s->prior_tune.mode<4 && available[s->prior_tune.mode]) {
        *chosen=s->prior_tune.mode;
        s->tune_cached=1;s->tune_cached_n=n;s->tune_cached_uploads=s->matrix_uploads;
        s->tune_cached_fused=requested_fused;s->tune_cached_mode=*chosen;
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: CG SpMV tune reused selected=%d\n",*chosen);
        ok=1;goto done;
    }
    if(total_start<0 || deadline<0) { ok=1;goto done; }
    /* Warm each available path once; rotate the order for three samples.
     * Budget checked between complete probes; incomplete candidates cannot win. */
    for(round=-1;round<3;++round) {
        for(j=0;j<4;++j) {
            mode=(j+(round<0?0:round))%4;
            if(!available[mode]) continue;
            start=lis_opencl_spmv_tune_now();
            if(deadline>0 && (start<0 || start>=deadline)) goto measured;
            if(!lis_opencl_spmv_tune_probe(s,n,p,q,mode,&pq)) {
                if(mode!=2 || !lis_opencl_optional_fallback(s,"CG SpMV tuning candidate")) goto done;
                available[2]=0;
                samples[2][0]=samples[2][1]=samples[2][2]=-1;
                if(baseline==2) { baseline=0;*chosen=0; }
                continue;
            }
            end=lis_opencl_spmv_tune_now();
            ++probes;
            if(!isfinite(pq) || pq<=0) goto done;
            if(round>=0 && start>=0 && end>start) samples[mode][round]=end-start;
        }
    }
measured:
    for(mode=0;mode<4;++mode)
        med[mode]=lis_opencl_spmv_tune_median(samples[mode][0],samples[mode][1],samples[mode][2]);
    *chosen=lis_opencl_spmv_tune_choice(med,baseline);
    total_end=lis_opencl_spmv_tune_now();
    if(med[baseline]>0 && isfinite(med[baseline])) {
        s->tune_cached=1;s->tune_cached_n=n;s->tune_cached_uploads=s->matrix_uploads;
        s->tune_cached_fused=requested_fused;s->tune_cached_mode=*chosen;
    }
    if(lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG SpMV tune baseline=%d selected=%d probes=%d scalar_s=%.9g group_s=%.9g fused_s=%.9g vector_s=%.9g overhead_s=%.9g\n",
            baseline,*chosen,probes,med[0],med[1],med[2],med[3],total_end>=total_start?total_end-total_start:-1.0);
    ok=1;
done:
    /* Solver counters count real iterations, not the tuning probes. */
    s->spmv_policy=previous;
    s->spmv_scalar_calls=scalar;s->spmv_group_calls=group;s->spmv_vector_calls=vector;
    s->subgroup_dot_calls=subgroup;
    return ok;
}

/* Opt-in scaled reduction for fused DOT/NRM2 paths. */
static inline int lis_opencl_vec_dot_norm_scaled(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,double *dot,double *norm)
{
    cl_int err;
    cl_double scalar[4];
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || !dot || !norm || dot==norm) return 0;
    if(!n) { *dot=*norm=0; return 1; }
    if(!x || !y || !lis_opencl_state_init(s)) return 0;
    if(!s->dot_norm_scaled) {
        s->dot_norm_scaled=lis_opencl_optional_kernel(s,"lis_dot_norm_scaled",&err);
        if(err!=CL_SUCCESS || !s->dot_norm_scaled) return 0;
    }
    if(!s->dot_norm_scaled_local)
        s->dot_norm_scaled_local=lis_opencl_local_width(s,s->dot_norm_scaled,128,4*sizeof(cl_double));
    if(!lis_opencl_vec_pair_reduce_impl(s,n,x,y,x,scalar,s->dot_norm_scaled,
                                        s->dot_norm_scaled_local,4)) return 0;
    *dot=scalar[0];
    *norm=scalar[1]*sqrt(scalar[2]);
    ++s->dot_norm_scaled_calls;
    return 1;
}

/* The default remains the scale-safe hypot tree. */
static inline int lis_opencl_vec_dot_norm(lis_opencl_state *s,int n,
    cl_mem x,cl_mem y,double *dot,double *norm)
{
    cl_int err;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<0 || !dot || !norm || dot==norm) return 0;
    if(!n) { *dot=*norm=0; return 1; }
    if(!x || !y || !lis_opencl_state_init(s)) return 0;
    if(!s->dot_norm) {
        s->dot_norm=lis_opencl_optional_kernel(s,"lis_dot_norm",&err);
        if(err!=CL_SUCCESS || !s->dot_norm) return 0;
    }
    if(!s->dot_norm_local)
        s->dot_norm_local=lis_opencl_local_width(s,s->dot_norm,128,2*sizeof(cl_double));
    return lis_opencl_vec_dot_pair_impl(s,n,x,y,x,dot,norm,s->dot_norm,s->dot_norm_local);
}

static inline cl_mem lis_opencl_const_buffer(lis_opencl_state *s,
                                              size_t bytes,const void *data)
{
    cl_int err;
    cl_mem b=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                                  bytes,(void *)data,&err);
    if(err==CL_SUCCESS && b) return b;
    if(b) s->cl.clReleaseMemObject(b);
    return NULL;
}

/* Flatten a native triangular factor and construct an exact level schedule.
 * A row reads only already completed levels. No atomics or spin-wait.
 */
static inline double lis_opencl_half_value(uint16_t h);

static inline int lis_opencl_tri_setup(lis_opencl_state *s,lis_opencl_tri *t,
    int n,const int *count,int *const *index,double *const *value,int upper,
    const float *fp32,uint16_t *const *half,const int16_t *scale)
{
    int *ptr=NULL,*idx=NULL,*order=NULL,*level=NULL,*next=NULL;
    void *val=NULL;
    int i,j,k,col,nnz=0,maxlevel=0,ok=0;
    int mode=half?2:fp32?1:0;
    int16_t zero=0;
    size_t ni=(size_t)n*sizeof(int),sz=mode==2?sizeof(uint16_t):mode==1?sizeof(float):sizeof(double);
    if(!count || !index || (half && (fp32 || !scale)) ||
       (!half && scale) || (!mode && !value) ||
       (mode==1 && (sizeof(float)!=4 || FLT_RADIX!=2 || FLT_MANT_DIG!=24 || FLT_MAX_EXP!=128))) return 0;
    ptr=malloc(ni+sizeof(int));
    level=malloc(ni);
    order=malloc(ni);
    next=calloc((size_t)n,sizeof(int));
    if(!ptr || !level || !order || !next) goto done;
    ptr[0]=0;
    for(i=0;i<n;++i) {
        if(count[i]<0 || count[i]>INT_MAX-nnz ||
           (count[i] && (!index[i] || (!mode && !value[i]) || (mode==2 && !half[i])))) goto done;
        nnz+=count[i]; ptr[i+1]=nnz;
    }
    if((size_t)nnz>(size_t)-1/sizeof(double) ||
       (size_t)nnz>(size_t)-1/sizeof(int)) goto done;
    idx=malloc((size_t)(nnz?nnz:1)*sizeof(int));
    val=malloc((size_t)(nnz?nnz:1)*sz);
    if(!idx || !val) goto done;
    if(!nnz) { idx[0]=0; memset(val,0,sz); }
    for(k=0;k<n;++k) {
        i=upper?n-1-k:k;
        level[i]=0;
        for(j=0;j<count[i];++j) {
            col=index[i][j];
            int pos=ptr[i]+j;
            double v=mode==2?ldexp(lis_opencl_half_value(half[i][j]),scale[i]):
                     mode==1?(double)fp32[pos]:value[i][j];
            if(col<0 || col>=n || (upper?col<=i:col>=i) || !isfinite(v)) goto done;
            if(level[i]<=level[col]) level[i]=level[col]+1;
            idx[pos]=col;
            if(mode==2) ((uint16_t *)val)[pos]=half[i][j];
            else if(mode==1) memcpy((float *)val+pos,fp32+pos,sizeof(float));
            else ((double *)val)[pos]=v;
        }
        if(maxlevel<level[i]) maxlevel=level[i];
        ++next[level[i]];
    }
    t->levels=maxlevel+1;
    t->offset=malloc(((size_t)t->levels+1)*sizeof(int));
    if(!t->offset) goto done;
    t->offset[0]=0;
    for(i=0;i<t->levels;++i) {
        t->offset[i+1]=t->offset[i]+next[i];
        next[i]=t->offset[i];
    }
    for(i=0;i<n;++i) order[next[level[i]]++]=i;
    t->ptr=lis_opencl_const_buffer(s,ni+sizeof(int),ptr);
    t->idx=lis_opencl_const_buffer(s,(size_t)(nnz?nnz:1)*sizeof(int),idx);
    t->mode=mode;t->coeff_bytes=(size_t)(nnz?nnz:1)*sz;
    t->val=lis_opencl_const_buffer(s,t->coeff_bytes,val);
    t->scale=lis_opencl_const_buffer(s,mode==2?(size_t)n*sizeof(int16_t):sizeof(zero),mode==2?scale:&zero);
    t->order=lis_opencl_const_buffer(s,ni,order);
    ok=t->ptr && t->idx && t->val && t->order && t->scale;
done:
    free(ptr);free(idx);free(val);free(order);free(level);free(next);
    return ok;
}

/* A batch uses exactly one work-group; a wider level must use the original
 * multi-group launch. Bound each dispatch to 64 dependency levels (not a
 * vendor-specific size) and retain the original arithmetic/order per row.
 * Allocation or capability failure during setup leaves the direct path intact.
 */
#define LIS_OPENCL_ILU_BATCH_CHUNK 64
static inline size_t lis_opencl_ilu_batch_width(lis_opencl_state *s,cl_kernel k,
                                               const lis_opencl_tri *t)
{
    size_t width=0,cap=1,local;
    int l;
    if(!k || !t->offset || t->levels<2) return 0;
    for(l=0;l<t->levels;++l) {
        size_t w=(size_t)(t->offset[l+1]-t->offset[l]);
        if(w>width) width=w;
    }
    if(!width) return 0;
    while(cap<width) cap*=2;
    /* Existing device-limit query; one byte/lane is conservative here,
     * although the kernel actually needs no dynamic local allocation. */
    local=lis_opencl_local_width(s,k,cap,1);
    return local>=width?local:0;
}

/* Find a run of narrow dependency levels. Wide or isolated levels use
 * the ordinary global dispatch. Only a single work-group owns a batch. */
static inline int lis_opencl_ilu_batch_end(const lis_opencl_tri *t,int start,size_t *local)
{
    int end=start;
    size_t width=0;
    *local=1;
    if(!t->batch_local || start<0 || start>=t->levels) return start;
    while(end<t->levels && end-start<LIS_OPENCL_ILU_BATCH_CHUNK) {
        size_t w=(size_t)(t->offset[end+1]-t->offset[end]);
        if(w>t->batch_local) break;
        if(w>width) width=w;
        ++end;
    }
    if(end-start<2) return start;
    while(*local<width) *local*=2;
    return end;
}

static inline int lis_opencl_ilu_cooperative_prepare(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;
    size_t preferred=0;
    cl_int err;
    if(!p->cooperative) {
        p->cooperative=lis_opencl_optional_kernel(s,"lis_ilu_batch_vector",&err);
        if(p->cooperative && s->cl.clGetKernelWorkGroupInfo(p->cooperative,s->device,
           CL_KERNEL_PREFERRED_WORK_GROUP_SIZE_MULTIPLE,sizeof(preferred),&preferred,NULL)==CL_SUCCESS &&
           preferred && preferred<=SIZE_MAX/4)
            p->cooperative_local=lis_opencl_local_width(s,p->cooperative,4*preferred,sizeof(cl_double));
    }
    p->cooperative_enabled=p->cooperative_local>=2;
    return p->cooperative_enabled;
}

static inline void lis_opencl_ilu_batch_prepare(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;
    cl_int err;
    int k;
    if(!p->batch) {
        p->batch=lis_opencl_optional_kernel(s,"lis_ilu_batch",&err);
        if(err!=CL_SUCCESS || !p->batch) {
            if(p->batch) s->cl.clReleaseKernel(p->batch);
            p->batch=NULL;
            return;
        }
    }
    for(k=0;k<2;++k) {
        lis_opencl_tri *t=&p->tri[k];
        size_t local=0,full=0;
        if(t->batch_offset) continue;
        if(p->batch_hybrid) {
            size_t preferred=0;
            /* Start with at most four preferred multiples, bounded by the
             * device and kernel limits. This is an opt-in heuristic, not a
             * claimed universal performance threshold. */
            if(s->cl.clGetKernelWorkGroupInfo(p->batch,s->device,
                    CL_KERNEL_PREFERRED_WORK_GROUP_SIZE_MULTIPLE,
                    sizeof(preferred),&preferred,NULL)!=CL_SUCCESS ||
               !preferred || preferred>SIZE_MAX/4) preferred=0;
            if(preferred) local=lis_opencl_local_width(s,p->batch,4*preferred,1);
        } else local=lis_opencl_ilu_batch_width(s,p->batch,t);
        if(p->batch_auto) full=lis_opencl_ilu_batch_width(s,p->batch,t);
        if(!local && !full) continue;
        t->batch_offset=lis_opencl_const_buffer(s,((size_t)t->levels+1)*sizeof(int),t->offset);
        if(t->batch_offset) {
            t->batch_local=local;t->batch_hybrid=p->batch_hybrid;
            p->full_local[k]=full;p->hybrid_local[k]=local;
        }
    }
    {
        const char *opt=getenv("LIS_OPENCL_ILU_COOPERATIVE");
        if((opt && !strcmp(opt,"1")) ||
           (p->batch_auto && (!opt || !strcmp(opt,"auto"))))
            lis_opencl_ilu_cooperative_prepare(s);
    }
}

/* Optional ordered FP64 ILUT(P): gather R P b, solve LU, scatter P^T C Q.
 * The caller must pass the native factor arrays, not reconstruct factors.
 */
static inline int lis_opencl_ilu_setup_packed(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *diagonal,
    const int *perm,const int *colperm,const double *row_scale,const double *col_scale,
    const float *fl,const float *fu,uint16_t *const *hl,uint16_t *const *hu,
    const int16_t *sl,const int16_t *su)
{
    lis_opencl_ilu *p=&s->ilu;
    int i,j,ok=0;
    int *map=NULL,*seen=NULL;
    double *scale=NULL;
    cl_int err;
    size_t ni,nd;
    if(n<=0 || n==INT_MAX || !diagonal || p->ready ||
       (!!fl!=!!fu) || (!!hl!=!!hu) || (fl && hl) ||
       (size_t)n >= (size_t)-1/sizeof(int) ||
       (size_t)n > (size_t)-1/sizeof(double) ||
       (!perm && (colperm || row_scale || col_scale)) ||
       (perm && !row_scale)) return 0;
    ni=(size_t)n*sizeof(int); nd=(size_t)n*sizeof(double);
    for(i=0;i<n;++i)
        if(!isfinite(diagonal[i]) || diagonal[i]==0) return 0;
    if(!lis_opencl_state_init(s)) return 0;
    if(!lis_opencl_tri_setup(s,&p->tri[0],n,lc,li,lv,0,fl,hl,sl) ||
       !lis_opencl_tri_setup(s,&p->tri[1],n,uc,ui,uv,1,fu,hu,su)) goto done;
    p->diag=lis_opencl_const_buffer(s,nd,diagonal);
    p->level=s->cl.clCreateKernel(s->program,"lis_ilu_level",&err);
    if(!p->diag || err!=CL_SUCCESS || !p->level) goto done;
    if(perm) {
        map=malloc(ni); seen=calloc((size_t)n,sizeof(int)); scale=malloc(nd);
        if(!map || !seen || !scale) goto done;
        for(i=0;i<n;++i) {
            j=perm[i];
            if(j<0 || j>=n || seen[j]++ || !isfinite(row_scale[i]) ||
               row_scale[i]==0) goto done;
            map[i]=j; scale[i]=row_scale[i];
        }
        p->in_map=lis_opencl_const_buffer(s,ni,map);
        p->in_scale=lis_opencl_const_buffer(s,nd,scale);
        memset(seen,0,ni);
        for(i=0;i<n;++i) {
            j=colperm?colperm[i]:i;
            if(j<0 || j>=n || seen[j]++) goto done;
            map[i]=perm[j]; scale[i]=col_scale?col_scale[j]:1.0;
            if(!isfinite(scale[i]) || scale[i]==0) goto done;
        }
        p->out_map=lis_opencl_const_buffer(s,ni,map);
        p->out_scale=lis_opencl_const_buffer(s,nd,scale);
        p->work=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,nd,NULL,&err);
        if(err!=CL_SUCCESS || !p->work) goto done;
        p->map=s->cl.clCreateKernel(s->program,"lis_ilu_map",&err);
        if(err!=CL_SUCCESS || !p->map || !p->in_map || !p->in_scale ||
           !p->out_map || !p->out_scale) goto done;
    }
    {
        const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        p->cmd_policy=cmd && (!strcmp(cmd,"1") || !strcmp(cmd,"auto"));
    }
    {
        const char *batch=getenv("LIS_OPENCL_ILU_BATCH_LEVELS");
        if(batch && (!strcmp(batch,"1") || !strcmp(batch,"hybrid") || !strcmp(batch,"auto")) && !p->cmd_policy) {
            p->batch_auto=!strcmp(batch,"auto");
            p->batch_hybrid=p->batch_auto || !strcmp(batch,"hybrid");
            lis_opencl_ilu_batch_prepare(s);
        }
    }
    p->n=n; p->ready=1; ok=1;
    /* Report the schedule before the first solve, including runs that time out.
     * End-of-solve counters remain separate and keep their existing format. */
    if(lis_opencl_verbose()) {
        int k,l,max_width[2]={0,0};
        for(k=0;k<2;++k) {
            const lis_opencl_tri *t=&p->tri[k];
            for(l=0;l<t->levels;++l) {
                int width=t->offset[l+1]-t->offset[l];
                if(width>max_width[k]) max_width[k]=width;
            }
        }
        fprintf(stderr,"LIS OpenCL: ILU setup schedule n=%d levels_L=%d levels_U=%d max_width_L=%d max_width_U=%d batch_local_L=%zu batch_local_U=%zu\n",
            n,p->tri[0].levels,p->tri[1].levels,max_width[0],max_width[1],
            p->tri[0].batch_local,p->tri[1].batch_local);
        fflush(stderr);
    }
done:
    free(map);free(seen);free(scale);
    if(!ok) lis_opencl_ilu_destroy(s);
    return ok;
}

static inline int lis_opencl_ilu_setup(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *diagonal,
    const int *perm,const int *colperm,const double *row_scale,const double *col_scale)
{
    return lis_opencl_ilu_setup_packed(s,n,lc,li,lv,uc,ui,uv,diagonal,perm,colperm,
                                      row_scale,col_scale,NULL,NULL,NULL,NULL,NULL,NULL);
}

static inline cl_int lis_opencl_ilu_enqueue(lis_opencl_state *s,cl_kernel k,const size_t *global)
{
    lis_opencl_ilu *p=&s->ilu;
    lis_cl_sync_point next;
    cl_int err;
    if(!p->cmd_recording)
        return s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,global,NULL,0,NULL,NULL);
    err=p->cmd_api.ndrange(p->cmd,NULL,NULL,k,1,NULL,global,NULL,
        p->cmd_has_sync?1:0,p->cmd_has_sync?&p->cmd_last:NULL,&next,NULL);
    if(err==CL_SUCCESS) {
        p->cmd_last=next;p->cmd_has_sync=1;++p->cmd_kernels;
    }
    return err;
}

static inline int lis_opencl_ilu_map(lis_opencl_state *s,int n,int scatter,
    cl_mem map,cl_mem scale,cl_mem x,cl_mem y)
{
    cl_int rows=n,mode=scatter;
    size_t global=(size_t)n;
    cl_kernel k=s->ilu.map;
    return s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,1,sizeof(mode),&mode)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,2,sizeof(map),&map)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,3,sizeof(scale),&scale)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,4,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,5,sizeof(y),&y)==CL_SUCCESS &&
        lis_opencl_ilu_enqueue(s,k,&global)==CL_SUCCESS;
}

static inline int lis_opencl_ilu_factor_args(lis_opencl_state *s,cl_kernel k,
    lis_opencl_tri *t,cl_int upper,cl_mem x)
{
    lis_opencl_ilu *p=&s->ilu;
    cl_int mode=t->mode;
    if(s->cl.clSetKernelArg(k,1,sizeof(upper),&upper)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(t->order),&t->order)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(t->ptr),&t->ptr)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,4,sizeof(t->idx),&t->idx)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,5,sizeof(t->val),&t->val)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,6,sizeof(p->diag),&p->diag)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,7,sizeof(x),&x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,8,sizeof(mode),&mode)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,9,sizeof(t->scale),&t->scale)!=CL_SUCCESS) return 0;
    return 1;
}

static inline size_t lis_opencl_ilu_cooperative_lanes(const lis_opencl_tri *t,int n,size_t local)
{
    size_t item=t->mode==2?sizeof(uint16_t):t->mode==1?sizeof(float):sizeof(double);
    size_t avg=n>0?t->coeff_bytes/item/(size_t)n:0,lanes=1;
    while(lanes<=local/2 && lanes<=avg/2) lanes*=2;
    return lanes;
}

static inline int lis_opencl_ilu_apply_direct(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    lis_opencl_ilu *p=&s->ilu;
    cl_mem x=p->work?p->work:z;
    cl_kernel k;
    cl_int first,upper;
    int l;
    size_t global;
    if(!p->ready || p->n!=n || !r || !z) return 0;
    if(p->work) {
        if(!lis_opencl_ilu_map(s,n,0,p->in_map,p->in_scale,r,x)) return 0;
    } else if(r!=x && !lis_opencl_vec_copy(s,n,r,x)) return 0;
    for(upper=0;upper<2;++upper) {
        lis_opencl_tri *t=&p->tri[upper];
        int batched=t->batch_local && t->batch_offset && p->batch &&
                    !p->cmd_policy && !p->cmd_recording;
        k=batched?p->batch:p->level;
        if(!lis_opencl_ilu_factor_args(s,k,t,upper,x)) return 0;
        if(batched) {
            if(t->batch_hybrid && !lis_opencl_ilu_factor_args(s,p->level,t,upper,x)) return 0;
            if(s->cl.clSetKernelArg(k,11,sizeof(t->batch_offset),&t->batch_offset)!=CL_SUCCESS) return 0;
        }
        for(l=0;l<t->levels;) {
            size_t local=t->batch_local;
            cl_int end=l;
            if(batched) {
                if(t->batch_hybrid) end=lis_opencl_ilu_batch_end(t,l,&local);
                else end=l+(t->levels-l>LIS_OPENCL_ILU_BATCH_CHUNK?
                    LIS_OPENCL_ILU_BATCH_CHUNK:t->levels-l);
            }
            if(end>l) {
                cl_kernel batch=p->batch;
                size_t coop_lanes=1;
                if(p->cooperative_enabled && p->cooperative && p->cooperative_local>=local)
                    coop_lanes=lis_opencl_ilu_cooperative_lanes(t,n,p->cooperative_local);
                if(coop_lanes>1 && coop_lanes<=INT_MAX) {
                    cl_int lanes=(cl_int)coop_lanes;
                    batch=p->cooperative;local=p->cooperative_local;
                    if(!lis_opencl_ilu_factor_args(s,batch,t,upper,x) ||
                       s->cl.clSetKernelArg(batch,11,sizeof(t->batch_offset),&t->batch_offset)!=CL_SUCCESS ||
                       s->cl.clSetKernelArg(batch,12,sizeof(lanes),&lanes)!=CL_SUCCESS ||
                       s->cl.clSetKernelArg(batch,13,local*sizeof(cl_double),NULL)!=CL_SUCCESS) return 0;
                }
                first=l;
                if(s->cl.clSetKernelArg(batch,0,sizeof(first),&first)!=CL_SUCCESS ||
                   s->cl.clSetKernelArg(batch,10,sizeof(end),&end)!=CL_SUCCESS ||
                   s->cl.clEnqueueNDRangeKernel(s->queue,batch,1,NULL,&local,&local,0,NULL,NULL)!=CL_SUCCESS)
                    return 0;
                if(batch==p->cooperative) ++p->cooperative_launches;
                ++p->direct_batch_launches;
                p->direct_batched_levels+=(size_t)(end-l);
                l=end;
                continue;
            }
            first=t->offset[l];
            global=(size_t)(t->offset[l+1]-t->offset[l]);
            ++l;
            if(!global) continue;
            if(s->cl.clSetKernelArg(p->level,0,sizeof(first),&first)!=CL_SUCCESS ||
               lis_opencl_ilu_enqueue(s,p->level,&global)!=CL_SUCCESS) return 0;
            if(!p->cmd_recording) ++p->direct_level_launches;
        }
    }
    if(p->work && !lis_opencl_ilu_map(s,n,1,p->out_map,p->out_scale,x,z)) return 0;
    if(!p->cmd_recording) ++p->direct_applies;
    return 1;
}

/* Fixed input/output staging avoids mutable dispatch. Unordered ILU
 * substitutes in place, so only one staging vector is needed there.
 * Each dependency level is recorded once, with explicit sync points. */
static inline int lis_opencl_ilu_cmd_prepare(lis_opencl_state *s,int n)
{
    lis_opencl_ilu *p=&s->ilu;
    cl_int err;
    size_t bytes=(size_t)n*sizeof(double);
    int ok;
    if(p->cmd_checked) return p->cmd!=NULL;
    p->cmd_checked=1;
    if(!p->cmd_policy) return 0;
    if(s->api_version<300 || !lis_cl_command_load(&s->cl,s->device,&p->cmd_api)) goto fail;
    p->cmd_out=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
    if(err!=CL_SUCCESS || !p->cmd_out) goto fail;
    if(p->work) {
        p->cmd_in=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !p->cmd_in) goto fail;
    }
    p->cmd=p->cmd_api.create(1,&s->queue,NULL,&err);
    if(err!=CL_SUCCESS || !p->cmd) goto fail;
    p->cmd_recording=1;p->cmd_has_sync=0;p->cmd_kernels=0;
    ok=lis_opencl_ilu_apply_direct(s,n,p->work?p->cmd_in:p->cmd_out,p->cmd_out);
    p->cmd_recording=0;
    if(!ok || !p->cmd_kernels || p->cmd_api.finalize(p->cmd)!=CL_SUCCESS) goto fail;
    ++p->cmd_records;
    return 1;
fail:
    lis_opencl_ilu_cmd_release(s);
    ++p->cmd_fallbacks;
    return 0;
}

static inline void lis_opencl_ilu_select_mode(lis_opencl_ilu *p,int mode)
{
    int k;
    for(k=0;k<2;++k) {
        p->tri[k].batch_local=mode==1?p->full_local[k]:mode>=2?p->hybrid_local[k]:0;
        p->tri[k].batch_hybrid=mode>=2;
    }
    p->cooperative_enabled=mode==3;
}

/* Check that at least one actual hybrid batch can run multiple lanes. */
static inline int lis_opencl_ilu_has_cooperative(const lis_opencl_ilu *p,int n)
{
    int k,l;
    if(!p->cooperative || p->cooperative_local<2) return 0;
    for(k=0;k<2;++k) {
        lis_opencl_tri t=p->tri[k];
        if(!t.batch_offset || !p->hybrid_local[k] ||
           lis_opencl_ilu_cooperative_lanes(&t,n,p->cooperative_local)<2) continue;
        t.batch_local=p->hybrid_local[k];
        for(l=0;l<t.levels;) {
            size_t local;
            int end=lis_opencl_ilu_batch_end(&t,l,&local);
            if(end>l && local<=p->cooperative_local) {
                int level;
                for(level=l;level<end;++level)
                    if((size_t)(t.offset[level+1]-t.offset[level])<=p->cooperative_local/2)
                        return 1;
            }
            l=end>l?end:l+1;
        }
    }
    return 0;
}

/* The RHS must remain immutable across all probes. An enqueue/finish
 * failure rejects the entire resident trial, never a partial CPU result. */
static inline int lis_opencl_ilu_auto_select(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    lis_opencl_ilu *p=&s->ilu;
    int mode,round,j,chosen=0,ok=0,probes=0;
    double sample[4][3]={{-1,-1,-1},{-1,-1,-1},{-1,-1,-1},{-1,-1,-1}},times[4]={-1,-1,-1,-1};
    int available[4]={1,!!(p->full_local[0] || p->full_local[1]),!!(p->hybrid_local[0] || p->hybrid_local[1]),
                      lis_opencl_ilu_has_cooperative(p,n)};
    double started=lis_opencl_spmv_tune_now();
    double deadline=lis_opencl_trial_deadline(getenv("LIS_OPENCL_ILU_TUNE_MAX_SECONDS"),started);
    size_t applies=p->direct_applies,levels=p->direct_level_launches,batches=p->direct_batch_launches;
    size_t batched=p->direct_batched_levels,coop=p->cooperative_launches;
    p->batch_decided=1;
    if(r==z || deadline<0 || started<0 || (!available[1] && !available[2] && !available[3])) { lis_opencl_ilu_select_mode(p,0);return 1; }
    if(s->cl.clFinish(s->queue)!=CL_SUCCESS) goto done;
    for(round=-1;round<3;++round) for(j=0;j<4;++j) {
        double start,end;
        mode=(j+(round<0?0:round))%4;
        if(!available[mode]) continue;
        start=lis_opencl_spmv_tune_now();
        if(start<0 || (deadline>0 && start>=deadline)) goto measured;
        lis_opencl_ilu_select_mode(p,mode);
        if(!lis_opencl_ilu_apply_direct(s,n,r,z) || s->cl.clFinish(s->queue)!=CL_SUCCESS) goto done;
        end=lis_opencl_spmv_tune_now();
        ++probes;
        if(round>=0 && end>start) sample[mode][round]=end-start;
    }
measured:
    for(mode=0;mode<4;++mode) times[mode]=lis_opencl_spmv_tune_median(sample[mode][0],sample[mode][1],sample[mode][2]);
    chosen=lis_opencl_spmv_tune_choice(times,0);
    if(lis_opencl_verbose()) {
        double end=lis_opencl_spmv_tune_now();
        fprintf(stderr,"LIS OpenCL: ILU tune selected=%d direct_s=%.9g batch_s=%.9g hybrid_s=%.9g cooperative_s=%.9g probes=%d overhead_s=%.9g\n",
            chosen,times[0],times[1],times[2],times[3],probes,end>=started?end-started:-1.0);
    }
    ok=1;
done:
    lis_opencl_ilu_select_mode(p,chosen);
    p->direct_applies=applies;p->direct_level_launches=levels;p->direct_batch_launches=batches;
    p->direct_batched_levels=batched;p->cooperative_launches=coop;
    return ok;
}

static inline int lis_opencl_ilu_apply(lis_opencl_state *s,int n,cl_mem r,cl_mem z)
{
    lis_opencl_ilu *p=&s->ilu;
    int event;
    if(!p->ready || p->n!=n || !r || !z) return 0;
    if(p->batch_auto && !p->batch_decided && !p->cmd_policy && !lis_opencl_ilu_auto_select(s,n,r,z)) return 0;
    if(!lis_opencl_ilu_cmd_prepare(s,n))
        return lis_opencl_ilu_apply_direct(s,n,r,z);
    event=lis_cl_command_event(&s->cl,&p->cmd_event,0);
    if(!event) return 0;
    if(event==2) {
        ++p->cmd_busy;
        return lis_opencl_ilu_apply_direct(s,n,r,z);
    }
    if(!lis_opencl_vec_copy(s,n,r,p->work?p->cmd_in:p->cmd_out)) return 0;
    if(p->cmd_api.enqueue(0,NULL,p->cmd,0,NULL,&p->cmd_event)!=CL_SUCCESS) {
        /* A rejected enqueue does not modify the caller vectors. */
        lis_opencl_ilu_cmd_release(s);
        ++p->cmd_fallbacks;
        return lis_opencl_ilu_apply_direct(s,n,r,z);
    }
    if(!p->cmd_event) return 0;
    ++p->cmd_replays;
    return lis_opencl_vec_copy(s,n,p->cmd_out,z);
}

#include "lis_opencl_mfamg.h"

/* A NULL diagonal denotes identity; otherwise use the exact reciprocal
 * diagonal already owned by LIS, including a deliberately reused precon.
 */
static inline int lis_opencl_apply_diag(lis_opencl_state *s, int n,
    cl_mem d, cl_mem r, cl_mem z)
{
    cl_int rows = n, err;
    size_t global = (size_t)n;
    if (s->amg.ready) return lis_opencl_amg_apply(s,n,r,z);
    if (s->ilu.ready) return lis_opencl_ilu_apply(s,n,r,z);
    if (!d) return lis_opencl_vec_copy(s,n,r,z);
    if (!s->jacobi) {
        s->jacobi = s->cl.clCreateKernel(s->program,"lis_jacobi",&err);
        if (err != CL_SUCCESS || !s->jacobi) return 0;
    }
    return s->cl.clSetKernelArg(s->jacobi,0,sizeof(rows),&rows)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->jacobi,1,sizeof(d),&d)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->jacobi,2,sizeof(r),&r)==CL_SUCCESS &&
        s->cl.clSetKernelArg(s->jacobi,3,sizeof(z),&z)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,s->jacobi,1,NULL,&global,
                                      NULL,0,NULL,NULL)==CL_SUCCESS;
}

/* Transactional PCG / right-preconditioned BiCGSTAB.
 * All vector recurrences reside on device; the CPU owns scalar control.
 * No host output is changed unless independent CSR certification succeeds.
 * Caller discards the state on a rejected attempt.
 */
static inline int lis_opencl_krylov_trial(lis_opencl_state *s, int bicgstab,
    int n, int nnz, const int *ptr, const int *idx, const double *val,
    const double *b, const double *r0, const double *diagonal, double *x,
    double bnrm, double tol, int maxiter, int *iterations, double *residual)
{
    enum { X,R,P,Q,Z,SHADOW,H,T,NV };
    cl_mem v[NV] = {0}, d = NULL;
    double *candidate = NULL;
    double rho = 0, old = 1, pq, alpha = 1, beta, omega = 1;
    double norm, certified, ts, tt,deadline;
    size_t sizes[3], bytes;
    cl_int err;
    int profile_phase=-1;
    double profile_start=-1.0;
    int i,j,iter,ok=0, count=bicgstab ? NV : Z+1;
    const char *fusion=getenv("LIS_OPENCL_CG_FUSED");
    const char *jacobi_fusion=getenv("LIS_OPENCL_CG_FUSED_JACOBI");
    const char *spmv_fusion=getenv("LIS_OPENCL_CG_FUSED_SPMV");
    const char *fast_nrm2=getenv("LIS_OPENCL_CG_FAST_NRM2");
    const char *spmv_tune=getenv("LIS_OPENCL_CG_SPMV_TUNE");
    const char *bicg_fusion=getenv("LIS_OPENCL_BICGSTAB_FUSED_RHO");
    const char *bicg_spmv=getenv("LIS_OPENCL_BICGSTAB_FUSED_SPMV");
    const char *bicg_jacobi=getenv("LIS_OPENCL_BICGSTAB_FUSED_JACOBI");
    int bicg_fused=0,bicg_spmv_fused=0,bicg_jacobi_fused=0;
    size_t bicg_jacobi_start=0;
    size_t bicg_spmv_start=0;
    size_t bicg_fused_reads=0;
    int tune=0,tuned_mode=-1,previous_policy=-1;
    int fused=0,fused_jacobi=0,fused_spmv=0,scaled_nrm2=0;
    size_t scaled_start=0;
    size_t fused_reads=0,fused_jacobi_calls=0,fused_spmv_calls=0;
    if (!s || s->disabled || n<=0 || nnz<=0 || maxiter<=0 ||
        maxiter==INT_MAX || !ptr || !idx || !val || !b || !r0 || !x ||
        !iterations || !residual || !isfinite(bnrm) || bnrm<=0 ||
        !isfinite(tol) || tol<0 ||
        sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double)) return 0;
    if (ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for (i=0;i<n;++i)
        if (ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
            !isfinite(x[i]) || !isfinite(r0[i]) || !isfinite(b[i]) ||
            (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0 ||
                          (!bicgstab && diagonal[i]<0)))) return 0;
    for (j=0;j<nnz;++j)
        if (idx[j]<0 || idx[j]>=n || !isfinite(val[j])) return 0;
    deadline=lis_opencl_trial_deadline(getenv("LIS_OPENCL_TRIAL_MAX_SECONDS"),lis_opencl_spmv_tune_now());
    if(deadline<0 || !lis_opencl_state_init(s)) goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_BUFFERS);
    sizes[0]=((size_t)n+1)*sizeof(cl_int);
    sizes[1]=(size_t)nnz*sizeof(cl_int);
    sizes[2]=(size_t)nnz*sizeof(cl_double);
    bytes=(size_t)n*sizeof(cl_double);
    candidate=malloc(bytes);
    if (!candidate) goto done;
    for (i=0;i<3;++i)
        if (!lis_opencl_reserve(s,i,sizes[i])) goto done;
    if (!lis_opencl_upload_matrix(s,0,ptr) ||
        !lis_opencl_upload_matrix(s,1,idx) ||
        !lis_opencl_upload_matrix(s,2,val)) goto done;
    for (i=0;i<count;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if (err!=CL_SUCCESS || !v[i]) goto done;
    }
    if (diagonal) {
        d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                              bytes,(void *)diagonal,&err);
        if (err!=CL_SUCCESS || !d) goto done;
    }
    if (s->cl.clEnqueueWriteBuffer(s->queue,v[X],CL_TRUE,0,bytes,x,0,NULL,NULL)!=CL_SUCCESS ||
        s->cl.clEnqueueWriteBuffer(s->queue,v[R],CL_TRUE,0,bytes,r0,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    if (bicgstab && !lis_opencl_vec_copy(s,n,v[R],v[SHADOW])) goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_PREPARE);
    fused=!bicgstab && !s->ilu.ready && !s->amg.ready && fusion && !strcmp(fusion,"1");
    fused_jacobi=fused && d && jacobi_fusion && !strcmp(jacobi_fusion,"1");
    scaled_nrm2=fused && fast_nrm2 && !strcmp(fast_nrm2,"1");
    scaled_start=s->dot_norm_scaled_calls;
    bicg_fused=bicgstab && bicg_fusion && !strcmp(bicg_fusion,"1");
    fused_spmv=!bicgstab && lis_opencl_spmv_allows_fusion(s,n) &&
               spmv_fusion && !strcmp(spmv_fusion,"1");
    bicg_spmv_fused=bicgstab && lis_opencl_spmv_allows_fusion(s,n) &&
                    bicg_spmv && !strcmp(bicg_spmv,"1");
    bicg_spmv_start=s->bicg_spmv_dots_calls;
    bicg_jacobi_fused=bicgstab && d && !s->ilu.ready && !s->amg.ready &&
                      bicg_jacobi && !strcmp(bicg_jacobi,"1");
    bicg_jacobi_start=s->bicg_jacobi_calls;
    tune=!bicgstab && s->spmv_policy==2 && maxiter>=32 &&
         spmv_tune && !strcmp(spmv_tune,"1");

    /* Resolve optional capabilities and scratch before the recurrence. A
     * failed preparation is not a failed GPU solve. After an enqueue, the
     * transactional failure path still discards the entire candidate. */
    if(scaled_nrm2 && !lis_opencl_optional_prepare(s,&s->dot_norm_scaled,"lis_dot_norm_scaled",
            &s->dot_norm_scaled_local,128,4,n,1)) scaled_nrm2=0;
    if(fused && !scaled_nrm2 && !lis_opencl_optional_prepare(s,&s->dot_norm,"lis_dot_norm",
            &s->dot_norm_local,128,2,n,1)) fused=fused_jacobi=0;
    if(bicg_fused && !lis_opencl_optional_prepare(s,&s->dot_norm_scaled,"lis_dot_norm_scaled",
            &s->dot_norm_scaled_local,128,4,n,1)) bicg_fused=0;
    if((fused_jacobi || bicg_jacobi_fused) &&
       !lis_opencl_optional_prepare(s,&s->cg_pair_jacobi,"lis_cg_pair_jacobi",NULL,0,0,n,0))
        fused_jacobi=bicg_jacobi_fused=0;
    if(bicg_jacobi_fused && !lis_opencl_optional_prepare(s,&s->bicg_direction_jacobi,
            "lis_bicg_direction_jacobi",NULL,0,0,n,0)) bicg_jacobi_fused=0;
    if(fused_spmv && !lis_opencl_optional_prepare(s,&s->cg_spmv_dot,"lis_cg_spmv_dot",
            &s->cg_spmv_dot_local,128,1,n,1)) fused_spmv=0;
    if(bicg_spmv_fused && !lis_opencl_optional_prepare(s,&s->bicg_spmv_dots,"lis_bicg_spmv_dots",
            &s->bicg_spmv_dots_local,128,2,n,1)) bicg_spmv_fused=0;

    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_ITERATIONS);
    for (iter=1;iter<=maxiter;++iter) {
        if(lis_opencl_trial_expired(deadline)) goto done;
        if (!bicgstab) {
            if ((!fused || iter==1) &&
                (!lis_opencl_apply_diag(s,n,d,v[R],v[Z]) ||
                 !lis_opencl_vec_dot(s,n,v[R],v[Z],&rho))) goto done;
            if (!isfinite(rho) || rho<=0) goto done;
            if (iter==1) {
                if (!lis_opencl_vec_copy(s,n,v[Z],v[P])) goto done;
            } else {
                beta=rho/old;
                if (!lis_opencl_vec_xpay(s,n,beta,v[Z],v[P])) goto done;
            }
            if(tune && iter==1) {
                previous_policy=s->spmv_policy;
                {
                    double started=lis_opencl_profile_now(&s->profile);
                    int tuned=lis_opencl_cg_spmv_tune(s,n,v[P],v[Q],
                        spmv_fusion && !strcmp(spmv_fusion,"1"),&tuned_mode);
                    lis_opencl_profile_stop(&s->profile,LIS_CL_PROF_TUNE,started);
                    if(!tuned) goto done;
                }
                s->spmv_policy=tuned_mode==1?1:tuned_mode==3?3:0;
                fused_spmv=tuned_mode==2;
            }
            if (fused_spmv) {
                if (!lis_opencl_cg_spmv_dot(s,n,v[P],v[Q],&pq)) {
                    if(!lis_opencl_optional_fallback(s,"CG SpMV/DOT")) goto done;
                    fused_spmv=0;s->tune_cached=0;
                } else ++fused_spmv_calls;
            }
            if (!fused_spmv && (!lis_opencl_spmv_device(s,n,v[P],v[Q]) ||
                       !lis_opencl_vec_dot(s,n,v[P],v[Q],&pq))) goto done;
            if (!isfinite(pq) || pq<=0) goto done;
            alpha=rho/pq;
            if (fused_jacobi && iter<maxiter) {
                if (!lis_opencl_cg_pair_jacobi(s,n,alpha,v[P],v[Q],v[X],v[R],d,v[Z])) {
                    if(!lis_opencl_optional_fallback(s,"CG Jacobi")) goto done;
                    fused_jacobi=0;
                } else ++fused_jacobi_calls;
            }
            if ((!fused_jacobi || iter==maxiter) &&
                !lis_opencl_vec_pair(s,n,alpha,v[P],v[Q],v[X],v[R])) goto done;
        } else {
            if ((!bicg_fused || iter==1) &&
                !lis_opencl_vec_dot(s,n,v[SHADOW],v[R],&rho)) goto done;
            if (!isfinite(rho) || rho==0) goto done;
            if (bicg_jacobi_fused) {
                beta=iter==1?0:(rho/old)*(alpha/omega);
                if (!lis_opencl_bicg_direction_jacobi(s,n,iter==1,beta,omega,
                        v[R],v[Q],v[P],d,v[Z])) {
                    if(!lis_opencl_optional_fallback(s,"BiCGSTAB direction/Jacobi")) goto done;
                    bicg_jacobi_fused=0;
                }
            }
            if (!bicg_jacobi_fused) {
                if (iter==1) {
                    if (!lis_opencl_vec_copy(s,n,v[R],v[P])) goto done;
                } else {
                    beta=(rho/old)*(alpha/omega);
                    if (!lis_opencl_bicg_direction(s,n,beta,omega,v[R],v[Q],v[P])) goto done;
                }
                if (!lis_opencl_apply_diag(s,n,d,v[P],v[Z])) goto done;
            }
            if (bicg_spmv_fused && !lis_opencl_bicg_spmv_dots(s,n,0,v[Z],v[SHADOW],v[Q],&pq,&tt)) {
                if(!lis_opencl_optional_fallback(s,"BiCGSTAB alpha SpMV/DOT")) goto done;
                bicg_spmv_fused=0;
            }
            if (!bicg_spmv_fused && (!lis_opencl_spmv_device(s,n,v[Z],v[Q]) ||
                       !lis_opencl_vec_dot(s,n,v[SHADOW],v[Q],&pq))) goto done;
            if (!isfinite(pq) || pq==0) goto done;
            alpha=rho/pq;
            if (bicg_jacobi_fused) {
                /* Reuse the CG update: H=D*(R-alpha*Q). The norm still
                 * decides whether the omega step is needed. */
                if (!lis_opencl_cg_pair_jacobi(s,n,alpha,v[Z],v[Q],v[X],v[R],d,v[H])) {
                    if(!lis_opencl_optional_fallback(s,"BiCGSTAB alpha/Jacobi")) goto done;
                    bicg_jacobi_fused=0;
                } else ++s->bicg_jacobi_calls;
            }
            if (!bicg_jacobi_fused && !lis_opencl_vec_pair(s,n,alpha,v[Z],v[Q],v[X],v[R])) goto done;
            if (!lis_opencl_vec_nrm2(s,n,v[R],&norm) ||
                !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
            if (norm*bnrm<=tol) goto certify;
            if (!bicg_jacobi_fused && !lis_opencl_apply_diag(s,n,d,v[R],v[H])) goto done;
            if (bicg_spmv_fused && !lis_opencl_bicg_spmv_dots(s,n,1,v[H],v[R],v[T],&ts,&tt)) {
                if(!lis_opencl_optional_fallback(s,"BiCGSTAB omega SpMV/DOT")) goto done;
                bicg_spmv_fused=0;
            }
            if (!bicg_spmv_fused && (!lis_opencl_spmv_device(s,n,v[H],v[T]) ||
                       !lis_opencl_vec_dot_pair(s,n,v[T],v[R],v[T],&ts,&tt))) goto done;
            if (!isfinite(ts) || !isfinite(tt) || ts==0 || tt<=0) goto done;
            omega=ts/tt;
            if (omega==0 || !lis_opencl_vec_pair(s,n,omega,v[H],v[T],v[X],v[R])) goto done;
        }
        if (bicg_fused && iter<maxiter) {
            /* Preserve this iteration's rho for beta; compute the next rho
             * together with the norm of the updated residual. Convergence
             * must be checked before interpreting the next rho as a breakdown.
             * The intermediate (alpha-step) convergence test stays unchanged. */
            old=rho;
            if (!lis_opencl_vec_dot_norm_scaled(s,n,v[R],v[SHADOW],&rho,&norm)) {
                if(!lis_opencl_optional_fallback(s,"BiCGSTAB RHO/NRM2")) goto done;
                bicg_fused=0;
            } else {
                if(!isfinite(norm) || !isfinite(norm*bnrm)) goto done;
                ++bicg_fused_reads;
                if (norm*bnrm<=tol) goto certify;
                continue;
            }
        }
        if (fused && iter<maxiter) {
            /* Compute rho for the next iteration alongside the current
             * residual norm. Convergence is checked before testing rho:
             * an exactly zero residual is a valid converged solution. */
            old=rho;
            if (!fused_jacobi && !lis_opencl_apply_diag(s,n,d,v[R],v[Z])) goto done;
            if (!(scaled_nrm2?lis_opencl_vec_dot_norm_scaled(s,n,v[R],v[Z],&rho,&norm):
                              lis_opencl_vec_dot_norm(s,n,v[R],v[Z],&rho,&norm))) {
                if(!lis_opencl_optional_fallback(s,"CG DOT/NRM2")) goto done;
                fused=fused_jacobi=scaled_nrm2=0;
            } else {
                if(!isfinite(norm) || !isfinite(norm*bnrm)) goto done;
                ++fused_reads;
                if (norm*bnrm<=tol) goto certify;
                continue;
            }
        }
        if (!lis_opencl_vec_nrm2(s,n,v[R],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
        old=rho;
    }
    goto done;

certify:
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_READBACK);
    if (lis_cl_command_event(&s->cl,&s->ilu.cmd_event,1)!=1) goto done;
    if (s->cl.clEnqueueReadBuffer(s->queue,v[X],CL_TRUE,0,bytes,
                                  candidate,0,NULL,NULL)!=CL_SUCCESS) goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_CERTIFY);
    certified=0;
    for (i=0;i<n;++i) {
        double ax=0;
        if (!isfinite(candidate[i])) goto done;
        for (j=ptr[i];j<ptr[i+1];++j) ax+=val[j]*candidate[idx[j]];
        if (!isfinite(ax)) goto done;
        certified=hypot(certified,b[i]-ax);
    }
    certified*=bnrm;
    if (!isfinite(certified) || certified>tol) goto done;
    memcpy(x,candidate,bytes);
    *iterations=iter;
    *residual=certified;
    if((bicg_jacobi_fused || s->bicg_jacobi_calls!=bicg_jacobi_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: BiCGSTAB fused Jacobi launches=%zu\n",s->bicg_jacobi_calls-bicg_jacobi_start);
    if((bicg_spmv_fused || s->bicg_spmv_dots_calls!=bicg_spmv_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: BiCGSTAB fused SpMV/DOT launches=%zu\n",s->bicg_spmv_dots_calls-bicg_spmv_start);
    if((bicg_fused || bicg_fused_reads) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: BiCGSTAB fused RHO/NRM2 reads=%zu\n",bicg_fused_reads);
    if((fused || fused_reads) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG fused DOT/NRM2 reads=%zu\n",fused_reads);
    if((scaled_nrm2 || s->dot_norm_scaled_calls!=scaled_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG scaled NRM2 reads=%zu\n",s->dot_norm_scaled_calls-scaled_start);
    if((fused_jacobi || fused_jacobi_calls) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG fused Jacobi launches=%zu\n",fused_jacobi_calls);
    if((fused_spmv || fused_spmv_calls) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: CG fused SpMV/DOT launches=%zu\n",fused_spmv_calls);
    ok=1;
done:
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_TRIAL_CLEANUP);
    if(previous_policy>=0) s->spmv_policy=previous_policy;
    if (s->queue) s->cl.clFinish(s->queue);
    if (d) s->cl.clReleaseMemObject(d);
    for (i=0;i<NV;++i) if (v[i]) s->cl.clReleaseMemObject(v[i]);
    free(candidate);
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,-1);
    return ok;
}

static inline int lis_opencl_cg_trial(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,double *x,double bnrm,double tol,int maxiter,
    int *iterations,double *residual)
{
    return lis_opencl_krylov_trial(s,0,n,nnz,ptr,idx,val,b,r0,NULL,x,
                                   bnrm,tol,maxiter,iterations,residual);
}
/* Two CGS passes. All projections in a pass see the same w; the
 * Hessenberg coefficients accumulate both passes. Separate basis buffers
 * avoid a packed-basis allocation. Only two blocking coefficient reads. */
enum { LIS_OPENCL_GMRES_LIMIT=128 };

static inline int lis_opencl_cgs2(lis_opencl_state *s,int n,int count,
    const cl_mem *v,cl_mem w,double *h,double *norm)
{
    cl_int err,rows=n,groups32;
    size_t groups,global,local,finish_local,batches;
    double coeff[LIS_OPENCL_GMRES_LIMIT],total[LIS_OPENCL_GMRES_LIMIT]={0};
    int pass,i,j;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<=0 || count<=0 || count>LIS_OPENCL_GMRES_LIMIT || !v || !w || !h || !norm) return 0;
    for(i=0;i<count;++i) {
        if(!v[i] || v[i]==w) return 0;
        for(j=0;j<i;++j) if(v[i]==v[j]) return 0;
    }
    if(!lis_opencl_state_init(s)) return 0;
    if(!s->cgs4_dot) {
        s->cgs4_dot=lis_opencl_optional_kernel(s,"lis_cgs4_dot",&err);
        if(err!=CL_SUCCESS || !s->cgs4_dot) return 0;
    }
    if(!s->cgs4_finish) {
        s->cgs4_finish=lis_opencl_optional_kernel(s,"lis_cgs4_finish",&err);
        if(err!=CL_SUCCESS || !s->cgs4_finish) return 0;
    }
    if(!s->cgs4_update) {
        s->cgs4_update=lis_opencl_optional_kernel(s,"lis_cgs4_update",&err);
        if(err!=CL_SUCCESS || !s->cgs4_update) return 0;
    }
    if(!s->cgs4_dot_local) s->cgs4_dot_local=lis_opencl_local_width(s,s->cgs4_dot,128,4*sizeof(cl_double));
    if(!s->cgs4_finish_local) s->cgs4_finish_local=lis_opencl_local_width(s,s->cgs4_finish,128,4*sizeof(cl_double));
    local=s->cgs4_dot_local; finish_local=s->cgs4_finish_local;
    if(!local || !finish_local) return 0;
    groups=((size_t)n+2*local-1)/(2*local); batches=((size_t)count+3)/4;
    if(groups>INT_MAX || groups>(size_t)-1/(4*batches) ||
       !lis_opencl_reduction_reserve(s,4*batches*groups)) return 0;
    groups32=(cl_int)groups;
    for(pass=0;pass<2;++pass) {
        cl_kernel dot=s->cgs4_dot,finish=s->cgs4_finish,update=s->cgs4_update;
        global=groups*local;
        for(i=0;i<count;i+=4) {
            cl_int active=count-i<4?count-i:4,batch=i/4;
            if(s->cl.clSetKernelArg(dot,0,sizeof(rows),&rows)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(dot,1,sizeof(active),&active)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(dot,2,sizeof(batch),&batch)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(dot,3,sizeof(w),&w)!=CL_SUCCESS) return 0;
            for(j=0;j<4;++j) {
                cl_mem a=v[i+(j<active?j:0)];
                if(s->cl.clSetKernelArg(dot,(cl_uint)(4+j),sizeof(a),&a)!=CL_SUCCESS) return 0;
            }
            if(s->cl.clSetKernelArg(dot,8,sizeof(cl_mem),&s->reduction[0])!=CL_SUCCESS ||
               s->cl.clSetKernelArg(dot,9,4*local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
               lis_opencl_optional_enqueue(s,dot,&global,&local)!=CL_SUCCESS) return 0;
        }
        global=batches*finish_local;
        if(s->cl.clSetKernelArg(finish,0,sizeof(groups32),&groups32)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(finish,1,sizeof(cl_mem),&s->reduction[0])!=CL_SUCCESS ||
           s->cl.clSetKernelArg(finish,2,sizeof(cl_mem),&s->reduction[1])!=CL_SUCCESS ||
           s->cl.clSetKernelArg(finish,3,4*finish_local*sizeof(cl_double),NULL)!=CL_SUCCESS ||
           lis_opencl_optional_enqueue(s,finish,&global,&finish_local)!=CL_SUCCESS ||
           s->cl.clEnqueueReadBuffer(s->queue,s->reduction[1],CL_TRUE,0,4*batches*sizeof(cl_double),coeff,0,NULL,NULL)!=CL_SUCCESS) return 0;
        for(i=0;i<count;++i) {
            total[i]+=coeff[i];
            if(!isfinite(coeff[i]) || !isfinite(total[i])) return 0;
        }
        global=(size_t)n;
        for(i=0;i<count;i+=4) {
            cl_int active=count-i<4?count-i:4;
            if(s->cl.clSetKernelArg(update,0,sizeof(rows),&rows)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(update,1,sizeof(active),&active)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(update,6,sizeof(w),&w)!=CL_SUCCESS) return 0;
            for(j=0;j<4;++j) {
                cl_double a=j<active?coeff[i+j]:0;
                cl_mem b=v[i+(j<active?j:0)];
                if(s->cl.clSetKernelArg(update,(cl_uint)(2+j),sizeof(a),&a)!=CL_SUCCESS ||
                   s->cl.clSetKernelArg(update,(cl_uint)(7+j),sizeof(b),&b)!=CL_SUCCESS) return 0;
            }
            if(lis_opencl_optional_enqueue(s,update,&global,NULL)!=CL_SUCCESS) return 0;
        }
    }
    if(!lis_opencl_vec_nrm2(s,n,w,norm) || !isfinite(*norm)) return 0;
    memcpy(h,total,(size_t)count*sizeof(*h));
    s->cgs2_reads+=2;
    return 1;
}

/* x += sum(a[i]*z[i]), preserving the order of the scalar AXPYs.
 * Reuse the CGS update kernel with negated coefficients. Validate the
 * entire list before enqueueing; a runtime failure rejects the trial. */
static inline int lis_opencl_gmres_update(lis_opencl_state *s,int n,int count,
    const cl_mem *z,const double *a,cl_mem x)
{
    cl_int err,rows=n;
    size_t global=(size_t)n;
    int i,j;
    if(s) s->optional_enqueued=0;
    if(!s || s->disabled || n<=0 || count<=0 || count>LIS_OPENCL_GMRES_LIMIT || !z || !a || !x) return 0;
    for(i=0;i<count;++i)
        if(!z[i] || z[i]==x || !isfinite(a[i])) return 0;
    if(!lis_opencl_state_init(s)) return 0;
    if(!s->cgs4_update) {
        s->cgs4_update=lis_opencl_optional_kernel(s,"lis_cgs4_update",&err);
        if(err!=CL_SUCCESS || !s->cgs4_update) return 0;
    }
    for(i=0;i<count;i+=4) {
        cl_int active=count-i<4?count-i:4;
        cl_kernel update=s->cgs4_update;
        if(s->cl.clSetKernelArg(update,0,sizeof(rows),&rows)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(update,1,sizeof(active),&active)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(update,6,sizeof(x),&x)!=CL_SUCCESS) return 0;
        for(j=0;j<4;++j) {
            cl_double coeff=j<active?-a[i+j]:0.0;
            cl_mem basis=z[i+(j<active?j:0)];
            if(s->cl.clSetKernelArg(update,(cl_uint)(2+j),sizeof(coeff),&coeff)!=CL_SUCCESS ||
               s->cl.clSetKernelArg(update,(cl_uint)(7+j),sizeof(basis),&basis)!=CL_SUCCESS) return 0;
        }
        if(lis_opencl_optional_enqueue(s,update,&global,NULL)!=CL_SUCCESS) return 0;
    }
    s->gmres_update_launches+=((size_t)count+3)/4;
    return 1;
}

/* Restarted right-preconditioned GMRES / FGMRES with a fixed identity or
 * Jacobi preconditioner. Arnoldi V and preconditioned Z stay on device.
 * CPU handles the small Hessenberg least-squares problem and control.
 * Limit restart to keep an experimental trial's allocations bounded.
 */
static inline int lis_opencl_gmres_trial(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *r0,const double *diagonal,double *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual)
{
    enum { LIMIT=LIS_OPENCL_GMRES_LIMIT };
    cl_mem v[LIMIT+1]={0}, z[LIMIT]={0}, dx=NULL, db=NULL, d=NULL;
    double *h=NULL,*g=NULL,*c=NULL,*sn=NULL,*candidate=NULL;
    size_t sizes[3],bytes,ld;
    int i,j,k,m,iter=0,used,ok=0;
    const char *fusion=getenv("LIS_OPENCL_GMRES_FUSED_NORM");
    const char *orthog=getenv("LIS_OPENCL_GMRES_CGS2");
    const char *update=getenv("LIS_OPENCL_GMRES_BATCH_UPDATE");
    int batched=update && !strcmp(update,"1");
    size_t update_start=0;
    int cgs2=orthog && !strcmp(orthog,"1");
    const char *reuse=getenv("LIS_OPENCL_GMRES_REUSE_NORM");
    int reuse_norm=reuse && !strcmp(reuse,"1"),have_norm=0;
    size_t reused_norm=0;
    size_t cgs2_start=0;
    int fused=fusion && !strcmp(fusion,"1");
    size_t fused_calls=0;
    cl_int err;
    int profile_phase=-1;
    double profile_start=-1.0;
    double norm,t,a,f,rot,certified,deadline;
    if (!s || s->disabled || n<=0 || nnz<=0 || maxiter<=0 ||
        maxiter==INT_MAX || restart<=0 || restart>LIMIT ||
        !ptr || !idx || !val || !b || !r0 || !x || !iterations || !residual ||
        !isfinite(bnrm) || bnrm<=0 || !isfinite(tol) || tol<0 ||
        sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double) ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double)) return 0;
    if (ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for (i=0;i<n;++i)
        if (ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
            !isfinite(x[i]) || !isfinite(r0[i]) || !isfinite(b[i]) ||
            (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0))) return 0;
    for (j=0;j<nnz;++j)
        if (idx[j]<0 || idx[j]>=n || !isfinite(val[j])) return 0;
    m=restart<maxiter?restart:maxiter;
    if (m>n) m=n;
    ld=(size_t)m+1;
    bytes=(size_t)n*sizeof(cl_double);
    h=malloc(ld*(size_t)m*sizeof(*h));
    g=malloc(ld*sizeof(*g));
    c=malloc((size_t)m*sizeof(*c));
    sn=malloc((size_t)m*sizeof(*sn));
    candidate=malloc(bytes);
    deadline=lis_opencl_trial_deadline(getenv("LIS_OPENCL_TRIAL_MAX_SECONDS"),lis_opencl_spmv_tune_now());
    if (!h || !g || !c || !sn || !candidate || deadline<0 ||
        !lis_opencl_state_init(s)) goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_BUFFERS);
    sizes[0]=((size_t)n+1)*sizeof(cl_int);
    sizes[1]=(size_t)nnz*sizeof(cl_int);
    sizes[2]=(size_t)nnz*sizeof(cl_double);
    for (i=0;i<3;++i)
        if (!lis_opencl_reserve(s,i,sizes[i])) goto done;
    if (!lis_opencl_upload_matrix(s,0,ptr) ||
        !lis_opencl_upload_matrix(s,1,idx) ||
        !lis_opencl_upload_matrix(s,2,val)) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,bytes,x,&err);
    if (err!=CL_SUCCESS || !dx) goto done;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,(void *)b,&err);
    if (err!=CL_SUCCESS || !db) goto done;
    if (diagonal) {
        d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                              bytes,(void *)diagonal,&err);
        if (err!=CL_SUCCESS || !d) goto done;
    }
    for (i=0;i<=m;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if (err!=CL_SUCCESS || !v[i]) goto done;
        if (i<m) {
            z[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if (err!=CL_SUCCESS || !z[i]) goto done;
        }
    }
    if (s->cl.clEnqueueWriteBuffer(s->queue,v[0],CL_TRUE,0,bytes,r0,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_PREPARE);
    if(fused && (!lis_opencl_reduction_init(s) ||
       !lis_opencl_optional_prepare(s,&s->axpy_norm,"lis_axpy_norm",&s->axpy_norm_local,
            s->reduction_local,1,n,1))) fused=0;
    if((cgs2 || batched) && !lis_opencl_optional_prepare(s,&s->cgs4_update,
            "lis_cgs4_update",NULL,0,0,n,0)) cgs2=batched=0;
    if(cgs2 && (!lis_opencl_optional_prepare(s,&s->cgs4_dot,"lis_cgs4_dot",&s->cgs4_dot_local,
            128,4,n,((size_t)m+3)/4) ||
       !lis_opencl_optional_prepare(s,&s->cgs4_finish,"lis_cgs4_finish",&s->cgs4_finish_local,
            128,4,1,1))) cgs2=0;
    cgs2_start=s->cgs2_reads;
    update_start=s->gmres_update_launches;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_ITERATIONS);
    while (iter<maxiter) {
        if(lis_opencl_trial_expired(deadline)) goto done;
        if(have_norm) { ++reused_norm;++s->gmres_reused_norm_reads; }
        else if(!lis_opencl_vec_nrm2(s,n,v[0],&norm)) goto done;
        have_norm=0;
        if(!isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
        if (norm<=0 || !isfinite(1.0/norm) ||
            !lis_opencl_vec_scale(s,n,1.0/norm,v[0])) goto done;
        memset(g,0,ld*sizeof(*g));
        g[0]=norm;
        used=0;
        for (j=0;j<m && iter<maxiter;++j) {
            double *col=h+(size_t)j*ld;
            if(lis_opencl_trial_expired(deadline)) goto done;
            if (!lis_opencl_apply_diag(s,n,d,v[j],z[j]) ||
                !lis_opencl_spmv_device(s,n,z[j],v[j+1])) goto done;
            if(cgs2 && j>=3 && !lis_opencl_cgs2(s,n,j+1,v,v[j+1],col,&norm)) {
                if(!lis_opencl_optional_fallback(s,"GMRES CGS2")) goto done;
                cgs2=0;
            }
            if(!cgs2 || j<3) {
                for (k=0;k<=j;++k) {
                    if (!lis_opencl_vec_dot(s,n,v[k],v[j+1],&t) || !isfinite(t)) goto done;
                    if(fused && k==j) {
                        if(!lis_opencl_vec_axpy_norm(s,n,-t,v[k],v[j+1],&norm)) {
                            if(!lis_opencl_optional_fallback(s,"GMRES AXPY/NRM2")) goto done;
                            fused=0;
                        } else ++fused_calls;
                    }
                    if((!fused || k!=j) && !lis_opencl_vec_axpy(s,n,-t,v[k],v[j+1])) goto done;
                    col[k]=t;
                }
                if ((!fused && !lis_opencl_vec_nrm2(s,n,v[j+1],&norm)) || !isfinite(norm)) goto done;
            }
            col[j+1]=norm;
            if (norm>0 && (!isfinite(1.0/norm) ||
                !lis_opencl_vec_scale(s,n,1.0/norm,v[j+1]))) goto done;
            for (k=0;k<j;++k) {
                a=col[k]; f=col[k+1];
                col[k]=c[k]*a+sn[k]*f;
                col[k+1]=-sn[k]*a+c[k]*f;
            }
            rot=hypot(col[j],col[j+1]);
            if (!isfinite(rot) || rot==0) goto done;
            c[j]=col[j]/rot; sn[j]=col[j+1]/rot;
            col[j]=rot; col[j+1]=0;
            g[j+1]=-sn[j]*g[j]; g[j]*=c[j];
            ++iter; used=j+1;
            if (!isfinite(g[j+1])) goto done;
            if (fabs(g[j+1])*bnrm<=tol || norm==0) break;
        }
        if (!used) goto done;
        for (i=used-1;i>=0;--i) {
            t=g[i];
            for (j=i+1;j<used;++j) t-=h[i+(size_t)j*ld]*g[j];
            a=h[i+(size_t)i*ld];
            if (!isfinite(a) || a==0) goto done;
            g[i]=t/a;
            if (!isfinite(g[i])) goto done;
        }
        if(batched && !lis_opencl_gmres_update(s,n,used,z,g,dx)) {
            if(!lis_opencl_optional_fallback(s,"GMRES batch update")) goto done;
            batched=0;
        }
        if(!batched) {
            for (i=0;i<used;++i)
                if (!lis_opencl_vec_axpy(s,n,g[i],z[i],dx)) goto done;
        }
        /* Recompute true residual on GPU after every restart. */
        if (!lis_opencl_spmv_device(s,n,dx,v[0]) ||
            !lis_opencl_vec_xpay(s,n,-1,db,v[0]) ||
            !lis_opencl_vec_nrm2(s,n,v[0],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
        have_norm=reuse_norm;
    }
    goto done;
certify:
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_READBACK);
    if (lis_cl_command_event(&s->cl,&s->ilu.cmd_event,1)!=1 ||
        !lis_opencl_amg_coarse_ok(s)) goto done;
    if (s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,bytes,candidate,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_CERTIFY);
    certified=0;
    for (i=0;i<n;++i) {
        double ax=0;
        if (!isfinite(candidate[i])) goto done;
        for (j=ptr[i];j<ptr[i+1];++j) ax+=val[j]*candidate[idx[j]];
        if (!isfinite(ax)) goto done;
        certified=hypot(certified,b[i]-ax);
    }
    certified*=bnrm;
    if (!isfinite(certified) || certified>tol) goto done;
    memcpy(x,candidate,bytes);
    *iterations=iter; *residual=certified; ok=1;
    if(reuse_norm && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES reused restart norm reads=%zu\n",reused_norm);
    if((batched || s->gmres_update_launches!=update_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES batched solution update launches=%zu\n",s->gmres_update_launches-update_start);
    if((cgs2 || s->cgs2_reads!=cgs2_start) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES CGS2 coefficient reads=%zu\n",s->cgs2_reads-cgs2_start);
    if((fused || fused_calls) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: GMRES/FGMRES fused AXPY/NRM2 reads=%zu\n",fused_calls);
done:
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,LIS_CL_PROF_TRIAL_CLEANUP);
    if (s->queue) s->cl.clFinish(s->queue);
    if (dx) s->cl.clReleaseMemObject(dx);
    if (db) s->cl.clReleaseMemObject(db);
    if (d) s->cl.clReleaseMemObject(d);
    for (i=0;i<=LIMIT;++i) if (v[i]) s->cl.clReleaseMemObject(v[i]);
    for (i=0;i<LIMIT;++i) if (z[i]) s->cl.clReleaseMemObject(z[i]);
    free(candidate); free(h); free(g); free(c); free(sn);
    lis_opencl_profile_switch(&s->profile,&profile_phase,&profile_start,-1);
    return ok;
}
#endif
