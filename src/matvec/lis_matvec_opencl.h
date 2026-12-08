/* Private scalar CSR baseline; solve-scoped exact matrix byte cache. */
#ifndef LIS_MATVEC_OPENCL_H
#define LIS_MATVEC_OPENCL_H
#define CL_TARGET_OPENCL_VERSION 310
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#include <stdio.h>
#include <stdint.h>
#include <limits.h>
#include <float.h>
#include <errno.h>
#include "lis_opencl_loader.h"
#include "lis_opencl_device.h"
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
    "}\n";

typedef struct {
    lis_cl_api cl;
    cl_device_id device;
    cl_context context;
    cl_command_queue queue;
    cl_program program;
    cl_kernel kernel;
    cl_mem buffers[5];
    size_t sizes[5];
    unsigned char *shadow[3];
    int valid[3];
    double *result;
    int disabled;
    int api_version, c_version;
    size_t matrix_uploads, spmv_scalar_calls;
} lis_opencl_state;

static void lis_opencl_state_destroy(lis_opencl_state *s)
{
    int i;
    if (s->queue) s->cl.clFinish(s->queue);
    for (i = 0; i < 5; ++i)
        if (s->buffers[i]) s->cl.clReleaseMemObject(s->buffers[i]);
    if (s->kernel) s->cl.clReleaseKernel(s->kernel);
    if (s->program) s->cl.clReleaseProgram(s->program);
    if (s->queue) s->cl.clReleaseCommandQueue(s->queue);
    if (s->context) s->cl.clReleaseContext(s->context);
    for (i = 0; i < 3; ++i) free(s->shadow[i]);
    free(s->result);
    lis_cl_unload(&s->cl);
    memset(s, 0, sizeof(*s));
}

static int lis_opencl_state_init(lis_opencl_state *s)
{
    lis_opencl_device selected;
    cl_device_id device;
    cl_int err;
    const char *source = lis_opencl_csr_source;
    const char *option;
    if (s->disabled) return 0;
    if (s->context) return s->queue && s->program && s->kernel;
    if (!lis_cl_load(&s->cl)) {
        if (lis_opencl_verbose()) fprintf(stderr, "LIS OpenCL: runtime unavailable\n");
        return 0;
    }
    selected = lis_opencl_select_gpu(&s->cl);
    device = selected.device;
    if (!device) return 0;
    s->device = device;
    s->api_version = selected.api_version;
    s->c_version = selected.c_version;
    option = lis_opencl_build_option(s->c_version);
    if (!option) return 0;
    if (lis_opencl_verbose())
        fprintf(stderr, "LIS OpenCL: API %d.%d, compiler %s, FP64\n",
                s->api_version / 100, (s->api_version % 100) / 10, option);
    s->context = s->cl.clCreateContext(NULL, 1, &device, NULL, NULL, &err);
    if (err != CL_SUCCESS || !s->context) return 0;
    if (s->api_version >= 200) {
        if (!s->cl.clCreateCommandQueueWithProperties) return 0;
        s->queue = s->cl.clCreateCommandQueueWithProperties(s->context, device,
                                                       NULL, &err);
    }
    else
        s->queue = s->cl.clCreateCommandQueue(s->context, device, 0, &err);
    if (err != CL_SUCCESS || !s->queue) return 0;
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
    s->valid[slot] = 1;
    ++s->matrix_uploads;
    return 1;
}

/* Requires valid, unsplit, square CSR (zero-based indices).
 * The host int and double representations must match OpenCL int/double.
 * An OpenCL failure disables this state until destroyed, leaving y intact.
 */
static int lis_opencl_csr_spmv_cached(lis_opencl_state *s, int n, int nnz,
                                     const int *ptr, const int *idx,
                                     const double *val, const double *x,
                                     double *y)
{
    cl_int rows,status;
    cl_event event=NULL;
    size_t sizes[5], global;
    int i;
    if (s->disabled || n <= 0 || nnz <= 0 ||
        !ptr || !idx || !val || !x || !y ||
        sizeof(int) != sizeof(cl_int) || sizeof(double) != sizeof(cl_double))
        return 0;
    if ((size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double))
        return 0;

    if (ptr[0] != 0 || ptr[n] != nnz) return 0;
    for (i=0;i<n;++i) if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz) return 0;
    for (i=0;i<nnz;++i) if(idx[i]<0 || idx[i]>=n) return 0;
    if (!lis_opencl_state_init(s)) goto fail;
    sizes[0] = ((size_t)n + 1) * sizeof(cl_int);
    sizes[1] = (size_t)nnz * sizeof(cl_int);
    sizes[2] = (size_t)nnz * sizeof(cl_double);
    sizes[3] = sizes[4] = (size_t)n * sizeof(cl_double);

    for (i = 0; i < 5; ++i)
        if (!lis_opencl_reserve(s, i, sizes[i])) goto fail;
    if (!lis_opencl_upload_matrix(s, 0, ptr) ||
        !lis_opencl_upload_matrix(s, 1, idx) ||
        !lis_opencl_upload_matrix(s, 2, val))
        goto fail;
    if (s->cl.clEnqueueWriteBuffer(s->queue, s->buffers[3], CL_TRUE,
                            0, sizes[3], x, 0, NULL, NULL) != CL_SUCCESS)
        goto fail;
    rows = (cl_int)n;
    if (s->cl.clSetKernelArg(s->kernel, 0, sizeof(rows), &rows) != CL_SUCCESS)
        goto fail;
    for (i = 0; i < 5; ++i)
        if (s->cl.clSetKernelArg(s->kernel, (cl_uint)i + 1, sizeof(cl_mem),
                           &s->buffers[i]) != CL_SUCCESS)
            goto fail;
    global = (size_t)n;
    if (s->cl.clEnqueueNDRangeKernel(s->queue, s->kernel, 1, NULL, &global,
                               NULL, 0, NULL, &event) != CL_SUCCESS || !event)
        goto fail;
    if (s->cl.clEnqueueReadBuffer(s->queue, s->buffers[4], CL_TRUE, 0, sizes[4],
                            s->result, 1, &event, NULL) != CL_SUCCESS ||
        s->cl.clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,
                           sizeof(status),&status,NULL)!=CL_SUCCESS ||
        status!=CL_COMPLETE)
        goto fail;
    if(s->cl.clReleaseEvent(event)!=CL_SUCCESS) goto fail;
    event=NULL;
    memcpy(y, s->result, sizes[4]);
    ++s->spmv_scalar_calls;
    return 1;

fail:
    {
        size_t uploads=s->matrix_uploads,calls=s->spmv_scalar_calls;
        if(event) s->cl.clReleaseEvent(event);
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: scalar CSR offload failed; using CPU for the remainder of this solve\n");
        lis_opencl_state_destroy(s);
        s->matrix_uploads=uploads;
        s->spmv_scalar_calls=calls;
        s->disabled=1;
    }
    return 0;
}
#endif
