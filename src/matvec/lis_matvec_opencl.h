/* Experimental, opt-in OpenCL 1.2 CSR SpMV backend.
 * A solve-scoped state reuses device resources; host CSR bytes remain authoritative.
 * Return 1 only after a complete result has been copied to y; otherwise 0.
 */
#ifndef LIS_MATVEC_OPENCL_H
#define LIS_MATVEC_OPENCL_H

#ifndef CL_TARGET_OPENCL_VERSION
#define CL_TARGET_OPENCL_VERSION 120
#endif
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#ifdef __APPLE__
#include <OpenCL/opencl.h>
#else
#include <CL/cl.h>
#endif
#include <stdlib.h>
#include <string.h>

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

static cl_device_id lis_opencl_find_gpu(void)
{
    cl_uint np = 0, nd = 0, i, j;
    cl_platform_id *platforms = NULL;
    cl_device_id *devices = NULL, selected = NULL;
    cl_device_fp_config fp64;
    cl_bool available, compiler;

    if (clGetPlatformIDs(0, NULL, &np) != CL_SUCCESS || !np)
        return NULL;
    if ((size_t)np > (size_t)-1 / sizeof(*platforms))
        return NULL;
    platforms = malloc((size_t)np * sizeof(*platforms));
    if (!platforms)
        return NULL;
    if (clGetPlatformIDs(np, platforms, NULL) != CL_SUCCESS)
        goto done;

    for (i = 0; i < np && !selected; ++i) {
        if (clGetDeviceIDs(platforms[i], CL_DEVICE_TYPE_GPU, 0,
                           NULL, &nd) != CL_SUCCESS || !nd)
            continue;
        if ((size_t)nd > (size_t)-1 / sizeof(*devices))
            continue;
        devices = malloc((size_t)nd * sizeof(*devices));
        if (!devices)
            break;
        if (clGetDeviceIDs(platforms[i], CL_DEVICE_TYPE_GPU,
                           nd, devices, NULL) == CL_SUCCESS) {
            for (j = 0; j < nd; ++j) {
                if (clGetDeviceInfo(devices[j], CL_DEVICE_AVAILABLE,
                                    sizeof(available), &available, NULL) == CL_SUCCESS &&
                    available &&
                    clGetDeviceInfo(devices[j], CL_DEVICE_COMPILER_AVAILABLE,
                                    sizeof(compiler), &compiler, NULL) == CL_SUCCESS &&
                    compiler &&
                    clGetDeviceInfo(devices[j], CL_DEVICE_DOUBLE_FP_CONFIG,
                                    sizeof(fp64), &fp64, NULL) == CL_SUCCESS && fp64) {
                    selected = devices[j];
                    break;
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

/* Zero-initialize before first use; destroy once at end of the scope.
 * Each state belongs to one calling thread. No borrowed host pointers are
 * retained: byte-for-byte snapshots allow safe reuse even with mutable CSR.
 */
typedef struct {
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
    size_t matrix_uploads;
} lis_opencl_state;

static void lis_opencl_state_destroy(lis_opencl_state *s)
{
    int i;
    if (s->queue) clFinish(s->queue);
    for (i = 0; i < 5; ++i)
        if (s->buffers[i]) clReleaseMemObject(s->buffers[i]);
    if (s->kernel) clReleaseKernel(s->kernel);
    if (s->program) clReleaseProgram(s->program);
    if (s->queue) clReleaseCommandQueue(s->queue);
    if (s->context) clReleaseContext(s->context);
    for (i = 0; i < 3; ++i) free(s->shadow[i]);
    free(s->result);
    memset(s, 0, sizeof(*s));
}

static int lis_opencl_state_init(lis_opencl_state *s)
{
    cl_device_id device;
    cl_int err;
    const char *source = lis_opencl_csr_source;
    if (s->disabled) return 0;
    if (s->context) return 1;
    device = lis_opencl_find_gpu();
    if (!device) return 0;
    s->context = clCreateContext(NULL, 1, &device, NULL, NULL, &err);
    if (err != CL_SUCCESS || !s->context) return 0;
    s->queue = clCreateCommandQueue(s->context, device, 0, &err);
    if (err != CL_SUCCESS || !s->queue) return 0;
    s->program = clCreateProgramWithSource(s->context, 1, &source, NULL, &err);
    if (err != CL_SUCCESS || !s->program) return 0;
    err = clBuildProgram(s->program, 1, &device, "-cl-std=CL1.2", NULL, NULL);
    if (err != CL_SUCCESS) return 0;
    s->kernel = clCreateKernel(s->program, "csr_spmv", &err);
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
    buffer = clCreateBuffer(s->context,
        slot == 4 ? CL_MEM_WRITE_ONLY : CL_MEM_READ_ONLY,
        bytes, NULL, &err);
    if (err != CL_SUCCESS || !buffer) {
        if (buffer) clReleaseMemObject(buffer);
        free(host);
        return 0;
    }
    if (s->buffers[slot]) clReleaseMemObject(s->buffers[slot]);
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
    if (clEnqueueWriteBuffer(s->queue, s->buffers[slot], CL_TRUE,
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
    cl_int rows;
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
    if (clEnqueueWriteBuffer(s->queue, s->buffers[3], CL_TRUE,
                            0, sizes[3], x, 0, NULL, NULL) != CL_SUCCESS)
        goto fail;
    rows = (cl_int)n;
    if (clSetKernelArg(s->kernel, 0, sizeof(rows), &rows) != CL_SUCCESS)
        goto fail;
    for (i = 0; i < 5; ++i)
        if (clSetKernelArg(s->kernel, (cl_uint)i + 1, sizeof(cl_mem),
                           &s->buffers[i]) != CL_SUCCESS)
            goto fail;
    global = (size_t)n;
    if (clEnqueueNDRangeKernel(s->queue, s->kernel, 1, NULL, &global,
                               NULL, 0, NULL, NULL) != CL_SUCCESS)
        goto fail;
    if (clEnqueueReadBuffer(s->queue, s->buffers[4], CL_TRUE, 0, sizes[4],
                            s->result, 0, NULL, NULL) != CL_SUCCESS)
        goto fail;
    memcpy(y, s->result, sizes[4]);
    return 1;

fail:
    lis_opencl_state_destroy(s);
    s->disabled = 1;
    return 0;
}
#endif
