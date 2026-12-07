/* Experimental, opt-in OpenCL 1.2 CSR SpMV backend.
 * No LIS state or device buffers survive a call in this first implementation.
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

/* Requires a valid, unsplit, square CSR matrix (zero-based indices).
 * The host int and double representations must match OpenCL int/double.
 */
static int lis_opencl_csr_spmv(int n, int nnz, const int *ptr,
                              const int *idx, const double *val,
                              const double *x, double *y)
{
    cl_device_id device;
    cl_context context = NULL;
    cl_command_queue queue = NULL;
    cl_program program = NULL;
    cl_kernel kernel = NULL;
    cl_mem buffers[5] = {NULL, NULL, NULL, NULL, NULL};
    cl_int err, rows;
    const char *source = lis_opencl_csr_source;
    size_t sizes[5], global;
    void *host[4];
    double *result = NULL;
    int i, ok = 0;

    if (n <= 0 || nnz <= 0 || !ptr || !idx || !val || !x || !y ||
        sizeof(int) != sizeof(cl_int) || sizeof(double) != sizeof(cl_double))
        return 0;
    if ((size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double))
        return 0;

    device = lis_opencl_find_gpu();
    if (!device)
        return 0;
    sizes[0] = ((size_t)n + 1) * sizeof(cl_int);
    sizes[1] = (size_t)nnz * sizeof(cl_int);
    sizes[2] = (size_t)nnz * sizeof(cl_double);
    sizes[3] = sizes[4] = (size_t)n * sizeof(cl_double);
    host[0] = (void *)ptr;
    host[1] = (void *)idx;
    host[2] = (void *)val;
    host[3] = (void *)x;
    result = malloc(sizes[4]);
    if (!result)
        return 0;

    context = clCreateContext(NULL, 1, &device, NULL, NULL, &err);
    if (err != CL_SUCCESS) goto done;
    queue = clCreateCommandQueue(context, device, 0, &err);
    if (err != CL_SUCCESS) goto done;
    program = clCreateProgramWithSource(context, 1, &source, NULL, &err);
    if (err != CL_SUCCESS) goto done;
    err = clBuildProgram(program, 1, &device, "-cl-std=CL1.2", NULL, NULL);
    if (err != CL_SUCCESS) goto done;
    kernel = clCreateKernel(program, "csr_spmv", &err);
    if (err != CL_SUCCESS) goto done;

    for (i = 0; i < 4; ++i) {
        buffers[i] = clCreateBuffer(context,
            CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, sizes[i], host[i], &err);
        if (err != CL_SUCCESS) goto done;
    }
    buffers[4] = clCreateBuffer(context, CL_MEM_WRITE_ONLY, sizes[4], NULL, &err);
    if (err != CL_SUCCESS) goto done;
    rows = (cl_int)n;
    if (clSetKernelArg(kernel, 0, sizeof(rows), &rows) != CL_SUCCESS)
        goto done;
    for (i = 0; i < 5; ++i)
        if (clSetKernelArg(kernel, (cl_uint)i + 1, sizeof(cl_mem),
                           &buffers[i]) != CL_SUCCESS)
            goto done;
    global = (size_t)n;
    if (clEnqueueNDRangeKernel(queue, kernel, 1, NULL, &global,
                               NULL, 0, NULL, NULL) != CL_SUCCESS)
        goto done;
    if (clEnqueueReadBuffer(queue, buffers[4], CL_TRUE, 0, sizes[4],
                            result, 0, NULL, NULL) != CL_SUCCESS)
        goto done;
    memcpy(y, result, sizes[4]);
    ok = 1;

done:
    if (queue) clFinish(queue);
    for (i = 0; i < 5; ++i)
        if (buffers[i]) clReleaseMemObject(buffers[i]);
    if (kernel) clReleaseKernel(kernel);
    if (program) clReleaseProgram(program);
    if (queue) clReleaseCommandQueue(queue);
    if (context) clReleaseContext(context);
    free(result);
    return ok;
}
#endif
