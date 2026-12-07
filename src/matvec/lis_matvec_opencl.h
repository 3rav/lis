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
#include "lis_opencl_loader.h"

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
    if (cl->clGetDeviceInfo(device, CL_DEVICE_NUMERIC_VERSION, sizeof(version),
                        &version, NULL) == CL_SUCCESS)
        return (int)(100 * CL_VERSION_MAJOR(version) +
                     10 * CL_VERSION_MINOR(version));
    return lis_opencl_version_string(cl, device, CL_DEVICE_VERSION);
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

static lis_opencl_device lis_opencl_select_gpu(const lis_cl_api *cl)
{
    cl_uint np = 0, nd = 0, i, j;
    cl_platform_id *platforms = NULL;
    cl_device_id *devices = NULL;
    lis_opencl_device selected = {0};
    cl_device_fp_config fp64;
    cl_bool available, compiler;
    int minimum = lis_opencl_minimum(), api, language;
    if (!cl->handle) return selected;
    if (!minimum) {
        if (lis_opencl_verbose())
            fprintf(stderr, "LIS OpenCL: invalid LIS_OPENCL_MIN_VERSION\n");
        return selected;
    }
    if (cl->clGetPlatformIDs(0, NULL, &np) != CL_SUCCESS || !np)
        return selected;
    if ((size_t)np > (size_t)-1 / sizeof(*platforms))
        return selected;
    platforms = malloc((size_t)np * sizeof(*platforms));
    if (!platforms)
        return selected;
    if (cl->clGetPlatformIDs(np, platforms, NULL) != CL_SUCCESS)
        goto done;

    for (i = 0; i < np; ++i) {
        if (cl->clGetDeviceIDs(platforms[i], CL_DEVICE_TYPE_GPU, 0,
                           NULL, &nd) != CL_SUCCESS || !nd)
            continue;
        if ((size_t)nd > (size_t)-1 / sizeof(*devices))
            continue;
        devices = malloc((size_t)nd * sizeof(*devices));
        if (!devices)
            break;
        if (cl->clGetDeviceIDs(platforms[i], CL_DEVICE_TYPE_GPU,
                           nd, devices, NULL) == CL_SUCCESS) {
            for (j = 0; j < nd; ++j) {
                if (cl->clGetDeviceInfo(devices[j], CL_DEVICE_AVAILABLE,
                                    sizeof(available), &available, NULL) != CL_SUCCESS ||
                    !available ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_COMPILER_AVAILABLE,
                                    sizeof(compiler), &compiler, NULL) != CL_SUCCESS ||
                    !compiler ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_DOUBLE_FP_CONFIG,
                                    sizeof(fp64), &fp64, NULL) != CL_SUCCESS || !fp64)
                    continue;
                api = lis_opencl_api_version(cl, devices[j]);
                if (api < minimum) continue;
                language = lis_opencl_choose_language(
                    lis_opencl_languages(cl, devices[j], api), minimum);
                if (!language) continue;
                if (language > selected.c_version ||
                    (language == selected.c_version && api > selected.api_version)) {
                    selected.device = devices[j];
                    selected.api_version = api;
                    selected.c_version = language;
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
    size_t matrix_uploads;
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
    if (s->context) return 1;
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
                               NULL, 0, NULL, NULL) != CL_SUCCESS)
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
#endif
