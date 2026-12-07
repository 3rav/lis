/* GPU correctness and transfer-reuse regression. Exit 77 = no FP64 GPU. */
#include "../src/matvec/lis_matvec_opencl.h"
#include <stdio.h>
#include <math.h>

static int matches(const double *y, const double *expected, int n)
{
    int i;
    for (i = 0; i < n; ++i) {
        if (!(fabs(y[i] - expected[i]) <= 1e-12)) {
            fprintf(stderr, "row %d: got %.17g, expected %.17g\n",
                    i, y[i], expected[i]);
            return 0;
        }
    }
    return 1;
}

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #expr); goto done; \
} } while (0)

int main(void)
{
    int ptr[] = {0, 2, 2, 4, 5};
    int idx[] = {0, 2, 1, 3, 3};
    double val[] = {2, -1, 3, 4, -2};
    double x[] = {1, 2, 3, 4};
    double y[] = {99, 99, 99, 99};
    const double first[] = {-1, 0, 22, -8};
    const double changed_x[] = {3, 0, 22, -8};
    const double changed_val[] = {9, 0, 22, -8};
    const double changed_idx[] = {10, 0, 22, -8};
    const double changed_ptr[] = {12, -2, 22, -8};
    const int ptr2[] = {0, 1, 2};
    const int idx2[] = {0, 1};
    const double val2[] = {5, 6}, x2[] = {2, 3}, exp2[] = {10, 18};
    lis_opencl_state s = {0};
    cl_context context;
    cl_kernel kernel;
    cl_mem buffers[5];
    int rc = 1;

    CHECK(!lis_opencl_csr_spmv_cached(&s, 0, 0, ptr, idx, val, x, y));
    CHECK(y[0] == 99);
    if (!lis_opencl_find_gpu()) {
        puts("SKIP: no available OpenCL GPU with FP64 and compiler");
        rc = 77;
        goto done;
    }
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, first, 4));
    CHECK(s.matrix_uploads == 3);
    context = s.context;
    kernel = s.kernel;
    memcpy(buffers, s.buffers, sizeof(buffers));

    /* Same matrix, new vector: no CSR uploads and no resource recreation. */
    x[0] = 3;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_x, 4));
    CHECK(s.matrix_uploads == 3);
    CHECK(s.context == context && s.kernel == kernel);
    CHECK(memcmp(buffers, s.buffers, sizeof(buffers)) == 0);

    /* In-place changes must invalidate exactly the modified CSR buffer. */
    val[0] = 4;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_val, 4));
    CHECK(s.matrix_uploads == 4);
    idx[1] = 1;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_idx, 4));
    CHECK(s.matrix_uploads == 5);
    ptr[1] = 1;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_ptr, 4));
    CHECK(s.matrix_uploads == 6);

    /* Different matrix sizes keep the context/program but resize buffers. */
    CHECK(lis_opencl_csr_spmv_cached(&s, 2, 2, ptr2, idx2, val2, x2, y));
    CHECK(matches(y, exp2, 2));
    CHECK(s.matrix_uploads == 9);
    CHECK(s.context == context && s.kernel == kernel);
    CHECK(s.sizes[0] == 3 * sizeof(cl_int));
    CHECK(s.sizes[4] == 2 * sizeof(cl_double));

    /* Invalid input cannot corrupt the caller's output or cached state. */
    CHECK(!lis_opencl_csr_spmv_cached(&s, 2, 2, NULL, idx2, val2, x2, y));
    CHECK(matches(y, exp2, 2));
    CHECK(s.matrix_uploads == 9);
    rc = 0;
    puts("PASS: OpenCL CSR SpMV and matrix transfer reuse");
done:
    lis_opencl_state_destroy(&s);
    return rc;
}
