/* Standalone OpenCL CSR correctness smoke test. Exit 77 = no FP64 GPU. */
#include "../src/matvec/lis_matvec_opencl.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    const int ptr[] = {0, 2, 2, 4, 5};
    const int idx[] = {0, 2, 1, 3, 3};
    const double val[] = {2, -1, 3, 4, -2};
    const double x[] = {1, 2, 3, 4};
    const double expected[] = {-1, 0, 22, -8};
    double y[] = {99, 99, 99, 99};
    int i, repeat;

    if (lis_opencl_csr_spmv(0, 0, ptr, idx, val, x, y) || y[0] != 99) {
        fprintf(stderr, "Invalid-input fallback changed output\n");
        return 1;
    }
    if (!lis_opencl_find_gpu()) {
        puts("SKIP: no available OpenCL GPU with FP64 and compiler");
        return 77;
    }
    for (repeat = 0; repeat < 2; ++repeat) {
        if (!lis_opencl_csr_spmv(4, 5, ptr, idx, val, x, y)) {
            fprintf(stderr, "OpenCL execution failed\n");
            return 1;
        }
        for (i = 0; i < 4; ++i) {
            if (!(fabs(y[i] - expected[i]) <= 1e-12)) {
                fprintf(stderr, "row %d: got %.17g, expected %.17g\n",
                        i, y[i], expected[i]);
                return 1;
            }
        }
    }
    puts("PASS: OpenCL CSR SpMV");
    return 0;
}
