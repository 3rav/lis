/* End-to-end native LIS CG contract. Run with LIS_OPENCL_CG=1 for the
 * resident path; without a compatible GPU this must still pass on CPU.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <math.h>
#include <stdio.h>

int main(int argc, char **argv)
{
    LIS_MATRIX A = NULL;
    LIS_VECTOR b = NULL, x = NULL;
    LIS_SOLVER solver = NULL;
    const int ptr[] = {0, 2, 5, 7};
    const int idx[] = {0, 1, 0, 1, 2, 1, 2};
    const double val[] = {4, -1, -1, 4, -1, -1, 3};
    const double rhs[] = {2, 4, 7};
    LIS_INT i, j;
    int rc = 1;
    if (lis_initialize(&argc, &argv)) return 1;
    if (lis_matrix_create(LIS_COMM_WORLD, &A) ||
        lis_matrix_set_size(A, 0, 3)) goto done;
    for (i = 0; i < 3; ++i)
        for (j = ptr[i]; j < ptr[i+1]; ++j)
            if (lis_matrix_set_value(LIS_INS_VALUE, i, idx[j], val[j], A))
                goto done;
    if (lis_matrix_set_type(A, LIS_MATRIX_CSR) ||
        lis_matrix_assemble(A) ||
        lis_vector_duplicate(A, &b) ||
        lis_vector_duplicate(A, &x) ||
        lis_solver_create(&solver)) goto done;
    for (i = 0; i < 3; ++i)
        if (lis_vector_set_value(LIS_INS_VALUE, i, rhs[i], b)) goto done;
    if (lis_vector_set_all(0.0, x) ||
        lis_solver_set_option("-i cg -p none -scale none -print none "
                              "-maxiter 20 -maxiter_noimp 0 -tol 1e-12", solver) ||
        lis_solve(A, b, x, solver)) goto done;
    if (solver->retcode != LIS_SUCCESS || !isfinite(solver->resid) ||
        solver->resid > 1e-12) goto done;
    for (i = 0; i < 3; ++i)
        if (!(fabs(x->value[i] - (double)(i+1)) <= 1e-10)) goto done;
    rc = 0;
    puts("PASS: native LIS CG solution and certified residual");
done:
    if (solver) lis_solver_destroy(solver);
    if (x) lis_vector_destroy(x);
    if (b) lis_vector_destroy(b);
    if (A) lis_matrix_destroy(A);
    lis_finalize();
    if (rc) fprintf(stderr, "FAIL: native LIS CG contract\n");
    return rc;
}
