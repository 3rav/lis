#ifndef FEA_PAIR_ENRICH_H
#define FEA_PAIR_ENRICH_H
#include "fea_signed_reduce.h"
typedef struct {int rank,selected,products;double relative;} fpe_info;
/* Minimize ||r-A*d|| in span(p,q), with optional NULL direction.
 * d must not overlap any input. Only publish on actual residual improvement.
 * Returns 0 on valid input, including no improvement; nonzero on failure.
 * selected=0 no commit, 1/2 individual, 3 joint. Workspace is internal. */
int fpe_enrich(const fsr_csr *A,const double *r,const double *p,const double *q,
               double *d,fpe_info *info);
#endif
