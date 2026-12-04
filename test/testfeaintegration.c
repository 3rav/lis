/* Exercise the three experimental mechanisms together on a public synthetic sequence. */
#include "lis_config.h"
#include "lislib.h"
#include <stdio.h>
#include <math.h>

#define CK(c) do { if(!(c)) { fprintf(stderr,"FAIL %d %s\n",__LINE__,#c); goto done; } } while(0)
#define OK(c) CK((c)==LIS_SUCCESS)
static int creates, refreshes, refresh_errors;
extern LIS_INT __real_lis_precon_create(LIS_SOLVER,LIS_PRECON*);
extern LIS_INT __real_lis_precon_update_ilut_frozen(LIS_SOLVER,LIS_PRECON);
LIS_INT __wrap_lis_precon_create(LIS_SOLVER s,LIS_PRECON *p)
{ creates++; return __real_lis_precon_create(s,p); }
LIS_INT __wrap_lis_precon_update_ilut_frozen(LIS_SOLVER s,LIS_PRECON p)
{ LIS_INT rc; refreshes++; rc=__real_lis_precon_update_ilut_frozen(s,p); if(rc)refresh_errors++; return rc; }

static LIS_INT make(LIS_MATRIX *A, int extra, int heterogeneous, double scale)
{
    LIS_INT rc,i;
    if((rc=lis_matrix_create(LIS_COMM_WORLD,A)) || (rc=lis_matrix_set_size(*A,0,64)))return rc;
    for(i=0;i<64;i++) {
        double d=scale*(6.0+0.03*i)*(heterogeneous?1.0+0.07*(i%7):1.0);
        if((rc=lis_matrix_set_value(LIS_INS_VALUE,i,i,d,*A)) ||
           (rc=lis_matrix_set_value(LIS_INS_VALUE,i,i^1,-0.4*scale,*A)))return rc;
    }
    if(extra && ((rc=lis_matrix_set_value(LIS_INS_VALUE,1,2,-0.8*scale,*A)) ||
                 (rc=lis_matrix_set_value(LIS_INS_VALUE,2,1,-0.8*scale,*A))))return rc;
    if((rc=lis_matrix_set_type(*A,LIS_MATRIX_CSR)) || (rc=lis_matrix_assemble(*A)))return rc;
    return lis_matrix_sort_csr(*A);
}

int main(int argc,char **argv)
{
    LIS_MATRIX a=NULL,u=NULL,next=NULL;
    LIS_SOLVER s=NULL;
    LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_INT added,st,rc,i,step;
    LIS_UNSIGNED_INT sg,vg,sg2,vg2;
    int failed=1,init=0;
    const int expected_create[]={1,1,1,1,2,2,2,2};
    const int expected_refresh[]={0,0,1,2,2,3,4,4};
    const int expected_age[]={0,1,0,0,0,0,0,1};
    const int expected_attempts[]={1,1,1,2,1,2,1,1};
    const double scale[]={1.0,1.01,1.02,1.02,1.02,1.02,1.03,1.04};
    OK(lis_initialize(&argc,&argv));init=1;
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 10000 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1 -scale none -tol 1e-12 -maxiter 1 -restart 20 -print none",s));
    OK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));
    OK(lis_solver_set_sequence_precon_max_age(s,1));
    for(step=0;step<8;step++) {
        OK(make(&a,step==4,step>=3,scale[step]));
        if(step==4) {
            OK(lis_matrix_get_generation(u,&sg,&vg));
            CK(lis_matrix_csr_union_step(u,a,128,&next,&added)==LIS_OUT_OF_MEMORY);
            CK(!next&&!added&&u->nnz==128);
            OK(lis_matrix_get_generation(u,&sg2,&vg2));CK(sg==sg2&&vg==vg2);
        }
        if(step==6)OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
        if(step==7)OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));
        OK(lis_matrix_csr_union_step(u,a,256,&next,&added));
        CK((next!=NULL)==(step==0||step==4));
        if(next) {OK(lis_solver_reset_sequence(s));if(u)lis_matrix_destroy(u);u=next;next=NULL;}
        if(!b) {
            OK(lis_vector_duplicate(a,&b));OK(lis_vector_duplicate(a,&x));
            OK(lis_vector_duplicate(a,&t));OK(lis_vector_duplicate(a,&r));
            for(i=0;i<64;i++)t->value[i]=0.5+0.1*(i%13);
        }
        OK(lis_matvec(a,t,b));OK(lis_vector_set_all(0,x));
        OK(lis_solve_sequence(u,b,x,s));OK(lis_solver_get_status(s,&st));
        CK(st==LIS_SUCCESS&&s->sequence_precon&&s->sequence_precon->ilutp_reuse);
        OK(lis_matvec(a,x,r));OK(lis_vector_axpy(-1,b,r));
        LIS_REAL rn,bn;OK(lis_vector_nrm2(r,&rn));OK(lis_vector_nrm2(b,&bn));
        CK(bn>0&&isfinite((double)rn)&&rn/bn<1e-12);
        printf("STEP %d creates=%d refreshes=%d age=%d attempts=%d residual=%.12g\n",(int)step,creates,refreshes,(int)s->sequence_precon_age,(int)s->sequence_diag_attempts,(double)(rn/bn));
        CK(creates==expected_create[step]&&refreshes==expected_refresh[step]);
        CK(s->sequence_precon_age==expected_age[step]&&s->sequence_diag_attempts==expected_attempts[step]);
        lis_matrix_destroy(a);a=NULL;
    }
    /* Force singular numeric refresh and ensure invalid factors are retired. */
    for(i=0;i<u->nnz;i++)u->value[i]=0;
    OK(lis_matrix_mark_values_changed(u));OK(lis_vector_set_all(1,b));OK(lis_vector_set_all(0,x));
    rc=lis_solve_sequence(u,b,x,s);OK(lis_solver_get_status(s,&st));
    CK(rc!=LIS_SUCCESS||st!=LIS_SUCCESS);CK(refresh_errors==1&&!s->sequence_precon&&!s->precon);
    OK(make(&a,1,0,1.0));OK(lis_matrix_csr_union_step(u,a,256,&next,&added));CK(!next&&!added);
    OK(lis_matvec(a,t,b));OK(lis_vector_set_all(0,x));OK(lis_solve_sequence(u,b,x,s));OK(lis_solver_get_status(s,&st));CK(st==LIS_SUCCESS);
    OK(lis_matvec(a,x,r));OK(lis_vector_axpy(-1,b,r));LIS_REAL rn,bn;OK(lis_vector_nrm2(r,&rn));OK(lis_vector_nrm2(b,&bn));CK(bn>0&&rn/bn<1e-12);
    puts("PASS combined union, stale AUTO, policy switch, wide refresh and error recovery");failed=0;
done:
    if(s)lis_solver_destroy(s);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(t)lis_vector_destroy(t);if(r)lis_vector_destroy(r);if(a)lis_matrix_destroy(a);
    if(u)lis_matrix_destroy(u);if(next)lis_matrix_destroy(next);if(init)lis_finalize();return failed;
}
