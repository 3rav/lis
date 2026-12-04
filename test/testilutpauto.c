#include "lis_config.h"
#include "lislib.h"
#include <stdio.h>
#include <math.h>
#define CK(c) do{if(!(c)){fprintf(stderr,"FAIL %d %s\n",__LINE__,#c);goto done;}}while(0)
#define OK(c) CK((c)==LIS_SUCCESS)
static int creates,refreshes;
extern LIS_INT __real_lis_precon_create(LIS_SOLVER,LIS_PRECON*);
extern LIS_INT __real_lis_precon_update_ilut_frozen(LIS_SOLVER,LIS_PRECON);
LIS_INT __wrap_lis_precon_create(LIS_SOLVER s,LIS_PRECON*p){creates++;return __real_lis_precon_create(s,p);}
LIS_INT __wrap_lis_precon_update_ilut_frozen(LIS_SOLVER s,LIS_PRECON p){refreshes++;return __real_lis_precon_update_ilut_frozen(s,p);}
int main(int argc,char **argv){LIS_MATRIX a=NULL;LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;LIS_SOLVER s=NULL;int ret=1;LIS_INT st;OK(lis_initialize(&argc,&argv));OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,16));for(int i=0;i<16;i++){if(i)OK(lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,a));OK(lis_matrix_set_value(LIS_INS_VALUE,i,i,6.0+i*0.1,a));if(i<15)OK(lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.5,a));}OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_matrix_assemble(a));OK(lis_matrix_sort_csr(a));OK(lis_vector_duplicate(a,&b));OK(lis_vector_duplicate(a,&x));OK(lis_vector_duplicate(a,&t));OK(lis_vector_duplicate(a,&r));for(int i=0;i<16;i++)t->value[i]=0.5+i*0.13;OK(lis_solver_create(&s));OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 10000 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1 -scale none -tol 1e-12 -maxiter 1 -restart 20 -print none",s));OK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));OK(lis_solver_set_sequence_precon_max_age(s,1));
for(int step=0;step<4;step++){
 if(step){for(int i=0;i<a->n;i++)for(int k=a->ptr[i];k<a->ptr[i+1];k++)a->value[k]*=step<3?1.01:(1.0+0.15*(k%5));OK(lis_matrix_mark_values_changed(a));}
 OK(lis_matvec(a,t,b));OK(lis_vector_set_all(0,x));OK(lis_solve_sequence(a,b,x,s));OK(lis_solver_get_status(s,&st));CK(st==LIS_SUCCESS);CK(s->sequence_precon&&s->sequence_precon->ilutp_reuse);
 OK(lis_matvec(a,x,r));OK(lis_vector_axpy(-1,b,r));LIS_REAL bn,rn;OK(lis_vector_nrm2(b,&bn));OK(lis_vector_nrm2(r,&rn));CK(bn>0&&rn/bn<1e-11);
 printf("STEP %d creates=%d refreshes=%d age=%d attempts=%d residual=%.12g\n",step,creates,refreshes,(int)s->sequence_precon_age,(int)s->sequence_diag_attempts,(double)(rn/bn));
 CK(creates==1);if(step==0)CK(refreshes==0&&s->sequence_precon_age==0);if(step==1)CK(refreshes==0&&s->sequence_precon_age==1&&s->sequence_diag_attempts==1);if(step==2)CK(refreshes==1&&s->sequence_precon_age==0);if(step==3)CK(refreshes==2&&s->sequence_precon_age==0&&s->sequence_diag_attempts==2);
}
puts("PASS adaptive AUTO stale reuse, age cap and in-place recovery");ret=0;
done:if(s)lis_solver_destroy(s);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);if(t)lis_vector_destroy(t);if(r)lis_vector_destroy(r);if(a)lis_matrix_destroy(a);lis_finalize();return ret;}
