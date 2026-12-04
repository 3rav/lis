/* Native LIS inverse action for a caller-supplied int32 real-double CSR. */
#define _POSIX_C_SOURCE 200809L
#include "lis_config.h"
#include "lislib.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <unistd.h>
#define CK(q) do{int rc=(q);if(rc){fprintf(stderr,"error %s %d\n",#q,rc);goto done;}}while(0)
int main(int argc,char**argv){LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL,r=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;LIS_INT n,nz,*p=NULL,*j=NULL;LIS_SCALAR*v=NULL;int ret=2,init=0,calls=0;double worst=0,secs=0;FILE*f=NULL,*out=NULL;
if(argc!=2||sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8)return 2;
out=fdopen(dup(STDOUT_FILENO),"wb");if(!out||dup2(STDERR_FILENO,STDOUT_FILENO)<0)return 2;
int ac=1;char *av[]={argv[0],NULL};char **ap=av;CK(lis_initialize(&ac,&ap));init=1;f=fopen(argv[1],"rb");if(!f||fread(&n,4,1,f)!=1||fread(&nz,4,1,f)!=1||n<=0||nz<=0)goto done;
CK(lis_matrix_create(LIS_COMM_WORLD,&A));CK(lis_matrix_set_size(A,0,n));CK(lis_matrix_malloc_csr(n,nz,&p,&j,&v));if(fread(p,4,n+1,f)!=(size_t)n+1||fread(j,4,nz,f)!=(size_t)nz||fread(v,8,nz,f)!=(size_t)nz)goto done;
CK(lis_matrix_set_csr(nz,p,j,v,A));p=NULL;j=NULL;v=NULL;CK(lis_matrix_assemble(A));fclose(f);f=NULL;CK(lis_vector_duplicate(A,&b));CK(lis_vector_duplicate(A,&x));CK(lis_vector_duplicate(A,&r));CK(lis_solver_create(&s));CK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_full_limit 64000000 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 0 -scale none -tol 1e-10 -maxiter 40 -restart 20 -print none",s));CK(lis_solver_set_matrix(A,s));double t=lis_wtime();int cr=lis_precon_create(s,&pc);if(cr){fprintf(stderr,"CREATE FAIL rc=%d\n",cr);pc=NULL;goto done;}uint64_t fill=0;for(int i=0;i<n;i++)fill+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];fprintf(stderr,"SETUP %.9f factor_offdiag=%llu\n",lis_wtime()-t,(unsigned long long)fill);fflush(stderr);
while(1){size_t got=fread(b->value,8,n,stdin);if(!got&&feof(stdin)){ret=0;break;}if(got!=(size_t)n)goto done;CK(lis_vector_set_all(0,x));t=lis_wtime();CK(lis_solve_kernel(A,b,x,s,pc));secs+=lis_wtime()-t;LIS_INT st;CK(lis_solver_get_status(s,&st));if(st)goto done;LIS_REAL bn,rn;CK(lis_matvec(A,x,r));CK(lis_vector_axpy(-1,b,r));CK(lis_vector_nrm2(b,&bn));CK(lis_vector_nrm2(r,&rn));double rel=bn>0?rn/bn:rn;if(!isfinite(rel)||rel>1e-10){fprintf(stderr,"RESIDUAL FAIL %.9g\n",rel);goto done;}if(rel>worst)worst=rel;calls++;if(fwrite(x->value,8,n,out)!=(size_t)n||fflush(out))goto done;}
done:fprintf(stderr,"SUMMARY calls=%d solve_s=%.9f maxres=%.12g exit=%d\n",calls,secs,worst,ret);if(s)s->precon=NULL;if(pc)lis_precon_destroy(pc);if(s)lis_solver_destroy(s);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);if(r)lis_vector_destroy(r);if(A)lis_matrix_destroy(A);if(p)lis_free(p);if(j)lis_free(j);if(v)lis_free(v);if(f)fclose(f);if(out)fclose(out);if(init)lis_finalize();return ret;}
