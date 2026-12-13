#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include <sys/resource.h>
#include "lis.h"
#include "lis_matrix_materialize.h"
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
#define CHECK(e) do{int rc=(e);if(rc){fprintf(stderr,"ERROR %s rc=%d line=%d\n",#e,rc,__LINE__);return 1;}}while(0)
int main(int argc,char **argv){
 if(argc!=4)return 2;
 int side=atoi(argv[1]),mode=atoi(argv[2]),rep=atoi(argv[3]),n=side*side;
 if(side<2||side>256||mode<0||mode>3)return 2;
 const double scale[]={1,1.01,1.015,1.10,1.11,1.12,1.20,1.21,1.22,1.30,1.31,1.32};
 int steps=sizeof(scale)/sizeof(scale[0]),k=0;
 int32_t *ptr=malloc((n+1)*sizeof(*ptr)),*col=malloc(5*n*sizeof(*col));
 double *base=malloc(5*n*sizeof(*base)),*v=malloc(5*n*sizeof(*v)),*b=malloc(n*sizeof(*b)),*x=malloc(n*sizeof(*x)),*truth=malloc(n*sizeof(*truth));
 if(!ptr||!col||!base||!v||!b||!x||!truth)return 2;
 for(int i=0;i<n;i++){int row=i/side,j=i%side;ptr[i]=k;
 if(row){col[k]=i-side;base[k++]=-1;}if(j){col[k]=i-1;base[k++]=-1;}
 col[k]=i;base[k++]=4.10;
 if(j+1<side){col[k]=i+1;base[k++]=-1;}if(row+1<side){col[k]=i+side;base[k++]=-1;}
 }ptr[n]=k;
 for(int z=0;z<k;z++)v[z]=base[z];
 int ac=1;char *av[]={argv[0],NULL};char **args=av;CHECK(lis_initialize(&ac,&args));
 LIS_FEA_AP_SESSION s=NULL;LIS_SOLVER solver=NULL;LIS_VECTOR basis=NULL;LIS_SPARSE_REAL64_DESC a={0};LIS_FEA_AP_REPORT r;
 char options[256];snprintf(options,sizeof(options),"-i fgmres -p %s -scale none -restart 40 -maxiter 400 -tol 1e-11%s",mode==3?"ilut":"mfamg",mode==3?"":" -mfamg_block_size 1");
 CHECK(lis_fea_ap_session_create(&s));CHECK(lis_fea_ap_session_get_solver(s,&solver));
 CHECK(lis_solver_set_option_replace(options,solver));CHECK(lis_solver_set_num_threads(solver,1));
 if(mode!=3){CHECK(lis_vector_create(LIS_COMM_WORLD,&basis));CHECK(lis_vector_set_size(basis,0,n));CHECK(lis_vector_set_all(1,basis));CHECK(lis_solver_set_amg_coarse_basis(solver,1,&basis));}
 a.struct_size=sizeof(a);a.version=LIS_SPARSE_REAL64_DESC_VERSION;a.format=LIS_SPARSE_REAL64_CSR;a.index_bytes=4;a.n=n;a.nnz=k;a.ptr=ptr;a.index=col;a.values=v;
 CHECK(lis_fea_ap_session_bind(s,&a,NULL));CHECK(lis_fea_ap_session_check_config(s));
 CHECK(lis_fea_ap_session_set_reuse_policy(s,mode==0?0:1,0.02,0));
 if(mode==2)CHECK(lis_fea_ap_session_set_mfamg_refresh_policy(s,2,0.2));
 int actions[4]={0};double total=0,maxres=0,maxerr=0,refreshsum=0;long retries=0;
 for(int t=0;t<steps;t++){
 for(int i=0;i<n;i++){truth[i]=1+0.2*sin(0.13*i+0.17*t)+0.1*cos(0.07*i);for(int z=ptr[i];z<ptr[i+1];z++){v[z]=scale[t]*base[z];if(col[z]==i)v[z]+=0.003*t*(1+sin(0.09*i));}}
 for(int i=0;i<n;i++){b[i]=0;for(int z=ptr[i];z<ptr[i+1];z++)b[i]+=v[z]*truth[col[z]];x[i]=NAN;}
 double t0=now();
 if(t)CHECK(lis_fea_ap_session_update_a(s,v,NULL,NULL));
 CHECK(lis_fea_ap_session_begin_trial(s));
 CHECK(lis_fea_ap_session_solve_certified(s,b,NULL,x,n,1e-9,&r));
 CHECK(lis_fea_ap_session_commit_trial(s));double dt=now()-t0;total+=dt;
 double rs=0,bs=0,es=0,xs=0;
 for(int i=0;i<n;i++){double ax=0;for(int z=ptr[i];z<ptr[i+1];z++)ax+=v[z]*x[col[z]];double d=b[i]-ax;rs+=d*d;bs+=b[i]*b[i];d=x[i]-truth[i];es+=d*d;xs+=truth[i]*truth[i];}
 double rel=sqrt(rs/bs),err=sqrt(es/xs),refresh=0;LIS_INT nr=0;
 if(!r.output_committed||!isfinite(rel)||rel>1e-9||!isfinite(err)||err>1e-7||r.final_action<1||r.final_action>3){fprintf(stderr,"CERT_FAIL step=%d rel=%g err=%g\n",t,rel,err);return 1;}
 CHECK(lis_fea_ap_session_get_mfamg_refresh_info(s,&nr,&refresh));
 actions[r.final_action]++;retries+=r.attempts-1;maxres=fmax(maxres,rel);maxerr=fmax(maxerr,err);refreshsum+=refresh;
 printf("STEP,%d,%d,%d,%d,%.9g,%d,%d,%d,%.9g,%.9g,%.9g\n",side,mode,rep,t,dt,(int)r.final_action,(int)r.reason,(int)r.attempts,rel,err,refresh);
 }
 lis_fea_ap_session_destroy(s);if(basis)lis_vector_destroy(basis);CHECK(lis_finalize());
 struct rusage ru;getrusage(RUSAGE_SELF,&ru);
 printf("RESULT,%d,%d,%d,%d,%d,%.9g,%d,%d,%d,%ld,%.9g,%.9g,%.9g,%ld\n",side,mode,rep,n,k,total,actions[1],actions[2],actions[3],retries,maxres,maxerr,refreshsum,ru.ru_maxrss);
 free(ptr);free(col);free(base);free(v);free(b);free(x);free(truth);return 0;
}
