/* Streaming structural union; each current input is read only when needed. */
#define _POSIX_C_SOURCE 200809L
#include "lis_config.h"
#include "lislib.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#define CAP 64000000
#define CHECK(e) do{if(!(e)){fprintf(stderr,"FAIL line=%d %s\n",__LINE__,#e);goto done;}}while(0)
#define OK(e) CHECK((e)==LIS_SUCCESS)
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static int load_rhs(const char *p,LIS_VECTOR b){FILE*f=fopen(p,"r");char l[256];long n,m;int ok=0;if(!f)return 1;if(!fgets(l,sizeof l,f)||!strstr(l,"array"))goto done;do{if(!fgets(l,sizeof l,f))goto done;}while(l[0]=='%');if(sscanf(l,"%ld %ld",&n,&m)!=2||n!=b->n||m!=1)goto done;for(LIS_INT i=0;i<b->n;i++)if(fscanf(f,"%lf",&b->value[i])!=1||!isfinite(b->value[i]))goto done;ok=1;done:fclose(f);return !ok;}
static int creates,refreshes,refresh_errors;static double create_s,refresh_s;
extern LIS_INT __real_lis_precon_create(LIS_SOLVER,LIS_PRECON*);
extern LIS_INT __real_lis_precon_update_ilut_frozen(LIS_SOLVER,LIS_PRECON);
LIS_INT __wrap_lis_precon_create(LIS_SOLVER s,LIS_PRECON*p){double t=now();creates++;LIS_INT rc=__real_lis_precon_create(s,p);create_s+=now()-t;return rc;}
LIS_INT __wrap_lis_precon_update_ilut_frozen(LIS_SOLVER s,LIS_PRECON p){double t=now();refreshes++;LIS_INT rc=__real_lis_precon_update_ilut_frozen(s,p);refresh_s+=now()-t;if(rc)refresh_errors++;return rc;}
static int same_file(const char *a,const char *b){FILE *f=fopen(a,"rb"),*g=fopen(b,"rb");int ok=0;if(f&&g){char x[8192],y[8192];size_t m,n;do{m=fread(x,1,sizeof x,f);n=fread(y,1,sizeof y,g);if(m!=n||memcmp(x,y,m))goto done;}while(m);ok=feof(f)&&feof(g)&&!ferror(f)&&!ferror(g);}done:if(f)fclose(f);if(g)fclose(g);return ok;}
static int valid(LIS_MATRIX a){if(a->n<=0||a->n!=a->gn||a->n==INT_MAX||a->matrix_type!=LIS_MATRIX_CSR||a->is_splited||a->nnz<0||a->nnz>CAP||!a->ptr||a->ptr[0]||a->ptr[a->n]!=a->nnz)return 0;for(LIS_INT i=0;i<a->n;i++){if(a->ptr[i]<0||a->ptr[i]>a->ptr[i+1]||a->ptr[i+1]>a->nnz)return 0;for(LIS_INT j=a->ptr[i];j<a->ptr[i+1];j++)if(a->index[j]<0||a->index[j]>=a->n||!isfinite(a->value[j])||(j>a->ptr[i]&&a->index[j-1]>=a->index[j]))return 0;}return 1;}
static LIS_INT merge(LIS_MATRIX old,LIS_MATRIX a,LIS_INT *p,LIS_INT *idx,LIS_SCALAR *v){LIS_INT k=0;if(p)p[0]=0;for(LIS_INT i=0;i<a->n;i++){LIS_INT j=old?old->ptr[i]:0,e=old?old->ptr[i+1]:0,l=a->ptr[i],r=a->ptr[i+1];while(j<e||l<r){LIS_INT x=j<e?old->index[j]:a->n,y=l<r?a->index[l]:a->n,c=x<y?x:y;if(k==CAP)return -1;if(idx){idx[k]=c;v[k]=y==c?a->value[l]:0.0;}k++;if(x==c)j++;if(y==c)l++;}if(p)p[i+1]=k;}return k;}
static int scatter(LIS_MATRIX a,LIS_MATRIX u){memset(u->value,0,(size_t)u->nnz*sizeof(*u->value));for(LIS_INT i=0;i<a->n;i++){LIS_INT k=u->ptr[i];for(LIS_INT j=a->ptr[i];j<a->ptr[i+1];j++){while(k<u->ptr[i+1]&&u->index[k]<a->index[j])k++;if(k==u->ptr[i+1]||u->index[k]!=a->index[j])return 1;u->value[k]=a->value[j];k++;}}return 0;}
int main(int argc,char **argv){
    LIS_MATRIX a=NULL,u=NULL,next=NULL;LIS_VECTOR b=NULL,x=NULL,r=NULL;LIS_SOLVER s=NULL;
    LIS_INT *p=NULL,*idx=NULL;LIS_SCALAR *v=NULL;int init=0,ret=1,grows=0,accepted=0;
    double total=0,maxres=0,load=0;
    if(argc<5||(argc-2)%3||(strcmp(argv[1],"fresh")&&strcmp(argv[1],"reuse")))return 2;
    int fresh=!strcmp(argv[1],"fresh");
    OK(lis_initialize(&argc,&argv));init=1;OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p ilut -scale none -print none -restart 30 -maxiter 30 -tol 1e-8 -ilutp 1 -ilutp_full 1 -ilutp_full_limit 64000000 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1",s));
    OK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
    for(int c=2;c<argc;c+=3){
        double t=now();CHECK(same_file(argv[4],argv[c+2]));OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_input_matrix(a,argv[c]));CHECK(valid(a)&&(!u||u->n==a->n));
        OK(lis_vector_duplicate(a,&b));CHECK(!load_rhs(argv[c+1],b));if(!x){OK(lis_vector_duplicate(a,&x));OK(lis_vector_duplicate(a,&r));}load+=now()-t;t=now();
        LIS_INT nz=merge(u,a,NULL,NULL,NULL);CHECK(nz>0);int growth=!u||nz!=u->nnz;
        if(growth){p=lis_malloc(((size_t)a->n+1)*sizeof(*p),"stream ptr");idx=lis_malloc((size_t)nz*sizeof(*idx),"stream index");v=lis_malloc((size_t)nz*sizeof(*v),"stream values");CHECK(p&&idx&&v);CHECK(merge(u,a,p,idx,v)==nz);
            OK(lis_matrix_create(LIS_COMM_WORLD,&next));OK(lis_matrix_set_size(next,0,a->n));OK(lis_matrix_set_csr(nz,p,idx,v,next));p=NULL;idx=NULL;v=NULL;OK(lis_matrix_assemble(next));CHECK(valid(next)&&next->nnz==nz);
            OK(lis_solver_reset_sequence(s));if(u)lis_matrix_destroy(u);u=next;next=NULL;grows++;
        }else{CHECK(!scatter(a,u));OK(lis_matrix_mark_values_changed(u));if(fresh)OK(lis_solver_reset_sequence(s));}
        OK(lis_vector_set_all(0,x));int api=lis_solve_sequence(u,b,x,s);LIS_INT st=-1,it=-1;OK(lis_solver_get_status(s,&st));OK(lis_solver_get_iter(s,&it));
        LIS_REAL rn,bn;OK(lis_matvec(a,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(r,&rn));OK(lis_vector_nrm2(b,&bn));double res=bn>0?rn/bn:rn,dt=now()-t;
        printf("STEP case=%d growth=%d nnz=%d api=%d status=%d iter=%d seconds=%.9f creates=%d refreshes=%d refresh_errors=%d residual=%.12g\n",(c-2)/3+1,growth,(int)nz,api,(int)st,(int)it,dt,creates,refreshes,refresh_errors,res);fflush(stdout);
        CHECK(api==0&&st==0&&isfinite(res)&&res<=1e-8);total+=dt;if(res>maxres)maxres=res;accepted++;lis_vector_destroy(b);b=NULL;lis_matrix_destroy(a);a=NULL;
    }
    printf("SUMMARY accepted=%d grows=%d creates=%d refreshes=%d refresh_errors=%d total=%.9f load=%.9f maxres=%.12g\n",accepted,grows,creates,refreshes,refresh_errors,total,load,maxres);ret=0;
done:if(s)lis_solver_destroy(s);if(x)lis_vector_destroy(x);if(r)lis_vector_destroy(r);if(b)lis_vector_destroy(b);if(a)lis_matrix_destroy(a);if(u)lis_matrix_destroy(u);if(next)lis_matrix_destroy(next);if(p)lis_free(p);if(idx)lis_free(idx);if(v)lis_free(v);if(init)lis_finalize();return ret;}
