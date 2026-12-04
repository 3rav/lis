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
/* One live factor object; a failed refresh is terminal. */
typedef struct { double r4; int stopped; } Pilot;
static LIS_INT pilot_stop(LIS_INT it,LIS_REAL res,void *arg)
{
    Pilot *p=arg;
    if(it==4) p->r4=res;
    if(it==8 && (!isfinite(res)||!isfinite(p->r4)||p->r4<=0||res>0.25*p->r4)) {
        p->stopped=1; return 1;
    }
    return 0;
}
static double physical(LIS_MATRIX a,LIS_VECTOR b,LIS_VECTOR x,LIS_VECTOR r)
{
    LIS_REAL rn,bn;
    if(lis_matvec(a,x,r)||lis_vector_axpy(-1,b,r)||lis_vector_nrm2(r,&rn)||lis_vector_nrm2(b,&bn)) return NAN;
    return bn>0?rn/bn:rn;
}

/* Real-input repeated fixed-pattern refresh, no IO in measured samples. */
int main(int argc,char **argv) {
    LIS_MATRIX a=NULL,z=NULL,u=NULL; LIS_SOLVER s=NULL; LIS_PRECON pc=NULL;
    LIS_VECTOR b[2]={NULL,NULL},x=NULL,r=NULL,q=NULL,y=NULL,ax=NULL,ay=NULL;
    LIS_INT *p=NULL,*idx=NULL;LIS_SCALAR *v=NULL;int ret=1,init=0;
    if(argc!=7)return 2;
    OK(lis_initialize(&argc,&argv));init=1;CHECK(same_file(argv[3],argv[6]));
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_input_matrix(a,argv[1]));CHECK(valid(a));
    OK(lis_matrix_create(LIS_COMM_WORLD,&z));OK(lis_matrix_set_type(z,LIS_MATRIX_CSR));OK(lis_input_matrix(z,argv[4]));CHECK(valid(z)&&z->n==a->n);
    OK(lis_vector_duplicate(a,&b[0]));CHECK(!load_rhs(argv[2],b[0]));OK(lis_vector_duplicate(a,&b[1]));CHECK(!load_rhs(argv[5],b[1]));
    OK(lis_vector_duplicate(a,&x));OK(lis_vector_duplicate(a,&r));OK(lis_vector_duplicate(a,&q));OK(lis_vector_duplicate(a,&y));OK(lis_vector_duplicate(a,&ax));OK(lis_vector_duplicate(a,&ay));
    LIS_INT nz=merge(z,a,NULL,NULL,NULL);CHECK(nz>0);
    p=lis_malloc(((size_t)a->n+1)*sizeof(*p),"bench ptr");idx=lis_malloc((size_t)nz*sizeof(*idx),"bench index");v=lis_malloc((size_t)nz*sizeof(*v),"bench values");CHECK(p&&idx&&v);CHECK(merge(z,a,p,idx,v)==nz);
    OK(lis_matrix_create(LIS_COMM_WORLD,&u));OK(lis_matrix_set_size(u,0,a->n));OK(lis_matrix_set_csr(nz,p,idx,v,u));p=NULL;idx=NULL;v=NULL;OK(lis_matrix_assemble(u));CHECK(valid(u));
    OK(lis_solver_create(&s));OK(lis_solver_set_option("-i fgmres -p ilut -scale none -print none -restart 30 -maxiter 30 -tol 1e-8 -initx_zeros true -ilutp 1 -ilutp_full 1 -ilutp_full_limit 64000000 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1",s));
    OK(lis_solver_set_matrix(u,s));double t=now();int rc=__wrap_lis_precon_create(s,&pc);if(rc){pc=NULL;goto done;}
    printf("CREATE seconds=%.9f\n",now()-t);
    for(int rep=0;rep<4;rep++) {
        int which=rep%2; LIS_MATRIX cur=which?z:a;double refresh=0;
        if(rep){CHECK(!scatter(cur,u));OK(lis_matrix_mark_values_changed(u));t=now();OK(__wrap_lis_precon_update_ilut_frozen(s,pc));refresh=now()-t;}
        size_t count=0,bytes=0;
        for(LIS_INT i=0;i<u->n;i++)for(int side=0;side<2;side++){
            LIS_MATRIX_ILU m=side?pc->U:pc->L;count+=(size_t)m->nnz[i];bytes+=(size_t)m->nnz[i]*(m->value[i]?sizeof(LIS_SCALAR):sizeof(float));
        }
        OK(lis_vector_set_all(0,x));t=now();OK(lis_solve_kernel(u,b[which],x,s,pc));double solve=now()-t;
        LIS_INT status,it;OK(lis_solver_get_status(s,&status));OK(lis_solver_get_iter(s,&it));double res=physical(cur,b[which],x,r);CHECK(status==LIS_SUCCESS&&isfinite(res)&&res<=1e-8);
        /* Bilinear identity for forward and transpose preconditioner actions. */
        for(LIS_INT i=0;i<u->n;i++){q->value[i]=sin((double)(i%97)+0.4);y->value[i]=cos((double)(i%89)+0.8);}
        s->precon=pc;OK(lis_psolve_ilut_csr(s,q,ax));OK(lis_psolveh_ilut_csr(s,y,ay));
        LIS_SCALAR d1,d2;LIS_REAL n1,n2,n3,n4;OK(lis_vector_dot(ax,y,&d1));OK(lis_vector_dot(q,ay,&d2));OK(lis_vector_nrm2(ax,&n1));OK(lis_vector_nrm2(y,&n2));OK(lis_vector_nrm2(q,&n3));OK(lis_vector_nrm2(ay,&n4));
        double defect=fabs(d1-d2)/fmax(n1*n2+n3*n4,1e-300);CHECK(isfinite(defect)&&defect<1e-12);
        printf("SAMPLE rep=%d input=%d refresh=%.9f solve=%.9f iter=%d residual=%.12g transpose_defect=%.12g factor_coeff=%zu payload_bytes=%zu\n",rep,which,refresh,solve,(int)it,res,defect,count,bytes);fflush(stdout);
    }
    ret=0;
done:
    if(s)s->precon=NULL;if(pc)lis_precon_destroy(pc);if(s)lis_solver_destroy(s);
    if(a)lis_matrix_destroy(a);if(z)lis_matrix_destroy(z);if(u)lis_matrix_destroy(u);if(p)lis_free(p);if(idx)lis_free(idx);if(v)lis_free(v);
    for(int i=0;i<2;i++)if(b[i])lis_vector_destroy(b[i]);if(x)lis_vector_destroy(x);if(r)lis_vector_destroy(r);if(q)lis_vector_destroy(q);if(y)lis_vector_destroy(y);if(ax)lis_vector_destroy(ax);if(ay)lis_vector_destroy(ay);if(init)lis_finalize();return ret;
}
