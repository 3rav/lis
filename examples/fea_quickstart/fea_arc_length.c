/* Arc-length continuation, application-side reference on a coupled
 * softening spring model. Fully bordered Newton correction avoids
 * inversion of the singular structural tangent at the simple fold. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <errno.h>
#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define TRY(e) do{rc=(e);if(rc)goto done;}while(0)
struct config {int n,steps,maxiter,correctors,plane,start_fold,truss;double ds,min_ds,max_ds,alpha;};
struct work {LIS_MATRIX A;LIS_VECTOR b,x;LIS_SOLVER s;};
static double spring(int i){return 2+0.1*(i%3);}
static double dot(const double *a,const double *b,const struct config *c)
{
    double z=0;int i;for(i=0;i<c->n;i++)z+=a[i]*b[i]/c->n;
    return z+c->alpha*c->alpha*a[c->n]*b[c->n];
}
static double norm(const double *a,int n)
{
    double z=0;int i;for(i=0;i<n;i++)z=hypot(z,a[i]);return z;
}
/* Two pin-jointed bars, half-span a=1, initial rise h=0.5,
 * axial EA=10, guided apex (vertical displacement u). Lagrangian
 * axial engineering strain, with current direction cosine. */
static double load_curve(const struct config *c,double u)
{
    if(c->truss){
        double y=0.5-u,L=hypot(1,y),L0=hypot(1,0.5);
        return 20*y*(1/L-1/L0);
    }
    return u-u*u*u;
}
static double load_tangent(const struct config *c,double u)
{
    if(c->truss){
        double L=hypot(1,0.5-u),L0=hypot(1,0.5);
        return 20*(1/L0-1/(L*L*L));
    }
    return 1-3*u*u;
}
static double first_fold(const struct config *c)
{
    return c->truss?0.5-sqrt(pow(hypot(1,0.5),2.0/3)-1):sqrt(1.0/3);
}
static void force(const double *z,double *f,const struct config *c)
{
    int i,n=c->n;f[0]=load_curve(c,z[0])-z[n];
    for(i=1;i<n;i++){f[i]=spring(i)*(z[i]-z[0]);f[0]-=f[i];}
}
static void close_work(struct work *w)
{
    if(w->s)lis_solver_destroy(w->s);
    if(w->x)lis_vector_destroy(w->x);
    if(w->b)lis_vector_destroy(w->b);
    if(w->A)lis_matrix_destroy(w->A);
}
static LIS_INT open_work(struct work *w,const struct config *c)
{
    LIS_INT rc,*ptr=NULL,*idx=NULL,k=0;LIS_SCALAR *v=NULL;
    int n=c->n,i,j;char options[160];
    TRY(lis_matrix_create(LIS_COMM_WORLD,&w->A));TRY(lis_matrix_set_size(w->A,0,n+1));
    TRY(lis_matrix_malloc_csr(n+1,4*n,&ptr,&idx,&v));
    ptr[0]=0;
    for(j=0;j<=n;j++){idx[k]=j;v[k++]=0;}
    for(i=1;i<n;i++){ptr[i]=k;idx[k]=0;v[k++]=0;idx[k]=i;v[k++]=0;}
    ptr[n]=k;for(j=0;j<=n;j++){idx[k]=j;v[k++]=0;}ptr[n+1]=k;
    TRY(lis_matrix_set_csr(k,ptr,idx,v,w->A));ptr=NULL;idx=NULL;v=NULL;
    TRY(lis_matrix_assemble(w->A));w->A->is_sorted=LIS_TRUE;
    TRY(lis_vector_duplicate(w->A,&w->b));TRY(lis_vector_duplicate(w->A,&w->x));
    TRY(lis_solver_create(&w->s));
    snprintf(options,sizeof(options),"-i fgmres -p none -scale none -restart 30 -maxiter %d -tol 1e-12",c->maxiter);
    TRY(lis_solver_set_option(options,w->s));
done:
    if(ptr)lis_free(ptr);
    if(idx)lis_free(idx);
    if(v)lis_free(v);
    return rc;
}
/* [K(u), -p; g_u, g_lambda]. The constraint row is allowed to be
 * nonsymmetric and its diagonal may be zero. Do not select CG or KKT
 * Schur (which assumes a positive primal diagonal). */
static LIS_INT bordered(struct work *w,const struct config *c,const double *z,
                       const double *normal,double factor,const double *rhs,
                       double *delta,long long *iterations,double *worst)
{
    LIS_MATRIX A=w->A;int n=c->n,i,k=0,j;LIS_INT rc,status,it=0;
    double d=load_tangent(c,z[0]),rn=0,bn=0;
    for(i=1;i<n;i++)d+=spring(i);
    A->value[k++]=d;
    for(i=1;i<n;i++)A->value[k++]=-spring(i);
    A->value[k++]=-1;
    for(i=1;i<n;i++){A->value[k++]=-spring(i);A->value[k++]=spring(i);}
    for(i=0;i<n;i++)A->value[k++]=factor*normal[i]/n;
    A->value[k++]=factor*c->alpha*c->alpha*normal[n];
    if(k!=A->nnz)return LIS_ERR_ILL_ARG;
    TRY(lis_matrix_mark_values_changed(A));
    for(i=0;i<=n;i++)w->b->value[i]=rhs[i];
    TRY(lis_vector_set_all(0,w->x));
    rc=lis_solve(A,w->b,w->x,w->s);
    if(rc!=LIS_SUCCESS&&rc!=LIS_MAXITER&&rc!=LIS_BREAKDOWN)goto done;
    {LIS_INT e=lis_solver_get_status(w->s,&status);if(e){rc=e;goto done;}}
    {LIS_INT e=lis_solver_get_iter(w->s,&it);if(e){rc=e;goto done;}}
    if(it>0)*iterations+=it;
    if(rc||status!=LIS_SUCCESS){if(!rc)rc=status;goto done;}
    for(i=0;i<=n;i++){
        delta[i]=w->x->value[i];if(!isfinite(delta[i])){rc=LIS_BREAKDOWN;goto done;}
    }
    for(i=0;i<=n;i++){
        long double r=rhs[i];
        for(j=A->ptr[i];j<A->ptr[i+1];j++)r-=(long double)A->value[j]*delta[A->index[j]];
        rn=hypot(rn,(double)r);bn=hypot(bn,rhs[i]);
    }
    rn=bn>0?rn/bn:rn;
    if(!isfinite(rn)||rn>1e-10){rc=LIS_MAXITER;goto done;}
    *worst=fmax(*worst,rn);
done:
    return rc;
}
static double constraint(const struct config *c,const double *inc,const double *t,double ds)
{
    return c->plane?dot(t,inc,c)-ds:dot(inc,inc,c)-ds*ds;
}
static LIS_INT run(const struct config *c)
{
    struct work w={0};int n=c->n,i,step,cor,accepted,cuts,folds=0,prevsign=1,sign;
    double *mem=NULL,*z,*old,*orient,*t,*inc,*f,*rhs,*delta;
    double ds=c->ds,used,tn,eq,g,gres,oracle,arc,projection,worst,st;
    long long iterations,all_cuts=0;LIS_INT rc;
    mem=calloc((size_t)8*(n+1),sizeof(*mem));if(!mem)return LIS_OUT_OF_MEMORY;
    old=mem;z=old+n+1;orient=z+n+1;t=orient+n+1;inc=t+n+1;f=inc+n+1;rhs=f+n+1;delta=rhs+n+1;
    TRY(open_work(&w,c));
    if(c->start_fold){
        for(i=0;i<n;i++){old[i]=first_fold(c);orient[i]=1;}
        old[n]=load_curve(c,old[0]);
    }else orient[n]=1/c->alpha;
    puts("profile,model,constraint,step,displacement,load_factor,ds,arc_norm,equilibrium,constraint_error,branch_error,orientation,tangent_load,correctors,cutbacks,linear_iterations,max_linear_residual,wall_s");
    for(step=0;step<c->steps;step++){
        cuts=0;iterations=0;worst=0;st=lis_wtime();
        memset(rhs,0,(size_t)(n+1)*sizeof(*rhs));rhs[n]=1;
        /* Predictor at the last accepted point. At an exact simple
         * fold, this full bordered solve remains regular. */
        TRY(bordered(&w,c,old,orient,1,rhs,t,&iterations,&worst));
        tn=sqrt(dot(t,t,c));
        if(!isfinite(tn)||tn<=0){rc=LIS_BREAKDOWN;goto done;}
        for(i=0;i<=n;i++)t[i]/=tn;
        if(dot(t,orient,c)<=0){rc=LIS_BREAKDOWN;goto done;}
        sign=t[n]>1e-9?1:t[n]<-1e-9?-1:0;
        if(sign&&sign!=prevsign){folds++;prevsign=sign;}
        for(;;){
            used=ds;accepted=0;
            for(i=0;i<=n;i++)z[i]=old[i]+used*t[i];
            for(cor=0;cor<=c->correctors;cor++){
                force(z,f,c);eq=norm(f,n)/fmax(1,fabs(z[n]));
                for(i=0;i<=n;i++)inc[i]=z[i]-old[i];
                g=constraint(c,inc,t,used);
                gres=fabs(g)/(c->plane?used:used*used);
                projection=dot(inc,t,c);
                if(isfinite(eq)&&isfinite(gres)&&eq<=1e-10&&gres<=1e-10&&projection>0){
                    accepted=1;break;
                }
                if(cor==c->correctors||!isfinite(eq)||!isfinite(gres))break;
                for(i=0;i<n;i++)rhs[i]=-f[i];
                rhs[n]=-g;
                rc=bordered(&w,c,z,c->plane?t:inc,c->plane?1:2,rhs,delta,&iterations,&worst);
                if(rc){if(rc!=LIS_MAXITER&&rc!=LIS_BREAKDOWN)goto done;break;}
                for(i=0;i<=n;i++)z[i]+=delta[i];
            }
            if(accepted)break;
            cuts++;all_cuts++;
            fprintf(stderr,"ARC_REJECT step=%d ds=%.12g accepted_u=%.12g accepted_lambda=%.12g\n",step,used,old[0],old[n]);
            if(used<=c->min_ds*(1+1e-12)||cuts>=20){rc=LIS_MAXITER;goto done;}
            ds=fmax(c->min_ds,0.5*used);
        }
        /* The analytical branch is a test oracle only, never used in
         * computing predictor/corrector updates. */
        oracle=fabs(z[n]-load_curve(c,z[0]));
        for(i=1;i<n;i++)oracle=fmax(oracle,fabs(z[i]-z[0]));
        arc=sqrt(dot(inc,inc,c));
        if(!isfinite(oracle)||oracle>1e-8||!isfinite(arc)||arc<=0){rc=LIS_MAXITER;goto done;}
        printf("arc-length,%s,%s,%d,%.17g,%.17g,%.17g,%.17g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%d,%lld,%.12g,%.9g\n",
            c->truss?"shallow-truss":"softening",c->plane?"plane":"spherical",step,z[0],z[n],used,arc,eq,gres,oracle,projection,t[n],cor,cuts,iterations,worst,lis_wtime()-st);
        /* Publish only now; failed attempts leave old and orient unchanged. */
        for(i=0;i<=n;i++){old[i]=z[i];orient[i]=inc[i]/arc;}
        ds=cor<=3?fmin(c->max_ds,used*1.25):cor>=7?fmax(c->min_ds,used*0.7):used;
    }
    fprintf(stderr,"ARC_COMPLETE steps=%d tangent_load_sign_changes=%d cutbacks=%lld PASS\n",c->steps,folds,all_cuts);
    rc=LIS_SUCCESS;
done:
    close_work(&w);free(mem);return rc;
}
static int integer(const char *s,int lo,int hi,int *out)
{
    char *end;long v;errno=0;v=strtol(s,&end,10);if(errno||end==s||*end||v<lo||v>hi)return 0;*out=(int)v;return 1;
}
static int number(const char *s,double lo,double hi,double *out)
{
    char *end;double v;errno=0;v=strtod(s,&end);if(errno||end==s||*end||!isfinite(v)||v<lo||v>hi)return 0;*out=v;return 1;
}
int main(int argc,char **argv)
{
    struct config c={16,18,500,12,0,0,0,0.10,0.0005,0.15,1.0};
    int i,ac=1;char *av[]={argv[0],NULL},**args=av;LIS_INT rc;
    if(sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8)return 77;
    if(argc==2&&!strcmp(argv[1],"--list")){puts("arc-length");return 0;}
    if(argc<2||strcmp(argv[1],"arc-length"))goto usage;
    for(i=2;i<argc;i++){
        if(!strcmp(argv[i],"--start-fold")){c.start_fold=1;continue;}
        if(i+1>=argc)goto usage;
        if(!strcmp(argv[i],"--size")){if(!integer(argv[++i],4,512,&c.n))goto usage;}
        else if(!strcmp(argv[i],"--steps")){if(!integer(argv[++i],1,200,&c.steps))goto usage;}
        else if(!strcmp(argv[i],"--maxiter")){if(!integer(argv[++i],1,10000,&c.maxiter))goto usage;}
        else if(!strcmp(argv[i],"--corrector-max")){if(!integer(argv[++i],1,30,&c.correctors))goto usage;}
        else if(!strcmp(argv[i],"--ds")){if(!number(argv[++i],1e-6,1,&c.ds))goto usage;}
        else if(!strcmp(argv[i],"--min-ds")){if(!number(argv[++i],1e-6,1,&c.min_ds))goto usage;}
        else if(!strcmp(argv[i],"--max-ds")){if(!number(argv[++i],1e-6,1,&c.max_ds))goto usage;}
        else if(!strcmp(argv[i],"--alpha")){if(!number(argv[++i],0.05,10,&c.alpha))goto usage;}
        else if(!strcmp(argv[i],"--model")){
            ++i;if(!strcmp(argv[i],"shallow-truss"))c.truss=1;
            else if(!strcmp(argv[i],"softening"))c.truss=0;else goto usage;
        }
        else if(!strcmp(argv[i],"--constraint")){
            ++i;if(!strcmp(argv[i],"plane"))c.plane=1;
            else if(!strcmp(argv[i],"spherical"))c.plane=0;else goto usage;
        }else goto usage;
    }
    if(c.min_ds>c.ds||c.ds>c.max_ds)goto usage;
    if(lis_initialize(&ac,&args))return 2;
    rc=run(&c);lis_finalize();
    if(rc)fprintf(stderr,"ARC_FAILED code=%d\n",(int)rc);
    return rc==LIS_SUCCESS?0:(rc==LIS_MAXITER||rc==LIS_BREAKDOWN)?10:2;
usage:
    fprintf(stderr,"usage: %s arc-length [--model softening|shallow-truss] [--constraint spherical|plane] [--size N] [--steps N] [--ds X] [--min-ds X] [--max-ds X] [--alpha X] [--corrector-max N] [--maxiter N] [--start-fold]\n",argv[0]);
    return 2;
}
#else
int main(void){return 77;}
#endif
