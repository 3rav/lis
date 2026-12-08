/* FP32 resident corrections and independent FP64 host certification.
 * Included after the typed vector API. */
#ifndef LIS_OPENCL_FP32_KRYLOV_H
#define LIS_OPENCL_FP32_KRYLOV_H

/* Inner recurrence target is not the final acceptance criterion.
 * Spend at most half the remaining relative residual allowance on
 * the correction, with the original precision-dependent floor. */
static inline double lis_fp32_inner_target(int mode,double tol,double relative)
{
    double floor=mode==1?1e-6:1e-4;
    if(!isfinite(tol) || tol<0 || !isfinite(relative) || relative<=0)return floor;
    return fmax(floor,fmin(0.1,0.5*(tol/relative)));
}
static inline int lis_opencl_fp32_krylov_trial(lis_opencl_fp32_state *owner, int bicgstab,
    int n, int nnz, const int *ptr, const int *idx, const float *val,
    const float *b, const float *r0, const float *diagonal, float *x,
    double bnrm, double tol, int maxiter, int *iterations, double *residual)
{
    lis_opencl_state *s=owner?&owner->inner:NULL;
    enum { X,R,P,Q,Z,SHADOW,H,T,NV };
    cl_mem v[NV] = {0}, d = NULL;
    float *candidate = NULL;
    double rho = 0, old = 1, pq, alpha = 1, beta, omega = 1;
    double norm, certified, ts, tt;
    size_t sizes[3], bytes;
    cl_int err;
    int i,j,iter,ok=0, count=bicgstab ? NV : Z+1;
    if (!s || s->disabled || n<=0 || nnz<=0 || maxiter<=0 ||
        maxiter==INT_MAX || !ptr || !idx || !val || !b || !r0 || !x ||
        !iterations || !residual || !isfinite(bnrm) || bnrm<=0 ||
        !isfinite(tol) || tol<0 ||
        sizeof(int)!=sizeof(cl_int) || sizeof(float)!=sizeof(cl_float) ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_float) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_float)) return 0;
    if (ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for (i=0;i<n;++i)
        if (ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
            !isfinite(x[i]) || !isfinite(r0[i]) || !isfinite(b[i]) ||
            (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0 ||
                          (!bicgstab && diagonal[i]<0)))) return 0;
    for (j=0;j<nnz;++j)
        if (idx[j]<0 || idx[j]>=n || !isfinite(val[j])) return 0;
    if (!lis_opencl_fp32_init(owner)) goto done;
    sizes[0]=((size_t)n+1)*sizeof(cl_int);
    sizes[1]=(size_t)nnz*sizeof(cl_int);
    sizes[2]=(size_t)nnz*sizeof(cl_float);
    bytes=(size_t)n*sizeof(cl_float);
    candidate=malloc(bytes);
    if (!candidate) goto done;
    for (i=0;i<3;++i)
        if (!lis_opencl_reserve(s,i,sizes[i])) goto done;
    if (!lis_opencl_upload_matrix(s,0,ptr) ||
        !lis_opencl_upload_matrix(s,1,idx) ||
        !lis_opencl_upload_matrix(s,2,val)) goto done;
    for (i=0;i<count;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if (err!=CL_SUCCESS || !v[i]) goto done;
    }
    if (diagonal) {
        d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                              bytes,(void *)diagonal,&err);
        if (err!=CL_SUCCESS || !d) goto done;
    }
    if (s->cl.clEnqueueWriteBuffer(s->queue,v[X],CL_TRUE,0,bytes,x,0,NULL,NULL)!=CL_SUCCESS ||
        s->cl.clEnqueueWriteBuffer(s->queue,v[R],CL_TRUE,0,bytes,r0,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    if (bicgstab && !lis_opencl_fp32_copy(owner,n,v[R],v[SHADOW])) goto done;

    for (iter=1;iter<=maxiter;++iter) {
        if (!bicgstab) {
            if (!lis_opencl_fp32_apply_diag(owner,n,d,v[R],v[Z]) ||
                !lis_opencl_fp32_dot(owner,n,v[R],v[Z],&rho) ||
                !isfinite(rho) || rho<=0) goto done;
            if (iter==1) {
                if (!lis_opencl_fp32_copy(owner,n,v[Z],v[P])) goto done;
            } else {
                beta=rho/old;
                if (!isfinite(beta) || !lis_fp32_xpay(owner,n,beta,v[Z],v[P])) goto done;
            }
            if (!lis_opencl_fp32_multiply(owner,n,v[P],v[Q]) ||
                !lis_opencl_fp32_dot(owner,n,v[P],v[Q],&pq) ||
                !isfinite(pq) || pq<=0) goto done;
            alpha=rho/pq;
            if (!isfinite(alpha) ||
                !lis_fp32_pair(owner,n,alpha,v[P],v[Q],v[X],v[R])) goto done;
        } else {
            if (!lis_opencl_fp32_dot(owner,n,v[SHADOW],v[R],&rho) ||
                !isfinite(rho) || rho==0) goto done;
            if (iter==1) {
                if (!lis_opencl_fp32_copy(owner,n,v[R],v[P])) goto done;
            } else {
                beta=(rho/old)*(alpha/omega);
                if (!isfinite(beta) ||
                    !lis_fp32_direction(owner,n,beta,omega,v[R],v[Q],v[P])) goto done;
            }
            if (!lis_opencl_fp32_apply_diag(owner,n,d,v[P],v[Z]) ||
                !lis_opencl_fp32_multiply(owner,n,v[Z],v[Q]) ||
                !lis_opencl_fp32_dot(owner,n,v[SHADOW],v[Q],&pq) ||
                !isfinite(pq) || pq==0) goto done;
            alpha=rho/pq;
            if (!isfinite(alpha) ||
                !lis_fp32_pair(owner,n,alpha,v[Z],v[Q],v[X],v[R]) ||
                !lis_opencl_fp32_nrm2(owner,n,v[R],&norm) ||
                !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
            if (norm*bnrm<=tol) goto certify;
            if (!lis_opencl_fp32_apply_diag(owner,n,d,v[R],v[H]) ||
                !lis_opencl_fp32_multiply(owner,n,v[H],v[T]) ||
                !lis_opencl_fp32_dot(owner,n,v[T],v[R],&ts) ||
                !lis_opencl_fp32_dot(owner,n,v[T],v[T],&tt) ||
                !isfinite(ts) || !isfinite(tt) || ts==0 || tt<=0) goto done;
            omega=ts/tt;
            if (!isfinite(omega) || omega==0 ||
                !lis_fp32_pair(owner,n,omega,v[H],v[T],v[X],v[R])) goto done;
        }
        if (!lis_opencl_fp32_nrm2(owner,n,v[R],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
        old=rho;
    }
    goto done;

certify:
    if (s->cl.clEnqueueReadBuffer(s->queue,v[X],CL_TRUE,0,bytes,
                                  candidate,0,NULL,NULL)!=CL_SUCCESS) goto done;
    certified=0;
    for (i=0;i<n;++i) {
        double ax=0;
        if (!isfinite(candidate[i])) goto done;
        for (j=ptr[i];j<ptr[i+1];++j) ax+=(double)val[j]*(double)candidate[idx[j]];
        if (!isfinite(ax)) goto done;
        certified=hypot(certified,b[i]-ax);
    }
    certified*=bnrm;
    if (!isfinite(certified)) goto done;
    /* This is a private correction against the rounded operator.
     * Recurrence convergence has already been checked. The caller
     * alone accepts/rejects the original double operator residual. */
    if(lis_opencl_verbose() && certified>tol)
        fprintf(stderr,"LIS OpenCL: FP32 inner rounded residual %.9g exceeds recurrence target %.9g; checking original FP64 operator\n",certified,tol);
    memcpy(x,candidate,bytes);
    *iterations=iter;
    *residual=certified;
    ok=1;
done:
    if (s->queue && s->cl.clFinish(s->queue)!=CL_SUCCESS)ok=0;
    lis_fp32_command_clear(s);
    if (d) s->cl.clReleaseMemObject(d);
    for (i=0;i<NV;++i) if (v[i]) s->cl.clReleaseMemObject(v[i]);
    free(candidate);
    return ok;
}


static inline int lis_opencl_fp32_gmres_trial(lis_opencl_fp32_state *owner,int n,int nnz,
    const int *ptr,const int *idx,const float *val,const float *b,
    const float *r0,const float *diagonal,float *x,double bnrm,double tol,
    int maxiter,int restart,int *iterations,double *residual)
{
    lis_opencl_state *s=owner?&owner->inner:NULL;
    enum { LIMIT=128 };
    cl_mem v[LIMIT+1]={0}, z[LIMIT]={0}, dx=NULL, db=NULL, d=NULL;
    double *h=NULL,*g=NULL,*c=NULL,*sn=NULL;
    float *candidate=NULL;
    size_t sizes[3],bytes,ld;
    int i,j,k,m,iter=0,used,ok=0;
    cl_int err;
    double norm,t,a,f,rot,certified;
    if (!s || s->disabled || n<=0 || nnz<=0 || maxiter<=0 ||
        maxiter==INT_MAX || restart<=0 || restart>LIMIT ||
        !ptr || !idx || !val || !b || !r0 || !x || !iterations || !residual ||
        !isfinite(bnrm) || bnrm<=0 || !isfinite(tol) || tol<0 ||
        sizeof(int)!=sizeof(cl_int) || sizeof(float)!=sizeof(cl_float) ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)n > (size_t)-1 / sizeof(cl_float) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_float)) return 0;
    if (ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for (i=0;i<n;++i)
        if (ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
            !isfinite(x[i]) || !isfinite(r0[i]) || !isfinite(b[i]) ||
            (diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0))) return 0;
    for (j=0;j<nnz;++j)
        if (idx[j]<0 || idx[j]>=n || !isfinite(val[j])) return 0;
    m=restart<maxiter?restart:maxiter;
    if (m>n) m=n;
    ld=(size_t)m+1;
    bytes=(size_t)n*sizeof(cl_float);
    h=malloc(ld*(size_t)m*sizeof(*h));
    g=malloc(ld*sizeof(*g));
    c=malloc((size_t)m*sizeof(*c));
    sn=malloc((size_t)m*sizeof(*sn));
    candidate=malloc(bytes);
    if (!h || !g || !c || !sn || !candidate ||
        !lis_opencl_fp32_init(owner)) goto done;
    sizes[0]=((size_t)n+1)*sizeof(cl_int);
    sizes[1]=(size_t)nnz*sizeof(cl_int);
    sizes[2]=(size_t)nnz*sizeof(cl_float);
    for (i=0;i<3;++i)
        if (!lis_opencl_reserve(s,i,sizes[i])) goto done;
    if (!lis_opencl_upload_matrix(s,0,ptr) ||
        !lis_opencl_upload_matrix(s,1,idx) ||
        !lis_opencl_upload_matrix(s,2,val)) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,bytes,x,&err);
    if (err!=CL_SUCCESS || !dx) goto done;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,(void *)b,&err);
    if (err!=CL_SUCCESS || !db) goto done;
    if (diagonal) {
        d=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                              bytes,(void *)diagonal,&err);
        if (err!=CL_SUCCESS || !d) goto done;
    }
    for (i=0;i<=m;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if (err!=CL_SUCCESS || !v[i]) goto done;
        if (i<m) {
            z[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if (err!=CL_SUCCESS || !z[i]) goto done;
        }
    }
    if (s->cl.clEnqueueWriteBuffer(s->queue,v[0],CL_TRUE,0,bytes,r0,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    while (iter<maxiter) {
        if (!lis_opencl_fp32_nrm2(owner,n,v[0],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
        if (norm<=0 || !isfinite(1.0/norm) ||
            !lis_opencl_fp32_scale(owner,n,1.0/norm,v[0])) goto done;
        memset(g,0,ld*sizeof(*g));
        g[0]=norm;
        used=0;
        for (j=0;j<m && iter<maxiter;++j) {
            double *col=h+(size_t)j*ld;
            if (!lis_opencl_fp32_apply_diag(owner,n,d,v[j],z[j]) ||
                !lis_opencl_fp32_multiply(owner,n,z[j],v[j+1])) goto done;
            for (k=0;k<=j;++k) {
                if (!lis_opencl_fp32_dot(owner,n,v[k],v[j+1],&t) ||
                    !isfinite(t) || !lis_opencl_fp32_axpy(owner,n,-t,v[k],v[j+1]))
                    goto done;
                col[k]=t;
            }
            if (!lis_opencl_fp32_nrm2(owner,n,v[j+1],&norm) || !isfinite(norm))
                goto done;
            col[j+1]=norm;
            if (norm>0 && (!isfinite(1.0/norm) ||
                !lis_opencl_fp32_scale(owner,n,1.0/norm,v[j+1]))) goto done;
            for (k=0;k<j;++k) {
                a=col[k]; f=col[k+1];
                col[k]=c[k]*a+sn[k]*f;
                col[k+1]=-sn[k]*a+c[k]*f;
            }
            rot=hypot(col[j],col[j+1]);
            if (!isfinite(rot) || rot==0) goto done;
            c[j]=col[j]/rot; sn[j]=col[j+1]/rot;
            col[j]=rot; col[j+1]=0;
            g[j+1]=-sn[j]*g[j]; g[j]*=c[j];
            ++iter; used=j+1;
            if (!isfinite(g[j+1])) goto done;
            if (fabs(g[j+1])*bnrm<=tol || norm==0) break;
        }
        if (!used) goto done;
        for (i=used-1;i>=0;--i) {
            t=g[i];
            for (j=i+1;j<used;++j) t-=h[i+(size_t)j*ld]*g[j];
            a=h[i+(size_t)i*ld];
            if (!isfinite(a) || a==0) goto done;
            g[i]=t/a;
            if (!isfinite(g[i])) goto done;
        }
        for (i=0;i<used;++i)
            if (!lis_opencl_fp32_axpy(owner,n,g[i],z[i],dx)) goto done;
        /* Recompute true residual on GPU after every restart. */
        if (!lis_opencl_fp32_multiply(owner,n,dx,v[0]) ||
            !lis_opencl_fp32_scale(owner,n,-1,v[0]) ||
            !lis_opencl_fp32_axpy(owner,n,1,db,v[0]) ||
            !lis_opencl_fp32_nrm2(owner,n,v[0],&norm) ||
            !isfinite(norm) || !isfinite(norm*bnrm)) goto done;
        if (norm*bnrm<=tol) goto certify;
    }
    goto done;
certify:
    if (s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,bytes,candidate,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    certified=0;
    for (i=0;i<n;++i) {
        double ax=0;
        if (!isfinite(candidate[i])) goto done;
        for (j=ptr[i];j<ptr[i+1];++j) ax+=(double)val[j]*(double)candidate[idx[j]];
        if (!isfinite(ax)) goto done;
        certified=hypot(certified,b[i]-ax);
    }
    certified*=bnrm;
    if (!isfinite(certified)) goto done;
    /* This is a private correction against the rounded operator.
     * Recurrence convergence has already been checked. The caller
     * alone accepts/rejects the original double operator residual. */
    if(lis_opencl_verbose() && certified>tol)
        fprintf(stderr,"LIS OpenCL: FP32 inner rounded residual %.9g exceeds recurrence target %.9g; checking original FP64 operator\n",certified,tol);
    memcpy(x,candidate,bytes);
    *iterations=iter; *residual=certified; ok=1;
done:
    if (s->queue && s->cl.clFinish(s->queue)!=CL_SUCCESS)ok=0;
    lis_fp32_command_clear(s);
    if (dx) s->cl.clReleaseMemObject(dx);
    if (db) s->cl.clReleaseMemObject(db);
    if (d) s->cl.clReleaseMemObject(d);
    for (i=0;i<=LIMIT;++i) if (v[i]) s->cl.clReleaseMemObject(v[i]);
    for (i=0;i<LIMIT;++i) if (z[i]) s->cl.clReleaseMemObject(z[i]);
    free(candidate); free(h); free(g); free(c); free(sn);
    return ok;
}

static inline int lis_opencl_fp32_host_residual(int n,const int *ptr,const int *idx,
    const double *val,const double *b,const double *x,double *r,double *norm)
{
    double sum=0;
    int i,j;
    for(i=0;i<n;++i) {
        double ax=0;
        if(!isfinite(x[i]) || !isfinite(b[i])) return 0;
        for(j=ptr[i];j<ptr[i+1];++j) ax+=val[j]*x[idx[j]];
        r[i]=b[i]-ax;
        if(!isfinite(r[i])) return 0;
        sum=hypot(sum,r[i]);
    }
    if(!isfinite(sum)) return 0;
    *norm=sum;
    return 1;
}

/* FP32 mode attempts one normalized correction; mixed permits at most
 * eight. Both preserve the public double iterate and certify the
 * original (not rounded) matrix. Budget is shared across corrections.
 * Non-progress, conversion failure, breakdown or inadequate accuracy
 * rejects the whole trial and leaves x/iterations/residual untouched. */
static inline int lis_opencl_fp32_certified_trial_ex(int mode,int method,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,
    const double *diagonal,double *x,double bnrm,double tol,int budget,int restart,
    int *iterations,double *residual,void *pc,lis_opencl_fp32_setup_fn setup,lis_opencl_fp32_apply_fn apply,lis_opencl_fp32_drop_fn drop)
{
    lis_opencl_fp32_state owner={0};
    lis_opencl_fp32_multi_adapter multi={0};
    const char *devices=getenv("LIS_OPENCL_DEVICES");
    float *af=NULL,*df=NULL,*rhs=NULL,*dx=NULL;
    double *candidate=NULL,*r=NULL;
    size_t fb,db,ab;
    int i,j,step,used=0,iter,ok=0,accepted;
    double norm,old,relative,scale,inner_tol,inner_norm,inner_res;
    if((mode!=1 && mode!=2) || method<0 || method>3 || n<=0 || nnz<=0 ||
       budget<=0 || budget==INT_MAX || !ptr || !idx || !val || !b || !x ||
       !iterations || !residual || !isfinite(bnrm) || bnrm<=0 || !isfinite(tol) || tol<0 ||
       !lis_opencl_size_mul(n,sizeof(float),&fb) || !lis_opencl_size_mul(n,sizeof(double),&db) ||
       !lis_opencl_size_mul(nnz,sizeof(float),&ab)) return 0;
    if(ptr[0]!=0 || ptr[n]!=nnz) return 0;
    for(i=0;i<n;++i) {
        if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz) return 0;
        if(diagonal && (!isfinite(diagonal[i]) || diagonal[i]==0 || (!method && diagonal[i]<0))) return 0;
    }
    for(j=0;j<nnz;++j) if(idx[j]<0 || idx[j]>=n) return 0;
    af=malloc(ab); rhs=malloc(fb); dx=malloc(fb);
    candidate=malloc(db); r=malloc(db);
    if(diagonal) df=malloc(fb);
    if(!af || !rhs || !dx || !candidate || !r || (diagonal && !df)) goto done;
    if(!lis_opencl_fp32_convert(val,af,nnz) ||
       (diagonal && !lis_opencl_fp32_convert(diagonal,df,n))) goto done;
    owner.inner.cache_allowed=1;
    if(setup && (!apply || !drop || diagonal || !setup(pc,&owner))) goto done;
    owner.precon=pc;owner.apply=apply;
    if(devices) {
        long ord[LIS_OPENCL_MULTI_LIMIT];
        if(!lis_opencl_fp32_multi_parse(devices,ord))goto done;
        multi.n=n;multi.nnz=nnz;multi.ptr=ptr;multi.idx=idx;multi.val=af;multi.selection=devices;
        owner.multiply_ctx=&multi;owner.multiply=lis_opencl_fp32_multi_multiply;
    }
    memcpy(candidate,x,db);
    if(!lis_opencl_fp32_host_residual(n,ptr,idx,val,b,candidate,r,&norm)) goto done;
    for(step=0;step<(mode==1?1:8) && used<budget;++step) {
        old=norm;
        relative=norm*bnrm;
        if(!isfinite(relative) || relative<=tol || norm<=0) goto done;
        /* Scale residual by its max magnitude to keep the FP32 inner
         * problem in range even near a double-precision solution. */
        scale=0;
        for(i=0;i<n;++i) if(fabs(r[i])>scale) scale=fabs(r[i]);
        if(!isfinite(scale) || scale<=0) goto done;
        inner_norm=0;
        for(i=0;i<n;++i) {
            double q=r[i]/scale;
            if(!lis_opencl_fp32_convert(&q,&rhs[i],1)) goto done;
            inner_norm=hypot(inner_norm,(double)rhs[i]);
        }
        if(!isfinite(inner_norm) || inner_norm<=0) goto done;
        memset(dx,0,fb);
        inner_tol=lis_fp32_inner_target(mode,tol,relative);
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 correction %d outer_before=%.9g inner_target=%.9g outer_target=%.9g\n",step+1,relative,inner_tol,tol);
        if(method>=2)
            accepted=lis_opencl_fp32_gmres_trial(&owner,n,nnz,ptr,idx,af,rhs,rhs,df,dx,
                1.0/inner_norm,inner_tol,budget-used,restart,&iter,&inner_res);
        else
            accepted=lis_opencl_fp32_krylov_trial(&owner,method,n,nnz,ptr,idx,af,rhs,rhs,df,dx,
                1.0/inner_norm,inner_tol,budget-used,&iter,&inner_res);
        if(!accepted || iter<=0 || iter>budget-used) {
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 inner solve rejected (correction=%d remaining_budget=%d)\n",step+1,budget-used);
            goto done;
        }
        used+=iter;
        for(i=0;i<n;++i) {
            candidate[i]+=scale*(double)dx[i];
            if(!isfinite(candidate[i])) goto done;
        }
        if(!lis_opencl_fp32_host_residual(n,ptr,idx,val,b,candidate,r,&norm)) goto done;
        relative=norm*bnrm;
        if(!isfinite(relative)) goto done;
        if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 correction %d inner_iterations=%d inner_rounded=%.9g outer_after=%.9g outer_target=%.9g\n",step+1,iter,inner_res,relative,tol);
        if(relative<=tol) {
            memcpy(x,candidate,db);
            *iterations=used; *residual=relative; ok=1;
            if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: %s corrections=%d inner_iterations=%d\n",mode==1?"FP32":"mixed",step+1,used);
            break;
        }
        if(norm>=0.9*old) {
            if(lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 correction insufficient progress\n");
            goto done;
        }
    }
    if(!ok && lis_opencl_verbose())fprintf(stderr,"LIS OpenCL: FP32 original residual target not reached within correction/iteration budget\n");
done:
    lis_opencl_fp32_multi_adapter_drop(&multi);
    if(drop) drop(pc,&owner);
    owner.inner.cache_accepted=ok;
    if(lis_opencl_verbose() && owner.inner.context)fprintf(stderr,"LIS OpenCL: FP32 CSR uploads=%zu\n",owner.inner.matrix_uploads);
    lis_opencl_fp32_destroy(&owner);
    free(af);free(df);free(rhs);free(dx);free(candidate);free(r);
    return ok;
}

static inline int lis_opencl_fp32_certified_trial(int mode,int method,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *b,const double *diagonal,
    double *x,double bnrm,double tol,int budget,int restart,int *iterations,double *residual)
{
    return lis_opencl_fp32_certified_trial_ex(mode,method,n,nnz,ptr,idx,val,b,diagonal,
        x,bnrm,tol,budget,restart,iterations,residual,NULL,NULL,NULL,NULL);
}
#endif
