/* Private implementation, included after OpenCL state and BLAS helpers.
 * Supported native hierarchy: scalar aggregates, FP64 weighted Jacobi,
 * assembled CSR levels and the existing small CPU dense coarse solve.
 */
#ifndef LIS_OPENCL_MFAMG_H
#define LIS_OPENCL_MFAMG_H

static inline int lis_opencl_amg_setup(lis_opencl_state *s,
                                      const lis_opencl_mfamg_view *v)
{
    lis_opencl_amg *p=&s->amg;
    cl_int err;
    int i,j,k,ok=0;
    int *rp=NULL,*rows=NULL,*next=NULL;
    size_t bytes;
    if(!v || v->nlevels<2 || v->nlevels>LIS_OPENCL_MFAMG_MAX_LEVELS ||
       v->smooth_steps<1 || v->smooth_steps>3 || !v->coarse ||
       !v->context || p->ready || !lis_opencl_state_init(s)) return 0;
    p->nlevels=v->nlevels; p->smooth_steps=v->smooth_steps;
    p->coarse=v->coarse; p->context=v->context;
    p->smooth=s->cl.clCreateKernel(s->program,"lis_amg_smooth",&err);
    if(err!=CL_SUCCESS || !p->smooth) goto done;
    p->restrict_kernel=s->cl.clCreateKernel(s->program,"lis_amg_restrict",&err);
    if(err!=CL_SUCCESS || !p->restrict_kernel) goto done;
    p->prolong=s->cl.clCreateKernel(s->program,"lis_amg_prolong",&err);
    if(err!=CL_SUCCESS || !p->prolong) goto done;
    for(k=0;k<v->nlevels;++k) {
        const lis_opencl_mfamg_level_view *a=&v->level[k];
        lis_opencl_amg_level *l=&p->level[k];
        if(a->n<=0 || a->n==INT_MAX ||
           (size_t)a->n> (size_t)-1/sizeof(double) ||
           (size_t)a->n>= (size_t)-1/sizeof(int)) goto done;
        l->n=a->n; bytes=(size_t)a->n*sizeof(double);
        if(k>0) {
            l->rhs=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if(err!=CL_SUCCESS || !l->rhs) goto done;
            l->x=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
            if(err!=CL_SUCCESS || !l->x) goto done;
        }
        if(k==v->nlevels-1) {
            p->coarse_rhs=malloc(bytes);p->coarse_x=malloc(bytes);
            if(!p->coarse_rhs || !p->coarse_x) goto done;
            break;
        }
        if(a->nc<=0 || a->nc>=a->n || a->nc!=v->level[k+1].n ||
           a->nnz<=0 || (size_t)a->nnz>(size_t)-1/sizeof(double) ||
           (size_t)a->nnz>(size_t)-1/sizeof(int) ||
           !a->ptr || !a->idx || !a->val || !a->diagonal || !a->aggregate ||
           !a->prolong || !isfinite(a->omega) || a->ptr[0]!=0 ||
           a->ptr[a->n]!=a->nnz) goto done;
        l->nc=a->nc;l->omega=a->omega;
        rp=calloc((size_t)a->nc+1,sizeof(int));
        next=malloc((size_t)a->nc*sizeof(int));
        rows=malloc((size_t)a->n*sizeof(int));
        if(!rp || !next || !rows) goto done;
        for(i=0;i<a->n;++i) {
            j=a->aggregate[i];
            if(j<0 || j>=a->nc || a->ptr[i]<0 ||
               a->ptr[i]>a->ptr[i+1] || a->ptr[i+1]>a->nnz ||
               !isfinite(a->prolong[i]) || !isfinite(a->diagonal[i]) ||
               a->diagonal[i]==0) goto done;
            ++rp[j+1];
        }
        for(i=0;i<a->nnz;++i)
            if(a->idx[i]<0 || a->idx[i]>=a->n || !isfinite(a->val[i])) goto done;
        for(i=0;i<a->nc;++i) { rp[i+1]+=rp[i]; next[i]=rp[i]; }
        for(i=0;i<a->n;++i) rows[next[a->aggregate[i]]++]=i;
        l->ptr=lis_opencl_const_buffer(s,((size_t)a->n+1)*sizeof(int),a->ptr);
        l->idx=lis_opencl_const_buffer(s,(size_t)a->nnz*sizeof(int),a->idx);
        l->val=lis_opencl_const_buffer(s,(size_t)a->nnz*sizeof(double),a->val);
        l->diag=lis_opencl_const_buffer(s,bytes,a->diagonal);
        l->agg=lis_opencl_const_buffer(s,(size_t)a->n*sizeof(int),a->aggregate);
        l->prolong=lis_opencl_const_buffer(s,bytes,a->prolong);
        l->restrict_ptr=lis_opencl_const_buffer(s,((size_t)a->nc+1)*sizeof(int),rp);
        l->restrict_rows=lis_opencl_const_buffer(s,(size_t)a->n*sizeof(int),rows);
        l->ax=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !l->ax || !l->ptr || !l->idx || !l->val ||
           !l->diag || !l->agg || !l->prolong || !l->restrict_ptr ||
           !l->restrict_rows) goto done;
        free(rp);free(next);free(rows);rp=next=rows=NULL;
    }
    p->ready=1;ok=1;
done:
    free(rp);free(next);free(rows);
    if(!ok) lis_opencl_amg_destroy(s);
    return ok;
}

static inline int lis_opencl_amg_spmv(lis_opencl_state *s,
                                     lis_opencl_amg_level *l,cl_mem x)
{
    cl_kernel k=s->kernel;
    cl_int n=l->n;
    size_t global=(size_t)n;
    return s->cl.clSetKernelArg(k,0,sizeof(n),&n)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,1,sizeof(l->ptr),&l->ptr)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,2,sizeof(l->idx),&l->idx)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,3,sizeof(l->val),&l->val)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,4,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,5,sizeof(l->ax),&l->ax)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_amg_smooth(lis_opencl_state *s,
    lis_opencl_amg_level *l,cl_mem b,cl_mem x,int initial)
{
    cl_kernel k=s->amg.smooth;
    cl_int n=l->n,zero=initial;
    cl_double omega=l->omega;
    size_t global=(size_t)n;
    if(!initial && !lis_opencl_amg_spmv(s,l,x)) return 0;
    return s->cl.clSetKernelArg(k,0,sizeof(n),&n)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,1,sizeof(zero),&zero)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,2,sizeof(omega),&omega)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,3,sizeof(l->diag),&l->diag)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,4,sizeof(b),&b)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,5,sizeof(l->ax),&l->ax)==CL_SUCCESS &&
        s->cl.clSetKernelArg(k,6,sizeof(x),&x)==CL_SUCCESS &&
        s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)==CL_SUCCESS;
}

static inline int lis_opencl_amg_apply(lis_opencl_state *s,int n,cl_mem input,cl_mem output)
{
    lis_opencl_amg *p=&s->amg;
    lis_opencl_amg_level *l,*next;
    cl_mem b,x;
    cl_kernel k;
    cl_int rows;
    size_t global,bytes;
    int i,j;
    if(!p->ready || p->level[0].n!=n || !input || !output || input==output) return 0;
    for(i=0;i<p->nlevels-1;++i) {
        l=&p->level[i];next=&p->level[i+1];
        b=i?l->rhs:input;x=i?l->x:output;
        for(j=0;j<p->smooth_steps;++j)
            if(!lis_opencl_amg_smooth(s,l,b,x,j==0)) return 0;
        if(!lis_opencl_amg_spmv(s,l,x)) return 0;
        k=p->restrict_kernel;rows=l->nc;global=(size_t)rows;
        if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,1,sizeof(l->restrict_ptr),&l->restrict_ptr)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(l->restrict_rows),&l->restrict_rows)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(l->prolong),&l->prolong)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,4,sizeof(b),&b)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,5,sizeof(l->ax),&l->ax)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,6,sizeof(next->rhs),&next->rhs)!=CL_SUCCESS ||
           s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)
            return 0;
    }
    l=&p->level[p->nlevels-1];bytes=(size_t)l->n*sizeof(double);
    if(s->cl.clEnqueueReadBuffer(s->queue,l->rhs,CL_TRUE,0,bytes,p->coarse_rhs,
                                 0,NULL,NULL)!=CL_SUCCESS ||
       !p->coarse(p->context,p->coarse_rhs,p->coarse_x)) return 0;
    for(j=0;j<l->n;++j) if(!isfinite(p->coarse_x[j])) return 0;
    if(s->cl.clEnqueueWriteBuffer(s->queue,l->x,CL_TRUE,0,bytes,p->coarse_x,
                                  0,NULL,NULL)!=CL_SUCCESS) return 0;
    for(i=p->nlevels-2;i>=0;--i) {
        l=&p->level[i];next=&p->level[i+1];
        b=i?l->rhs:input;x=i?l->x:output;
        k=p->prolong;rows=l->n;global=(size_t)rows;
        if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,1,sizeof(l->agg),&l->agg)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(l->prolong),&l->prolong)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(next->x),&next->x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,4,sizeof(x),&x)!=CL_SUCCESS ||
           s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)
            return 0;
        for(j=0;j<p->smooth_steps;++j)
            if(!lis_opencl_amg_smooth(s,l,b,x,0)) return 0;
    }
    return 1;
}
#endif
