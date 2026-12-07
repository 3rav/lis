/* Private implementation, included after OpenCL state and BLAS helpers.
 * Supported native hierarchy: scalar/multivector aggregates, FP64 weighted Jacobi,
 * assembled CSR levels and the existing small CPU dense coarse solve.
 */
#ifndef LIS_OPENCL_MFAMG_H
#define LIS_OPENCL_MFAMG_H

/* Exact host-side binary16 decoding, no FP16 device extension required. */
static inline double lis_opencl_half_value(uint16_t h)
{
    unsigned exp=(h>>10)&31u,m=h&1023u;
    double v;
    if(exp==31u) return m?NAN:((h&0x8000u)?-INFINITY:INFINITY);
    v=exp?ldexp((double)(1024u+m),(int)exp-25):ldexp((double)m,-24);
    return (h&0x8000u)?-v:v;
}

/* Build P and its transpose by counting and stable scatter; each coarse
 * row retains native fine-row order, with no atomics on GPU. */
static inline int lis_opencl_amg_transfer_setup(lis_opencl_state *s,
    lis_opencl_amg_level *l,const lis_opencl_mfamg_level_view *a)
{
    int i,j,k,ag,rank,base,nnz,ok=0;
    int *pp=NULL,*pc=NULL,*rp=NULL,*ri=NULL,*next=NULL;
    double *pv=NULL,*rv=NULL,*diag=NULL;
    if(a->prolong_row_ptr) {
        if(a->aggregate_count<=0 || !a->aggregate_rank || !a->aggregate_offset ||
           a->aggregate_offset[a->aggregate_count]!=a->nc ||
           a->prolong_row_ptr[0]!=0) return 0;
        nnz=a->prolong_row_ptr[a->n];
    } else nnz=a->n;
    if(nnz<=0 || (size_t)nnz>(size_t)-1/sizeof(double) ||
       (size_t)nnz>(size_t)-1/sizeof(int)) return 0;
    pp=malloc(((size_t)a->n+1)*sizeof(int));pc=malloc((size_t)nnz*sizeof(int));
    rp=calloc((size_t)a->nc+1,sizeof(int));ri=malloc((size_t)nnz*sizeof(int));
    next=malloc((size_t)a->nc*sizeof(int));
    pv=malloc((size_t)nnz*sizeof(double));rv=malloc((size_t)nnz*sizeof(double));
    diag=malloc((size_t)a->n*sizeof(double));
    if(!pp || !pc || !rp || !ri || !next || !pv || !rv || !diag) goto done;
    for(i=0;i<a->n;++i) {
        ag=a->aggregate[i];
        if(a->prolong_row_ptr) {
            if(ag<0 || ag>=a->aggregate_count) goto done;
            rank=a->aggregate_rank[ag];base=a->aggregate_offset[ag];
            pp[i]=a->prolong_row_ptr[i];
            if(rank<0 || base<0 || base>a->nc || rank>a->nc-base ||
               pp[i]<0 || pp[i]>nnz || rank>nnz-pp[i] ||
               a->prolong_row_ptr[i+1]!=pp[i]+rank) goto done;
        } else {
            if(ag<0 || ag>=a->nc) goto done;
            rank=1;base=ag;pp[i]=i;
        }
        diag[i]=a->diagonal_half?lis_opencl_half_value(a->diagonal_half[i]):a->diagonal[i];
        if(!isfinite(diag[i]) || diag[i]==0) goto done;
        for(j=0;j<rank;++j) {
            k=pp[i]+j;pc[k]=base+j;
            pv[k]=a->prolong_half?lis_opencl_half_value(a->prolong_half[k]):a->prolong[k];
            if(!isfinite(pv[k])) goto done;
            ++rp[pc[k]+1];
        }
    }
    pp[a->n]=nnz;
    for(i=0;i<a->nc;++i) { rp[i+1]+=rp[i];next[i]=rp[i]; }
    for(i=0;i<a->n;++i) for(j=pp[i];j<pp[i+1];++j) {
        k=next[pc[j]]++;ri[k]=i;rv[k]=pv[j];
    }
    l->diag=lis_opencl_const_buffer(s,(size_t)a->n*sizeof(double),diag);
    l->prolong_ptr=lis_opencl_const_buffer(s,((size_t)a->n+1)*sizeof(int),pp);
    l->prolong_cols=lis_opencl_const_buffer(s,(size_t)nnz*sizeof(int),pc);
    l->prolong=lis_opencl_const_buffer(s,(size_t)nnz*sizeof(double),pv);
    l->restrict_ptr=lis_opencl_const_buffer(s,((size_t)a->nc+1)*sizeof(int),rp);
    l->restrict_rows=lis_opencl_const_buffer(s,(size_t)nnz*sizeof(int),ri);
    l->restrict_val=lis_opencl_const_buffer(s,(size_t)nnz*sizeof(double),rv);
    ok=l->diag && l->prolong_ptr && l->prolong_cols && l->prolong &&
        l->restrict_ptr && l->restrict_rows && l->restrict_val;
done:
    free(pp);free(pc);free(rp);free(ri);free(next);free(pv);free(rv);free(diag);
    return ok;
}

static inline int lis_opencl_amg_setup(lis_opencl_state *s,
                                      const lis_opencl_mfamg_view *v)
{
    lis_opencl_amg *p=&s->amg;
    cl_int err;
    int i,k,ok=0;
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
           !a->ptr || !a->idx || !a->val || (!a->diagonal && !a->diagonal_half) ||
           !a->aggregate || (!a->prolong && !a->prolong_half) ||
           !isfinite(a->omega) || a->ptr[0]!=0 ||
           a->ptr[a->n]!=a->nnz) goto done;
        l->nc=a->nc;l->omega=a->omega;
        for(i=0;i<a->n;++i)
            if(a->ptr[i]<0 || a->ptr[i]>a->ptr[i+1] || a->ptr[i+1]>a->nnz) goto done;
        for(i=0;i<a->nnz;++i)
            if(a->idx[i]<0 || a->idx[i]>=a->n || !isfinite(a->val[i])) goto done;
        l->ptr=lis_opencl_const_buffer(s,((size_t)a->n+1)*sizeof(int),a->ptr);
        l->idx=lis_opencl_const_buffer(s,(size_t)a->nnz*sizeof(int),a->idx);
        l->val=lis_opencl_const_buffer(s,(size_t)a->nnz*sizeof(double),a->val);
        if(!l->ptr || !l->idx || !l->val || !lis_opencl_amg_transfer_setup(s,l,a)) goto done;
        l->ax=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(err!=CL_SUCCESS || !l->ax) goto done;
    }
    p->ready=1;ok=1;
done:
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
           s->cl.clSetKernelArg(k,3,sizeof(l->restrict_val),&l->restrict_val)!=CL_SUCCESS ||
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
           s->cl.clSetKernelArg(k,1,sizeof(l->prolong_ptr),&l->prolong_ptr)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,2,sizeof(l->prolong_cols),&l->prolong_cols)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,3,sizeof(l->prolong),&l->prolong)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,4,sizeof(next->x),&next->x)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(k,5,sizeof(x),&x)!=CL_SUCCESS ||
           s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,NULL)!=CL_SUCCESS)
            return 0;
        for(j=0;j<p->smooth_steps;++j)
            if(!lis_opencl_amg_smooth(s,l,b,x,0)) return 0;
    }
    return 1;
}
#endif
