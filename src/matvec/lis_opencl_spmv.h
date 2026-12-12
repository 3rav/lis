/* CSR kernel geometry, dispatch and host-staged SpMV.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* Enqueue SpMV directly between device vectors. The caller has already
 * uploaded a valid CSR matrix into slots 0..2. Vectors are distinct buffers
 * in this context, each containing at least n doubles. No host transfer.
 */
/* Pick a power-of-two local size within the kernel, dimension and
 * local-memory limits. No vendor-specific subgroup assumption. */
static inline size_t lis_opencl_local_width(lis_opencl_state *s,cl_kernel kernel,size_t cap,size_t item_bytes)
{
    size_t maximum,local=1,*items=NULL,bytes;
    cl_uint dims;
    cl_ulong memory,used;
    cl_int err;
    if(s->cl.clGetKernelWorkGroupInfo(kernel,s->device,CL_KERNEL_WORK_GROUP_SIZE,
          sizeof(maximum),&maximum,NULL)!=CL_SUCCESS || !maximum ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_DIMENSIONS,
          sizeof(dims),&dims,NULL)!=CL_SUCCESS || !dims ||
       !lis_opencl_size_mul(dims,sizeof(*items),&bytes) ||
       s->cl.clGetDeviceInfo(s->device,CL_DEVICE_LOCAL_MEM_SIZE,
          sizeof(memory),&memory,NULL)!=CL_SUCCESS ||
       s->cl.clGetKernelWorkGroupInfo(kernel,s->device,CL_KERNEL_LOCAL_MEM_SIZE,
          sizeof(used),&used,NULL)!=CL_SUCCESS || used>=memory)
        return 0;
    items=malloc(bytes);
    if(!items) return 0;
    err=s->cl.clGetDeviceInfo(s->device,CL_DEVICE_MAX_WORK_ITEM_SIZES,
                                bytes,items,NULL);
    if(err==CL_SUCCESS && items[0]<maximum) maximum=items[0];
    free(items);
    if(err!=CL_SUCCESS || !maximum || !item_bytes || memory-used<item_bytes) return 0;
    if((memory-used)/item_bytes<maximum)
        maximum=(size_t)((memory-used)/item_bytes);
    while(local<=cap/2 && local<=maximum/2) local*=2;
    return local;
}

static inline int lis_opencl_spmv_group_init(lis_opencl_state *s)
{
    cl_int err;
    if(s->spmv_group_checked) return s->spmv_local>=2;
    s->spmv_group_checked=1;
    s->spmv_group=s->cl.clCreateKernel(s->program,"csr_spmv_group",&err);
    if(err!=CL_SUCCESS || !s->spmv_group) return 0;
    s->spmv_local=lis_opencl_local_width(s,s->spmv_group,128,sizeof(cl_double));
    return s->spmv_local>=2;
}

/* Single policy decision shared by the standalone SpMV and fused CG path.
 * Auto retains the existing conservative mean-row-length threshold. */
static inline int lis_opencl_spmv_wants_group(const lis_opencl_state *s,int n)
{
    return s && n>0 && (s->spmv_policy==1 || (s->spmv_policy==2 &&
           s->sizes[1]/sizeof(cl_int)/(size_t)n>=64));
}

/* Select a power-of-two lane count from the row-length distribution.
 * Median nonempty row length limits wasted lanes for highly skewed CSR.
 * Long rows are still handled by a strided loop. This is a conservative
 * candidate heuristic, not a measured performance guarantee. */
static inline size_t lis_opencl_spmv_vector_width(const int *ptr,int n,size_t local)
{
    size_t hist[sizeof(size_t)*CHAR_BIT]={0},seen=0,cumulative=0,width=1;
    int i;
    unsigned b;
    if(!ptr || n<=0 || !local) return 1;
    for(i=0;i<n;++i) {
        size_t count;
        if(ptr[i]<0 || ptr[i+1]<ptr[i]) return 1;
        count=(size_t)(ptr[i+1]-ptr[i]);
        if(!count) continue;
        b=0;
        while(count>1) { count>>=1; ++b; }
        ++hist[b]; ++seen;
    }
    if(!seen) return 1;
    for(b=0;b<sizeof(hist)/sizeof(hist[0]);++b) {
        cumulative+=hist[b];
        if(cumulative>=seen/2+seen%2) break;
        if(width<=local/2) width*=2;
    }
    return width;
}

static inline int lis_opencl_spmv_vector_init(lis_opencl_state *s,int n)
{
    cl_int err;
    size_t preferred=0,cap=128;
    if(!s->spmv_vector_checked) {
        s->spmv_vector_checked=1;
        s->spmv_vector=lis_opencl_optional_kernel(s,"csr_spmv_vector",&err);
        if(!s->spmv_vector) return 0;
        if(s->cl.clGetKernelWorkGroupInfo(s->spmv_vector,s->device,
           CL_KERNEL_PREFERRED_WORK_GROUP_SIZE_MULTIPLE,sizeof(preferred),&preferred,NULL)==CL_SUCCESS &&
           preferred && preferred<=SIZE_MAX/4) cap=4*preferred;
        s->spmv_vector_local=lis_opencl_local_width(s,s->spmv_vector,cap,sizeof(cl_double));
    }
    if(s->spmv_vector_local<2) return 0;
    if(s->spmv_vector_rows!=n) {
        s->spmv_vector_lanes=lis_opencl_spmv_vector_width((const int *)s->shadow[0],n,s->spmv_vector_local);
        s->spmv_vector_rows=n;
    }
    return s->spmv_vector_lanes>=2;
}

static inline int lis_opencl_spmv_allows_fusion(const lis_opencl_state *s,int n)
{
    return s && s->spmv_policy!=3 && s->spmv_policy!=4 && !lis_opencl_spmv_wants_group(s,n);
}

static int lis_opencl_sell_prepare(lis_opencl_state *s,int n)
{
    lis_sell m={0};
    size_t nnz=s->sizes[1]/sizeof(int);
    size_t bytes[4];
    void *host[4];
    cl_int err;
    int i;
    if(s->sell_attempted) {
        if(!s->sell_buffers[3]) return 0;
        if(!s->sell_values_dirty) return 1;
        lis_sell_refresh_values((int)nnz,s->sell_csr_to_slot,
                                (const double *)s->shadow[2],s->sell_host_values);
        if(s->cl.clEnqueueWriteBuffer(s->queue,s->sell_buffers[3],CL_TRUE,0,
               (size_t)s->sell_slots*sizeof(double),s->sell_host_values,
               0,NULL,NULL)!=CL_SUCCESS) goto fail;
        s->sell_values_dirty=0;
        ++s->sell_refreshes;
        return 1;
    }
    s->sell_attempted=1;
    if(nnz>INT_MAX || s->sizes[1]%sizeof(int) ||
       nnz>SIZE_MAX/sizeof(double) || s->sizes[2]!=nnz*sizeof(double)) return 0;
    if(!lis_sell_pack(&m,n,(int)nnz,(const int *)s->shadow[0],
                      (const int *)s->shadow[1],(const double *)s->shadow[2],
                      s->sell_c,s->sell_sigma)) return 0;
    if(!s->sell_kernel) {
        s->sell_kernel=lis_opencl_optional_kernel(s,"lis_sell_spmv",&err);
        if(err!=CL_SUCCESS || !s->sell_kernel) {
            if(s->sell_kernel) s->cl.clReleaseKernel(s->sell_kernel);
            s->sell_kernel=NULL; goto fail;
        }
        /* Prefer a bounded power-of-two local width so work-groups
         * align with the power-of-two slice width when supported. */
        s->sell_local=lis_opencl_local_width(s,s->sell_kernel,128,1);
    }
    bytes[0]=((size_t)m.nslices+1)*sizeof(int);
    bytes[1]=(size_t)n*sizeof(int);
    bytes[2]=(size_t)m.slots*sizeof(int);
    bytes[3]=(size_t)m.slots*sizeof(double);
    host[0]=m.offset; host[1]=m.row; host[2]=m.col; host[3]=m.value;
    for(i=0;i<4;++i) {
        s->sell_buffers[i]=s->cl.clCreateBuffer(s->context,
            CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes[i],host[i],&err);
        if(err!=CL_SUCCESS || !s->sell_buffers[i]) goto fail;
    }
    s->sell_slots=m.slots;
    /* Transfer host ownership only after all four device buffers succeed. */
    s->sell_csr_to_slot=m.csr_to_sell; m.csr_to_sell=NULL;
    s->sell_host_values=m.value; m.value=NULL;
    s->sell_values_dirty=0;
    ++s->sell_builds;
    lis_sell_free(&m);
    return 1;
fail:
    lis_sell_free(&m);
    lis_opencl_sell_invalidate(s);
    s->sell_attempted=1;
    return 0;
}

/* Return 0 only for preparation failure; -1 after an attempted enqueue. */
static int lis_opencl_sell_device(lis_opencl_state *s,int n,cl_mem x,cl_mem y,cl_event *completion)
{
    cl_int rows=n,c=s->sell_c;
    size_t global=(size_t)n;
    int i;
    cl_kernel k;
    if(!lis_opencl_sell_prepare(s,n)) return 0;
    k=s->sell_kernel;
    if(s->sell_local)
        global=((global+s->sell_local-1)/s->sell_local)*s->sell_local;
    if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(c),&c)!=CL_SUCCESS) goto fail;
    for(i=0;i<4;++i)
        if(s->cl.clSetKernelArg(k,(cl_uint)i+2,sizeof(cl_mem),&s->sell_buffers[i])
           !=CL_SUCCESS) goto fail;
    if(s->cl.clSetKernelArg(k,6,sizeof(x),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,7,sizeof(y),&y)!=CL_SUCCESS) goto fail;
    if(s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,
           s->sell_local?&s->sell_local:NULL,0,NULL,completion)!=CL_SUCCESS) return -1;
    ++s->sell_calls;
    return 1;
fail:
    lis_opencl_sell_invalidate(s);
    s->sell_attempted=1;
    return 0;
}

static inline int lis_opencl_spmv_device_event(lis_opencl_state *s, int n,
                                         cl_mem x, cl_mem y,cl_event *completion)
{
    cl_int rows = (cl_int)n;
    size_t global, local=0;
    cl_kernel kernel;
    int i, group=0,vector=0;
    size_t lanes=1;
    if (!s || s->disabled || n <= 0 || !x || !y || x == y ||
        !s->kernel || !s->queue ||
        (size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        s->sizes[0] != ((size_t)n + 1) * sizeof(cl_int))
        return 0;
    for (i = 0; i < 3; ++i)
        if (!s->buffers[i] || !s->valid[i]) return 0;
    if(s->spmv_policy==4){
        int result=lis_opencl_sell_device(s,n,x,y,completion);
        if(result)return result>0;
        ++s->sell_fallbacks;
    }
    /* In auto mode use a conservative mean-row-length threshold; no speedup is assumed. */
    if(lis_opencl_spmv_wants_group(s,n)) {
        if(lis_opencl_spmv_group_init(s) && (size_t)n<=(size_t)-1/s->spmv_local) {
            group=1; local=s->spmv_local;
        } else if(s->spmv_policy==1) return 0;
    }
    if(s->spmv_policy==3 && lis_opencl_spmv_vector_init(s,n)) {
        lanes=s->spmv_vector_lanes;local=s->spmv_vector_local;
        if((size_t)n<=(SIZE_MAX-(local-1))/lanes) vector=1;
    }
    kernel=vector?s->spmv_vector:group?s->spmv_group:s->kernel;
    if (s->cl.clSetKernelArg(kernel, 0, sizeof(rows), &rows) != CL_SUCCESS)
        return 0;
    for (i = 0; i < 3; ++i)
        if (s->cl.clSetKernelArg(kernel, (cl_uint)i + 1,
                                 sizeof(cl_mem), &s->buffers[i]) != CL_SUCCESS)
            return 0;
    if (s->cl.clSetKernelArg(kernel, 4, sizeof(x), &x) != CL_SUCCESS ||
        s->cl.clSetKernelArg(kernel, 5, sizeof(y), &y) != CL_SUCCESS)
        return 0;
    global=(size_t)n*(group?local:1);
    if(vector) {
        cl_int width=(cl_int)lanes;
        global=(((size_t)n*lanes+local-1)/local)*local;
        if(s->cl.clSetKernelArg(kernel,6,sizeof(width),&width)!=CL_SUCCESS ||
           s->cl.clSetKernelArg(kernel,7,local*sizeof(cl_double),NULL)!=CL_SUCCESS) return 0;
    } else if(group && s->cl.clSetKernelArg(kernel,6,local*sizeof(cl_double),NULL)!=CL_SUCCESS)
        return 0;
    if(s->cl.clEnqueueNDRangeKernel(s->queue,kernel,1,NULL,&global,
                      (group || vector)?&local:NULL,0,NULL,completion)!=CL_SUCCESS) return 0;
    if(vector) ++s->spmv_vector_calls;
    else if(group) ++s->spmv_group_calls;
    else ++s->spmv_scalar_calls;
    return 1;
}

static inline int lis_opencl_spmv_device(lis_opencl_state *s,int n,cl_mem x,cl_mem y)
{ return lis_opencl_spmv_device_event(s,n,x,y,NULL); }

/* Requires valid unsplit local CSR (zero-based indices, n rows, np columns).
 * The host int and double representations must match OpenCL int/double.
 * An OpenCL failure disables this state until destroyed, leaving y intact.
 */
static int lis_opencl_csr_spmv_local(lis_opencl_state *s, int n, int np, int nnz,
                                     const int *ptr, const int *idx,
                                     const double *val, const double *x,
                                     double *y)
{
    size_t sizes[5];
    int i,ptr_same,idx_same;
    cl_event event=NULL;
    cl_int status,release_status;
    if (s->disabled || n <= 0 || np < n || nnz <= 0 ||
        !ptr || !idx || !val || !x || !y ||
        sizeof(int) != sizeof(cl_int) || sizeof(double) != sizeof(cl_double))
        return 0;
    if ((size_t)n >= (size_t)-1 / sizeof(cl_int) ||
        (size_t)np > (size_t)-1 / sizeof(cl_double) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_int) ||
        (size_t)nnz > (size_t)-1 / sizeof(cl_double))
        return 0;

    sizes[0] = ((size_t)n + 1) * sizeof(cl_int);
    sizes[1] = (size_t)nnz * sizeof(cl_int);
    sizes[2] = (size_t)nnz * sizeof(cl_double);
    sizes[3] = (size_t)np * sizeof(cl_double);
    sizes[4] = (size_t)n * sizeof(cl_double);
    /* Preserve exact comparisons, avoiding duplicate validation scans only
     * when prior validated bytes and all relevant bounds match. */
    ptr_same=s->staged_structure_valid && s->valid[0] && s->sizes[0]==sizes[0] && s->sizes[1]==sizes[1] &&
        memcmp(s->shadow[0],ptr,sizes[0])==0;
    idx_same=s->staged_structure_valid && s->valid[1] && s->sizes[0]==sizes[0] && s->sizes[1]==sizes[1] &&
        s->sizes[3]==sizes[3] && memcmp(s->shadow[1],idx,sizes[1])==0;
    if(!ptr_same) {
        if(ptr[0]!=0 || ptr[n]!=nnz)return 0;
        for(i=0;i<n;++i)if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz)return 0;
    }
    if(!idx_same)
        for(i=0;i<nnz;++i)if(idx[i]<0 || idx[i]>=np)return 0;
    if (!lis_opencl_state_init(s)) goto fail;

    for (i = 0; i < 5; ++i)
        if (!lis_opencl_reserve(s, i, sizes[i])) goto fail;
    if ((!ptr_same && !lis_opencl_upload_matrix(s, 0, ptr)) ||
        (!idx_same && !lis_opencl_upload_matrix(s, 1, idx)) ||
        !lis_opencl_upload_matrix(s, 2, val))
        goto fail;
    s->staged_structure_valid=1;
    if (s->cl.clEnqueueWriteBuffer(s->queue, s->buffers[3], CL_TRUE,
                            0, sizes[3], x, 0, NULL, NULL) != CL_SUCCESS)
        goto fail;
    if (!lis_opencl_spmv_device_event(s,n,s->buffers[3],s->buffers[4],&event) || !event)
        goto fail;
    if (s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizes[4],
                            s->result,1,&event,NULL)!=CL_SUCCESS ||
        s->cl.clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,
                             sizeof(status),&status,NULL)!=CL_SUCCESS ||
        status!=CL_COMPLETE) goto fail;
    release_status=s->cl.clReleaseEvent(event);event=NULL;
    if(release_status!=CL_SUCCESS)goto fail;
    memcpy(y, s->result, sizes[4]);
    return 1;

fail:
    {
        size_t uploads=s->matrix_uploads,scalar=s->spmv_scalar_calls,
            group=s->spmv_group_calls,vector=s->spmv_vector_calls,
            sell=s->sell_calls,builds=s->sell_builds,refresh=s->sell_refreshes,falls=s->sell_fallbacks;
        if(event)s->cl.clReleaseEvent(event);
        s->profile.accepted=0;
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: host-staged CSR failed; using CPU for the remainder of this solve\n");
        lis_opencl_state_destroy(s);
        s->matrix_uploads=uploads;s->spmv_scalar_calls=scalar;
        s->spmv_group_calls=group;s->spmv_vector_calls=vector;s->disabled=1;
        s->sell_calls=sell;s->sell_builds=builds;s->sell_refreshes=refresh;s->sell_fallbacks=falls;
    }
    return 0;
}
static inline int lis_opencl_csr_spmv_cached(lis_opencl_state *s,int n,int nnz,
    const int *ptr,const int *idx,const double *val,const double *x,double *y)
{
    return lis_opencl_csr_spmv_local(s,n,n,nnz,ptr,idx,val,x,y);
}

/* Private block device primitive; caller owns a valid uploaded square CSR
 * and distinct row-major buffers of n*nrhs doubles. A completion event
 * is mandatory for the staged transaction. No scalar fallback here. */
static inline int lis_opencl_spmm4_device(lis_opencl_state *s,int n,int nrhs,
    cl_mem x,cl_mem y,cl_event *event)
{
    cl_kernel k=NULL;cl_int err;size_t global,groups;
    int i,ok=0;
    if(!s || s->disabled || n<=0 || nrhs<2 || nrhs>32 || !x || !y || x==y ||
       !event || *event || !s->queue || (size_t)n>=SIZE_MAX/sizeof(int) ||
       s->sizes[0]!=((size_t)n+1)*sizeof(int))return 0;
    for(i=0;i<3;++i)if(!s->buffers[i] || !s->valid[i] || x==s->buffers[i] || y==s->buffers[i])return 0;
    groups=((size_t)nrhs+3)/4;
    if((size_t)n>SIZE_MAX/groups)return 0;
    global=(size_t)n*groups;
    k=lis_opencl_optional_kernel(s,"lis_csr_spmm4",&err);
    if(!k || err!=CL_SUCCESS)goto done;
    if(s->cl.clSetKernelArg(k,0,sizeof(cl_int),&n)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(cl_int),&nrhs)!=CL_SUCCESS)goto done;
    for(i=0;i<3;++i)if(s->cl.clSetKernelArg(k,(cl_uint)i+2,sizeof(cl_mem),&s->buffers[i])!=CL_SUCCESS)goto done;
    if(s->cl.clSetKernelArg(k,5,sizeof(cl_mem),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,6,sizeof(cl_mem),&y)!=CL_SUCCESS)goto done;
    if(s->cl.clEnqueueNDRangeKernel(s->queue,k,1,NULL,&global,NULL,0,NULL,event)!=CL_SUCCESS || !*event)goto done;
    ok=1;
done:
    if(k && s->cl.clReleaseKernel(k)!=CL_SUCCESS)ok=0;
    return ok;
}

/* Initial public API adapter uses a private temporary state, not the
 * resident solver's buffers. Publish only a complete finite block.
 * The memory estimate covers host and device CSR/block payload, not
 * runtime/driver overhead. */
static inline int lis_opencl_csr_spmm_staged(lis_opencl_state *s,int n,int nnz,int nrhs,
    const int *ptr,const int *idx,const double *val,const double *x,double *y)
{
    size_t sizes[5],count;int i,ok=0;size_t j;
    cl_event event=NULL;cl_int status;
    const uint64_t cap=UINT64_C(256)*1024*1024;
    if(!s || s->disabled || n<=0 || n==INT_MAX || nnz<=0 || nrhs<2 || nrhs>32 ||
       !ptr || !idx || !val || !x || !y || x==y ||
       sizeof(int)!=sizeof(cl_int) || sizeof(double)!=sizeof(cl_double))return 0;
    if(2*((uint64_t)(n+1)*sizeof(int)+(uint64_t)nnz*(sizeof(int)+sizeof(double)))+
       5*(uint64_t)n*nrhs*sizeof(double)>cap)return 0;
    count=(size_t)n*nrhs;
    if(ptr[0]!=0 || ptr[n]!=nnz)return 0;
    for(i=0;i<n;++i)if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz)return 0;
    for(i=0;i<nnz;++i)if(idx[i]<0 || idx[i]>=n || !isfinite(val[i]))return 0;
    for(j=0;j<count;++j)if(!isfinite(x[j]))return 0;
    sizes[0]=((size_t)n+1)*sizeof(int);sizes[1]=(size_t)nnz*sizeof(int);
    sizes[2]=(size_t)nnz*sizeof(double);sizes[3]=sizes[4]=count*sizeof(double);
    if(!lis_opencl_state_init(s))goto done;
    s->staged_structure_valid=0;
    for(i=0;i<5;++i)if(!lis_opencl_reserve(s,i,sizes[i]))goto done;
    for(i=0;i<3;++i)if(!lis_opencl_upload_matrix(s,i,i==0?(const void *)ptr:i==1?(const void *)idx:(const void *)val))goto done;
    if(s->cl.clEnqueueWriteBuffer(s->queue,s->buffers[3],CL_TRUE,0,sizes[3],x,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_spmm4_device(s,n,nrhs,s->buffers[3],s->buffers[4],&event))goto done;
    if(s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizes[4],s->result,1,&event,NULL)!=CL_SUCCESS ||
       s->cl.clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,sizeof(status),&status,NULL)!=CL_SUCCESS ||
       status!=CL_COMPLETE)goto done;
    status=s->cl.clReleaseEvent(event);event=NULL;
    if(status!=CL_SUCCESS)goto done;
    for(j=0;j<count;++j)if(!isfinite(s->result[j]))goto done;
    memcpy(y,s->result,sizes[4]);ok=1;
done:
    if(event)s->cl.clReleaseEvent(event);
    if(!ok)s->disabled=1;
    return ok;
}

/* Solve-local traversal only; CSR coefficients, within-row accumulation,
 * output indices and factor-cache keys are unchanged. */
#define LIS_PRECON_ORDER_BYTES (UINT64_C(16)*1024*1024)
#define LIS_PRECON_ORDER_WINDOW 128
typedef struct { int row,key; } lis_precon_order_row;
static inline int lis_precon_order_compare(const void *pa,const void *pb)
{
    const lis_precon_order_row *a=pa,*b=pb;
    if(a->key!=b->key)return a->key>b->key?-1:1;
    return (a->row>b->row)-(a->row<b->row);
}
static inline int lis_precon_order_build(int n,int nnz,const int *p,const int *j,int *order)
{
    lis_precon_order_row local[LIS_PRECON_ORDER_WINDOW];
    int base,count,i,k;
    if(n<=0 || nnz<=0 || !p || !j || !order || p[0]!=0 || p[n]!=nnz)return 0;
    for(i=0;i<n;++i)if(p[i]<0 || p[i]>p[i+1] || p[i+1]>nnz)return 0;
    for(base=0;base<n;base+=count){
        count=n-base<LIS_PRECON_ORDER_WINDOW?n-base:LIS_PRECON_ORDER_WINDOW;
        for(i=0;i<count;++i){
            int row=base+i,len=p[row+1]-p[row];uint64_t sum=0;
            for(k=p[row];k<p[row+1];++k){
                if(j[k]<0 || j[k]>=n)return 0;
                sum+=(uint64_t)j[k];
            }
            local[i]=(lis_precon_order_row){row,len?(int)(sum/(uint64_t)len):row};
        }
        qsort(local,(size_t)count,sizeof(*local),lis_precon_order_compare);
        for(i=0;i<count;++i)order[base+i]=local[i].row;
    }
    return 1;
}
/* Returns 1 with an owned map, 0 for optional budget/allocation rejection,
 * -1 for failed readback or malformed structure. Values are never read. */
static inline int lis_opencl_precon_order_prepare(lis_opencl_state *s,int n,int nnz,
    const int *p,const int *j,cl_mem dp,cl_mem dj,uint64_t room,cl_mem *map)
{
    uint64_t bytes,readbytes=0,limit;
    int *hp=NULL,*hj=NULL,*order=NULL,rc=0;
    cl_int err;
    if(!s->precon_order_enabled || n<=0 || nnz<=0 || !map || *map)return 0;
    if((p==NULL)!=(j==NULL))return -1;
    bytes=(uint64_t)n*sizeof(int);
    if(!p)readbytes=((uint64_t)n+1+(uint64_t)nnz)*sizeof(int);
    limit=room<LIS_PRECON_ORDER_BYTES?room:LIS_PRECON_ORDER_BYTES;
    if(s->precon_order_bytes>limit || 2*bytes+readbytes>limit-s->precon_order_bytes)return 0;
    if(!s->precon_order_checked){
        s->precon_order_checked=1;
        s->precon_order_kernel=lis_opencl_optional_kernel(s,"lis_precon_ordered_spmv",&err);
    }
    if(!s->precon_order_kernel)return 0;
    if(!p){
        if(!dp || !dj)return -1;
        hp=malloc(((size_t)n+1)*sizeof(int));hj=malloc((size_t)nnz*sizeof(int));
        if(!hp || !hj)goto done;
        if(s->cl.clEnqueueReadBuffer(s->queue,dp,CL_TRUE,0,((size_t)n+1)*sizeof(int),hp,0,NULL,NULL)!=CL_SUCCESS ||
           s->cl.clEnqueueReadBuffer(s->queue,dj,CL_TRUE,0,(size_t)nnz*sizeof(int),hj,0,NULL,NULL)!=CL_SUCCESS){rc=-1;goto done;}
        p=hp;j=hj;
    }
    order=malloc((size_t)bytes);if(!order)goto done;
    if(!lis_precon_order_build(n,nnz,p,j,order)){rc=-1;goto done;}
    *map=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,(size_t)bytes,order,&err);
    if(err!=CL_SUCCESS || !*map){
        if(*map)s->cl.clReleaseMemObject(*map);
        *map=NULL;goto done;
    }
    s->precon_order_bytes+=bytes;rc=1;
done:
    free(hp);free(hj);free(order);return rc;
}
static inline int lis_opencl_precon_order_apply(lis_opencl_state *s,int kind,int n,
    cl_mem p,cl_mem j,cl_mem a,cl_mem x,cl_mem y,cl_mem map)
{
    cl_kernel k=s->precon_order_kernel;cl_int rows=n;size_t g=(size_t)n;
    if(!k || n<=0 || !p || !j || !a || !x || !y || x==y || !map)return 0;
    if(s->cl.clSetKernelArg(k,0,sizeof(rows),&rows)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,1,sizeof(p),&p)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,2,sizeof(j),&j)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,3,sizeof(a),&a)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,4,sizeof(x),&x)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,5,sizeof(y),&y)!=CL_SUCCESS ||
       s->cl.clSetKernelArg(k,6,sizeof(map),&map)!=CL_SUCCESS ||
       lis_opencl_optional_enqueue(s,k,&g,NULL)!=CL_SUCCESS)return 0;
    if(!(s->precon_order_seen&kind) && lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: preconditioner column order applied=%s\n",
            kind==1?"ISAI":kind==2?"FSAI":"MFAMG");
    s->precon_order_seen|=kind;return 1;
}
