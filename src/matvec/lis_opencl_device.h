/* Runtime capabilities, host layout and device selection.
 * Private implementation fragment; included only by lis_matvec_opencl.h.
 */
/* Language versions are not inferred from the runtime's version string.
 * OpenCL 3.x reports a list; 1.2/2.x use the legacy compiler version query.
 * The patch revision of the specification is not a -cl-std argument.
 */
#include "lis_opencl_sell.h"
#define LIS_CL_C12 1u
#define LIS_CL_C20 2u
#define LIS_CL_C30 4u
#define LIS_CL_C31 8u

typedef struct {
    cl_device_id device;
    int api_version;
    int c_version;
} lis_opencl_device;

/* Reported global-memory cache is not necessarily the last-level cache.
 * Auto is an explicit experimental budget request, not a speed estimate.
 * Use half the reported size, capped at 64 MiB, only for a GPU with
 * internally plausible cache properties. No vendor/model assumptions. */
static inline uint64_t lis_opencl_sell_budget(const lis_cl_api *cl,cl_device_id device,
    const char *request,int verbose)
{
    uint64_t kib=0,budget=0;
    cl_ulong bytes=0;
    cl_uint line=0;
    cl_device_type type=0;
    cl_device_mem_cache_type cache=CL_NONE;
    if(!request || !*request)return 0;
    if(!strcmp(request,"auto")){
        if(cl && cl->clGetDeviceInfo && device &&
           cl->clGetDeviceInfo(device,CL_DEVICE_TYPE,sizeof(type),&type,NULL)==CL_SUCCESS &&
           (type&CL_DEVICE_TYPE_GPU) &&
           cl->clGetDeviceInfo(device,CL_DEVICE_GLOBAL_MEM_CACHE_TYPE,sizeof(cache),&cache,NULL)==CL_SUCCESS &&
           (cache==CL_READ_ONLY_CACHE || cache==CL_READ_WRITE_CACHE) &&
           cl->clGetDeviceInfo(device,CL_DEVICE_GLOBAL_MEM_CACHE_SIZE,sizeof(bytes),&bytes,NULL)==CL_SUCCESS &&
           cl->clGetDeviceInfo(device,CL_DEVICE_GLOBAL_MEM_CACHELINE_SIZE,sizeof(line),&line,NULL)==CL_SUCCESS &&
           line && !(line&(line-1)) && bytes>=UINT64_C(128)*1024 && bytes>=line){
            budget=(uint64_t)bytes/2;
            if(budget>UINT64_C(64)*1024*1024)budget=UINT64_C(64)*1024*1024;
        }
        if(verbose)fprintf(stderr,"LIS OpenCL: SELL cache hint reported_bytes=%llu line_bytes=%u budget_bytes=%llu\n",
            (unsigned long long)bytes,(unsigned)line,(unsigned long long)budget);
        return budget;
    }
    for(;*request;++request){
        if(*request<'0' || *request>'9')return 0;
        kib=10*kib+(unsigned)(*request-'0');
        if(kib>262144)return 0;
    }
    return kib*1024;
}

/* In-order dispatches with explicit event dependencies. A failed
 * enqueue or completion rejects the entire operation, not a CSR retry.
 * Tiled mode intentionally synchronizes once per product to establish
 * successful completion even for callers without an output event. */
static inline int lis_opencl_sell_launch_tiles(const lis_cl_api *cl,cl_command_queue queue,
    cl_kernel kernel,const size_t *first,const size_t *rows,int count,cl_event *completion)
{
    cl_event prev=NULL,next=NULL;
    cl_int err,status;
    int i,ok=1;
    if(!cl || !queue || !kernel || !first || !rows || count<2 || count>64 ||
       (completion && *completion))return 0;
    for(i=0;i<count;++i){
        err=cl->clEnqueueNDRangeKernel(queue,kernel,1,&first[i],&rows[i],NULL,
            prev?1:0,prev?&prev:NULL,&next);
        if(prev && cl->clReleaseEvent(prev)!=CL_SUCCESS)ok=0;
        prev=next;next=NULL;
        if(err!=CL_SUCCESS || !prev || !ok){ok=0;break;}
    }
    if(ok){
        err=cl->clWaitForEvents?cl->clWaitForEvents(1,&prev):cl->clFinish(queue);
        if(err!=CL_SUCCESS ||
           cl->clGetEventInfo(prev,CL_EVENT_COMMAND_EXECUTION_STATUS,sizeof(status),&status,NULL)!=CL_SUCCESS ||
           status!=CL_COMPLETE)ok=0;
    }
    if(ok && completion){*completion=prev;return 1;}
    if(prev && cl->clReleaseEvent(prev)!=CL_SUCCESS)ok=0;
    return ok;
}

/* Shared bounded tile tuner. Only explicit SELL invokes this routine.
 * Its kernel arguments already point to distinct device x and private y.
 * Compare full outputs against the same monolithic SELL operator.
 * No persistent decision, no extra device allocations. */
#define LIS_SELL_TILE_TUNE_BYTES (UINT64_C(8)*1024*1024)
static inline double lis_sell_tile_now(void)
{
    struct timespec t;
    if(timespec_get(&t,TIME_UTC)!=TIME_UTC)return -1.;
    return (double)t.tv_sec+1e-9*(double)t.tv_nsec;
}
static inline double lis_sell_tile_median(double a,double b,double c)
{
    if(a>b){double t=a;a=b;b=t;}
    if(b>c){double t=b;b=c;c=t;}
    return a>b?a:b;
}
static inline int lis_sell_tile_profitable(double baseline,double candidate,double cost)
{
    return isfinite(baseline) && isfinite(candidate) && isfinite(cost) &&
        baseline>0. && candidate>0. && cost>=0. &&
        candidate<.9*baseline && (baseline-candidate)*64.>cost;
}
static inline int lis_sell_tile_equal(const void *ref,const void *got,int n,size_t width)
{
    int i;
    for(i=0;i<n;++i){
        double a=width==sizeof(float)?((const float *)ref)[i]:((const double *)ref)[i];
        double b=width==sizeof(float)?((const float *)got)[i]:((const double *)got)[i];
        if(!isfinite(a) || !isfinite(b) || a!=b)return 0;
    }
    return 1;
}
static inline int lis_sell_tile_measure(const lis_cl_api *cl,cl_command_queue q,cl_kernel k,
    size_t global,size_t local,const lis_sell_tiles *plan,double *seconds)
{
    cl_event event=NULL;cl_int err,status;int ok;
    double start=lis_sell_tile_now(),end;
    if(plan && plan->count>1)
        ok=lis_opencl_sell_launch_tiles(cl,q,k,plan->first,plan->rows,plan->count,&event);
    else{
        err=cl->clEnqueueNDRangeKernel(q,k,1,NULL,&global,local?&local:NULL,0,NULL,&event);
        ok=err==CL_SUCCESS && event;
        if(ok)ok=(cl->clWaitForEvents?cl->clWaitForEvents(1,&event):cl->clFinish(q))==CL_SUCCESS &&
            cl->clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,sizeof(status),&status,NULL)==CL_SUCCESS &&
            status==CL_COMPLETE;
    }
    if(event && cl->clReleaseEvent(event)!=CL_SUCCESS)ok=0;
    end=lis_sell_tile_now();*seconds=end-start;
    if(!ok)return -1;
    return start>=0 && isfinite(*seconds) && *seconds>0.?1:0;
}
static inline int lis_sell_tile_tune(const lis_cl_api *cl,cl_command_queue q,cl_kernel k,
    cl_mem offsets,cl_mem y,int n,int c,int slots,size_t width,size_t global,size_t local,
    uint64_t hint,lis_sell_tiles *selected,uint64_t *chosen,int verbose)
{
    int *p=NULL,i,j,r,ok=1,probes=0;
    void *ref=NULL,*got=NULL;
    size_t bytes,offsetbytes;
    uint64_t budgets[3];
    double best=0.,start,end,base[3],trial[3],warm,save=0.;
    lis_sell_tiles candidate={0};
    selected->count=0;selected->checked=1;*chosen=0;
    if(n<=0 || !hint || (c!=16 && c!=32 && c!=64) || (width!=4 && width!=8) ||
       (uint64_t)n*width*2>LIS_SELL_TILE_TUNE_BYTES)return 1;
    bytes=(size_t)n*width;offsetbytes=((size_t)(1+(n-1)/c)+1)*sizeof(int);
    if(offsetbytes>LIS_SELL_OFFSET_READ_MAX)return 1;
    p=malloc(offsetbytes);ref=malloc(bytes);got=malloc(bytes);
    if(!p || !ref || !got)goto done;
    start=lis_sell_tile_now();
    if(cl->clFinish(q)!=CL_SUCCESS ||
       cl->clEnqueueReadBuffer(q,offsets,CL_TRUE,0,offsetbytes,p,0,NULL,NULL)!=CL_SUCCESS){ok=0;goto done;}
    budgets[0]=hint/2;budgets[1]=hint;
    budgets[2]=hint<=UINT64_C(128)*1024*1024?hint*2:UINT64_C(256)*1024*1024;
    for(i=0;i<3;++i){
        double bm,tm;
        if((i && budgets[i]==budgets[i-1]) ||
           lis_sell_tiles_plan(&candidate,n,c,slots,p,width,budgets[i])<2)continue;
        /* Warm baseline and candidate, checking the complete results. */
        r=lis_sell_tile_measure(cl,q,k,global,local,NULL,&warm);
        if(r<0){ok=0;goto done;}if(!r)goto no_evidence;
        if(cl->clEnqueueReadBuffer(q,y,CL_TRUE,0,bytes,ref,0,NULL,NULL)!=CL_SUCCESS){ok=0;goto done;}
        r=lis_sell_tile_measure(cl,q,k,global,local,&candidate,&warm);
        if(r<0){ok=0;goto done;}if(!r)goto no_evidence;
        if(cl->clEnqueueReadBuffer(q,y,CL_TRUE,0,bytes,got,0,NULL,NULL)!=CL_SUCCESS){ok=0;goto done;}
        ++probes;
        if(!lis_sell_tile_equal(ref,got,n,width))continue;
        for(j=0;j<3;++j){
            int reverse=(i+j)%2;
            r=lis_sell_tile_measure(cl,q,k,global,local,reverse?&candidate:NULL,reverse?&trial[j]:&base[j]);
            if(r<0){ok=0;goto done;}if(!r)goto no_evidence;
            r=lis_sell_tile_measure(cl,q,k,global,local,reverse?NULL:&candidate,reverse?&base[j]:&trial[j]);
            if(r<0){ok=0;goto done;}if(!r)goto no_evidence;
        }
        bm=lis_sell_tile_median(base[0],base[1],base[2]);
        tm=lis_sell_tile_median(trial[0],trial[1],trial[2]);
        if(lis_sell_tile_profitable(bm,tm,0.) && (!*chosen || tm<best)){
            *selected=candidate;*chosen=budgets[i];best=tm;save=bm-tm;
        }
    }
    end=lis_sell_tile_now();
    /* The observed saving must repay all probe time within 64 calls.
     * This is a conservative heuristic, not a performance guarantee. */
    if(start<0 || !isfinite(end-start) || end<start || (*chosen && save*64.<=end-start))goto no_evidence;
    goto done;
no_evidence:
    selected->count=0;selected->checked=1;*chosen=0;
done:
    if(!ok){selected->count=0;*chosen=0;}
    if(verbose)fprintf(stderr,"LIS OpenCL: SELL tile tune probes=%d selected_bytes=%llu tiles=%d status=%s\n",
        probes,(unsigned long long)*chosen,selected->count,ok?"complete":"failed");
    free(p);free(ref);free(got);return ok;
}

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

static unsigned lis_opencl_language_bit(unsigned major, unsigned minor)
{
    if (major == 3 && minor == 1) return LIS_CL_C31;
    if (major == 3 && minor == 0) return LIS_CL_C30;
    if (major == 2 && minor == 0) return LIS_CL_C20;
    if (major == 1 && minor == 2) return LIS_CL_C12;
    return 0;
}

static int lis_opencl_choose_language(unsigned mask, int minimum)
{
    if ((mask & LIS_CL_C31) && minimum <= 310) return 310;
    if ((mask & LIS_CL_C30) && minimum <= 300) return 300;
    if ((mask & LIS_CL_C20) && minimum <= 200) return 200;
    if ((mask & LIS_CL_C12) && minimum <= 120) return 120;
    return 0;
}

static int lis_opencl_minimum(void)
{
    const char *v = getenv("LIS_OPENCL_MIN_VERSION");
    if (!v || !strcmp(v, "auto") || !strcmp(v, "1.2")) return 120;
    if (!strcmp(v, "2.0")) return 200;
    if (!strcmp(v, "3.0")) return 300;
    if (!strcmp(v, "3.1")) return 310;
    return 0; /* Invalid policy must not silently enable a legacy device. */
}

static int lis_opencl_verbose(void)
{
    const char *v = getenv("LIS_OPENCL_VERBOSE");
    return v && !strcmp(v, "1");
}

/* Generic host-staged SpMV is not the resident solver. Keep the costly
 * path explicitly opt-in, and never create a one-shot production context
 * outside a solve. The software-device CI build retains its old probe. */
static inline int lis_opencl_generic_allowed(int scoped,int cpu_only,
    const char *policy,int multi,int software_test)
{
    if(cpu_only) return 0;
    if(software_test) return 1;
    return scoped && (multi || (policy && !strcmp(policy,"1")));
}

/* Capability first, then reported compute units only as a tie-breaker.
 * CU counts are not comparable performance measurements across vendors. */
static inline int lis_opencl_device_better(int language,int api,cl_uint cu,
    int old_language,int old_api,cl_uint old_cu)
{
    return language>old_language || (language==old_language &&
        (api>old_api || (api==old_api && cu>old_cu)));
}

static const char *lis_opencl_build_option(int version)
{
    switch (version) {
    case 310: return "-cl-std=CL3.1";
    case 300: return "-cl-std=CL3.0";
    case 200: return "-cl-std=CL2.0";
    case 120: return "-cl-std=CL1.2";
    default: return NULL;
    }
}

static int lis_opencl_version_string(const lis_cl_api *cl, cl_device_id device, cl_device_info key)
{
    size_t bytes = 0;
    char *value;
    unsigned major, minor;
    int result = 0;
    if (cl->clGetDeviceInfo(device, key, 0, NULL, &bytes) != CL_SUCCESS || !bytes)
        return 0;
    value = malloc(bytes);
    if (!value) return 0;
    if (cl->clGetDeviceInfo(device, key, bytes, value, NULL) == CL_SUCCESS &&
        value[bytes-1] == '\0' &&
        sscanf(value, key == CL_DEVICE_VERSION ? "OpenCL %u.%u" :
               "OpenCL C %u.%u", &major, &minor) == 2 &&
        major <= 99 && minor <= 9)
        result = (int)(100 * major + 10 * minor);
    free(value);
    return result;
}

static int lis_opencl_api_version(const lis_cl_api *cl, cl_device_id device)
{
    cl_version version = 0;
    int text = lis_opencl_version_string(cl, device, CL_DEVICE_VERSION);
    /* The numeric query was introduced in 3.0 (or extended versioning).
     * Legacy runtimes may return success with an unrelated integer.
     * Prefer their required version string; never promote an inconsistent
     * numeric report above the version advertised in that string. */
    if (text > 0 && text < 300) return text;
    if (cl->clGetDeviceInfo(device, CL_DEVICE_NUMERIC_VERSION, sizeof(version),
                        &version, NULL) == CL_SUCCESS) {
        unsigned major=CL_VERSION_MAJOR(version), minor=CL_VERSION_MINOR(version);
        if (major>=3 && major<=99 && minor<=9) {
            int numeric=(int)(100*major+10*minor);
            if (!text || numeric==text) return numeric;
        }
    }
    return text;
}

static unsigned lis_opencl_languages(const lis_cl_api *cl, cl_device_id device, int api)
{
    unsigned mask = 0;
    size_t bytes = 0, i;
    cl_name_version *versions;
    int legacy;
    if (api >= 300) {
        if (cl->clGetDeviceInfo(device, CL_DEVICE_OPENCL_C_ALL_VERSIONS,
                            0, NULL, &bytes) != CL_SUCCESS || !bytes ||
            bytes % sizeof(*versions) != 0)
            return 0;
        versions = malloc(bytes);
        if (!versions) return 0;
        if (cl->clGetDeviceInfo(device, CL_DEVICE_OPENCL_C_ALL_VERSIONS,
                            bytes, versions, NULL) == CL_SUCCESS) {
            for (i = 0; i < bytes / sizeof(*versions); ++i) {
                if (strncmp(versions[i].name, "OpenCL C",
                            sizeof(versions[i].name)) == 0)
                    mask |= lis_opencl_language_bit(
                        CL_VERSION_MAJOR(versions[i].version),
                        CL_VERSION_MINOR(versions[i].version));
            }
        }
        free(versions);
        return mask;
    }
    legacy = lis_opencl_version_string(cl, device, CL_DEVICE_OPENCL_C_VERSION);
    if (legacy >= 120) mask |= LIS_CL_C12;
    if (legacy >= 200) mask |= LIS_CL_C20;
    return mask;
}

/* Explicit ordinal among compatible devices in ICD enumeration order.
 * No MPI calls or collectives: ranks can set this independently. */
static int lis_opencl_device_ordinal(long *ordinal)
{
    const char *v=getenv("LIS_OPENCL_DEVICE");
    char *end;
    *ordinal=-1;
    if(!v || !strcmp(v,"auto")) return 1;
    if(!strcmp(v,"local-rank")) {
        v=getenv("OMPI_COMM_WORLD_LOCAL_RANK");
        if(!v) v=getenv("MPI_LOCALRANKID");
        if(!v) v=getenv("SLURM_LOCALID");
    }
    if(!v || *v<'0' || *v>'9') return 0;
    errno=0;
    *ordinal=strtol(v,&end,10);
    return !errno && !*end && *ordinal>=0;
}

/* Buffer uploads copy native scalar/index bytes. Reject unsupported host
 * layouts and devices of opposite endianness instead of silently
 * interpreting CSR indices or packed factors incorrectly. */
static inline int lis_opencl_host_layout(cl_bool *little)
{
    uint32_t marker=UINT32_C(0x01020304);
    uint64_t bits=0;
    double one=1.0;
    unsigned char bytes[4];
    if(CHAR_BIT!=8 || sizeof(int)!=sizeof(cl_int) || sizeof(int)!=4 ||
       sizeof(double)!=sizeof(cl_double) || sizeof(double)!=8 ||
       FLT_RADIX!=2 || DBL_MANT_DIG!=53 || DBL_MAX_EXP!=1024) return 0;
    memcpy(bytes,&marker,sizeof(bytes));
    memcpy(&bits,&one,sizeof(bits));
    if(bits!=UINT64_C(0x3ff0000000000000)) return 0;
    if(bytes[0]==4 && bytes[1]==3 && bytes[2]==2 && bytes[3]==1)
        *little=CL_TRUE;
    else if(bytes[0]==1 && bytes[1]==2 && bytes[2]==3 && bytes[3]==4)
        *little=CL_FALSE;
    else return 0;
    return 1;
}

/* Check allocation sizes before multiplying, without assuming the width of
 * size_t relative to cl_uint. Leave the output unchanged on overflow. */
static inline int lis_opencl_size_mul(uintmax_t count,size_t item_bytes,size_t *bytes)
{
    if(!bytes || (item_bytes && count>SIZE_MAX/item_bytes)) return 0;
    *bytes=item_bytes?(size_t)count*item_bytes:0;
    return 1;
}

/* The public LIS host remains FP64. FP32 offload additionally requires a
 * native IEEE binary32 layout and never queries FP64 device capability. */
static inline int lis_opencl_host_layout_fp32(cl_bool *little)
{
    float one=1.0f;
    uint32_t bits=0;
    if(!lis_opencl_host_layout(little) || sizeof(float)!=sizeof(cl_float) ||
       sizeof(float)!=4 || FLT_MANT_DIG!=24 || FLT_MAX_EXP!=128) return 0;
    memcpy(&bits,&one,sizeof(bits));
    return bits==UINT32_C(0x3f800000);
}

static lis_opencl_device lis_opencl_select_gpu_precision(const lis_cl_api *cl,long requested,int fp32)
{
    cl_uint np = 0, nd = 0, i, j, selected_cu=0;
    size_t bytes;
    cl_platform_id *platforms = NULL;
    cl_device_id *devices = NULL;
    lis_opencl_device selected = {0};
    /* CI-only build flag: use a CPU OpenCL device to exercise actual kernels
     * on hosted runners. Production builds always select a GPU. */
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
    const cl_device_type device_type = CL_DEVICE_TYPE_CPU;
#else
    const cl_device_type device_type = CL_DEVICE_TYPE_GPU;
#endif
    cl_device_fp_config fp_config;
    cl_bool available, compiler, host_little, device_little;
    int minimum = lis_opencl_minimum(), api, language;
    long ordinal, seen=0;
    if (!cl->handle || !(fp32?lis_opencl_host_layout_fp32(&host_little):lis_opencl_host_layout(&host_little))) return selected;
    ordinal=requested;
    if (requested==-2 && !lis_opencl_device_ordinal(&ordinal)) {
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid device selection\n");
        return selected;
    }
    if (!minimum) {
        if (lis_opencl_verbose())
            fprintf(stderr, "LIS OpenCL: invalid LIS_OPENCL_MIN_VERSION\n");
        return selected;
    }
    if (cl->clGetPlatformIDs(0, NULL, &np) != CL_SUCCESS || !np)
        return selected;
    if (!lis_opencl_size_mul(np,sizeof(*platforms),&bytes))
        return selected;
    platforms = malloc(bytes);
    if (!platforms)
        return selected;
    if (cl->clGetPlatformIDs(np, platforms, NULL) != CL_SUCCESS)
        goto done;

    for (i = 0; i < np; ++i) {
        if (cl->clGetDeviceIDs(platforms[i], device_type, 0,
                           NULL, &nd) != CL_SUCCESS || !nd)
            continue;
        if (!lis_opencl_size_mul(nd,sizeof(*devices),&bytes))
            continue;
        devices = malloc(bytes);
        if (!devices)
            break;
        if (cl->clGetDeviceIDs(platforms[i], device_type,
                           nd, devices, NULL) == CL_SUCCESS) {
            for (j = 0; j < nd; ++j) {
                if (cl->clGetDeviceInfo(devices[j], CL_DEVICE_AVAILABLE,
                                    sizeof(available), &available, NULL) != CL_SUCCESS ||
                    !available ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_COMPILER_AVAILABLE,
                                    sizeof(compiler), &compiler, NULL) != CL_SUCCESS ||
                    !compiler ||
                    cl->clGetDeviceInfo(devices[j], fp32?CL_DEVICE_SINGLE_FP_CONFIG:CL_DEVICE_DOUBLE_FP_CONFIG,
                                    sizeof(fp_config), &fp_config, NULL) != CL_SUCCESS || !fp_config ||
                    cl->clGetDeviceInfo(devices[j], CL_DEVICE_ENDIAN_LITTLE,
                                    sizeof(device_little), &device_little, NULL) != CL_SUCCESS ||
                    device_little!=host_little)
                    continue;
                api = lis_opencl_api_version(cl, devices[j]);
                if (api < minimum) continue;
                language = lis_opencl_choose_language(
                    lis_opencl_languages(cl, devices[j], api), minimum);
                if (!language) continue;
                if (ordinal>=0) {
                    if (seen==ordinal) {
                        selected.device=devices[j];
                        selected.api_version=api;
                        selected.c_version=language;
                        free(devices);
                        devices=NULL;
                        goto done;
                    }
                    if(seen<LONG_MAX) ++seen;
                    continue;
                }
                {
                    cl_uint cu=0;
                    if(cl->clGetDeviceInfo(devices[j],CL_DEVICE_MAX_COMPUTE_UNITS,
                        sizeof(cu),&cu,NULL)!=CL_SUCCESS) cu=0;
                    if(lis_opencl_device_better(language,api,cu,
                        selected.c_version,selected.api_version,selected_cu)) {
                        selected.device=devices[j];
                        selected.api_version=api;
                        selected.c_version=language;
                        selected_cu=cu;
                    }
                }
            }
        }
        free(devices);
        devices = NULL;
    }
done:
    free(platforms);
    return selected;
}

static lis_opencl_device lis_opencl_select_gpu_ordinal(const lis_cl_api *cl,long requested)
{
    return lis_opencl_select_gpu_precision(cl,requested,0);
}

static lis_opencl_device lis_opencl_select_gpu(const lis_cl_api *cl)
{
    return lis_opencl_select_gpu_ordinal(cl,-2);
}

/* Capability-only auto policy; no speed or conditioning prediction.
 * The explicitly selected multi-device path requires typed FP32 slices.
 * Ordinals are interpreted in the selected precision's compatible list. */
static inline int lis_opencl_auto_precision(const lis_cl_api *cl,int multi)
{
    if(!multi && lis_opencl_select_gpu(cl).device)return 0;
    if(lis_opencl_select_gpu_precision(cl,-2,1).device)return 2;
    return -1;
}

/* Opt-in serial performance profile. Explicit switches always override
 * its defaults; MPI retains the existing collective opt-in contract. */
static inline int lis_opencl_performance_auto(void)
{
#ifndef USE_MPI
    const char *v=getenv("LIS_OPENCL");
    return v && !strcmp(v,"auto");
#else
    return 0;
#endif
}
static inline int lis_opencl_policy_on(const char *name,int auto_default)
{
    const char *v=getenv(name);
    return v?!strcmp(v,"1"):(auto_default && lis_opencl_performance_auto());
}
static inline int lis_opencl_auto_matrix(int n,int nnz)
{return n>=8192 && nnz>=65536;}
static inline int lis_opencl_proxy_gpu(double cpu,double gpu)
{return isfinite(cpu) && isfinite(gpu) && cpu>0 && gpu>0 && gpu<0.8*cpu;}
static inline double lis_opencl_proxy_median(double a,double b,double c)
{
    double q;
    if(a>b){q=a;a=b;b=q;}if(b>c){q=b;b=c;c=q;}if(a>b)b=a;return b;
}
#include <time.h>
static inline double lis_opencl_proxy_now(void)
{
#ifdef _WIN32
    LARGE_INTEGER count,freq;
    if(!QueryPerformanceFrequency(&freq) || freq.QuadPart<=0 || !QueryPerformanceCounter(&count))return -1;
    return (double)count.QuadPart/(double)freq.QuadPart;
#else
    struct timespec ts;
#ifdef CLOCK_MONOTONIC
    if(clock_gettime(CLOCK_MONOTONIC,&ts)!=0)return -1;
#else
    if(timespec_get(&ts,TIME_UTC)!=TIME_UTC)return -1;
#endif
    return (double)ts.tv_sec+1e-9*(double)ts.tv_nsec;
#endif
}
/* Native FP64 identity/Jacobi + SpMV + stable norm proxy. The temporary
 * vectors never alias LIS state. OpenMP uses the current host team. */
static inline double lis_opencl_cpu_proxy(int n,int nnz,const int *ptr,const int *idx,
    const double *val,const double *r,const double *diag,double scale)
{
    double *z=NULL,*ax=NULL,*input=NULL,times[3],result=-1;size_t bytes;int i,j,rep;
    if(n<=0 || nnz<=0 || !ptr || !idx || !val || !r || !isfinite(scale) || scale<=0 ||
       ptr[0]!=0 || ptr[n]!=nnz || !lis_opencl_size_mul(n,sizeof(double),&bytes))return -1;
    for(i=0;i<n;++i)if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz ||
        !isfinite(r[i]) || (diag && !isfinite(diag[i])))return -1;
    for(j=0;j<nnz;++j)if(idx[j]<0 || idx[j]>=n || !isfinite(val[j]))return -1;
    z=malloc(bytes);ax=malloc(bytes);input=malloc(bytes);if(!z || !ax || !input)goto done;
    for(i=0;i<n;++i){input[i]=r[i]/scale;if(!isfinite(input[i]))goto done;}
    for(rep=-1;rep<3;++rep){
        double start=lis_opencl_proxy_now(),end,s=0,ssq=0;
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for(i=0;i<n;++i)z[i]=input[i]*(diag?diag[i]:1);
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for(i=0;i<n;++i){
            int k;double a=0;
            for(k=ptr[i];k<ptr[i+1];++k)a+=val[k]*z[idx[k]];
            ax[i]=a;
        }
        for(i=0;i<n;++i){
            double v=fabs(ax[i]),q;
            if(!isfinite(v))goto done;
            if(v>s){q=s/v;ssq=1+ssq*q*q;s=v;}
            else if(v>0){q=v/s;ssq+=q*q;}
        }
        if(!isfinite(s*sqrt(ssq)))goto done;
        end=lis_opencl_proxy_now();
        if(start<0 || end<=start)goto done;
        if(rep>=0)times[rep]=end-start;
    }
    result=lis_opencl_proxy_median(times[0],times[1],times[2]);
done:
    free(z);free(ax);free(input);return result;
}

/* Shared real FP32/FP64 nonzero-weighted partition policy. */
/* Parse positive bounded integer weights (not device IDs). */
static inline int lis_opencl_partition_weights(const char *text,int count,unsigned *weights)
{
    int i;char *end;unsigned long v;
    if(!text || !weights || count<2 || count>16)return 0;
    for(i=0;i<count;++i){
        if(*text<'0' || *text>'9')return 0;
        errno=0;v=strtoul(text,&end,10);
        if(errno || v<1 || v>1000000ul || (i+1<count?*end!=',':*end!=0))return 0;
        weights[i]=(unsigned)v;
        text=end+(i+1<count);
    }
    return 1;
}
/* Split by cumulative nonzeros, retaining at least one row per device.
 * Tie chooses the lower row boundary. Never split a CSR row. */
static inline int lis_opencl_partition_nnz(int n,int nnz,const int *ptr,int count,const unsigned *weights,int *bounds)
{
    uint64_t total=0,cum=0;int i,lo,hi,mid,min,max;
    if(n<count || count<2 || count>16 || nnz<=0 || !ptr || !weights || !bounds || ptr[0]!=0 || ptr[n]!=nnz)return 0;
    for(i=0;i<count;++i){if(!weights[i] || weights[i]>1000000u)return 0;total+=weights[i];}
    bounds[0]=0;bounds[count]=n;
    for(i=1;i<count;++i){
        uint64_t target,lower,upper;
        cum+=weights[i-1];target=((uint64_t)nnz*cum+total/2)/total;
        min=bounds[i-1]+1;max=n-(count-i);lo=min;hi=max;
        while(lo<hi){mid=lo+(hi-lo)/2;if((uint64_t)ptr[mid]<target)lo=mid+1;else hi=mid;}
        if(lo>min && (uint64_t)ptr[lo]>=target){
            lower=(uint64_t)ptr[lo-1];upper=(uint64_t)ptr[lo];
            if(lower>=target || target-lower<=upper-target)--lo;
        }
        bounds[i]=lo;
    }
    for(i=0;i<count;++i)if(ptr[bounds[i]]==ptr[bounds[i+1]])return 0;
    return 1;
}
