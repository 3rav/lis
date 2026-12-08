/* FP32 discovery, exact cache, conversion and failure-atomic output. */
#include "../src/matvec/lis_matvec_opencl.h"
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e); rc=1; goto done; } } while(0)

static clGetDeviceInfo_t *real_info;
static unsigned double_queries;
static cl_int CL_API_CALL single_only_info(cl_device_id dev,cl_device_info key,
    size_t size,void *value,size_t *written)
{
    if(key==CL_DEVICE_DOUBLE_FP_CONFIG) {
        cl_device_fp_config none=0;
        ++double_queries;
        if(written) *written=sizeof(none);
        if(value) {
            if(size<sizeof(none)) return CL_INVALID_VALUE;
            memcpy(value,&none,sizeof(none));
        }
        return CL_SUCCESS;
    }
    return real_info(dev,key,size,value,written);
}

int main(int argc,char **argv)
{
    lis_opencl_fp32_state f={0};
    lis_cl_api probe={0};
    lis_opencl_device device;
    int ptr[]={0,2,2,4,5},idx[]={0,2,1,3,3};
    float val[]={2,-1,3,4,-2},x[]={1,2,3,4},y[]={99,99,99,99};
    const double good[]={1.25,-2.5},bad[]={1,DBL_MAX},tiny[]={1,DBL_MIN};
    float out[]={99,99};
    int i,rc=0,required=argc==2 && !strcmp(argv[1],"--require-device");
    int unavailable=argc==2 && !strcmp(argv[1],"--require-unavailable");
    CHECK(argc==1 || required || unavailable);
    CHECK(lis_opencl_fp32_convert(good,out,2) && out[0]==1.25f && out[1]==-2.5f);
    CHECK(!lis_opencl_fp32_convert(bad,out,2) && out[0]==1.25f && out[1]==-2.5f);
    CHECK(!lis_opencl_fp32_convert(tiny,out,2) && out[0]==1.25f && out[1]==-2.5f);
    if(!lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y)) {
        CHECK(!required && f.inner.disabled && !f.inner.cl.handle);
        for(i=0;i<4;++i) CHECK(y[i]==99);
        puts("PASS: missing FP32 runtime/device preserves output");
        goto done;
    }
    CHECK(!unavailable);
    CHECK(f.inner.fp32==1 && f.inner.sizes[2]==5*sizeof(float));
    CHECK(f.inner.sizes[3]==4*sizeof(float) && f.inner.sizes[4]==4*sizeof(float));
    CHECK(y[0]==-1 && y[1]==0 && y[2]==22 && y[3]==-8 && f.inner.matrix_uploads==3);
    x[0]=3; CHECK(lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==3 && f.inner.matrix_uploads==3);
    val[0]=4; CHECK(lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==9 && f.inner.matrix_uploads==4);
    idx[1]=1; CHECK(lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==10 && f.inner.matrix_uploads==5);
    ptr[1]=1; CHECK(lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-2 && f.inner.matrix_uploads==6);
    idx[0]=4; CHECK(!lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-2 && f.inner.matrix_uploads==6);
    idx[0]=0;
    /* FP64 entry point must not reuse an FP32 context. */
    CHECK(!lis_opencl_state_init(&f.inner));
    CHECK(lis_cl_load(&probe));
    real_info=probe.clGetDeviceInfo;
    probe.clGetDeviceInfo=single_only_info;
    double_queries=0;
    device=lis_opencl_select_gpu_precision(&probe,-2,1);
    CHECK(device.device && double_queries==0);
    CHECK(!lis_opencl_select_gpu(&probe).device && double_queries>0);
    probe.clGetDeviceInfo=real_info;
    puts("PASS: FP32 selects a device even when FP64 is reported unavailable (injected query)");
    /* Output overflow must reject the entire result, not publish partial rows. */
    val[0]=FLT_MAX; x[0]=2;
    CHECK(!lis_opencl_fp32_spmv_cached(&f,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-2 && y[2]==22 && y[3]==-8 && f.inner.disabled);
    puts("PASS: actual FP32 scalar kernels, 4-byte buffers, mutations, overflow rejection");
done:
    lis_cl_unload(&probe);
    lis_opencl_fp32_destroy(&f);
    return rc;
}
