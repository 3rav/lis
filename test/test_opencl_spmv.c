#include "../src/matvec/lis_matvec_opencl.h"
#include <math.h>
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e); rc=1; goto done; } } while(0)
static cl_int CL_API_CALL failed_event_status(cl_event event,cl_event_info key,
    size_t bytes,void *value,size_t *written)
{
    (void)event;
    if(key!=CL_EVENT_COMMAND_EXECUTION_STATUS || bytes!=sizeof(cl_int) || !value)
        return CL_INVALID_VALUE;
    *(cl_int *)value=-1;
    if(written) *written=sizeof(cl_int);
    return CL_SUCCESS;
}
int main(int argc,char **argv)
{
    lis_opencl_state s={0};
    int ptr[]={0,2,2,4,5},idx[]={0,2,1,3,3};
    double val[]={2,-1,3,4,-2},x[]={1,2,3,4},y[]={99,99,99,99};
    int rc=0,required=argc==2 && !strcmp(argv[1],"--require-device");
    int unavailable=argc==2 && !strcmp(argv[1],"--require-unavailable");
    CHECK(argc==1 || required || unavailable);
    CHECK(!lis_opencl_csr_spmv_cached(&s,0,5,ptr,idx,val,x,y));
    if(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y)) {
        CHECK(!required && s.disabled && !s.cl.handle);
        CHECK(y[0]==99 && y[1]==99 && y[2]==99 && y[3]==99);
        puts("PASS: missing runtime leaves output unchanged"); goto done;
    }
    CHECK(!unavailable);
    CHECK(y[0]==-1 && y[1]==0 && y[2]==22 && y[3]==-8 && s.matrix_uploads==3);
    x[0]=3; CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==3 && s.matrix_uploads==3);
    val[0]=4; CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==9 && s.matrix_uploads==4);
    idx[1]=0; CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==9 && s.matrix_uploads==5);
    ptr[1]=1; CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-3 && s.matrix_uploads==6);
    idx[0]=4; CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    CHECK(y[0]==12 && y[1]==-3 && s.matrix_uploads==6);
    puts("PASS: actual scalar CSR, exact cache reuse, mutations and invalid index rejection");
    idx[0]=0;
#ifdef LIS_OPENCL_IDLE_CACHE
    if(lis_opencl_cache_enabled()) {
        cl_context context=s.context;cl_program program=s.program;
        lis_opencl_state_release(&s,1);
        CHECK(lis_opencl_idle.context==context && lis_opencl_idle.program==program);
        CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
        CHECK(s.context==context && s.program==program && s.matrix_uploads==3);
        CHECK(!lis_opencl_idle.context && y[0]==12 && y[1]==-3);
        puts("PASS: idle context and program reused with fresh matrix buffers");
    }
#endif
    { size_t uploads=s.matrix_uploads,calls=s.spmv_scalar_calls;
      double before[4];memcpy(before,y,sizeof(y));
      s.cl.clGetEventInfo=failed_event_status;
      CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
      CHECK(!memcmp(before,y,sizeof(y)) && s.disabled && !s.cl.handle);
      CHECK(s.matrix_uploads==uploads && s.spmv_scalar_calls==calls);
      CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
      CHECK(!memcmp(before,y,sizeof(y)));
    }
    puts("PASS: failed kernel event rejects output, preserves counters and disables solve offload");
done:
    lis_opencl_state_destroy(&s);
    lis_opencl_cache_clear();
    return rc;
}
