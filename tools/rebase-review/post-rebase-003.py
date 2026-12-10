#!/usr/bin/env python3
"""Preserve upstream standalone ISAI retry guard and admit only explicit adaptive candidate."""
from pathlib import Path
def edit(path, pairs):
    p=Path(path);s=p.read_text()
    for old,new,count in pairs:
        assert s.count(old)==count,(path,old[:150],s.count(old))
        s=s.replace(old,new)
    p.write_text(s)

edit("src/matvec/lis_opencl_ilu.h",[
    ("""static inline int lis_native_isai_prepare(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
""",
     """/* Standalone setup must never overwrite a ready factor. Only the bounded
 * adaptive pilot and private multi-candidate trial may add a disjoint ISAI
 * candidate to a complete, ordinary FP64 exact triangular schedule. */
static inline int lis_native_isai_prepare_impl(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di,int adaptive)
""",1),
    ("""    if(p->ready || p->isai_enabled || p->isai_kernel || lanes<1 || (lanes&(lanes-1)))return 0;
""",
     """    if(p->isai_enabled || p->isai_kernel || lanes<1 || (lanes&(lanes-1)))return 0;
    for(int k=0;k<2;++k){
        if(p->isai_tmp[k] || p->isai_scale[k])return 0;
        for(int j=0;j<3;++j)if(p->isai_csr[k][j])return 0;
    }
    if(!adaptive && p->ready)return 0;
    if(adaptive && (!p->ready || p->n!=n || !p->diag || !p->level ||
       !p->tri[0].ptr || !p->tri[1].ptr || p->tri[0].mode || p->tri[1].mode ||
       p->work || p->map || p->batch || p->cmd_policy || p->cooperative_enabled ||
       p->tns_enabled || p->tns_kernel || p->parilut_enabled ||
       storage || lanes!=1 || threads!=1 || ls || refresh_enabled || automatic ||
       (cache && strcmp(cache,"0")) || (device_refresh && strcmp(device_refresh,"0"))))return 0;
""",1),
    ("""static inline int lis_opencl_ilu_setup_packed(lis_opencl_state *s,int n,
""",
     """static inline int lis_native_isai_prepare(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
{
    return lis_native_isai_prepare_impl(s,n,lc,li,lv,uc,ui,uv,di,0);
}

static inline int lis_native_isai_prepare_candidate(lis_opencl_state *s,int n,
    const int *lc,int *const *li,double *const *lv,
    const int *uc,int *const *ui,double *const *uv,const double *di)
{
    return lis_native_isai_prepare_impl(s,n,lc,li,lv,uc,ui,uv,di,1);
}

static inline int lis_opencl_ilu_setup_packed(lis_opencl_state *s,int n,
""",1),
])
edit("src/matvec/lis_matvec_csr.c",[
    ("lis_native_isai_prepare(s,n,", "lis_native_isai_prepare_candidate(s,n,",2),
    ("""                "LIS_OPENCL_ISAI_BUILD_THREADS"};
            size_t q;
            for(q=0;q<sizeof(names)/sizeof(names[0]);++q)if(getenv(names[q]))return 0;
""",
     """                "LIS_OPENCL_ISAI_BUILD_THREADS","LIS_OPENCL_ISAI_LS","LIS_OPENCL_ISAI_LS_BUDGET_PCT"};
            size_t q;
            for(q=0;q<sizeof(names)/sizeof(names[0]);++q)if(getenv(names[q]))return 0;
""",1),
])
edit("test/test_opencl_csr.c",[
    ("""    puts("PASS: ISAI partial allocation rollback and retry");
    ok=1;
done:
    lis_opencl_ilu_destroy(s);return ok;
""",
     """    puts("PASS: ISAI partial allocation rollback and retry");
    lis_opencl_ilu_destroy(s);
    /* The upstream standalone guard still rejects a ready exact factor,
     * but an explicitly requested adaptive candidate owns separate buffers. */
    if(lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
       !lis_opencl_ilu_setup(s,N,lc,li,lv,uc,ui,uv,d,NULL,NULL,NULL,NULL))goto done;
    {
        cl_mem exact_l=s->ilu.tri[0].ptr,exact_u=s->ilu.tri[1].ptr,diag=s->ilu.diag;
        if(lis_native_isai_prepare(s,N,lc,li,lv,uc,ui,uv,d) ||
           !lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
           lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
           !s->ilu.ready || !s->ilu.isai_enabled ||
           s->ilu.tri[0].ptr!=exact_l || s->ilu.tri[1].ptr!=exact_u || s->ilu.diag!=diag ||
           !lis_opencl_adaptive_isai_drop(s) || s->ilu.isai_enabled || !s->ilu.ready ||
           s->ilu.tri[0].ptr!=exact_l || s->ilu.tri[1].ptr!=exact_u || s->ilu.diag!=diag)goto done;
    }
    puts("PASS: explicit adaptive ISAI candidate preserves exact schedule and rejects repeated preparation");
    ok=1;
done:
    lis_opencl_ilu_destroy(s);return ok;
""",1),
])
edit(".github/workflows/opencl-native.yml",[
    ("""          for policy in cap storage; do
""",
     """          # FP32 ISAI factor storage is now qualified; retain independent
          # FP64 residual certification and reject invalid storage below.
          LIS_OPENCL_VERBOSE=1 LIS_OPENCL_ADAPTIVE=0 LIS_OPENCL_ILU_NATIVE_ISAI=1 LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=fp32 /tmp/opencl-cg --isai --require-resident >/tmp/isai-fp32.log 2>&1 || { cat /tmp/isai-fp32.log; exit 1; }
          cat /tmp/isai-fp32.log
          test "$(grep -c 'NATIVE_ISAI .*certification=1' /tmp/isai-fp32.log)" = 12
          test "$(grep -c 'native ISAI storage=fp32 lanes=1 ' /tmp/isai-fp32.log)" = 12
          test "$(grep -c 'native ISAI applications=[1-9][0-9]* spmv_launches=[1-9][0-9]*' /tmp/isai-fp32.log)" = 12
          for policy in cap storage; do
""",1),
    ("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=fp32 /tmp/opencl-cg --isai >/tmp/isai-reject.log",
     "LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=invalid /tmp/opencl-cg --isai >/tmp/isai-reject.log",1),
])
