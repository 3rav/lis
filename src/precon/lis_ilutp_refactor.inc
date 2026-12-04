/* Copyright (C) 2005 The Scalable Software Infrastructure Project. All rights reserved.

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions are met:
   1. Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.
   2. Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in the
      documentation and/or other materials provided with the distribution.
   3. Neither the name of the project nor the names of its contributors 
      may be used to endorse or promote products derived from this software 
      without specific prior written permission.

   THIS SOFTWARE IS PROVIDED BY THE SCALABLE SOFTWARE INFRASTRUCTURE PROJECT
   ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
   PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE SCALABLE SOFTWARE INFRASTRUCTURE
   PROJECT BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY,
   OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
   POSSIBILITY OF SUCH DAMAGE.
*/

/* Experimental caller-owned session for fixed-pattern full ILUTP.
 * No shared cache. The session owns
 * its factors and a byte-exact copy of the original CSR pattern.
 * Any failed refresh invalidates the factors; destroy/recreate session.
 * Solver and matrices must remain serial real-double CSR. No scaling.
 */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
typedef struct LIS_ILUTP_REUSE_STRUCT {
    LIS_INT n, nnz;
    LIS_INT *ptr, *index;
    LIS_PRECON factors;
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && defined(LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_CACHED_PACKED_REFRESH)
    packed_numeric_plan numeric_plan;
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN)
    LIS_INT packed_md;
#endif
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED_SOLVE) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32)
    /* Packed apply-only plan, never a frozen numeric reuse session. */
    size_t *packed_lp,*packed_up;
    LIS_INT *packed_offset,*packed_rows,packed_levels;
    packed_level_cost *packed_cost;
    int packed_team_cap,packed_best;
#endif
} *LIS_ILUTP_REUSE;

static int reuse_config(LIS_SOLVER s) {
    return s && sizeof(LIS_INT)==4 && sizeof(LIS_SCALAR)==8 &&
        s->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILUT &&
        s->options[LIS_OPTIONS_PRECISION]==LIS_PRECISION_DOUBLE &&
        s->options[LIS_OPTIONS_SCALE]==LIS_SCALE_NONE &&
        !s->options[LIS_OPTIONS_ADDS] && s->ilutp_enabled==LIS_ILUTP_FP64 && s->ilutp_full &&
        s->ilutp_threshold==0 && !s->ilut_rcm && !s->ilut_row_scale &&
        !s->ilut_equil && s->ilut_ras_overlap<0 && !s->ilut_schur &&
        s->precon_half_mode==LIS_PRECON_HALF_OFF &&
        s->ilutp_md && s->ilutp_symbolic;
}
#if defined(LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN)
static int packed_refresh_config(LIS_SOLVER s)
{
    return s && sizeof(LIS_INT)==4 && sizeof(LIS_SCALAR)==8 &&
        s->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILUT &&
        s->options[LIS_OPTIONS_PRECISION]==LIS_PRECISION_DOUBLE &&
        s->options[LIS_OPTIONS_SCALE]==LIS_SCALE_NONE &&
        !s->options[LIS_OPTIONS_ADDS] && s->ilutp_enabled==LIS_ILUTP_FP32 &&
        !s->ilutp_full && s->ilutp_symbolic==2 && s->ilutp_reuse==1 &&
        s->ilutp_md>=1 && s->ilutp_md<=3 && s->ilutp_full_limit>0 &&
        s->ilutp_threshold==0 && !s->ilut_rcm && !s->ilut_row_scale &&
        !s->ilut_equil && s->ilut_ras_overlap<0 && !s->ilut_schur &&
        s->precon_half_mode==LIS_PRECON_HALF_OFF;
}
#endif
static int reuse_matrix(LIS_MATRIX A) {
    return A && A->matrix_type==LIS_MATRIX_CSR && A->nprocs==1 && A->is==0 &&
        A->n==A->gn && A->n>0 && A->nnz>0 && A->ptr && A->index && A->value &&
        A->ptr[0]==0 && A->ptr[A->n]==A->nnz;
}
void lis_ilutp_reuse_destroy(LIS_ILUTP_REUSE c) {
    if(!c)return;
    if(c->factors)lis_precon_destroy(c->factors);
    free(c->ptr);free(c->index);
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && defined(LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_CACHED_PACKED_REFRESH)
    packed_numeric_destroy(&c->numeric_plan);
#endif
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED_SOLVE) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32)
    free(c->packed_lp);free(c->packed_up);free(c->packed_offset);
    free(c->packed_rows);free(c->packed_cost);
#endif
    free(c);
}
LIS_INT lis_ilutp_reuse_create(LIS_SOLVER s,LIS_MATRIX A,LIS_ILUTP_REUSE *out) {
    LIS_ILUTP_REUSE c; LIS_INT err; LIS_MATRIX old;
    if(!out)return LIS_ERR_ILL_ARG;
    *out=NULL;
    if(!reuse_config(s)||!reuse_matrix(A))return LIS_ERR_NOT_IMPLEMENTED;
    c=calloc(1,sizeof(*c));if(!c)return LIS_OUT_OF_MEMORY;
    c->n=A->n;c->nnz=A->nnz;
    c->ptr=malloc(((size_t)c->n+1)*sizeof(LIS_INT));
    c->index=malloc((size_t)c->nnz*sizeof(LIS_INT));
    if(!c->ptr||!c->index){lis_ilutp_reuse_destroy(c);return LIS_OUT_OF_MEMORY;}
    memcpy(c->ptr,A->ptr,((size_t)c->n+1)*sizeof(LIS_INT));
    memcpy(c->index,A->index,(size_t)c->nnz*sizeof(LIS_INT));
    old=s->A;s->A=A;err=lis_precon_create(s,&c->factors);s->A=old;
    /* lis_precon_create destroys its output on failure in this version. */
    if(err){c->factors=NULL;lis_ilutp_reuse_destroy(c);return err;}
    if(!c->factors->ilutp_symbolic_factor||!c->factors->ilutp_symbolic_valid||!c->factors->ilut_perm||!c->factors->ilutp_colperm||c->factors->ilutp_swap_count||!c->factors->L||!c->factors->U||!c->factors->D){lis_ilutp_reuse_destroy(c);return LIS_ERR_NOT_IMPLEMENTED;}
    *out=c;return LIS_SUCCESS;
}
LIS_PRECON lis_ilutp_reuse_factors(LIS_ILUTP_REUSE c){return c?c->factors:NULL;}
static LIS_INT reuse_refresh_impl(LIS_ILUTP_REUSE c,LIS_SOLVER s,LIS_MATRIX A) {
    LIS_INT err=LIS_ERR_ILL_ARG,i,n,*inv=NULL;
    LIS_PRECON p;
    LIS_SCALAR *w=NULL;
    uint64_t fill=0,limit;
    if(!c||!(p=c->factors)||!p->ilutp_symbolic_factor||!p->ilutp_symbolic_valid)return LIS_ERR_ILL_ARG;
    p->ilutp_symbolic_valid=0;
    n=c->n;
    if(!reuse_config(s)||!reuse_matrix(A)||A->n!=n||A->nnz!=c->nnz||s->ilutp_full_limit<0)goto done;
    if(memcmp(c->ptr,A->ptr,((size_t)n+1)*sizeof(LIS_INT))||memcmp(c->index,A->index,(size_t)c->nnz*sizeof(LIS_INT)))goto done;
    for(i=0;i<n;i++)fill+=(uint64_t)p->L->nnz[i]+p->U->nnz[i];
    limit=s->ilutp_full_limit?(uint64_t)s->ilutp_full_limit:(uint64_t)c->nnz*20;
    if(!s->ilutp_full_limit){if(limit>INT32_MAX)limit=INT32_MAX;if(limit<(uint64_t)n*4)limit=(uint64_t)n*4;}
    if(fill>limit){err=LIS_OUT_OF_MEMORY;goto done;}
    inv=malloc((size_t)n*sizeof(*inv));w=calloc((size_t)n,sizeof(*w));
    if(!inv||!w){err=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<n;i++)inv[p->ilut_perm[i]]=i;
    for(i=0;i<n;i++)
        if((err=lis_ilutp_numeric_row(A,p->L,p->U,p->D,i,w,p->ilut_perm,inv)))goto done;
    p->ilutp_symbolic_valid=1;
 done:
    free(inv);free(w);
    return err;
}
LIS_INT lis_ilutp_reuse_refresh(LIS_ILUTP_REUSE c,LIS_SOLVER s,LIS_MATRIX A) {
    LIS_INT err=reuse_refresh_impl(c,s,A);
    if(err && c && c->factors){if(s && s->precon==c->factors)s->precon=NULL;lis_precon_destroy(c->factors);c->factors=NULL;}
    return err;
}
/* Built-in state is separate from application user_data. */
void lis_ilutp_destroy_attached(LIS_PRECON p) {
    LIS_ILUTP_REUSE c=p->ilutp_reuse;
    p->ilutp_reuse=NULL;
    if(c){c->factors=NULL;lis_ilutp_reuse_destroy(c);}
}
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED_SOLVE) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32)
static double packed_tri_gain(packed_level_cost c,LIS_INT width,int team)
{
    double ideal;
    if(team<2||width<team)return 0;
    ideal=c.work/team;
    if(ideal<c.largest)ideal=c.largest;
    return c.work-ideal-(512.0+128.0*team);
}
static LIS_ILUTP_REUSE packed_tri_build(LIS_PRECON p)
{
    LIS_MATRIX_ILU L=p->L,U=p->U;
    LIS_INT n=L->n,i,j,k,l,count=0;
    LIS_INT *level=NULL,*cursor=NULL;
    LIS_ILUTP_REUSE c=NULL;
    if(n<=0||(size_t)n>=SIZE_MAX/sizeof(size_t)||(size_t)n>=SIZE_MAX/sizeof(LIS_INT))return NULL;
    c=calloc(1,sizeof(*c));
    if(!c)return NULL;
    c->n=n;
    c->packed_lp=malloc(((size_t)n+1)*sizeof(size_t));
    c->packed_up=malloc(((size_t)n+1)*sizeof(size_t));
    c->packed_offset=calloc((size_t)n+1,sizeof(LIS_INT));
    c->packed_rows=malloc((size_t)n*sizeof(LIS_INT));
    level=malloc((size_t)n*sizeof(LIS_INT));cursor=malloc((size_t)n*sizeof(LIS_INT));
    if(!c->packed_lp||!c->packed_up||!c->packed_offset||!c->packed_rows||!level||!cursor)goto fail;
    c->packed_lp[0]=c->packed_up[0]=0;
    for(i=0;i<n;i++){
        l=0;
        for(k=0;k<L->nnz[i];k++){
            j=L->index[i][k];
            if(j<0||j>=i)goto fail;
            if(level[j]+1>l)l=level[j]+1;
        }
        level[i]=l;c->packed_offset[l+1]++;
        if(l+1>count)count=l+1;
        c->packed_lp[i+1]=c->packed_lp[i]+(size_t)L->nnz[i];
        c->packed_up[i+1]=c->packed_up[i]+(size_t)U->nnz[i];
    }
    /* Independently validate the reverse schedule on every retained U
     * edge. No assumption about complete-fill closure is necessary. */
    for(i=0;i<n;i++)for(k=0;k<U->nnz[i];k++){
        j=U->index[i][k];if(j<=i||j>=n||level[j]<=level[i])goto fail;
    }
    c->packed_levels=count;
    if((size_t)count>SIZE_MAX/sizeof(*c->packed_cost)/2)goto fail;
    c->packed_cost=calloc((size_t)count*2,sizeof(*c->packed_cost));
    if(!c->packed_cost)goto fail;
    for(l=0;l<count;l++){c->packed_offset[l+1]+=c->packed_offset[l];cursor[l]=c->packed_offset[l];}
    for(i=0;i<n;i++){
        double lo=1.0+L->nnz[i],up=1.0+U->nnz[i];
        l=level[i];c->packed_rows[cursor[l]++]=i;
        c->packed_cost[l].work+=lo;c->packed_cost[count+l].work+=up;
        if(lo>c->packed_cost[l].largest)c->packed_cost[l].largest=lo;
        if(up>c->packed_cost[count+l].largest)c->packed_cost[count+l].largest=up;
    }
    free(level);free(cursor);return c;
fail:
    free(level);free(cursor);lis_ilutp_reuse_destroy(c);return NULL;
}
static void packed_tri_row(LIS_MATRIX_ILU F,const float *v,const size_t *off,
    const LIS_SCALAR *d,LIS_SCALAR *x,LIS_INT row)
{
    LIS_INT k;LIS_SCALAR value=x[row];
    for(k=0;k<F->nnz[row];k++)value-=(LIS_SCALAR)v[off[row]+(size_t)k]*x[F->index[row][k]];
    x[row]=d?d[row]*value:value;
}
static int packed_tri_apply(LIS_PRECON p,LIS_SCALAR *x)
{
    LIS_ILUTP_REUSE c=p->ilutp_reuse;
    LIS_INT l,count;
    int requested=omp_get_max_threads(),best=1,t;
    double gain_best=0;
    if(requested<2||requested>64||omp_in_parallel())return 0;
    if(requested>omp_get_num_procs())requested=omp_get_num_procs();
    if(requested<2)return 0;
    if(!c){
        c=packed_tri_build(p);
        if(!c)return 0;
        p->ilutp_reuse=c;
    }
    if(!c->packed_offset||c->n!=p->L->n)return 0;
    count=c->packed_levels;
    if(c->packed_team_cap==requested)best=c->packed_best;
    else{
        for(t=2;t<=requested;t++){
            double gain=-4096.0*t;
            for(l=0;l<count;l++){
                LIS_INT width=c->packed_offset[l+1]-c->packed_offset[l];
                double g=packed_tri_gain(c->packed_cost[l],width,t);
                if(g>0)gain+=g;
                g=packed_tri_gain(c->packed_cost[count+l],width,t);
                if(g>0)gain+=g;
            }
            if(gain>gain_best){gain_best=gain;best=t;}
        }
        c->packed_team_cap=requested;c->packed_best=best;
#ifdef LIS_ILUTP_EXPERIMENTAL_PACKED_TRACE
        printf("PACKED_TRI_PLAN n=%d requested=%d selected=%d ran=%d\n",(int)c->n,requested,best,best>1);
#endif
    }
    if(best<2)return 0;
#pragma omp parallel num_threads(best)
    {
        int pass,team=omp_get_num_threads();
        for(pass=0;pass<2;pass++){
            LIS_MATRIX_ILU F=pass?p->U:p->L;
            const float *v=pass?p->ilutp_fp32_u:p->ilutp_fp32_l;
            const size_t *off=pass?c->packed_up:c->packed_lp;
            const LIS_SCALAR *d=pass?p->D->value:NULL;
            const packed_level_cost *cost=c->packed_cost+(pass?count:0);
            LIS_INT lev=pass?count-1:0,dir=pass?-1:1;
            while(lev>=0&&lev<count){
                LIS_INT begin=c->packed_offset[lev],end=c->packed_offset[lev+1],pos;
                if(packed_tri_gain(cost[lev],end-begin,team)>0){
#pragma omp for schedule(static)
                    for(pos=begin;pos<end;pos++)packed_tri_row(F,v,off,d,x,c->packed_rows[pos]);
                    lev+=dir;
                }else{
                    LIS_INT first=lev,last;
                    do{lev+=dir;}while(lev>=0&&lev<count&&
                       packed_tri_gain(cost[lev],c->packed_offset[lev+1]-c->packed_offset[lev],team)<=0);
                    last=lev-dir;
#pragma omp single
                    {
                        LIS_INT vlev=first;
                        for(;;vlev+=dir){
                            for(pos=c->packed_offset[vlev];pos<c->packed_offset[vlev+1];pos++)
                                packed_tri_row(F,v,off,d,x,c->packed_rows[pos]);
                            if(vlev==last)break;
                        }
                    }
                }
            }
        }
    }
    return 1;
}
#endif
#if defined(LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN)
/* Explicit frozen packed refresh. The attached session owns the original
 * CSR snapshot; numeric buffers are reused in place. Failure invalidates
 * the preconditioner, including any cached triangular schedule. */
static LIS_INT packed_refresh(LIS_ILUTP_REUSE c,LIS_SOLVER s,LIS_MATRIX A)
{
    LIS_PRECON p=c?c->factors:NULL;
    LIS_INT n,i,*inv=NULL,*mask=NULL,err=LIS_ERR_ILL_ARG;
    LIS_SCALAR *w=NULL;
    size_t *up=NULL;
    uint64_t fill=0;
    int ran=0;
    if(!p||!p->ilutp_symbolic_valid)return LIS_ERR_ILL_ARG;
    p->ilutp_symbolic_valid=0;
    n=c->n;
    if(!packed_refresh_config(s)||s->ilutp_md!=c->packed_md||
       !reuse_matrix(A)||A->n!=n||A->nnz!=c->nnz||
       !c->ptr||!c->index||!p->ilut_perm||!p->ilutp_fp32_l||!p->ilutp_fp32_u)goto done;
    if(memcmp(c->ptr,A->ptr,((size_t)n+1)*sizeof(LIS_INT))||
       memcmp(c->index,A->index,(size_t)c->nnz*sizeof(LIS_INT)))goto done;
    for(i=0;i<n;i++)fill+=(uint64_t)p->L->nnz[i]+p->U->nnz[i];
    if(fill>(uint64_t)s->ilutp_full_limit){err=LIS_OUT_OF_MEMORY;goto done;}
    /* Scan input values before any numeric write. */
    for(i=0;i<A->nnz;i++)if(!isfinite((double)A->value[i]))goto done;
    inv=malloc((size_t)n*sizeof(*inv));
    up=malloc(((size_t)n+1)*sizeof(*up));
    if(!inv||!up){err=LIS_OUT_OF_MEMORY;goto done;}
    up[0]=0;
    for(i=0;i<n;i++){
        inv[p->ilut_perm[i]]=i;
        up[i+1]=up[i]+(size_t)p->U->nnz[i];
    }
    if(up[n]!=fill/2)goto done;
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED)
    err=lis_ilutp_parallel_packed(A,p->L,p->U,p->D,p->ilutp_fp32_l,
        p->ilutp_fp32_u,up,&ran,p->ilut_perm,inv,
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && defined(LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN) && defined(LIS_ILUTP_EXPERIMENTAL_CACHED_PACKED_REFRESH)
        &c->numeric_plan
#else
        NULL
#endif
        );
    if(err)goto done;
#endif
    if(!ran){
        w=calloc((size_t)n,sizeof(*w));mask=malloc((size_t)n*sizeof(*mask));
        if(!w||!mask){err=LIS_OUT_OF_MEMORY;goto done;}
        err=lis_ilutp_symbolic_fp32_numeric(A,p->L,p->U,p->D,w,
            p->ilutp_fp32_l,p->ilutp_fp32_u,up,mask,p->ilut_perm,inv);
        if(err)goto done;
    }
    p->ilutp_symbolic_valid=1;err=LIS_SUCCESS;
done:
    free(inv);free(up);free(w);free(mask);
    return err;
}
#endif
static LIS_INT reuse_attach(LIS_SOLVER s,LIS_PRECON p) {
    LIS_MATRIX A=s->A; LIS_ILUTP_REUSE c;
    int packed=0;
#if defined(LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN)
    packed=packed_refresh_config(s);
#endif
    if(!s->ilutp_reuse || (!packed && !reuse_config(s)) || !reuse_matrix(A))return LIS_SUCCESS;
    if(p->precon_type!=LIS_PRECON_TYPE_ILUT || p->ilutp_reuse || !p->ilutp_symbolic_factor || !p->ilutp_symbolic_valid || !p->ilut_perm || !p->ilutp_colperm || p->ilutp_swap_count || p->half)return LIS_SUCCESS;
    c=NULL;
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED_SOLVE) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_PACKED) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32)
    if(packed)c=packed_tri_build(p);
#endif
    if(!c)c=calloc(1,sizeof(*c));
    if(!c)return LIS_OUT_OF_MEMORY;
#if defined(LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN)
    if(packed)c->packed_md=s->ilutp_md;
#endif
    c->n=A->n;c->nnz=A->nnz;
    c->ptr=malloc(((size_t)c->n+1)*sizeof(LIS_INT));c->index=malloc((size_t)c->nnz*sizeof(LIS_INT));
    if(!c->ptr||!c->index){lis_ilutp_reuse_destroy(c);return LIS_OUT_OF_MEMORY;}
    memcpy(c->ptr,A->ptr,((size_t)c->n+1)*sizeof(LIS_INT));memcpy(c->index,A->index,(size_t)c->nnz*sizeof(LIS_INT));
    c->factors=p;p->ilutp_reuse=c;
    return LIS_SUCCESS;
}
LIS_INT lis_ilutp_refresh_attached(LIS_SOLVER s,LIS_PRECON p) {
    if(!s || !p || !p->ilutp_reuse)return LIS_ERR_NOT_IMPLEMENTED;
    if(p->ilutp_fp32_l || p->ilutp_fp32_u){
#if defined(LIS_ILUTP_EXPERIMENTAL_PACKED_REFRESH) && defined(LIS_ILUTP_EXPERIMENTAL_DIRECT_FP32) && defined(LIS_ILUTP_EXPERIMENTAL_BOUNDED_PATTERN)
        LIS_ILUTP_REUSE c=p->ilutp_reuse;
        if(c->factors==p && c->packed_md)return packed_refresh(c,s,s->A);
#endif
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if(!s->ilutp_reuse)return LIS_ERR_NOT_IMPLEMENTED;
    /* Caller must destroy this preconditioner if update fails. */
    return reuse_refresh_impl(p->ilutp_reuse,s,s->A);
}
#else
LIS_INT lis_ilutp_refresh_attached(LIS_SOLVER s,LIS_PRECON p) { (void)s;(void)p;return LIS_ERR_NOT_IMPLEMENTED; }
void lis_ilutp_destroy_attached(LIS_PRECON p) { (void)p; }
#endif
