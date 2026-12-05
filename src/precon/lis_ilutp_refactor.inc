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
#ifdef _OPENMP
    LIS_INT level_count,level_max_width;
    LIS_INT *level_offset, *level_rows;
#endif
} *LIS_ILUTP_REUSE;

#ifdef _OPENMP
/* The fixed symbolic L pattern determines all row dependencies. Cache the
 * schedule in the owning reuse session, not in global or matrix state. */
static LIS_INT reuse_build_levels(LIS_ILUTP_REUSE c, LIS_MATRIX_ILU L)
{
    LIS_INT n=c->n,i,j,k,l,count=0,rc=LIS_OUT_OF_MEMORY;
    LIS_INT *level=NULL,*offset=NULL,*rows=NULL,*cursor=NULL;
    if(c->level_offset)return LIS_SUCCESS;
    if(n<=0 || (size_t)n>=SIZE_MAX/sizeof(*offset))return LIS_ERR_ILL_ARG;
    level=malloc((size_t)n*sizeof(*level));
    offset=calloc((size_t)n+1,sizeof(*offset));
    rows=malloc((size_t)n*sizeof(*rows));
    cursor=malloc((size_t)n*sizeof(*cursor));
    if(!level||!offset||!rows||!cursor)goto done;
    for(i=0;i<n;i++) {
        l=0;
        for(k=0;k<L->nnz[i];k++) {
            j=L->index[i][k];
            if(j<0||j>=i){rc=LIS_ERR_ILL_ARG;goto done;}
            if(level[j]+1>l)l=level[j]+1;
        }
        level[i]=l;offset[l+1]++;
        if(l+1>count)count=l+1;
    }
    for(l=0;l<count;l++){
        if(offset[l+1]>c->level_max_width)c->level_max_width=offset[l+1];
        offset[l+1]+=offset[l];cursor[l]=offset[l];
    }
    for(i=0;i<n;i++)rows[cursor[level[i]]++]=i;
    c->level_count=count;c->level_offset=offset;c->level_rows=rows;
    offset=NULL;rows=NULL;rc=LIS_SUCCESS;
 done:
    free(level);free(offset);free(rows);free(cursor);return rc;
}

/* A single team across the levels. Each worker owns a zero-initialized
 * dense scratch row. Consecutive narrow levels are executed by one worker
 * to avoid repeated team-wide barriers. All workers observe a failure
 * before entering the next group. After its first failed row a worker
 * skips further rows, since its scratch may contain partial results.
 * Report an observed error from the first failed group, not necessarily
 * the first row in serial order. Optional setup failures fall back before
 * any numerical row is changed. */
static LIS_INT reuse_level_numeric(LIS_ILUTP_REUSE c,LIS_MATRIX A,
    LIS_MATRIX_ILU L,LIS_MATRIX_ILU U,LIS_VECTOR D,
    const LIS_INT *perm,const LIS_INT *inv,int threads,int *ran)
{
    LIS_INT n=c->n,err,failed_row=n;
    LIS_SCALAR *scratch;
    size_t max_threads;
#ifdef LIS_ILUTP_INITIAL_PHASE_PROFILE
    double phase_start=lis_wtime(),plan_s,scratch_s,execution_s;
    int actual=0;
#endif
    /* Bound the total parallel scratch to 64 MiB, independent of the
     * factor-entry guard. Never require more than the serial scratch
     * when even two dense rows do not fit. */
    const size_t scratch_budget=(size_t)64*1024*1024;
    *ran=0;
    if(n<=0||threads<2||threads>64)return LIS_ERR_ILL_ARG;
    max_threads=scratch_budget/sizeof(*scratch)/(size_t)n;
    if((size_t)threads>max_threads)threads=(int)max_threads;
    if(threads<2)return LIS_SUCCESS;
    err=reuse_build_levels(c,L);
    if(err==LIS_OUT_OF_MEMORY)return LIS_SUCCESS;
    if(err)return err;
    /* No level would execute via worksharing at this team size. */
    if(c->level_max_width<2*threads)return LIS_SUCCESS;
#ifdef LIS_ILUTP_INITIAL_PHASE_PROFILE
    plan_s=lis_wtime()-phase_start;phase_start=lis_wtime();
#endif
    scratch=calloc((size_t)n*(size_t)threads,sizeof(*scratch));
    if(!scratch)return LIS_SUCCESS;
    *ran=1;
#ifdef LIS_ILUTP_INITIAL_PHASE_PROFILE
    scratch_s=lis_wtime()-phase_start;phase_start=lis_wtime();
#endif
#pragma omp parallel num_threads(threads) shared(err,failed_row)
    {
        LIS_INT l=0,begin,end,q,row,rc,failed,j;
        LIS_SCALAR *w=scratch+(size_t)omp_get_thread_num()*(size_t)n;
        int width=2*omp_get_num_threads();
#ifdef LIS_ILUTP_INITIAL_PHASE_PROFILE
#pragma omp single nowait
        {actual=omp_get_num_threads();}
#endif
        while(l<c->level_count) {
            begin=c->level_offset[l];end=c->level_offset[l+1];
            if(end-begin<width) {
                do {l++;end=c->level_offset[l];}
                while(l<c->level_count && c->level_offset[l+1]-end<width);
#pragma omp single
                {
                    for(j=begin;j<end;j++) {
                        row=c->level_rows[j];
                        rc=lis_ilutp_numeric_row(A,L,U,D,row,w,perm,inv);
                        if(rc){err=rc;failed_row=row;break;}
                    }
                }
            } else {
                l++;
                failed=0;
#pragma omp for schedule(dynamic,4)
                for(q=begin;q<end;q++) {
                    if(failed)continue;
                    row=c->level_rows[q];
                    rc=lis_ilutp_numeric_row(A,L,U,D,row,w,perm,inv);
                    if(rc) {
                        failed=1;
#pragma omp critical(lis_ilutp_level_error)
                        {if(row<failed_row){failed_row=row;err=rc;}}
                    }
                }
            }
            failed=err;
#pragma omp barrier
            if(failed)break;
        }
    }
#ifdef LIS_ILUTP_INITIAL_PHASE_PROFILE
    execution_s=lis_wtime()-phase_start;
    /* Count structural work AFTER timing: no perturbation inside rows.
     * Proxy assumes every stored multiplier is nonzero. */
    if(!perm && !err){
        LIS_INT l,q,i,k,wide_levels=0,wide_rows=0;
        double total=0.0,wide=0.0,ideal=0.0,scan=lis_wtime();
        for(l=0;l<c->level_count;l++){
            double sum=0.0,largest=0.0;
            LIS_INT begin=c->level_offset[l],end=c->level_offset[l+1];
            int iswide=end-begin>=2*actual;
            for(q=begin;q<end;q++){
                double work;
                i=c->level_rows[q];
                work=1.0+L->nnz[i]+U->nnz[i]+(A->ptr[i+1]-A->ptr[i]);
                for(k=0;k<L->nnz[i];k++)work+=(double)U->nnz[L->index[i][k]];
                sum+=work;if(work>largest)largest=work;
            }
            total+=sum;
            if(iswide){
                double balanced=sum/actual;
                wide_levels++;wide_rows+=end-begin;wide+=sum;
                ideal+=balanced>largest?balanced:largest;
            }else ideal+=sum;
        }
        printf("INITIAL_SCHEDULE n=%d actual=%d levels=%d max_width=%d wide_levels=%d wide_rows=%d work=%.0f wide_work=%.0f ideal_work=%.0f plan_s=%.9g scratch_s=%.9g execution_s=%.9g profile_scan_s=%.9g\n",
               (int)n,actual,(int)c->level_count,(int)c->level_max_width,(int)wide_levels,(int)wide_rows,total,wide,ideal,plan_s,scratch_s,execution_s,lis_wtime()-scan);
    }
#endif
    free(scratch);return err;
}

/* The initial matrix is already in factor coordinates. A temporary
 * dependency plan is sufficient; the original CSR cache is still
 * attached by reuse_attach after ordered_create restores solver->A.
 * Do not change the cached refresh policy or ownership in this PR. */
static LIS_INT lis_ilutp_initial_levels(LIS_MATRIX A,LIS_MATRIX_ILU L,
    LIS_MATRIX_ILU U,LIS_VECTOR D,int *ran)
{
    struct LIS_ILUTP_REUSE_STRUCT plan={0};
    int threads=omp_get_max_threads(),procs=omp_get_num_procs();
    LIS_INT err;
    *ran=0;
    if(omp_in_parallel())return LIS_SUCCESS;
    if(threads>procs)threads=procs;
    if(threads>64)threads=64;
    if(threads<2)return LIS_SUCCESS;
    plan.n=A->n;
#ifdef LIS_ILUTP_INITIAL_WORK_GATE
    /* Initial-only work gate: do not infer parallel work from row count.
     * The estimate assumes every multiplier is nonzero, and is not a
     * calibrated runtime prediction. The existing refresh policy and
     * its allocations are intentionally untouched. */
    {
        const size_t budget=(size_t)64*1024*1024;
        size_t cap=budget/sizeof(LIS_SCALAR)/(size_t)A->n;
        LIS_INT l,q,i,k;
        double total=0.0,benefit=0.0,start=lis_wtime();
        if((size_t)threads>cap)threads=(int)cap;
        if(threads<2)return LIS_SUCCESS;
        err=reuse_build_levels(&plan,L);
        if(err==LIS_OUT_OF_MEMORY){err=LIS_SUCCESS;goto done;}
        if(err)goto done;
        for(l=0;l<plan.level_count;l++){
            LIS_INT begin=plan.level_offset[l],end=plan.level_offset[l+1];
            double sum=0.0,largest=0.0;
            for(q=begin;q<end;q++){
                double work;
                i=plan.level_rows[q];
                work=1.0+(double)L->nnz[i]+U->nnz[i]+
                    (double)(A->ptr[i+1]-A->ptr[i]);
                for(k=0;k<L->nnz[i];k++)
                    work+=(double)U->nnz[L->index[i][k]];
                sum+=work;
                if(work>largest)largest=work;
            }
            total+=sum;
            if(end-begin>=2*threads){
                double balanced=sum/threads;
                benefit+=sum-(balanced>largest?balanced:largest);
            }
        }
        /* Require 10% idealized savings plus a minimum amount of work.
         * This is a conservative experimental threshold, not a guarantee. */
        {
            int use=benefit>=0.10*total && benefit>=8192.0*threads;
#ifdef LIS_ILUTP_INITIAL_PHASE_PROFILE
            printf("INITIAL_GATE n=%d threads=%d work=%.0f benefit=%.0f ratio=%.9g selected=%d gate_s=%.9g\n",
                   (int)A->n,threads,total,benefit,total>0?benefit/total:0,use?threads:1,lis_wtime()-start);
#else
            (void)start;
#endif
            if(!use){err=LIS_SUCCESS;goto done;}
        }
    }
#endif
    err=reuse_level_numeric(&plan,A,L,U,D,NULL,NULL,threads,ran);
#ifdef LIS_ILUTP_INITIAL_WORK_GATE
done:
#endif
    free(plan.level_offset);free(plan.level_rows);
    return err;
}
#endif

static int reuse_config(LIS_SOLVER s) {
    return s && sizeof(LIS_INT)==4 && sizeof(LIS_SCALAR)==8 &&
        s->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_ILUT &&
        s->options[LIS_OPTIONS_PRECISION]==LIS_PRECISION_DOUBLE &&
        s->options[LIS_OPTIONS_SCALE]==LIS_SCALE_NONE &&
        !s->options[LIS_OPTIONS_ADDS] && s->ilutp_enabled && s->ilutp_full &&
        s->ilutp_threshold==0 && !s->ilut_rcm && !s->ilut_row_scale &&
        !s->ilut_equil && s->ilut_ras_overlap<0 && !s->ilut_schur &&
        s->precon_half_mode==LIS_PRECON_HALF_OFF &&
        s->ilutp_md && s->ilutp_symbolic;
}
static int reuse_matrix(LIS_MATRIX A) {
    return A && A->matrix_type==LIS_MATRIX_CSR && A->nprocs==1 && A->is==0 &&
        A->n==A->gn && A->n>0 && A->nnz>0 && A->ptr && A->index && A->value &&
        A->ptr[0]==0 && A->ptr[A->n]==A->nnz;
}
void lis_ilutp_reuse_destroy(LIS_ILUTP_REUSE c) {
    if(!c)return;
    if(c->factors)lis_precon_destroy(c->factors);
#ifdef _OPENMP
    free(c->level_offset);free(c->level_rows);
#endif
    free(c->ptr);free(c->index);free(c);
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
    inv=malloc((size_t)n*sizeof(*inv));
    if(!inv){err=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<n;i++)inv[p->ilut_perm[i]]=i;
#ifdef _OPENMP
    {
        int threads=omp_get_max_threads(),ran=0;
        if(s->ilutp_reuse==2&&threads>1&&threads<=64) {
            if((err=reuse_level_numeric(c,A,p->L,p->U,p->D,p->ilut_perm,inv,threads,&ran)))goto done;
        }
        if(!ran)
#endif
        {
            w=calloc((size_t)n,sizeof(*w));
            if(!w){err=LIS_OUT_OF_MEMORY;goto done;}
            for(i=0;i<n;i++)
                if((err=lis_ilutp_numeric_row(A,p->L,p->U,p->D,i,w,p->ilut_perm,inv)))goto done;
        }
#ifdef _OPENMP
    }
#endif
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
static LIS_INT reuse_attach(LIS_SOLVER s,LIS_PRECON p) {
    LIS_MATRIX A=s->A; LIS_ILUTP_REUSE c;
    if(!s->ilutp_reuse || !reuse_config(s) || !reuse_matrix(A))return LIS_SUCCESS;
    if(p->precon_type!=LIS_PRECON_TYPE_ILUT || p->ilutp_reuse || !p->ilutp_symbolic_factor || !p->ilutp_symbolic_valid || !p->ilut_perm || !p->ilutp_colperm || p->ilutp_swap_count || p->half)return LIS_SUCCESS;
    c=calloc(1,sizeof(*c));if(!c)return LIS_OUT_OF_MEMORY;
    c->n=A->n;c->nnz=A->nnz;
    c->ptr=malloc(((size_t)c->n+1)*sizeof(LIS_INT));c->index=malloc((size_t)c->nnz*sizeof(LIS_INT));
    if(!c->ptr||!c->index){lis_ilutp_reuse_destroy(c);return LIS_OUT_OF_MEMORY;}
    memcpy(c->ptr,A->ptr,((size_t)c->n+1)*sizeof(LIS_INT));memcpy(c->index,A->index,(size_t)c->nnz*sizeof(LIS_INT));
    c->factors=p;p->ilutp_reuse=c;
    return LIS_SUCCESS;
}
LIS_INT lis_ilutp_refresh_attached(LIS_SOLVER s,LIS_PRECON p) {
    if(!s || !s->ilutp_reuse || !p || !p->ilutp_reuse)return LIS_ERR_NOT_IMPLEMENTED;
    /* Caller must destroy this preconditioner if update fails. */
    return reuse_refresh_impl(p->ilutp_reuse,s,s->A);
}
#else
LIS_INT lis_ilutp_refresh_attached(LIS_SOLVER s,LIS_PRECON p) { (void)s;(void)p;return LIS_ERR_NOT_IMPLEMENTED; }
void lis_ilutp_destroy_attached(LIS_PRECON p) { (void)p; }
#endif
