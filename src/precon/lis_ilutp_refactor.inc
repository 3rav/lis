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
#if defined(_OPENMP) && defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_INITIAL)
typedef struct {
    double work, largest;
} initial_level_cost;
#endif
typedef struct LIS_ILUTP_REUSE_STRUCT {
    LIS_INT n, nnz;
    LIS_INT *ptr, *index;
    LIS_PRECON factors;
#ifdef _OPENMP
    LIS_INT level_count,level_max_width;
    LIS_INT *level_offset, *level_rows;
#if defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_INITIAL)
    initial_level_cost *numeric_cost;
    double numeric_work;
    int numeric_team_cap,numeric_best,numeric_parallel_levels;
    double numeric_gain;
#ifdef LIS_ILUTP_EXPERIMENTAL_PARALLEL_SOLVE
    initial_level_cost *tri_cost;
    int tri_team_cap,tri_best,tri_reported;
#endif
#endif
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
#if !defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_INITIAL) || !defined(LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_REFRESH)
static LIS_INT reuse_level_refresh(LIS_ILUTP_REUSE c,LIS_MATRIX A,
    LIS_PRECON p,const LIS_INT *inv,int threads,int *ran)
{
    LIS_INT n=c->n,err,failed_row=n;
    LIS_SCALAR *scratch;
    size_t max_threads;
    /* Bound the total parallel scratch to 64 MiB, independent of the
     * factor-entry guard. Never require more than the serial scratch
     * when even two dense rows do not fit. */
    const size_t scratch_budget=(size_t)64*1024*1024;
    *ran=0;
    if(n<=0||threads<2||threads>64)return LIS_ERR_ILL_ARG;
    max_threads=scratch_budget/sizeof(*scratch)/(size_t)n;
    if((size_t)threads>max_threads)threads=(int)max_threads;
    if(threads<2)return LIS_SUCCESS;
    err=reuse_build_levels(c,p->L);
    if(err==LIS_OUT_OF_MEMORY)return LIS_SUCCESS;
    if(err)return err;
    /* No level would execute via worksharing at this team size. */
    if(c->level_max_width<2*threads)return LIS_SUCCESS;
    scratch=calloc((size_t)n*(size_t)threads,sizeof(*scratch));
    if(!scratch)return LIS_SUCCESS;
    *ran=1;
#pragma omp parallel num_threads(threads) shared(err,failed_row)
    {
        LIS_INT l=0,begin,end,q,row,rc,failed,j;
        LIS_SCALAR *w=scratch+(size_t)omp_get_thread_num()*(size_t)n;
        int width=2*omp_get_num_threads();
        while(l<c->level_count) {
            begin=c->level_offset[l];end=c->level_offset[l+1];
            if(end-begin<width) {
                do {l++;end=c->level_offset[l];}
                while(l<c->level_count && c->level_offset[l+1]-end<width);
#pragma omp single
                {
                    for(j=begin;j<end;j++) {
                        row=c->level_rows[j];
                        rc=lis_ilutp_numeric_row(A,p->L,p->U,p->D,row,w,p->ilut_perm,inv);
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
                    rc=lis_ilutp_numeric_row(A,p->L,p->U,p->D,row,w,p->ilut_perm,inv);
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
    free(scratch);return err;
}
#endif
#ifdef LIS_ILUTP_EXPERIMENTAL_PARALLEL_INITIAL
/* Upper-bound work proxy: the numeric row visits U[j] for each L[i,j].
 * Values can skip zero multipliers, so this is not a FLOP/time estimate.
 * Use doubles to avoid integer overflow for unusually large graphs. */
static double initial_level_gain(const initial_level_cost *cost,LIS_INT width,int threads)
{
    double ideal, overhead;
    if(width<threads || threads<2)return 0.0;
    ideal=cost->work/threads;
    if(ideal<cost->largest)ideal=cost->largest;
    overhead=2048.0+256.0*threads;
    return cost->work-ideal-overhead;
}

/* Shared experimental initial/refresh adaptation; optional allocations
 * precede any writes. The original matrix row is perm[i] during refresh.
 * Each group owns an error slot written only in that group. The implicit
 * worksharing/single barrier publishes the slot and completed factors.
 * Reading an old group slot cannot race with writes in the next group. */
static LIS_INT initial_adaptive_numeric(LIS_ILUTP_REUSE c,LIS_MATRIX A,
    LIS_MATRIX_ILU L,LIS_MATRIX_ILU U,LIS_VECTOR D,const LIS_INT *perm,
    const LIS_INT *inv,int requested,int *ran)
{
    LIS_INT n=c->n,l,q,i,j,k,old,rc=LIS_SUCCESS;
    LIS_INT *errors=NULL;
    initial_level_cost *cost=NULL;
    LIS_SCALAR *scratch=NULL;
    int threads=requested,best=1,t,parallel_levels=0,actual_team=0,cached_cost=c->numeric_cost!=NULL;
    double best_gain=0.0,total_work=0.0;
    size_t max_threads=(size_t)64*1024*1024/sizeof(*scratch)/(size_t)n;
    *ran=0;
    if(threads>omp_get_num_procs())threads=omp_get_num_procs();
    if((size_t)threads>max_threads)threads=(int)max_threads;
    if(threads<2)return LIS_SUCCESS;
    rc=reuse_build_levels(c,L);
    if(rc==LIS_OUT_OF_MEMORY)return LIS_SUCCESS;
    if(rc)return rc;
    cost=c->numeric_cost;
    if(!cost) {
    if((size_t)c->level_count>SIZE_MAX/sizeof(*cost))return LIS_SUCCESS;
    cost=calloc((size_t)c->level_count,sizeof(*cost));
    if(!cost)return LIS_SUCCESS;
    for(l=0;l<c->level_count;l++) {
        for(q=c->level_offset[l];q<c->level_offset[l+1];q++) {
            double work;
            i=c->level_rows[q];
            old=perm?perm[i]:i;
            work=1.0+(double)L->nnz[i]+(double)U->nnz[i]+(double)(A->ptr[old+1]-A->ptr[old]);
            for(k=0;k<L->nnz[i];k++) {
                j=L->index[i][k];
                work+=(double)U->nnz[j];
            }
            cost[l].work+=work;
            if(work>cost[l].largest)cost[l].largest=work;
        }
        total_work+=cost[l].work;
    }
    c->numeric_cost=cost;c->numeric_work=total_work;
    } else total_work=c->numeric_work;
    /* Estimate saved work after a conservative per-level and team charge.
     * Thresholds are experimental, not calibrated wall-clock predictions. */
    if(c->numeric_team_cap==threads) {
        best=c->numeric_best;best_gain=c->numeric_gain;
        parallel_levels=c->numeric_parallel_levels;
    } else {
    for(t=2;t<=threads;t++) {
        double gain=-8192.0*t;
        for(l=0;l<c->level_count;l++) {
            double g=initial_level_gain(&cost[l],c->level_offset[l+1]-c->level_offset[l],t);
            if(g>0.0)gain+=g;
        }
        if(gain>best_gain){best_gain=gain;best=t;}
    }
    for(l=0;l<c->level_count;l++)
        if(initial_level_gain(&cost[l],c->level_offset[l+1]-c->level_offset[l],best)>0.0)parallel_levels++;
    c->numeric_team_cap=threads;c->numeric_best=best;
    c->numeric_gain=best_gain;c->numeric_parallel_levels=parallel_levels;
    }
    if(best<2)goto done;
    errors=calloc((size_t)c->level_count,sizeof(*errors));
    scratch=calloc((size_t)n*(size_t)best,sizeof(*scratch));
    if(!errors||!scratch)goto done;
    *ran=1;
#pragma omp parallel num_threads(best) shared(actual_team)
    {
        LIS_INT lev=0,group,begin,end,pos,row,err,failed;
        int team=omp_get_num_threads();
        LIS_SCALAR *w=scratch+(size_t)omp_get_thread_num()*(size_t)n;
#pragma omp single nowait
        {actual_team=team;}
        while(lev<c->level_count) {
            group=lev;
            begin=c->level_offset[lev];end=c->level_offset[lev+1];
            if(initial_level_gain(&cost[lev],end-begin,team)<=0.0) {
                do {lev++;end=c->level_offset[lev];}
                while(lev<c->level_count &&
                      initial_level_gain(&cost[lev],c->level_offset[lev+1]-end,team)<=0.0);
#pragma omp single
                {
                    for(pos=begin;pos<end;pos++) {
                        row=c->level_rows[pos];
                        err=lis_ilutp_numeric_row(A,L,U,D,row,w,perm,inv);
                        if(err){errors[group]=err;break;}
                    }
                }
            } else {
                /* Static assignment for fairly balanced levels. Dynamic
                 * single-row tasks only when row work is highly skewed. */
                int skew=cost[lev].largest*(end-begin)>4.0*cost[lev].work;
                lev++;
                failed=0;
                if(skew) {
#pragma omp for schedule(dynamic,1)
                    for(pos=begin;pos<end;pos++) {
                        if(failed)continue;
                        row=c->level_rows[pos];
                        err=lis_ilutp_numeric_row(A,L,U,D,row,w,perm,inv);
                        if(err){
                            failed=1;
#pragma omp critical(lis_ilutp_initial_error)
                            {if(!errors[group])errors[group]=err;}
                        }
                    }
                } else {
#pragma omp for schedule(static)
                    for(pos=begin;pos<end;pos++) {
                        if(failed)continue;
                        row=c->level_rows[pos];
                        err=lis_ilutp_numeric_row(A,L,U,D,row,w,perm,inv);
                        if(err){
                            failed=1;
#pragma omp critical(lis_ilutp_initial_error)
                            {if(!errors[group])errors[group]=err;}
                        }
                    }
                }
            }
            if(errors[group])break;
        }
    }
    for(l=0;l<c->level_count;l++)if(errors[l]){rc=errors[l];break;}
 done:
#ifdef LIS_ILUTP_EXPERIMENTAL_INITIAL_TRACE
    printf("%s_PLAN n=%d requested=%d selected=%d actual=%d levels=%d parallel_levels=%d work=%.0f gain=%.0f ran=%d cached_cost=%d\n",
           perm?"REFRESH":"INITIAL",(int)n,requested,best,actual_team,(int)c->level_count,parallel_levels,total_work,best_gain,*ran,cached_cost);
#else
    (void)actual_team;(void)parallel_levels;(void)total_work;(void)cached_cost;
#endif
    free(errors);free(scratch);
    return rc;
}

/* A successful temporary plan may be moved to the owning preconditioner.
 * Its original CSR snapshot is attached later, after ordered_create has
 * restored solver->A. On error the normal preconditioner destroy path
 * releases any pending plan. No globally shared cache or public field. */
static LIS_INT lis_ilutp_experimental_initial(LIS_MATRIX A,LIS_MATRIX_ILU L,
    LIS_MATRIX_ILU U,LIS_VECTOR D,LIS_PRECON owner,int *ran)
{
    struct LIS_ILUTP_REUSE_STRUCT plan={0};
    int threads=omp_get_max_threads();
    LIS_INT rc;
    *ran=0;
    if(threads<2 || threads>64)return LIS_SUCCESS;
    plan.n=A->n;
    rc=initial_adaptive_numeric(&plan,A,L,U,D,NULL,NULL,threads,ran);
    if(!rc && plan.level_offset && owner->precon_type==LIS_PRECON_TYPE_ILUT && !owner->ilutp_reuse) {
        LIS_ILUTP_REUSE saved=malloc(sizeof(*saved));
        if(saved) {
            *saved=plan;
            owner->ilutp_reuse=saved;
            plan.level_offset=NULL;plan.level_rows=NULL;plan.numeric_cost=NULL;
#ifdef LIS_ILUTP_EXPERIMENTAL_INITIAL_TRACE
            printf("INITIAL_PLAN_HANDOFF n=%d levels=%d\n",(int)A->n,(int)saved->level_count);
#endif
        }
    }
    free(plan.level_offset);free(plan.level_rows);free(plan.numeric_cost);
    return rc;
}
#ifdef LIS_ILUTP_EXPERIMENTAL_PARALLEL_SOLVE
/* U's structural pattern is exactly the transpose of L in symbolic
 * complete-fill LU. Reverse L levels therefore form a valid U schedule.
 * Use gather only: each worker writes x[row], never another row.
 * The existing adjoint scatter path is deliberately left serial. */
static double tri_gain(const initial_level_cost *c,LIS_INT width,int threads)
{
    double ideal;
    if(threads<2||width<threads)return 0.0;
    ideal=c->work/threads;
    if(ideal<c->largest)ideal=c->largest;
    return c->work-ideal-(512.0+128.0*threads);
}

static void tri_row(LIS_MATRIX_ILU F,const LIS_SCALAR *d,LIS_SCALAR *x,LIS_INT row)
{
    LIS_INT k;
    LIS_SCALAR v=x[row];
    for(k=0;k<F->nnz[row];k++)v-=F->value[row][k]*x[F->index[row][k]];
    x[row]=d?d[row]*v:v;
}

/* Return 1 only after completing both substitutions. All optional
 * allocations and plan decisions precede any modification to x.
 * The same preconditioner must be externally serialized, as before. */
static int reuse_parallel_triangular(LIS_SOLVER s,LIS_PRECON p,LIS_SCALAR *x)
{
    LIS_ILUTP_REUSE c=p->ilutp_reuse;
    LIS_INT l,q,row,levels;
    int requested=omp_get_max_threads(),best=1,t;
    double best_gain=0.0;
    if(s->ilutp_reuse!=2 || !c || c->factors!=p ||
       !c->ptr || c->n!=s->A->n || requested<2 || requested>64 ||
       omp_in_parallel())return 0;
    if(requested>omp_get_num_procs())requested=omp_get_num_procs();
    if(requested<2 || reuse_build_levels(c,p->L))return 0;
    levels=c->level_count;
    if(!c->tri_cost) {
        initial_level_cost *cost;
        if((size_t)levels>SIZE_MAX/sizeof(*cost)/2)return 0;
        cost=calloc((size_t)levels*2,sizeof(*cost));
        if(!cost)return 0;
        for(l=0;l<levels;l++)for(q=c->level_offset[l];q<c->level_offset[l+1];q++) {
            double lower,upper;
            row=c->level_rows[q];
            lower=1.0+p->L->nnz[row];upper=1.0+p->U->nnz[row];
            cost[l].work+=lower;cost[levels+l].work+=upper;
            if(lower>cost[l].largest)cost[l].largest=lower;
            if(upper>cost[levels+l].largest)cost[levels+l].largest=upper;
        }
        c->tri_cost=cost;
    }
    if(c->tri_team_cap==requested)best=c->tri_best;
    else {
        for(t=2;t<=requested;t++) {
            double gain=-4096.0*t;
            for(l=0;l<levels;l++) {
                LIS_INT width=c->level_offset[l+1]-c->level_offset[l];
                double g=tri_gain(&c->tri_cost[l],width,t);
                if(g>0.0)gain+=g;
                g=tri_gain(&c->tri_cost[levels+l],width,t);
                if(g>0.0)gain+=g;
            }
            if(gain>best_gain){best_gain=gain;best=t;}
        }
        c->tri_team_cap=requested;c->tri_best=best;c->tri_reported=0;
    }
    if(best<2)return 0;
#pragma omp parallel num_threads(best)
    {
        int pass,team=omp_get_num_threads();
        for(pass=0;pass<2;pass++) {
            LIS_MATRIX_ILU F=pass?p->U:p->L;
            const LIS_SCALAR *d=pass?p->D->value:NULL;
            const initial_level_cost *cost=c->tri_cost+(pass?levels:0);
            LIS_INT lev=pass?levels-1:0,dir=pass?-1:1;
            while(lev>=0 && lev<levels) {
                LIS_INT begin=c->level_offset[lev],end=c->level_offset[lev+1];
                LIS_INT pos;
                if(tri_gain(&cost[lev],end-begin,team)>0.0) {
#pragma omp for schedule(static)
                    for(pos=begin;pos<end;pos++)tri_row(F,d,x,c->level_rows[pos]);
                    lev+=dir;
                } else {
                    LIS_INT first=lev,last;
                    do {lev+=dir;}
                    while(lev>=0 && lev<levels &&
                          tri_gain(&cost[lev],c->level_offset[lev+1]-c->level_offset[lev],team)<=0.0);
                    last=lev-dir;
#pragma omp single
                    {
                        LIS_INT v=first;
                        for(;;v+=dir) {
                            for(pos=c->level_offset[v];pos<c->level_offset[v+1];pos++)
                                tri_row(F,d,x,c->level_rows[pos]);
                            if(v==last)break;
                        }
                    }
                }
            }
        }
    }
#ifdef LIS_ILUTP_EXPERIMENTAL_INITIAL_TRACE
    if(!c->tri_reported)printf("TRIANGULAR_PLAN n=%d requested=%d selected=%d ran=1\n",
                               (int)c->n,requested,best);
#endif
    c->tri_reported=1;
    return 1;
}
#endif
#endif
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
#ifdef LIS_ILUTP_EXPERIMENTAL_PARALLEL_INITIAL
    free(c->numeric_cost);
#ifdef LIS_ILUTP_EXPERIMENTAL_PARALLEL_SOLVE
    free(c->tri_cost);
#endif
#endif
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
#if defined(LIS_ILUTP_EXPERIMENTAL_PARALLEL_INITIAL) && defined(LIS_ILUTP_EXPERIMENTAL_ADAPTIVE_REFRESH)
            if((err=initial_adaptive_numeric(c,A,p->L,p->U,p->D,p->ilut_perm,inv,threads,&ran)))goto done;
#else
            if((err=reuse_level_refresh(c,A,p,inv,threads,&ran)))goto done;
#endif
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
    if(p->precon_type!=LIS_PRECON_TYPE_ILUT || !p->ilutp_symbolic_factor || !p->ilutp_symbolic_valid || !p->ilut_perm || !p->ilutp_colperm || p->ilutp_swap_count || p->half)return LIS_SUCCESS;
    c=p->ilutp_reuse;
    if(c && c->ptr && c->index)return LIS_SUCCESS;
    if(c) {
        /* Pending initial plan owns no CSR snapshot or factors yet. */
        if(c->n!=A->n || c->ptr || c->index || c->factors)return LIS_ERR_ILL_ARG;
    } else {
        c=calloc(1,sizeof(*c));if(!c)return LIS_OUT_OF_MEMORY;
    }
    c->n=A->n;c->nnz=A->nnz;
    c->ptr=malloc(((size_t)c->n+1)*sizeof(LIS_INT));c->index=malloc((size_t)c->nnz*sizeof(LIS_INT));
    if(!c->ptr||!c->index){p->ilutp_reuse=NULL;lis_ilutp_reuse_destroy(c);return LIS_OUT_OF_MEMORY;}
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
