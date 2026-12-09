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

#ifdef HAVE_CONFIG_H
	#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
	#include "lis_config_win.h"
#endif
#endif

#include <stdio.h>
#include <stdlib.h>
#ifdef HAVE_MALLOC_H
        #include <malloc.h>
#endif
#include <string.h>
#include <math.h>
#include <stdint.h> /* SIZE_MAX */
#include <limits.h> /* INT_MAX, LLONG_MAX */
#ifdef USE_SSE2
	#include <emmintrin.h>
#endif
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"

#if defined(LIS_ENABLE_OPENCL) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define LIS_OPENCL_CSR_ENABLED
#include "lis_matvec_opencl.h"
#ifndef USE_MPI
#include "lis_opencl_multigpu.h"
#endif

/* A solve owns one thread-local scope; nested solves restore their parent.
 * No global cache, public LIS ABI change, or borrowed matrix pointer.
 */
typedef struct lis_opencl_scope {
    lis_opencl_state state;
#ifndef USE_MPI
    lis_opencl_multi multi;
#endif
    int cpu_only_spmv;
    struct lis_opencl_scope *previous;
} lis_opencl_scope;

static _Thread_local lis_opencl_scope *lis_opencl_current_scope;
#ifndef USE_MPI
/* Explicit same-thread session, idle outside a top-level solve. */
static _Thread_local lis_opencl_scope *lis_opencl_session;
static _Thread_local uint64_t lis_opencl_session_totals[6];
#endif
#ifndef USE_MPI
/* Private per-thread witness for the strict integration test. Increment
 * only after a resident candidate has actually passed certification. */
static _Thread_local unsigned long lis_opencl_certifications;
unsigned long lis_opencl_certified_count(void)
{
    return lis_opencl_certifications;
}
#endif
/* A failed nested allocation must never borrow the parent's resources.
 * Suspension tokens require no heap allocation and nest in LIFO order. */
static _Thread_local size_t lis_opencl_suspended;
static _Thread_local char lis_opencl_suspended_token;

static int lis_opencl_requested(void)
{
    const char *enabled = getenv("LIS_OPENCL");
    return !lis_opencl_suspended && enabled && strcmp(enabled, "1") == 0;
}

#ifndef USE_MPI
LIS_INT lis_opencl_session_begin(void)
{
    if(lis_opencl_current_scope || lis_opencl_suspended || lis_opencl_session ||
       !lis_opencl_requested() || getenv("LIS_OPENCL_DEVICES"))
        return LIS_ERR_ILL_ARG;
    lis_opencl_session=calloc(1,sizeof(*lis_opencl_session));
    if(!lis_opencl_session) return LIS_OUT_OF_MEMORY;
    memset(lis_opencl_session_totals,0,sizeof(lis_opencl_session_totals));
    return LIS_SUCCESS;
}

LIS_INT lis_opencl_session_get_stats(uint64_t *solves,uint64_t *csr_uploads,
    uint64_t *sell_builds,uint64_t *sell_refreshes,uint64_t *sell_launches,
    uint64_t *sell_fallbacks)
{
    uint64_t *out[]={solves,csr_uploads,sell_builds,sell_refreshes,sell_launches,sell_fallbacks};
    int i;
    if(!lis_opencl_session || lis_opencl_current_scope || lis_opencl_suspended)
        return LIS_ERR_ILL_ARG;
    for(i=0;i<6;++i) if(out[i]) *out[i]=lis_opencl_session_totals[i];
    return LIS_SUCCESS;
}

LIS_INT lis_opencl_session_end(void)
{
    if(!lis_opencl_session || lis_opencl_current_scope || lis_opencl_suspended)
        return LIS_ERR_ILL_ARG;
    lis_opencl_state_destroy(&lis_opencl_session->state);
    lis_opencl_multi_destroy(&lis_opencl_session->multi);
    free(lis_opencl_session);
    lis_opencl_session=NULL;
    memset(lis_opencl_session_totals,0,sizeof(lis_opencl_session_totals));
    return LIS_SUCCESS;
}
#endif

void *lis_opencl_solve_begin(void)
{
    lis_opencl_scope *scope;
    if (!lis_opencl_requested()) {
        if (!lis_opencl_current_scope && !lis_opencl_suspended) return NULL;
        ++lis_opencl_suspended;
        return &lis_opencl_suspended_token;
    }
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
    {
        const char *fail=getenv("LIS_OPENCL_TEST_SCOPE_FAIL");
        if(fail && !strcmp(fail,"1")) {
            ++lis_opencl_suspended;
            return &lis_opencl_suspended_token;
        }
    }
#endif
#ifndef USE_MPI
    if(lis_opencl_session && !lis_opencl_current_scope && !getenv("LIS_OPENCL_DEVICES")) {
        scope=lis_opencl_session;
        /* A rejected trial disables only that solve. Never retain failed
         * resources or a previous solve's CPU-only decision. */
        if(scope->state.disabled) lis_opencl_state_destroy(&scope->state);
        scope->cpu_only_spmv=0;
        scope->previous=NULL;
        lis_opencl_current_scope=scope;
        return scope;
    }
#endif
    scope=calloc(1,sizeof(*scope));
    if (!scope) {
        ++lis_opencl_suspended;
        return &lis_opencl_suspended_token;
    }
    scope->previous = lis_opencl_current_scope;
    lis_opencl_current_scope = scope;
    return scope;
}

static void lis_opencl_report_spmv(const lis_opencl_state *state)
{
    if(lis_opencl_verbose() && (state->spmv_scalar_calls || state->spmv_group_calls))
        fprintf(stderr,"LIS OpenCL: SpMV launches scalar=%zu group=%zu local=%zu, CSR uploads=%zu\n",
            state->spmv_scalar_calls,state->spmv_group_calls,
            state->spmv_local,state->matrix_uploads);
    if(lis_opencl_verbose() && (state->sell_calls || state->sell_fallbacks))
        fprintf(stderr,"LIS OpenCL: SELL launches=%zu builds=%zu fallback=%zu C=%d sigma=%d slots=%d refreshes=%zu\n",
            state->sell_calls,state->sell_builds,state->sell_fallbacks,
            state->sell_c,state->sell_sigma,state->sell_slots,state->sell_refreshes);
    if(lis_opencl_verbose() && (state->amg.coarse_gpu_calls || state->amg.coarse_cpu_calls))
        fprintf(stderr,"LIS OpenCL: MFAMG coarse launches gpu=%zu cpu=%zu\n",
            state->amg.coarse_gpu_calls,state->amg.coarse_cpu_calls);
    if(lis_opencl_verbose() && state->subgroup_policy)
        fprintf(stderr,"LIS OpenCL: subgroup reductions dot=%zu pair=%zu fallback=%zu\n",
            state->subgroup_dot_calls,state->subgroup_pair_calls,state->subgroup_fallbacks);
    if(lis_opencl_verbose() && state->ilu.ready) {
        const char *fmt=state->ilu.tri[0].mode==2?"fp16":state->ilu.tri[0].mode==1?"fp32":"fp64";
        fprintf(stderr,"LIS OpenCL: ILU storage %s L=%zu U=%zu bytes (values only)\n",fmt,
            state->ilu.tri[0].coeff_bytes,state->ilu.tri[1].coeff_bytes);
    }
    if(lis_opencl_verbose() && state->ilu.cmd_policy)
        fprintf(stderr,"LIS OpenCL: ILU command buffer records=%zu replays=%zu kernels=%zu fallback=%zu busy=%zu\n",
            state->ilu.cmd_records,state->ilu.cmd_replays,state->ilu.cmd_kernels,
            state->ilu.cmd_fallbacks,state->ilu.cmd_busy);
    if(lis_opencl_verbose() && state->amg.cmd_policy)
        fprintf(stderr,"LIS OpenCL: MFAMG command buffer records=%zu replays=%zu kernels=%zu fallback=%zu busy=%zu\n",
            state->amg.cmd_records,state->amg.cmd_replays,state->amg.cmd_kernels,
            state->amg.cmd_fallbacks,state->amg.cmd_busy);
    if(lis_opencl_verbose() && (state->amg.star_calls || state->amg.sparse_calls))
        fprintf(stderr,"LIS OpenCL: MFAMG terminal star=%zu sparse=%zu\n",
            state->amg.star_calls,state->amg.sparse_calls);
}

void lis_opencl_solve_end(void *token)
{
    lis_opencl_scope *scope;
    if(token==&lis_opencl_suspended_token) {
        if(lis_opencl_suspended) --lis_opencl_suspended;
        return;
    }
    scope=token;
    if (lis_opencl_suspended || !scope || scope != lis_opencl_current_scope) return;
    lis_opencl_current_scope = scope->previous;
    lis_opencl_report_spmv(&scope->state);
#ifndef USE_MPI
    if(scope==lis_opencl_session) {
        lis_opencl_state *s=&scope->state;
        uint64_t delta[]={1,s->matrix_uploads,s->sell_builds,s->sell_refreshes,
                          s->sell_calls,s->sell_fallbacks};
        int i;
        for(i=0;i<6;++i) {
            uint64_t old=lis_opencl_session_totals[i];
            lis_opencl_session_totals[i]=delta[i]>UINT64_MAX-old?UINT64_MAX:old+delta[i];
        }
        /* No borrowed preconditioner context, pending command, or stale
         * factors may survive a solve. Retain only owned core resources. */
        if(s->disabled || (s->queue && s->cl.clFinish(s->queue)!=CL_SUCCESS))
            lis_opencl_state_destroy(s);
        else {
            lis_opencl_ilu_destroy(s);
            lis_opencl_amg_destroy(s);
            s->matrix_uploads=0;
            s->sell_calls=s->sell_builds=s->sell_refreshes=s->sell_fallbacks=0;
            s->spmv_scalar_calls=s->spmv_group_calls=0;
            s->dot_pair_calls=0;
            s->subgroup_dot_calls=s->subgroup_pair_calls=s->subgroup_fallbacks=0;
        }
        scope->cpu_only_spmv=0;
        return;
    }
#endif
    lis_opencl_state_destroy(&scope->state);
#ifndef USE_MPI
    lis_opencl_multi_destroy(&scope->multi);
#endif
    free(scope);
}

#ifndef USE_MPI /* Fully resident Krylov is serial only. */
extern int lis_opencl_mfamg_export(LIS_SOLVER,lis_opencl_mfamg_view *);
extern int lis_opencl_half_ilu_export(LIS_PRECON,uint16_t ***,uint16_t ***,
                                      const int16_t **,const int16_t **);
static int lis_opencl_krylov_requested(int method)
{
    const char *enabled = getenv(method == 0 ? "LIS_OPENCL_CG" :
        method == 1 ? "LIS_OPENCL_BICGSTAB" : "LIS_OPENCL_GMRES");
    return lis_opencl_requested() && !getenv("LIS_OPENCL_DEVICES") && enabled && !strcmp(enabled,"1");
}

/* Keep native initial/final certification and rejected trials on CPU. */
static void lis_opencl_krylov_prepare(int method)
{
    if (lis_opencl_current_scope && lis_opencl_krylov_requested(method))
        lis_opencl_current_scope->cpu_only_spmv = 1;
}

void lis_opencl_cg_prepare(void) { lis_opencl_krylov_prepare(0); }
void lis_opencl_bicgstab_prepare(void) { lis_opencl_krylov_prepare(1); }
void lis_opencl_gmres_prepare(void) { lis_opencl_krylov_prepare(2); }

/* Called only after the native initial-residual helper succeeded. */
static int lis_opencl_try_krylov(LIS_SOLVER solver, LIS_VECTOR r, int method)
{
    LIS_MATRIX A = solver->A;
    lis_opencl_state *state;
    const double *diagonal = NULL;
    const char *name = method == 0 ? "CG" : method == 1 ? "BiCGSTAB" :
        method == 2 ? "GMRES" : "FGMRES";
    int iter, precon, accepted, ilu, amg, budget;
    double resid;
    if (!lis_opencl_krylov_requested(method) ||
        !lis_opencl_current_scope || !A || !r || !solver->x || !solver->b ||
        !solver->precon ||
        solver->options[LIS_OPTIONS_SCALE] != LIS_SCALE_NONE ||
        solver->options[LIS_OPTIONS_OUTPUT] != LIS_PRINT_NONE ||
        solver->options[LIS_OPTIONS_MAXITER_NO_IMP] != 0 ||
        (solver->options[LIS_OPTIONS_CONV_COND] != LIS_CONV_COND_NRM2_R &&
         solver->options[LIS_OPTIONS_CONV_COND] != LIS_CONV_COND_NRM2_B) ||
        (method == 1 && solver->options[LIS_OPTIONS_INIT_SHADOW_RESID] == LIS_RANDOM) ||
        solver->monitor || solver->convergence || solver->nullspace_dim ||
        solver->left_nullspace_dim || solver->near_nullspace_dim ||
        solver->precision != LIS_PRECISION_DOUBLE ||
        A->matrix_type != LIS_MATRIX_CSR || A->is_splited || A->np != A->n ||
        solver->x->n != A->n || solver->b->n != A->n || r->n != A->n)
        return 0;
    budget=lis_opencl_trial_budget(solver->options[LIS_OPTIONS_MAXITER],getenv("LIS_OPENCL_TRIAL_MAXITER"));
    if(!budget) {
        if(lis_opencl_verbose()) fprintf(stderr,"LIS OpenCL: invalid trial budget; using CPU\n");
        return 0;
    }
    precon = solver->options[LIS_OPTIONS_PRECON];
    ilu = precon == LIS_PRECON_TYPE_ILU || precon == LIS_PRECON_TYPE_ILUT;
    amg = precon == LIS_PRECON_TYPE_MFAMG;
    if (precon != solver->precon->precon_type ||
        (precon != LIS_PRECON_TYPE_NONE && precon != LIS_PRECON_TYPE_JACOBI && !ilu && !amg) ||
        (precon != LIS_PRECON_TYPE_NONE && solver->options[LIS_OPTIONS_ADDS]) ||
        (ilu && method == 0) || (amg && method != 3)) return 0;
    if (precon == LIS_PRECON_TYPE_JACOBI) {
        if (!solver->precon->D || solver->precon->D->n != A->n ||
            !solver->precon->D->value) return 0;
        diagonal = solver->precon->D->value;
    }
    state = &lis_opencl_current_scope->state;
    if (state->disabled) return 0;
    if (ilu) {
        LIS_PRECON pc=solver->precon;
        uint16_t **hl=NULL,**hu=NULL;
        const int16_t *sl=NULL,*su=NULL;
        int fp32=!!(pc->ilutp_fp32_l || pc->ilutp_fp32_u);
#ifdef _OPENMP
        /* Preserve the native serial triangular semantics. */
        if (omp_get_max_threads()!=1) return 0;
#endif
        if (!pc->L || !pc->U || !pc->D || pc->L->n!=A->n ||
            pc->U->n!=A->n || pc->D->n!=A->n ||
            pc->L->bs!=1 || pc->U->bs!=1 ||
            pc->ilut_ras ||
            (fp32 && (!pc->ilutp_fp32_l || !pc->ilutp_fp32_u || !pc->ilut_perm || pc->half)) ||
            (pc->half && pc->ilutp_colperm && pc->ilutp_symbolic_factor) ||
            pc->ilut_apply_active || solver->ilut_schur ||
            (pc->ilutp_symbolic_factor && !pc->ilutp_symbolic_valid))
            return 0;
        if (pc->half && !lis_opencl_half_ilu_export(pc,&hl,&hu,&sl,&su)) return 0;
        if (!lis_opencl_ilu_setup_packed(state,A->n,
            pc->L->nnz,pc->L->index,pc->L->value,
            pc->U->nnz,pc->U->index,pc->U->value,pc->D->value,
            pc->ilut_perm,pc->ilutp_colperm,pc->ilut_row_scale,pc->ilut_col_scale,
            pc->ilutp_fp32_l,pc->ilutp_fp32_u,hl,hu,sl,su)) {
            lis_opencl_state_destroy(state);
            state->disabled=1;
            return 0;
        }
    }
    if (amg) {
        lis_opencl_mfamg_view view;
        if (!lis_opencl_mfamg_export(solver,&view)) return 0;
        if (!lis_opencl_amg_setup(state,&view)) {
            lis_opencl_state_destroy(state);
            state->disabled=1;
            return 0;
        }
    }
    if (method >= 2)
        accepted = lis_opencl_gmres_trial(state,A->n,A->nnz,A->ptr,A->index,A->value,
            solver->b->value,r->value,diagonal,solver->x->value,solver->bnrm,
            solver->tol,budget,
            solver->options[LIS_OPTIONS_RESTART],&iter,&resid);
    else
        accepted = lis_opencl_krylov_trial(state,method,A->n,A->nnz,A->ptr,A->index,A->value,
            solver->b->value,r->value,diagonal,solver->x->value,solver->bnrm,
            solver->tol,budget,&iter,&resid);
    if (!accepted) {
        lis_opencl_state_destroy(state);
        state->disabled = 1;
        if (lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: %s trial rejected; retrying on CPU (GPU budget=%d)\n",name,budget);
        return 0;
    }
    solver->retcode = LIS_SUCCESS;
    solver->iter = iter;
    solver->resid = resid;
    solver->ptime = 0.0;
    ++lis_opencl_certifications;
    if (lis_opencl_verbose())
        fprintf(stderr,"LIS OpenCL: resident %s certified in %d iterations\n",name,iter);
    return 1;
}

int lis_opencl_try_cg(LIS_SOLVER solver,LIS_VECTOR r)
{ return lis_opencl_try_krylov(solver,r,0); }

int lis_opencl_try_bicgstab(LIS_SOLVER solver,LIS_VECTOR r)
{ return lis_opencl_try_krylov(solver,r,1); }

int lis_opencl_try_gmres(LIS_SOLVER solver,LIS_VECTOR r,int flexible)
{ return lis_opencl_try_krylov(solver,r,flexible ? 3 : 2); }

#else /* USE_MPI: collective resident Krylov */
#include "lis_opencl_mpi.h"

static int lis_opencl_mpi_requested(int method)
{
    const char *enabled=getenv(method==0?"LIS_OPENCL_MPI_CG":method==1?"LIS_OPENCL_MPI_BICGSTAB":"LIS_OPENCL_MPI_GMRES");
    return lis_opencl_requested() && enabled && !strcmp(enabled,"1");
}

static void lis_opencl_mpi_prepare(int method)
{
    if(lis_opencl_current_scope && lis_opencl_mpi_requested(method))
        lis_opencl_current_scope->cpu_only_spmv=1;
}

static int lis_opencl_try_mpi_krylov(LIS_SOLVER solver,LIS_VECTOR r,int method)
{
    LIS_MATRIX A=solver->A;
    lis_opencl_state *state=lis_opencl_current_scope?&lis_opencl_current_scope->state:NULL;
    const double *diagonal=NULL;
    int precon=solver->options[LIS_OPTIONS_PRECON],iter,ok,votes[7],all[7],budget;
    double resid;
    const char *name=method==0?"CG":method==1?"BiCGSTAB":method==2?"GMRES":"FGMRES";
    /* All ranks enter the eligibility vote even when their environment
     * differs or a local scope allocation failed. */
    ok=lis_opencl_mpi_requested(method) && state && !state->disabled &&
        r && solver->x && solver->b && solver->precon &&
        solver->options[LIS_OPTIONS_SCALE]==LIS_SCALE_NONE &&
        solver->options[LIS_OPTIONS_OUTPUT]==LIS_PRINT_NONE &&
        !solver->options[LIS_OPTIONS_MAXITER_NO_IMP] &&
        (solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_R ||
         solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_B) &&
        (method!=1 || solver->options[LIS_OPTIONS_INIT_SHADOW_RESID]!=LIS_RANDOM) &&
        !solver->monitor && !solver->convergence && !solver->nullspace_dim &&
        !solver->left_nullspace_dim && !solver->near_nullspace_dim &&
        solver->precision==LIS_PRECISION_DOUBLE &&
        A->matrix_type==LIS_MATRIX_CSR && !A->is_splited &&
        A->np>=A->n && solver->x->n==A->n && solver->b->n==A->n && r->n==A->n &&
        solver->precon->precon_type==precon &&
        (precon==LIS_PRECON_TYPE_NONE ||
         (precon==LIS_PRECON_TYPE_JACOBI && !solver->options[LIS_OPTIONS_ADDS]));
    if(ok && precon==LIS_PRECON_TYPE_JACOBI) {
        ok=solver->precon->D && solver->precon->D->n==A->n && solver->precon->D->value;
        if(ok) diagonal=solver->precon->D->value;
    }
    budget=lis_opencl_trial_budget(solver->options[LIS_OPTIONS_MAXITER],getenv("LIS_OPENCL_TRIAL_MAXITER"));
    ok=ok && budget>0;
    votes[0]=!!ok;votes[1]=!lis_opencl_mpi_requested(method);
    votes[2]=method;votes[3]=-method;
    votes[4]=ok?precon:0;votes[5]=ok?-precon:0;
    votes[6]=budget;
    if(MPI_Allreduce(votes,all,7,MPI_INT,MPI_MIN,A->comm)!=MPI_SUCCESS) return 0;
    budget=all[6];
    if(!all[1] && !lis_opencl_suspended && lis_opencl_current_scope)
        lis_opencl_current_scope->cpu_only_spmv=1;
    if(!all[0] || all[2]!=-all[3] || all[4]!=-all[5]) return 0;
    if(!(method>=2?lis_opencl_mpi_gmres_trial(state,solver,r,method,diagonal,budget,&iter,&resid):
        lis_opencl_mpi_krylov_trial(state,solver,r,method,diagonal,budget,&iter,&resid))) {
        lis_opencl_state_destroy(state);state->disabled=1;
        if(lis_opencl_verbose())
            fprintf(stderr,"LIS OpenCL: MPI resident %s rejected; collective CPU fallback rank=%d (GPU budget=%d)\n",name,(int)A->my_rank,budget);
        return 0;
    }
    solver->retcode=LIS_SUCCESS;solver->iter=iter;solver->resid=resid;solver->ptime=0;
    return 1;
}
void lis_opencl_cg_prepare(void) { lis_opencl_mpi_prepare(0); }
void lis_opencl_bicgstab_prepare(void) { lis_opencl_mpi_prepare(1); }
void lis_opencl_gmres_prepare(void) { lis_opencl_mpi_prepare(2); }
int lis_opencl_try_cg(LIS_SOLVER s,LIS_VECTOR r) { return lis_opencl_try_mpi_krylov(s,r,0); }
int lis_opencl_try_bicgstab(LIS_SOLVER s,LIS_VECTOR r) { return lis_opencl_try_mpi_krylov(s,r,1); }
int lis_opencl_try_gmres(LIS_SOLVER s,LIS_VECTOR r,int flexible) { return lis_opencl_try_mpi_krylov(s,r,flexible?3:2); }

#endif /* USE_MPI */

static int lis_opencl_dispatch_csr(LIS_MATRIX A, const LIS_SCALAR *x,
                                   LIS_SCALAR *y)
{
    lis_opencl_state temporary = {0};
    lis_opencl_state *state;
    int ok;
    if (!lis_opencl_requested() || A->is_splited || A->np < A->n ||
        (lis_opencl_current_scope && lis_opencl_current_scope->cpu_only_spmv))
        return 0;
#ifdef USE_MPI
    /* A failed scope allocation must not start a new device during a CG trial. */
    if (!lis_opencl_current_scope && (lis_opencl_mpi_requested(0) || lis_opencl_mpi_requested(1) || lis_opencl_mpi_requested(2))) return 0;
#endif
    #ifndef USE_MPI
    {
        const char *devices=getenv("LIS_OPENCL_DEVICES");
        if(devices) {
            lis_opencl_multi temp={0};
            lis_opencl_multi *multi=lis_opencl_current_scope?&lis_opencl_current_scope->multi:&temp;
            if(A->np!=A->n) return 0;
            ok=lis_opencl_multi_spmv(multi,A->n,A->nnz,A->ptr,A->index,A->value,x,y,devices);
            if(!lis_opencl_current_scope) lis_opencl_multi_destroy(&temp);
            return ok;
        }
    }
    #endif
    state = lis_opencl_current_scope ? &lis_opencl_current_scope->state : &temporary;
    ok = lis_opencl_csr_spmv_local(state, A->n, A->np, A->nnz, A->ptr,
                                     A->index, A->value, x, y);
    if (ok && lis_opencl_verbose() && !lis_opencl_current_scope)
        fprintf(stderr,"LIS OpenCL: local CSR SpMV completed\n");
    if (!lis_opencl_current_scope) {
        lis_opencl_report_spmv(&temporary);
        lis_opencl_state_destroy(&temporary);
    }
    return ok;
}
#endif

#if !defined(LIS_OPENCL_CSR_ENABLED) || defined(USE_MPI)
/* Stable link interface in builds that cannot retain a serial session. */
LIS_INT lis_opencl_session_begin(void) { return LIS_ERR_NOT_IMPLEMENTED; }
LIS_INT lis_opencl_session_end(void) { return LIS_ERR_NOT_IMPLEMENTED; }
LIS_INT lis_opencl_session_get_stats(uint64_t *a,uint64_t *b,uint64_t *c,
    uint64_t *d,uint64_t *e,uint64_t *f)
{
    (void)a;(void)b;(void)c;(void)d;(void)e;(void)f;
    return LIS_ERR_NOT_IMPLEMENTED;
}
#endif

void lis_matvec_csr(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
	LIS_INT	i,j;
	LIS_INT	n;
	LIS_INT	is,ie;
	LIS_INT	j0;
	LIS_INT	*jj0;
	LIS_SCALAR *vv0;
	LIS_SCALAR t0;

	n     = A->n;
#ifdef LIS_OPENCL_CSR_ENABLED
	/* A failed offload leaves y untouched for the CPU path. */
	if (lis_opencl_dispatch_csr(A, x, y)) return;
#endif
	if( A->is_splited )
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j,is,ie,j0,t0)
		#endif
		for(i=0;i<n;i++)
		{
			t0  = A->D->value[i]*x[i];

			is = A->L->ptr[i];
			ie = A->L->ptr[i+1];
			for(j=is;j<ie-0;j+=1)
			{
				j0  = A->L->index[j+0];
				t0 += A->L->value[j+ 0]*x[j0];
			}
			is = A->U->ptr[i];
			ie = A->U->ptr[i+1];
			for(j=is;j<ie-0;j+=1)
			{
				j0  = A->U->index[j+0];
				t0 += A->U->value[j+ 0]*x[j0];
			}
			y[i] = t0;
		}
	}
	else
	{
		jj0 = A->index;
		vv0 = A->value;
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j,is,ie,j0,t0)
		#endif
		for(i=0;i<n;i++)
		{
			t0  = 0;

			is = A->ptr[i];
			ie = A->ptr[i+1];
			for(j=is;j<ie-0;j+=1)
			{
				j0 = jj0[j+0];
				t0 += vv0[j+ 0]*x[j0];
			}
			y[i] = t0;
		}
	}
}

#ifdef _OPENMP
/* Allocation-free serial fallback for transpose SpMV, used when the
 * OpenMP thread-private reduction buffer cannot safely be allocated. */
static void
lis_matvech_csr_serial_fallback(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
    LIS_INT i,j,js,je,jj;
    LIS_INT n=A->n,np=A->np;
    LIS_SCALAR t;
    if(A->is_splited)
    {
        for(i=0;i<np;i++) y[i]=conj(A->D->value[i])*x[i];
        for(i=0;i<n;i++)
        {
            t=x[i];
            js=A->L->ptr[i]; je=A->L->ptr[i+1];
            for(j=js;j<je;j++)
            {
                jj=A->L->index[j];
                y[jj]+=conj(A->L->value[j])*t;
            }
            js=A->U->ptr[i]; je=A->U->ptr[i+1];
            for(j=js;j<je;j++)
            {
                jj=A->U->index[j];
                y[jj]+=conj(A->U->value[j])*t;
            }
        }
    }
    else
    {
        for(i=0;i<np;i++) y[i]=(LIS_SCALAR)0.0;
        for(i=0;i<n;i++)
        {
            t=x[i];
            js=A->ptr[i]; je=A->ptr[i+1];
            for(j=js;j<je;j++)
            {
                jj=A->index[j];
                y[jj]+=conj(A->value[j])*t;
            }
        }
    }
}

static LIS_SCALAR *
lis_matvech_csr_thread_scratch(LIS_INT nthreads,LIS_INT np)
{
    size_t threads,rows;
    if(nthreads<=0 || np<=0) return NULL;
    threads=(size_t)nthreads;
    rows=(size_t)np;
    /* The allocation and the legacy k*np/j*np index arithmetic need
     * separate bounds: size_t may be wider than LIS_INT. */
    if(threads>SIZE_MAX/rows ||
       threads*rows>SIZE_MAX/sizeof(LIS_SCALAR) ||
       threads>(sizeof(LIS_INT)<=sizeof(int) ?
                (size_t)INT_MAX/rows : (size_t)LLONG_MAX/rows))
        return NULL;
    return (LIS_SCALAR *)lis_malloc(
        threads*rows*sizeof(LIS_SCALAR),"lis_matvech_csr::w");
}

#endif /* _OPENMP */

void lis_matvech_csr(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
	LIS_INT i,j,js,je,jj;
	LIS_INT n,np;
	LIS_SCALAR t;
	#ifdef _OPENMP
		LIS_INT k,nprocs;
		LIS_SCALAR *w;
	#endif

	n    = A->n;
	np   = A->np;
#ifdef _OPENMP
	/* With one worker, unsplit CSR can use the existing serial scatter
	 * order without scratch allocation, memset or a parallel region.
	 * Split CSR intentionally keeps its established OpenMP path. */
	if(!A->is_splited && omp_get_max_threads()==1)
	{
		lis_matvech_csr_serial_fallback(A,x,y);
		return;
	}
#endif
	if( A->is_splited )
	{
		#ifdef _OPENMP
			nprocs = omp_get_max_threads();
			w = lis_matvech_csr_thread_scratch(nprocs,np);
			if(w==NULL)
			{
				fprintf(stderr,"LIS CSR transpose SpMV: OpenMP scratch unavailable; using serial fallback\n");
				lis_matvech_csr_serial_fallback(A,x,y);
				return;
			}
			#pragma omp parallel private(i,j,js,je,t,jj,k)
			{
				k = omp_get_thread_num();
				#pragma omp for
				for(j=0;j<nprocs;j++)
				{
					memset( &w[j*np], 0, np*sizeof(LIS_SCALAR) );
				}
				#pragma omp for 
				for(i=0; i<n; i++)
				{
					js = A->L->ptr[i];
					je = A->L->ptr[i+1];
					t = x[i];
					for(j=js;j<je;j++)
					{
						jj  = k*np+A->L->index[j];
						w[jj] += conj(A->L->value[j]) * t;
					}
					js = A->U->ptr[i];
					je = A->U->ptr[i+1];
					for(j=js;j<je;j++)
					{
						jj  = k*np+A->U->index[j];
						w[jj] += conj(A->U->value[j]) * t;
					}
				}
				#pragma omp for 
				for(i=0;i<np;i++)
				{
					t = 0.0;
					for(j=0;j<nprocs;j++)
					{
						t += w[j*np+i];
					}
					y[i] = conj(A->D->value[i]) * x[i] + t;
				}
			}
			lis_free(w);
		#else
			for(i=0; i<np; i++)
			{
				y[i] = conj(A->D->value[i]) * x[i];
			}
			for(i=0; i<n; i++)
			{
				js = A->L->ptr[i];
				je = A->L->ptr[i+1];
				t = x[i];
				for(j=js;j<je;j++)
				{
					jj  = A->L->index[j];
					y[jj] += conj(A->L->value[j]) * t;
				}
			}
			for(i=0; i<n; i++)
			{
				js = A->U->ptr[i];
				je = A->U->ptr[i+1];
				t = x[i];
				for(j=js;j<je;j++)
				{
					jj  = A->U->index[j];
					y[jj] += conj(A->U->value[j]) * t;
				}
			}
		#endif
	}
	else
	{
		#ifdef _OPENMP
			nprocs = omp_get_max_threads();
			w = lis_matvech_csr_thread_scratch(nprocs,np);
			if(w==NULL)
			{
				fprintf(stderr,"LIS CSR transpose SpMV: OpenMP scratch unavailable; using serial fallback\n");
				lis_matvech_csr_serial_fallback(A,x,y);
				return;
			}
			#pragma omp parallel private(i,j,js,je,t,jj,k)
			{
				k = omp_get_thread_num();
				#pragma omp for
				for(j=0;j<nprocs;j++)
				{
					memset( &w[j*np], 0, np*sizeof(LIS_SCALAR) );
				}
				#pragma omp for 
				for(i=0; i<n; i++)
				{
					js = A->ptr[i];
					je = A->ptr[i+1];
					t = x[i];
					for(j=js;j<je;j++)
					{
						jj  = k*np+A->index[j];
						w[jj] += conj(A->value[j]) * t;
					}
				}
				#pragma omp for 
				for(i=0;i<np;i++)
				{
					t = 0.0;
					for(j=0;j<nprocs;j++)
					{
						t += w[j*np+i];
					}
					y[i] = t;
				}
			}
			lis_free(w);
		#else
			for(i=0; i<np; i++)
			{
				y[i] = 0.0;
			}
			for(i=0; i<n; i++)
			{
				js = A->ptr[i];
				je = A->ptr[i+1];
				t = x[i];
				for(j=js;j<je;j++)
				{
					jj  = A->index[j];
					y[jj] += conj(A->value[j]) * t;
				}
			}
		#endif
	}
}


