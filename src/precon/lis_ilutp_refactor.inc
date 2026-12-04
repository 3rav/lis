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
    int fp32;
    float **lf, **uf;
} *LIS_ILUTP_REUSE;

#include <float.h>
/* Experimental resident binary32 L/U storage. Pivot reciprocals and all
 * arithmetic remain FP64. Packing is only allowed in attached symbolic
 * reuse state. Refresh invalidates old factors before unpack/reallocation.
 */
static void reuse_free_fp32(LIS_ILUTP_REUSE c)
{
    LIS_INT i;
    if(!c)return;
    for(i=0;i<c->n;i++) {
        if(c->lf)free(c->lf[i]);
        if(c->uf)free(c->uf[i]);
    }
    free(c->lf);free(c->uf);c->lf=NULL;c->uf=NULL;
}
static LIS_INT reuse_pack_fp32(LIS_ILUTP_REUSE c,LIS_PRECON p)
{
    LIS_INT i,k,side;
    if(!c||!c->fp32)return LIS_SUCCESS;
    if(c->lf||c->uf)return LIS_ERR_ILL_ARG;
    c->lf=calloc((size_t)c->n,sizeof(*c->lf));
    c->uf=calloc((size_t)c->n,sizeof(*c->uf));
    if(!c->lf||!c->uf)return LIS_OUT_OF_MEMORY;
    for(side=0;side<2;side++) {
        LIS_MATRIX_ILU m=side?p->U:p->L;float **f=side?c->uf:c->lf;
        for(i=0;i<c->n;i++)if(m->nnz[i]) {
            f[i]=malloc((size_t)m->nnz[i]*sizeof(*f[i]));
            if(!f[i])return LIS_OUT_OF_MEMORY;
            for(k=0;k<m->nnz[i];k++) {
                double d=m->value[i][k];
                if(!isfinite(d)||fabs(d)>FLT_MAX)return LIS_BREAKDOWN;
                f[i][k]=(float)d;
            }
            free(m->value[i]);m->value[i]=NULL;
        }
    }
    return LIS_SUCCESS;
}
/* Internal diagnostic accessor for regression tests; not an installed API. */
LIS_SCALAR lis_ilutp_experiment_value(LIS_PRECON p,int upper,LIS_INT i,LIS_INT k)
{
    LIS_MATRIX_ILU m; LIS_ILUTP_REUSE c;
    if(!p||!p->ilutp_symbolic_valid)return NAN;
    m=upper?p->U:p->L; c=p->ilutp_reuse;
    if(!m||i<0||i>=m->n||k<0||k>=m->nnz[i])return NAN;
    if(c&&c->fp32) {
        float **f=upper?c->uf:c->lf;
        return f&&f[i]?(LIS_SCALAR)f[i][k]:NAN;
    }
    return m->value[i]?m->value[i][k]:NAN;
}
static LIS_INT reuse_restore_fp64(LIS_ILUTP_REUSE c,LIS_PRECON p)
{
    LIS_INT i,side;
    if(!c||!c->fp32)return LIS_SUCCESS;
    if(!c->lf||!c->uf)return LIS_ERR_ILL_ARG;
    /* Old values are invalid: release them, then allocate fresh FP64 rows.
     * Numeric refresh overwrites every row in dependency order. */
    reuse_free_fp32(c);
    for(side=0;side<2;side++) {
        LIS_MATRIX_ILU m=side?p->U:p->L;
        for(i=0;i<c->n;i++)if(m->nnz[i]) {
            if(m->value[i])return LIS_ERR_ILL_ARG;
            m->value[i]=malloc((size_t)m->nnz[i]*sizeof(*m->value[i]));
            if(!m->value[i])return LIS_OUT_OF_MEMORY;
        }
    }
    return LIS_SUCCESS;
}

/* Experimental level scheduling for fixed-pattern numeric LU refresh.
 * Rows of one level are independent because all their strict-lower
 * dependencies belong to earlier levels. Scratch is private per worker.
 */
#if defined(_OPENMP)
static LIS_INT reuse_level_refresh(LIS_MATRIX A,LIS_PRECON p,const LIS_INT *inv,int threads)
{
    LIS_INT n=A->n,i,j,k,level,nlevels=0,err=LIS_SUCCESS;
    LIS_INT *levels=NULL,*offset=NULL,*rows=NULL,*cursor=NULL;
    LIS_SCALAR *scratch=NULL;
    if(threads<2||threads>64||n<=0||
       (size_t)n>SIZE_MAX/sizeof(*scratch)/(size_t)threads) return LIS_ERR_ILL_ARG;
    levels=malloc((size_t)n*sizeof(*levels));
    offset=calloc((size_t)n+1,sizeof(*offset));
    rows=malloc((size_t)n*sizeof(*rows));
    cursor=malloc((size_t)n*sizeof(*cursor));
    scratch=calloc((size_t)n*(size_t)threads,sizeof(*scratch));
    if(!levels||!offset||!rows||!cursor||!scratch){err=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<n;i++) {
        level=0;
        for(k=0;k<p->L->nnz[i];k++) {
            j=p->L->index[i][k];
            if(j<0||j>=i){err=LIS_ERR_ILL_ARG;goto done;}
            if(levels[j]+1>level)level=levels[j]+1;
        }
        levels[i]=level;offset[level+1]++;
        if(level+1>nlevels)nlevels=level+1;
    }
    for(i=0;i<nlevels;i++){offset[i+1]+=offset[i];cursor[i]=offset[i];}
    for(i=0;i<n;i++)rows[cursor[levels[i]]++]=i;
    for(level=0;level<nlevels;level++) {
        LIS_INT start=offset[level],end=offset[level+1],q;
        int failed=0;
        /* Narrow levels run serially to avoid fork/join overhead. */
        if(end-start<2*threads) {
            for(q=start;q<end;q++) {
                err=lis_ilutp_numeric_row(A,p->L,p->U,p->D,rows[q],scratch,p->ilut_perm,inv);
                if(err)goto done;
            }
        } else {
#pragma omp parallel for num_threads(threads) schedule(dynamic,4) reduction(max:failed)
            for(q=start;q<end;q++) {
                LIS_INT rc=lis_ilutp_numeric_row(A,p->L,p->U,p->D,rows[q],
                    scratch+(size_t)omp_get_thread_num()*(size_t)n,p->ilut_perm,inv);
                if(rc>failed)failed=rc;
            }
            if(failed){err=failed;goto done;}
        }
    }
done:
    free(levels);free(offset);free(rows);free(cursor);free(scratch);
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
    reuse_free_fp32(c);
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
    LIS_ILUTP_REUSE storage=NULL;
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
    storage=p->ilutp_reuse;
    if((err=reuse_restore_fp64(storage,p)))goto done;
    inv=malloc((size_t)n*sizeof(*inv));w=calloc((size_t)n,sizeof(*w));
    if(!inv||!w){err=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<n;i++)inv[p->ilut_perm[i]]=i;
#ifdef _OPENMP
    {
        const char *opt=getenv("LIS_EXPERIMENT_ILUTP_LEVEL_REFRESH");
        int threads=omp_get_max_threads();
        if(opt&&!strcmp(opt,"1")&&threads>1) {
            if((err=reuse_level_refresh(A,p,inv,threads)))goto done;
        } else
#endif
        for(i=0;i<n;i++)
            if((err=lis_ilutp_numeric_row(A,p->L,p->U,p->D,i,w,p->ilut_perm,inv)))goto done;
#ifdef _OPENMP
    }
#endif
    if((err=reuse_pack_fp32(storage,p)))goto done;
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
    { const char *opt=getenv("LIS_EXPERIMENT_ILUTP_FP32_REUSE");
      c->fp32=opt&&!strcmp(opt,"1"); }
    if(c->fp32) {
        LIS_INT rc=reuse_pack_fp32(c,p);
        if(rc){p->ilutp_symbolic_valid=0;return rc;}
    }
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
