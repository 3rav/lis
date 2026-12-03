/* Real native-LIS integration regression: static condensation -> LIS FGMRES
 * -> full-space reconstruction and true residual.
 *
 * Default: native FGMRES / no preconditioner, tested by `make check`.
 * Optional: ./testcondense_lis mfamg | ca-mfamg | ilutp |
 *           mfamg_ilutp | ca-mfamg_ilutp
 *
 * All matrices are generated internally; no CalculiX geometry or external
 * numerical packages are required. The internal blocks are of size 2 and 4,
 * with DOFs interleaved with the retained physical DOFs.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_condense_lis.h"
#include "lis_matrix_materialize.h"
#include "lis_precon.h"
#include "lis_esolver.h"
#include "lis_matrix_graph.h"
#include "lis_nullspace_candidates.h"

#define NP 240
#define NQ 6
#define N (NP+NQ)
#define NB 2
#define NMODES 3
#define NEXT_MODES 4

/* An optional native MFAMG+ILUTP composite is provided by upstream develop.
 * CA mode is opt-in, with partition metadata propagated to the MFAMG child. */
static int uses_mfamg(const char *profile){
    return !strcmp(profile,"mfamg") || !strcmp(profile,"ca-mfamg") ||
           !strcmp(profile,"mfamg_ilutp") || !strcmp(profile,"ca-mfamg_ilutp");
}
static int uses_contact(const char *profile){
    return !strcmp(profile,"ca-mfamg") || !strcmp(profile,"ca-mfamg_ilutp");
}

static LIS_INT qd[NQ]={4,41,82,131,187,224};
static LIS_INT bp[NB+1]={0,2,6};
static LIS_INT phys[NP], full2phys[N], internal[N];

static void make_map(void){
    LIS_INT i,k=0;
    for(i=0;i<N;i++) {internal[i]=0;full2phys[i]=-1;}
    for(i=0;i<NQ;i++)internal[qd[i]]=1;
    for(i=0;i<N;i++)if(!internal[i]){
        phys[k]=i;full2phys[i]=k++;}
}

static LIS_INT put(LIS_MATRIX a,LIS_INT i,LIS_INT j,double v){
    return lis_matrix_set_value(LIS_INS_VALUE,i,j,(LIS_SCALAR)v,a);
}

static LIS_INT build_matrix(LIS_MATRIX *a,double diagonal_shift){
    LIS_INT i,j,k,err;
    err=lis_matrix_create(LIS_COMM_WORLD,a);if(err)return err;
    err=lis_matrix_set_size(*a,0,N);if(err)return err;
    for(i=0;i<N;i++){
        err=put(*a,i,i,5.2+diagonal_shift);if(err)return err;
    }
    /* 1-D algebraic elasticity surrogate with three contact partitions. */
    for(i=0;i<NP-1;i++){
        double w=(i==79 || i==159)?-0.32:-0.75;
        err=put(*a,phys[i],phys[i+1],w);if(err)return err;
        err=put(*a,phys[i+1],phys[i],w);if(err)return err;
    }
    /* Two independent local blocks with different sizes. */
    for(k=0;k<NB;k++)for(i=bp[k];i<bp[k+1];i++)
        for(j=bp[k];j<bp[k+1];j++)if(i!=j){
            err=put(*a,qd[i],qd[j],-0.11);if(err)return err;
        }
    for(i=0;i<NQ;i++){
        /* Coupling is symmetric, but block metadata makes no such assumption. */
        LIS_INT p=(13*i+21)%NP;
        err=put(*a,qd[i],phys[p],-0.13);if(err)return err;
        err=put(*a,phys[p],qd[i],-0.13);if(err)return err;
        err=put(*a,qd[i],phys[(p+3)%NP],-0.07);if(err)return err;
        err=put(*a,phys[(p+3)%NP],qd[i],-0.07);if(err)return err;
    }
    return lis_matrix_assemble(*a);
}

/* A second nonlinear-like coefficient update, with the same CSR sparsity
 * and the same internal-DOF metadata. Crucially this function builds a NEW
 * Krylov solver and new vectors after the session's Schur was replaced;
 * no AMG or ILUTP setup is assumed reusable until LIS exposes that safely. */
static int run_update_step(lis_sc_lis_session *sc, LIS_VECTOR exact,
                            const LIS_INT labels[NP],
                            const char *profile, char *options){
    LIS_MATRIX next_a=NULL, s=NULL, old=NULL;
    LIS_VECTOR next_b=NULL,next_g=NULL,next_u=NULL,next_x=NULL;
    LIS_VECTOR modes[NEXT_MODES]={NULL,NULL,NULL,NULL};
    LIS_VECTOR full_modes[NEXT_MODES]={NULL,NULL,NULL,NULL};
    LIS_SOLVER next_solver=NULL;
    LIS_INT err=0,it=0,k;
    double rr=1;
    int failed=1;
    err=build_matrix(&next_a,0.125);if(err)goto done;
    err=lis_vector_duplicate(next_a,&next_b);if(err)goto done;
    err=lis_vector_duplicate(next_a,&next_x);if(err)goto done;
    err=lis_matvec(next_a,exact,next_b);if(err)goto done;
    old=lis_sc_lis_matrix(sc);
    if(lis_sc_lis_update(sc,next_a,NB,bp,qd,1e-13,LIS_SC_NUMERIC)!=LIS_SC_OK)goto done;
    s=lis_sc_lis_matrix(sc);
    if(!s||s==old||s->n!=NP)goto done;
    err=lis_vector_duplicate(s,&next_g);if(err)goto done;
    err=lis_vector_duplicate(s,&next_u);if(err)goto done;
    if(lis_sc_lis_rhs(sc,next_b,next_g)!=LIS_SC_OK)goto done;
    /* The partition count and near-nullspace dimension both change between
     * steps: 3 -> 4. These are application-supplied algebraic modes, never
     * inferred from DOF number or element type by the preconditioner. */
    for(k=0;k<NEXT_MODES;k++){
        err=lis_vector_duplicate(next_a,&full_modes[k]);if(err)goto done;
        err=lis_vector_duplicate(s,&modes[k]);if(err)goto done;
        for(LIS_INT i=0;i<NP;i++){
            err=lis_vector_set_value(LIS_INS_VALUE,phys[i],
                 (LIS_SCALAR)(labels[i]==k?1.0:0.0),full_modes[k]);
            if(err)goto done;
        }
    }
    if(lis_sc_lis_modes(sc,NEXT_MODES,full_modes,modes)!=LIS_SC_OK)goto done;
    err=lis_solver_create(&next_solver);if(err)goto done;
    err=lis_solver_set_option(options,next_solver);if(err)goto done;
    if(uses_mfamg(profile)){
        err=lis_solver_set_near_nullspace(next_solver,NEXT_MODES,modes);if(err)goto done;
    }
    if(uses_contact(profile)){
        err=lis_solver_set_mfamg_contact_partition(next_solver,NP,labels);if(err)goto done;
    }
    err=lis_solve(s,next_g,next_u,next_solver);if(err)goto done;
    if(lis_sc_lis_reconstruct(sc,next_u,next_b,next_x)!=LIS_SC_OK)goto done;
    if(lis_sc_lis_residual(sc,next_b,next_x,&rr)!=LIS_SC_OK||!isfinite(rr)||rr>=1e-6)goto done;
    (void)lis_solver_get_iter(next_solver,&it);
    printf("LIS updated Schur: %s PASS; n=%d, nphys=%d, true residual=%.3e, iters=%d\n",
           profile,N,NP,rr,(int)it);
    failed=0;
done:
    if(failed)fprintf(stderr,"LIS updated Schur: %s FAIL (err=%d, residual=%.3e)\n",
                      profile,(int)err,rr);
    if(next_solver)lis_solver_destroy(next_solver);
    for(k=0;k<NEXT_MODES;k++){
        if(modes[k])lis_vector_destroy(modes[k]);
        if(full_modes[k])lis_vector_destroy(full_modes[k]);
    }
    if(next_g)lis_vector_destroy(next_g);
    if(next_u)lis_vector_destroy(next_u);
    if(next_x)lis_vector_destroy(next_x);
    if(next_b)lis_vector_destroy(next_b);
    if(next_a)lis_matrix_destroy(next_a);
    return failed;
}

/* Negative contract: CA composite MUST reject absent partition metadata.
 * If the MFAMG child forgets contact-aware flags, this silently succeeds
 * and the regression fails. Valid labels are tested in the normal path. */
static int check_missing_ca_labels(LIS_MATRIX s, LIS_VECTOR g,
                                   LIS_VECTOR const modes[NMODES]){
    LIS_SOLVER probe=NULL;
    LIS_VECTOR x=NULL;
    LIS_INT err;
    int failed=1;
    char options[]= "-i fgmres -p mfamg_ilutp -mfamg_contact_aware 1 "
        "-scale none -print none -maxiter 40 -restart 20 -tol 1e-8 "
        "-ilutp_threshold 0.5 -ilut_drop 0.005 -ilut_rate 8";
    err=lis_vector_duplicate(s,&x);if(err)goto done;
    err=lis_solver_create(&probe);if(err)goto done;
    err=lis_solver_set_option(options,probe);if(err)goto done;
    err=lis_solver_set_near_nullspace(probe,NMODES,(LIS_VECTOR*)modes);
    if(err)goto done;
    /* Deliberately do NOT call lis_solver_set_mfamg_contact_partition(). */
    err=lis_solve(s,g,x,probe);
    if(!err){
        fprintf(stderr,"CA composite ERROR: accepted missing partition labels\n");
        goto done;
    }
    puts("CA composite rejects missing partition labels: PASS");
    failed=0;
done:
    if(probe)lis_solver_destroy(probe);
    if(x)lis_vector_destroy(x);
    return failed;
}

/* Native reference solve on the ORIGINAL matrix, not a second Schur solve.
 * This verifies physical residual independently of the condensation path.
 * Baseline timings in this 246x246 manufactured test are not benchmarks. */
static int run_full_reference(LIS_MATRIX A,LIS_VECTOR b,
                              lis_sc_lis_session *sc){
    LIS_SOLVER solver=NULL;
    LIS_VECTOR fullx=NULL;
    LIS_INT err,it=0;
    double relative=1.0;
    char options[]="-i fgmres -p none -scale none -print none "
                   "-maxiter 500 -restart 120 -tol 1e-8";
    int failed=1;
    err=lis_vector_duplicate(A,&fullx);if(err)goto done;
    err=lis_solver_create(&solver);if(err)goto done;
    err=lis_solver_set_option(options,solver);if(err)goto done;
    err=lis_solve(A,b,fullx,solver);if(err)goto done;
    if(lis_sc_lis_residual(sc,b,fullx,&relative)!=LIS_SC_OK ||
       !isfinite(relative)||relative>=1e-6)goto done;
    (void)lis_solver_get_iter(solver,&it);
    printf("LIS full reference: no preconditioner PASS; true residual=%.3e, iters=%d\n",
           relative,(int)it);
    failed=0;
done:
    if(failed)fprintf(stderr,"LIS full reference FAIL, error=%d, res=%.3e\n",
                      (int)err,relative);
    if(solver)lis_solver_destroy(solver);
    if(fullx)lis_vector_destroy(fullx);
    return failed;
}

static int check_managed_session(void){
    LIS_MATRIX a=NULL,next=NULL,old_s=NULL;
    LIS_VECTOR exact=NULL,b=NULL,x=NULL,r=NULL,kernel=NULL;
    LIS_SOLVER solver=NULL;
    lis_sc_solver_session *session=NULL;
    lis_sc_solver_report report;
    LIS_REAL nr,nb;
    int failed=1;

    if(build_matrix(&a,0.0) || lis_vector_duplicate(a,&exact) ||
       lis_vector_duplicate(a,&b) || lis_vector_duplicate(a,&x) ||
       lis_vector_duplicate(a,&r) || lis_vector_set_all((LIS_SCALAR)1,exact) ||
       lis_matvec(a,exact,b))goto done;
    if(lis_sc_solver_session_create(a,NB,bp,qd,1e-13,&session)!=LIS_SC_OK)
        goto done;
    solver=lis_sc_solver_session_get_solver(session);
    if(!solver || lis_solver_set_option(
        "-i fgmres -p none -scale none -print none -maxiter 500 -restart 120 -tol 1e-9 -initx_zeros false",solver))
        goto done;
    old_s=lis_sc_lis_matrix(lis_sc_solver_session_get_condensation(session));
    /* Deliberately accept the zero initial reduced iterate at a very loose
     * solver tolerance. Physical certification must still reject it, leaving
     * the caller's full output untouched. */
    if(lis_solver_set_option("-tol 2",solver) ||
       lis_vector_set_all((LIS_SCALAR)7,x) ||
       lis_sc_solver_session_solve(session,b,x,1e-7)!=LIS_SC_RESIDUAL_REJECTED ||
       lis_sc_solver_session_get_report(session,&report)!=LIS_SC_OK ||
       !report.solver_called || report.solution_committed ||
       report.solver_status!=LIS_SUCCESS || !report.full_residual_valid ||
       !(report.full_relative_residual>1e-7))
        goto done;
    {
        LIS_INT i;
        for(i=0;i<x->n;i++)if(x->value[i]!=(LIS_SCALAR)7)goto done;
    }
    if(lis_solver_set_option("-tol 1e-9",solver))goto done;
    if(lis_sc_solver_session_solve(session,b,x,1e-7)!=LIS_SC_OK ||
       lis_sc_solver_session_get_report(session,&report)!=LIS_SC_OK ||
       report.version!=LIS_SC_SOLVER_REPORT_VERSION ||
       report.struct_size!=sizeof(report) ||
       !report.solver_called || !report.solution_committed ||
       !report.full_residual_valid || report.full_relative_residual>1e-7)
        goto done;
    if(lis_sc_solver_session_get_report_ex(session,&report,
           LIS_SC_SOLVER_REPORT_V1_SIZE-1)!=LIS_SC_BAD_ARGUMENT)
        goto done;
    if(lis_sc_solver_session_update(session,a,NB,bp,qd,1e-13,LIS_SC_REUSE_ALL)!=LIS_SC_OK ||
       lis_sc_lis_matrix(lis_sc_solver_session_get_condensation(session))!=old_s ||
       lis_sc_solver_session_solve(session,b,x,1e-7)!=LIS_SC_OK)
        goto done;
    if(build_matrix(&next,0.125) || lis_matvec(next,exact,b))goto done;
    if(lis_sc_solver_session_update(session,next,NB,bp,qd,1e-13,LIS_SC_REUSE_ALL)==LIS_SC_OK ||
       lis_sc_lis_matrix(lis_sc_solver_session_get_condensation(session))!=old_s)
        goto done;
    /* Register a candidate as an exact kernel only to exercise the update
     * guard; this nonsingular fixture must never be solved with it attached. */
    if(lis_vector_duplicate(old_s,&kernel) ||
       lis_vector_set_all((LIS_SCALAR)1,kernel) ||
       lis_solver_set_nullspace(solver,1,&kernel) ||
       lis_sc_solver_session_update(session,next,NB,bp,qd,1e-13,LIS_SC_NUMERIC)!=LIS_SC_REBIND_REQUIRED ||
       lis_sc_solver_session_update(session,next,NB,bp,qd,1e-13,LIS_SC_FULL)!=LIS_SC_REBIND_REQUIRED ||
       lis_sc_lis_matrix(lis_sc_solver_session_get_condensation(session))!=old_s ||
       lis_solver_clear_nullspace(solver) ||
       lis_solver_set_left_nullspace(solver,1,&kernel) ||
       lis_sc_solver_session_update(session,next,NB,bp,qd,1e-13,LIS_SC_NUMERIC)!=LIS_SC_REBIND_REQUIRED ||
       lis_sc_solver_session_update(session,next,NB,bp,qd,1e-13,LIS_SC_FULL)!=LIS_SC_REBIND_REQUIRED ||
       lis_sc_lis_matrix(lis_sc_solver_session_get_condensation(session))!=old_s ||
       lis_solver_clear_left_nullspace(solver))
        goto done;
    if(lis_sc_solver_session_update(session,next,NB,bp,qd,1e-13,LIS_SC_NUMERIC)!=LIS_SC_OK ||
       lis_sc_lis_matrix(lis_sc_solver_session_get_condensation(session))==old_s ||
       lis_sc_solver_session_get_report(session,&report)==LIS_SC_OK)
        goto done;
    if(lis_vector_set_all((LIS_SCALAR)7,x) ||
       lis_sc_solver_session_solve(session,b,x,-1)!=LIS_SC_BAD_ARGUMENT ||
       lis_sc_solver_session_get_report(session,&report)!=LIS_SC_OK ||
       report.solver_called || report.solution_committed ||
       x->value[0]!=(LIS_SCALAR)7)
        goto done;
    if(lis_sc_solver_session_solve(session,b,x,1e-7)!=LIS_SC_OK ||
       lis_matvec(next,x,r) || lis_vector_axpy((LIS_SCALAR)-1,b,r) ||
       lis_vector_nrm2(r,&nr) || lis_vector_nrm2(b,&nb) || !(nb>0) ||
       !(nr/nb<1e-7))
        goto done;
    failed=0;
done:
    lis_sc_solver_session_destroy(session);
    if(kernel)lis_vector_destroy(kernel);
    if(r)lis_vector_destroy(r);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(exact)lis_vector_destroy(exact);
    if(next)lis_matrix_destroy(next);
    if(a)lis_matrix_destroy(a);
    printf("MANAGED_SCHUR_SESSION %s\n",failed?"FAILED":"PASSED");
    return failed;
}

/* Use a genuinely different Schur P while certifying against physical S.
 * Exercise native MFAMG/CA-MFAMG and their ILUTP composite with the
 * explicit interpolation basis, never with mathematical near-nullspace. */
static int check_paired_schur_profile(LIS_MATRIX S,LIS_VECTOR g,
                  LIS_VECTOR modes[],const LIS_INT labels[],const char *profile,
                  char *options)
{
    LIS_MATRIX shifted=NULL,P=NULL;
    lis_sc_lis_session *pc_sc=NULL;
    LIS_MATRIX_AUTO_SESSION session=NULL;
    LIS_SOLVER solver=NULL;
    LIS_VECTOR x=NULL,r=NULL;
    LIS_PRECON kept=NULL;
    LIS_REAL nr,nb;
    LIS_INT status,pp,pa,pass;
    int failed=1;
    if(!uses_mfamg(profile) && strcmp(profile,"ilutp"))return 0;
    if(build_matrix(&shifted,0.125) ||
       lis_sc_lis_create(shifted,NB,bp,qd,1e-13,&pc_sc)!=LIS_SC_OK)
        goto done;
    P=lis_sc_lis_matrix(pc_sc);
    if(!P || P==S || lis_vector_duplicate(S,&x) ||
       lis_vector_duplicate(S,&r) || lis_matrix_auto_session_create(&session) ||
       lis_matrix_auto_session_get_solver(session,&solver) ||
       lis_solver_set_option(options,solver) ||
       lis_solver_set_num_threads(solver,1))goto done;
    if(uses_mfamg(profile) && lis_solver_set_amg_coarse_basis(solver,NMODES,modes))
        goto done;
    if(uses_contact(profile) &&
       lis_solver_set_mfamg_contact_partition(solver,NP,labels))goto done;
    for(pass=0;pass<6;pass++)
    {
        /* Second pair of solves tests independent P with local RAS
         * factors. Standalone MFAMG has no ILUT child. */
        if(pass==2)
        {
            if(strcmp(profile,"ilutp") &&
               strcmp(profile,"mfamg_ilutp") &&
               strcmp(profile,"ca-mfamg_ilutp"))break;
            if(lis_solver_set_option(
                "-ilut_ras_overlap 1 -ilut_ras_domains 2",solver))
                goto done;
            kept=NULL;
        }
        if(pass==4)
        {
            if(lis_solver_set_option("-ilut_schur 1",solver))goto done;
            kept=NULL;
        }
        if(lis_vector_set_all((LIS_SCALAR)0,x) ||
           lis_matrix_auto_session_solve_with_precon_matrix(
                session,S,P,g,x,NULL,NULL,&pp,&pa) ||
           pp!=LIS_MATRIX_POLICY_DIRECT || pa!=LIS_MATRIX_POLICY_ACTION_DIRECT ||
           lis_solver_get_status(solver,&status) || status!=LIS_SUCCESS ||
           !solver->sequence_precon || solver->sequence_precon_matrix!=P ||
           solver->sequence_precon_ilut_ras_overlap!=solver->ilut_ras_overlap ||
           solver->sequence_precon_ilut_ras_domains!=solver->ilut_ras_domains ||
           solver->sequence_precon_ilut_schur!=solver->ilut_schur ||
           (kept && solver->sequence_precon!=kept) ||
           lis_matvec(S,x,r) || lis_vector_axpy((LIS_SCALAR)-1,g,r) ||
           lis_vector_nrm2(r,&nr) || lis_vector_nrm2(g,&nb) ||
           !(nb>0) || !(nr/nb<1e-7))goto done;
        kept=solver->sequence_precon;
    }
    failed=0;
done:
    lis_matrix_auto_session_destroy(session);
    if(r)lis_vector_destroy(r);
    if(x)lis_vector_destroy(x);
    lis_sc_lis_destroy(pc_sc);
    if(shifted)lis_matrix_destroy(shifted);
    printf("PAIRED_SCHUR_%s %s\n",profile,failed?"FAILED":"PASSED");
    return failed;
}


#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
/* Reference USERDEF preconditioner for a symmetric saddle-point system
 * [K G^T; G -C] with caller-supplied contiguous primal/dual split.
 * P = diag(D, diag(C + G D^{-1} G^T)), D = diag(K).
 * This is a diagonal Schur approximation, not a direct factorization.
 * No global solver options, ABI changes or automatic field detection. */
static LIS_INT kkt_diagonal_build(LIS_MATRIX a,LIS_INT np,LIS_VECTOR *out){
    LIS_VECTOR inv=NULL;
    LIS_INT i,j,k,err;
    double d,v;
    *out=NULL;
    if(!a || a->nprocs!=1 || a->matrix_type!=LIS_MATRIX_CSR ||
       a->is_scaled || a->is_splited || !a->ptr || !a->index || !a->value ||
       np<=0 || np>=a->n || sizeof(LIS_SCALAR)!=sizeof(double))
        return LIS_ERR_ILL_ARG;
    err=lis_vector_duplicate(a,&inv);if(err)return err;
    for(i=0;i<np;i++){
        d=0.0;
        for(k=a->ptr[i];k<a->ptr[i+1];k++){
            v=(double)a->value[k];
            if(!isfinite(v))goto invalid;
            if(a->index[k]==i)d+=v;
        }
        if(!(d>0.0) || !isfinite(d))goto invalid;
        d=1.0/d;
        if(!(d>0.0) || !isfinite(d))goto invalid;
        inv->value[i]=(LIS_SCALAR)d;
    }
    for(i=np;i<a->n;i++){
        double c=0.0;
        d=0.0;
        for(k=a->ptr[i];k<a->ptr[i+1];k++){
            j=a->index[k];v=(double)a->value[k];
            if(j<0 || j>=a->n || !isfinite(v))goto invalid;
            if(j<np)d+=v*(v*(double)inv->value[j]);
            else if(j==i)c-=v;
        }
        if(c<0.0 || !isfinite(c))goto invalid;
        d+=c;
        if(!(d>0.0) || !isfinite(d))goto invalid;
        d=1.0/d;
        if(!(d>0.0) || !isfinite(d))goto invalid;
        inv->value[i]=(LIS_SCALAR)d;
    }
    *out=inv;
    return LIS_SUCCESS;
invalid:
    lis_vector_destroy(inv);
    return LIS_ERR_ILL_ARG;
}

/* The split is supplied by the application; four is the manufactured
 * example's primal count, not a convention inferred from matrix entries. */
#define KKT_NP 4
#define KKT_N 6
static LIS_INT kkt_diagonal_create(LIS_SOLVER solver,LIS_PRECON precon){
    LIS_VECTOR inv=NULL;
    LIS_INT err=kkt_diagonal_build(solver->A,KKT_NP,&inv);
    if(err)return err;
    err=lis_precon_set_user_data(precon,inv);
    if(err)lis_vector_destroy(inv);
    return err;
}
static LIS_INT kkt_diagonal_apply(LIS_SOLVER solver,LIS_VECTOR b,LIS_VECTOR x){
    void *data=NULL;
    LIS_VECTOR inv;
    LIS_INT i,err=lis_precon_get_user_data(solver->precon,&data);
    if(err)return err;
    inv=(LIS_VECTOR)data;
    if(!inv || b->n!=inv->n || x->n!=inv->n)return LIS_ERR_ILL_ARG;
    for(i=0;i<inv->n;i++)x->value[i]=inv->value[i]*b->value[i];
    return LIS_SUCCESS;
}
static LIS_INT kkt_diagonal_destroy(LIS_PRECON precon){
    void *data=NULL;
    LIS_INT err=lis_precon_get_user_data(precon,&data);
    if(err)return err;
    err=lis_precon_set_user_data(precon,NULL);
    if(!err && data)lis_vector_destroy((LIS_VECTOR)data);
    return err;
}


/* Lower block-triangular approximation:
 * P = [D 0; G -S], where S is the positive diagonal approximation.
 * The transpose callback applies P^{-T}, NOT P^{-1}. Both use the
 * same lower CSR block, so they are adjoints even in floating point
 * up to rounding. No additional storage or inner solve is required.
 * The matrix and inverse diagonal must refer to the same snapshot. */
static LIS_INT kkt_triangular_action(LIS_MATRIX a,LIS_VECTOR inv,LIS_INT np,
                                    LIS_VECTOR b,LIS_VECTOR x,int transpose){
    LIS_INT i,j,k;
    LIS_SCALAR v;
    if(!a || !inv || !b || !x || np<=0 || np>=a->n ||
       a->matrix_type!=LIS_MATRIX_CSR || a->is_scaled || a->is_splited ||
       a->nprocs!=1 || !a->ptr || !a->index || !a->value ||
       inv->n!=a->n || b->n!=a->n || x->n!=a->n ||
       !inv->value || !b->value || !x->value)return LIS_ERR_ILL_ARG;
    if(!transpose){
        for(i=0;i<np;i++)x->value[i]=inv->value[i]*b->value[i];
        for(i=np;i<a->n;i++){
            v=-b->value[i];
            for(k=a->ptr[i];k<a->ptr[i+1];k++){
                j=a->index[k];
                if(j<0 || j>=a->n)return LIS_ERR_ILL_ARG;
                if(j<np)v+=a->value[k]*x->value[j];
            }
            x->value[i]=inv->value[i]*v;
        }
    }else{
        for(i=np;i<a->n;i++)x->value[i]=-inv->value[i]*b->value[i];
        for(i=0;i<np;i++)x->value[i]=b->value[i];
        for(i=np;i<a->n;i++){
            for(k=a->ptr[i];k<a->ptr[i+1];k++){
                j=a->index[k];
                if(j<0 || j>=a->n)return LIS_ERR_ILL_ARG;
                if(j<np)x->value[j]-=a->value[k]*x->value[i];
            }
        }
        for(i=0;i<np;i++)x->value[i]*=inv->value[i];
    }
    for(i=0;i<a->n;i++)
        if(!isfinite((double)x->value[i]))return LIS_FAILS;
    return LIS_SUCCESS;
}
static LIS_INT kkt_triangular_apply(LIS_SOLVER solver,LIS_VECTOR b,LIS_VECTOR x){
    void *data=NULL;
    LIS_INT err=lis_precon_get_user_data(solver->precon,&data);
    if(err)return err;
    return kkt_triangular_action(solver->A,(LIS_VECTOR)data,KKT_NP,b,x,0);
}
static LIS_INT kkt_triangular_applyh(LIS_SOLVER solver,LIS_VECTOR b,LIS_VECTOR x){
    void *data=NULL;
    LIS_INT err=lis_precon_get_user_data(solver->precon,&data);
    if(err)return err;
    return kkt_triangular_action(solver->A,(LIS_VECTOR)data,KKT_NP,b,x,1);
}

/* Independently check P x = b and P^T x = b using the manufactured
 * block entries, not the CSR traversal used in the implementation.
 * Also check exact input/output aliasing, supported by the loop order. */
static int check_kkt_triangular_action(LIS_MATRIX a,LIS_VECTOR inv,
                                       LIS_VECTOR b,LIS_VECTOR x,LIS_VECTOR work,
                                       double c){
    const double g[2][KKT_NP]={{1.0,-1.0,0.0,0.0},{0.0,0.0,2.0,-1.0}};
    const double schur[2]={c+1.0/4.0+1.0/5.0,c+4.0/6.0+1.0/7.0};
    LIS_INT i,j;
    int transpose;
    double v;
    for(i=0;i<KKT_N;i++)b->value[i]=(LIS_SCALAR)(i+1);
    for(transpose=0;transpose<2;transpose++){
        if(kkt_triangular_action(a,inv,KKT_NP,b,x,transpose))return 1;
        for(i=0;i<KKT_NP;i++){
            v=(4.0+(double)i)*(double)x->value[i];
            if(transpose)for(j=0;j<2;j++)
                v+=g[j][i]*(double)x->value[KKT_NP+j];
            if(!isfinite(v) || fabs(v-(double)b->value[i])>1e-12)return 1;
        }
        for(i=0;i<2;i++){
            v=-schur[i]*(double)x->value[KKT_NP+i];
            if(!transpose)for(j=0;j<KKT_NP;j++)
                v+=g[i][j]*(double)x->value[j];
            if(!isfinite(v) || fabs(v-(double)b->value[KKT_NP+i])>1e-12)return 1;
        }
        if(lis_vector_copy(b,work) ||
           kkt_triangular_action(a,inv,KKT_NP,work,work,transpose))return 1;
        for(i=0;i<KKT_N;i++)
            if(fabs((double)(work->value[i]-x->value[i]))>1e-13)return 1;
    }
    return 0;
}

static LIS_INT build_kkt(LIS_MATRIX *a,double c,int missing_constraint){
    LIS_INT i,err;
    const double g[2][KKT_NP]={{1.0,-1.0,0.0,0.0},{0.0,0.0,2.0,-1.0}};
    err=lis_matrix_create(LIS_COMM_WORLD,a);if(err)return err;
    err=lis_matrix_set_size(*a,0,KKT_N);if(err)return err;
    for(i=0;i<KKT_NP;i++){
        err=put(*a,i,i,4.0+(double)i);if(err)return err;
        if(i+1<KKT_NP){
            err=put(*a,i,i+1,-1.0);if(err)return err;
            err=put(*a,i+1,i,-1.0);if(err)return err;
        }
        for(LIS_INT j=0;j<2;j++)if(g[j][i]!=0.0 && !(missing_constraint && j==1)){
            err=put(*a,KKT_NP+j,i,g[j][i]);if(err)return err;
            err=put(*a,i,KKT_NP+j,g[j][i]);if(err)return err;
        }
    }
    for(i=KKT_NP;i<KKT_N;i++){
        err=put(*a,i,i,-c);if(err)return err;
    }
    err=lis_matrix_set_type(*a,LIS_MATRIX_CSR);if(err)return err;
    return lis_matrix_assemble(*a);
}

static int check_kkt_schur_reference(void){
    LIS_MATRIX a=NULL;
    LIS_VECTOR inv=NULL,b=NULL,x=NULL,truth=NULL,ax=NULL;
    LIS_SOLVER solver=NULL;
    LIS_INT i,status,err,iters;
    int trial,method,failed=1;
    double rn,bn,c,want;
    const char *names[]={"kktschur","kkttri"};
    char options[128];
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    err=lis_precon_register_ex("kktschur",kkt_diagonal_create,
        kkt_diagonal_apply,kkt_diagonal_apply,kkt_diagonal_destroy);
    if(err)goto done;
    err=lis_precon_register_ex("kkttri",kkt_diagonal_create,
        kkt_triangular_apply,kkt_triangular_applyh,kkt_diagonal_destroy);
    if(err)goto done;
    for(trial=0;trial<2;trial++){
        c=trial?0.25:0.0;
        err=build_kkt(&a,c,0);if(err)goto done;
        err=kkt_diagonal_build(a,KKT_NP,&inv);if(err)goto done;
        for(i=0;i<KKT_N;i++){
            want=i<KKT_NP?1.0/(4.0+(double)i):
                (i==KKT_NP?1.0/(c+1.0/4.0+1.0/5.0):
                 1.0/(c+4.0/6.0+1.0/7.0));
            if(!isfinite((double)inv->value[i]) ||
               fabs((double)inv->value[i]-want)>1e-13)goto done;
        }
        err=lis_vector_duplicate(a,&b);if(err)goto done;
        err=lis_vector_duplicate(a,&x);if(err)goto done;
        err=lis_vector_duplicate(a,&truth);if(err)goto done;
        err=lis_vector_duplicate(a,&ax);if(err)goto done;
        if(check_kkt_triangular_action(a,inv,b,x,ax,c))goto done;
        for(i=0;i<KKT_N;i++)truth->value[i]=(LIS_SCALAR)(i+1);
        err=lis_matvec(a,truth,b);if(err)goto done;
        for(method=0;method<2;method++){
            if(snprintf(options,sizeof(options),
                "-i fgmres -p %s -scale none -print none "
                "-maxiter 60 -restart 10 -tol 1e-12",names[method])>=
                (int)sizeof(options))goto done;
            err=lis_vector_set_all((LIS_SCALAR)0,x);if(err)goto done;
            err=lis_solver_create(&solver);if(err)goto done;
            err=lis_solver_set_option(options,solver);if(err)goto done;
            err=lis_solve(a,b,x,solver);if(err)goto done;
            err=lis_solver_get_status(solver,&status);if(err || status!=LIS_SUCCESS)goto done;
            err=lis_matvec(a,x,ax);if(err)goto done;
            rn=bn=0.0;
            for(i=0;i<KKT_N;i++){
                rn=hypot(rn,(double)(b->value[i]-ax->value[i]));
                bn=hypot(bn,(double)b->value[i]);
                if(!isfinite((double)x->value[i]) ||
                   fabs((double)(x->value[i]-truth->value[i]))>1e-8)goto done;
            }
            if(!isfinite(rn) || !(bn>0.0) || rn/bn>1e-10)goto done;
            err=lis_solver_get_iter(solver,&iters);if(err)goto done;
            printf("KKT %s (C=%g): PASS, true residual %.3e, iterations %d\n",
                   names[method],c,rn/bn,(int)iters);
            lis_solver_destroy(solver);solver=NULL;
        }
        lis_vector_destroy(inv);inv=NULL;
        lis_vector_destroy(b);b=NULL;
        lis_vector_destroy(x);x=NULL;
        lis_vector_destroy(truth);truth=NULL;
        lis_vector_destroy(ax);ax=NULL;
        lis_matrix_destroy(a);a=NULL;
    }
    /* A disconnected, unregularized multiplier must not yield 1/0. */
    err=build_kkt(&a,0.0,1);if(err)goto done;
    if(kkt_diagonal_build(a,KKT_NP,&inv)!=LIS_ERR_ILL_ARG || inv)goto done;
    puts("KKT diagonal Schur rejects empty constraint: PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"KKT diagonal Schur reference: FAIL\n");
    if(solver)lis_solver_destroy(solver);
    if(inv)lis_vector_destroy(inv);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(truth)lis_vector_destroy(truth);
    if(ax)lis_vector_destroy(ax);
    if(a)lis_matrix_destroy(a);
    return failed;
}

/* Application-side adaptive reuse: configure max_age only once (the setter
 * resets the age). Never accept a stale-preconditioner result without
 * recomputing the original residual. Reset on a failed or expensive solve,
 * and retry exactly once with fresh state. Do not change LIS defaults. */
static LIS_INT adaptive_mfamg_step(LIS_MATRIX a,LIS_VECTOR b,LIS_VECTOR x,
                                  LIS_VECTOR work,LIS_SOLVER solver,
                                  LIS_INT iteration_budget,int *retried){
    LIS_INT err,status,it,attempt;
    LIS_REAL bn,rn;
    *retried=0;
    err=lis_vector_nrm2(b,&bn);if(err)return err;
    if(!isfinite((double)bn))return LIS_ERR_ILL_ARG;
    for(attempt=0;attempt<2;attempt++){
        err=lis_vector_set_all((LIS_SCALAR)0,x);if(err)return err;
        err=lis_solve_sequence(a,b,x,solver);
        if(!err){
            err=lis_solver_get_status(solver,&status);if(err)return err;
            err=lis_solver_get_iter(solver,&it);if(err)return err;
            if(status==LIS_SUCCESS){
                err=lis_matvec(a,x,work);if(err)return err;
                err=lis_vector_axpy((LIS_SCALAR)-1,b,work);if(err)return err;
                err=lis_vector_nrm2(work,&rn);if(err)return err;
                if(isfinite((double)rn) && rn<=1e-8*(bn>0?bn:1) &&
                   (attempt || it<=iteration_budget))
                    return LIS_SUCCESS;
            }
        }
        if(attempt)break;
        err=lis_solver_reset_sequence(solver);if(err)return err;
        *retried=1;
    }
    return LIS_FAILS;
}
static int check_adaptive_mfamg_reference(void){
    LIS_MATRIX a=NULL;
    LIS_VECTOR b=NULL,x=NULL,truth=NULL,work=NULL,z=NULL;
    LIS_SOLVER solver=NULL;
    LIS_INT i,k,step,age;
    int retried,failed=1;
    char options[]="-i fgmres -p mfamg -scale none -print none "
                   "-maxiter 150 -restart 30 -tol 1e-10";
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(build_matrix(&a,0.0) ||
       lis_vector_duplicate(a,&b) || lis_vector_duplicate(a,&x) ||
       lis_vector_duplicate(a,&truth) || lis_vector_duplicate(a,&work) ||
       lis_vector_duplicate(a,&z) || lis_solver_create(&solver) ||
       lis_vector_set_all((LIS_SCALAR)1,z) ||
       lis_solver_set_option(options,solver) ||
       lis_solver_set_amg_coarse_basis(solver,1,&z) ||
       lis_solver_set_sequence_policy(solver,LIS_SEQUENCE_POLICY_MANUAL) ||
       lis_solver_set_sequence_precon_max_age(solver,2))goto done;
    for(step=0;step<4;step++){
        if(step){
            for(i=0;i<a->n;i++)for(k=a->ptr[i];k<a->ptr[i+1];k++)
                if(a->index[k]==i)a->value[k]+=(LIS_SCALAR)0.03;
            if(lis_matrix_mark_values_changed(a))goto done;
        }
        for(i=0;i<a->n;i++)truth->value[i]=(LIS_SCALAR)(1.0+sin(0.13*i+step));
        if(lis_matvec(a,truth,b) ||
           adaptive_mfamg_step(a,b,x,work,solver,150,&retried) ||
           lis_solver_get_sequence_precon_age(solver,&age) ||
           age<0 || age>2)goto done;
        for(i=0;i<a->n;i++)
            if(!isfinite((double)x->value[i]) ||
               fabs((double)(x->value[i]-truth->value[i]))>1e-7)goto done;
    }
    /* Force the iteration-budget branch; the second certified solve is
     * accepted even if it exceeds the budget. */
    if(adaptive_mfamg_step(a,b,x,work,solver,0,&retried) || !retried)goto done;
    puts("Adaptive MFAMG sequence reference: PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"Adaptive MFAMG sequence reference: FAIL\n");
    if(solver)lis_solver_destroy(solver);
    if(z)lis_vector_destroy(z);
    if(work)lis_vector_destroy(work);
    if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(a)lis_matrix_destroy(a);
    return failed;
}


/* Balanced rank-one SPD coarse correction:
 * Q = z (z^T A z)^{-1} z^T,
 * B = (I-Q A) D^{-1} (I-A Q) + Q.
 * The application supplies z; a nonpositive coarse energy is rejected.
 * This is distinct from the existing flexible near-nullspace correction:
 * B is symmetric positive definite for SPD A,D and suitable for CG.
 * Work arrays are owned by the caller; no mutation of A or z. */
static LIS_INT balanced_deflation(LIS_MATRIX a,LIS_VECTOR z,LIS_VECTOR az,
                                 LIS_VECTOR dinv,LIS_VECTOR b,LIS_VECTOR x){
    LIS_INT i,err;
    LIS_SCALAR e,alpha,beta;
    err=lis_vector_dot(z,az,&e);if(err)return err;
    if(!isfinite((double)e) || !(e>0))return LIS_ERR_ILL_ARG;
    err=lis_vector_dot(z,b,&alpha);if(err)return err;
    alpha/=e;
    for(i=0;i<a->n;i++){
        if(!(dinv->value[i]>0) || !isfinite((double)dinv->value[i]))
            return LIS_ERR_ILL_ARG;
        x->value[i]=dinv->value[i]*(b->value[i]-alpha*az->value[i]);
    }
    err=lis_vector_dot(az,x,&beta);if(err)return err;
    beta/=e;
    for(i=0;i<a->n;i++){
        x->value[i]+=(alpha-beta)*z->value[i];
        if(!isfinite((double)x->value[i]))return LIS_FAILS;
    }
    return LIS_SUCCESS;
}
static int check_balanced_deflation(void){
    LIS_MATRIX a=NULL;
    LIS_VECTOR z=NULL,az=NULL,d=NULL,b=NULL,c=NULL,x=NULL,y=NULL;
    LIS_INT i,k,step;
    LIS_SCALAR lhs,rhs,energy;
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(build_matrix(&a,0.0) ||
       lis_vector_duplicate(a,&z) || lis_vector_duplicate(a,&az) ||
       lis_vector_duplicate(a,&d) || lis_vector_duplicate(a,&b) ||
       lis_vector_duplicate(a,&c) || lis_vector_duplicate(a,&x) ||
       lis_vector_duplicate(a,&y))goto done;
    for(i=0;i<a->n;i++){
        z->value[i]=(LIS_SCALAR)(1.0+0.1*sin(i));
        b->value[i]=(LIS_SCALAR)cos(0.13*i);
        c->value[i]=(LIS_SCALAR)sin(0.17*i);
    }
    for(step=0;step<2;step++){
        if(step){
            for(i=0;i<a->n;i++)for(k=a->ptr[i];k<a->ptr[i+1];k++)
                if(a->index[k]==i)a->value[k]+=(LIS_SCALAR)0.4;
            if(lis_matrix_mark_values_changed(a))goto done;
        }
        for(i=0;i<a->n;i++){
            double diag=0;
            for(k=a->ptr[i];k<a->ptr[i+1];k++)
                if(a->index[k]==i)diag+=(double)a->value[k];
            if(!(diag>0))goto done;
            d->value[i]=(LIS_SCALAR)(1.0/diag);
        }
        if(lis_matvec(a,z,az) ||
           balanced_deflation(a,z,az,d,az,x))goto done;
        for(i=0;i<a->n;i++)
            if(fabs((double)(x->value[i]-z->value[i]))>1e-10)goto done;
        if(balanced_deflation(a,z,az,d,b,x) ||
           balanced_deflation(a,z,az,d,c,y) ||
           lis_vector_dot(b,y,&lhs) || lis_vector_dot(c,x,&rhs) ||
           lis_vector_dot(b,x,&energy))goto done;
        if(!isfinite((double)lhs) || !isfinite((double)rhs) ||
           fabs((double)(lhs-rhs))>1e-10*(1+fabs((double)lhs)) ||
           !isfinite((double)energy) || !(energy>0))goto done;
    }
    if(lis_vector_set_all((LIS_SCALAR)0,az) ||
       balanced_deflation(a,z,az,d,b,x)!=LIS_ERR_ILL_ARG)goto done;
    puts("Balanced deflation reference: PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"Balanced deflation reference: FAIL\n");
    if(y)lis_vector_destroy(y);
    if(x)lis_vector_destroy(x);
    if(c)lis_vector_destroy(c);
    if(b)lis_vector_destroy(b);
    if(d)lis_vector_destroy(d);
    if(az)lis_vector_destroy(az);
    if(z)lis_vector_destroy(z);
    if(a)lis_matrix_destroy(a);
    return failed;
}


/* Solve a symmetric positive 2x2 Gram system for two right-hand sides.
 * Reject rank loss rather than divide by a nearly zero pivot. */
static int block2_solve(const double h[4],const double g[4],double t[4]){
    double scale=fmax(fabs(h[0]),fabs(h[3])),a,b,d,p;
    int j;
    if(!(scale>0) || !isfinite(scale))return 1;
    a=h[0]/scale;b=0.5*(h[1]/scale+h[2]/scale);d=h[3]/scale;
    if(!(a>1e-13))return 1;
    p=d-b*(b/a);
    if(!(p>1e-13) || !isfinite(p))return 1;
    for(j=0;j<2;j++){
        t[2+j]=(g[2+j]/scale-(b/a)*(g[j]/scale))/p;
        t[j]=(g[j]/scale-b*t[2+j])/a;
        if(!isfinite(t[j]) || !isfinite(t[2+j]))return 1;
    }
    return 0;
}
static LIS_INT block2_gram(LIS_VECTOR a[2],LIS_VECTOR b[2],double g[4]){
    LIS_INT i,j,err;
    LIS_SCALAR v;
    for(i=0;i<2;i++)for(j=0;j<2;j++){
        err=lis_vector_dot(a[i],b[j],&v);if(err)return err;
        g[2*i+j]=(double)v;
        if(!isfinite(g[2*i+j]))return LIS_FAILS;
    }
    return LIS_SUCCESS;
}
/* Two-RHS unpreconditioned block CG reference for SPD systems. Rank loss
 * (including dependent RHS or one early converged column) falls back to
 * independent native CG solves. Success requires true residual checks. */
static LIS_INT block2_cg(LIS_MATRIX a,LIS_VECTOR b[2],LIS_VECTOR x[2],
                         LIS_INT limit,double tol,int *fallback){
    LIS_VECTOR r[2]={NULL,NULL},p[2]={NULL,NULL},q[2]={NULL,NULL};
    LIS_SOLVER scalar=NULL;
    LIS_INT i,j,k,step,err=LIS_SUCCESS,status;
    double g[4],next[4],h[4],alpha[4],beta[4],v0,v1;
    LIS_REAL bn[2],rn;
    *fallback=0;
    for(j=0;j<2;j++){
        if((err=lis_vector_duplicate(a,&r[j])) ||
           (err=lis_vector_duplicate(a,&p[j])) ||
           (err=lis_vector_duplicate(a,&q[j])) ||
           (err=lis_vector_set_all((LIS_SCALAR)0,x[j])) ||
           (err=lis_vector_copy(b[j],r[j])) ||
           (err=lis_vector_copy(r[j],p[j])) ||
           (err=lis_vector_nrm2(b[j],&bn[j])))goto done;
    }
    if((err=block2_gram(r,r,g)))goto done;
    for(step=0;step<limit;step++){
        if(sqrt(fmax(0,g[0]))<=tol*(bn[0]>0?bn[0]:1) &&
           sqrt(fmax(0,g[3]))<=tol*(bn[1]>0?bn[1]:1))break;
        if((err=lis_matvec_block(a,2,p,q)) ||
           (err=block2_gram(p,q,h)))goto done;
        if(block2_solve(h,g,alpha)){*fallback=1;break;}
        for(i=0;i<a->n;i++)for(j=0;j<2;j++){
            x[j]->value[i]+=p[0]->value[i]*alpha[j]+p[1]->value[i]*alpha[2+j];
            r[j]->value[i]-=q[0]->value[i]*alpha[j]+q[1]->value[i]*alpha[2+j];
        }
        if((err=block2_gram(r,r,next)))goto done;
        if(sqrt(fmax(0,next[0]))<=tol*(bn[0]>0?bn[0]:1) &&
           sqrt(fmax(0,next[3]))<=tol*(bn[1]>0?bn[1]:1))break;
        if(block2_solve(g,next,beta)){*fallback=1;break;}
        for(i=0;i<a->n;i++){
            v0=(double)p[0]->value[i];v1=(double)p[1]->value[i];
            p[0]->value[i]=r[0]->value[i]+v0*beta[0]+v1*beta[2];
            p[1]->value[i]=r[1]->value[i]+v0*beta[1]+v1*beta[3];
        }
        memcpy(g,next,sizeof(g));
    }
    /* Always certify against the original matrix before success. */
    for(j=0;j<2;j++){
        if((err=lis_matvec(a,x[j],q[j])) ||
           (err=lis_vector_axpy((LIS_SCALAR)-1,b[j],q[j])) ||
           (err=lis_vector_nrm2(q[j],&rn)))goto done;
        if(!isfinite((double)rn) || rn>tol*(bn[j]>0?bn[j]:1))*fallback=1;
    }
    if(*fallback){
        char opts[128];
        if(snprintf(opts,sizeof(opts),"-i cg -p none -scale none -print none "
           "-maxiter %d -tol %.17g",(int)limit,tol)>=(int)sizeof(opts)){
            err=LIS_ERR_ILL_ARG;goto done;
        }
        if((err=lis_solver_create(&scalar)) ||
           (err=lis_solver_set_option(opts,scalar)))goto done;
        for(k=0;k<2;k++){
            if((err=lis_vector_set_all((LIS_SCALAR)0,x[k])) ||
               (err=lis_solve(a,b[k],x[k],scalar)) ||
               (err=lis_solver_get_status(scalar,&status)))goto done;
            if(status!=LIS_SUCCESS){err=LIS_FAILS;goto done;}
        }
    }
    for(j=0;j<2;j++){
        if((err=lis_matvec(a,x[j],q[j])) ||
           (err=lis_vector_axpy((LIS_SCALAR)-1,b[j],q[j])) ||
           (err=lis_vector_nrm2(q[j],&rn)))goto done;
        if(!isfinite((double)rn) || rn>2*tol*(bn[j]>0?bn[j]:1)){
            err=LIS_FAILS;goto done;
        }
    }
done:
    if(scalar)lis_solver_destroy(scalar);
    for(j=0;j<2;j++){
        if(q[j])lis_vector_destroy(q[j]);
        if(p[j])lis_vector_destroy(p[j]);
        if(r[j])lis_vector_destroy(r[j]);
    }
    return err;
}
static int check_block2_cg(void){
    LIS_MATRIX a=NULL;
    LIS_VECTOR b[2]={NULL,NULL},x[2]={NULL,NULL},truth[2]={NULL,NULL};
    LIS_INT i,j,trial;
    int fallback,failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(build_matrix(&a,0.0))goto done;
    for(j=0;j<2;j++)
        if(lis_vector_duplicate(a,&b[j]) || lis_vector_duplicate(a,&x[j]) ||
           lis_vector_duplicate(a,&truth[j]))goto done;
    for(trial=0;trial<2;trial++){
        for(i=0;i<a->n;i++){
            truth[0]->value[i]=(LIS_SCALAR)sin(0.13*i+0.1);
            truth[1]->value[i]=trial?2*truth[0]->value[i]:
                (LIS_SCALAR)cos(0.17*i);
        }
        if(lis_matvec_block(a,2,truth,b) ||
           block2_cg(a,b,x,100,1e-10,&fallback) ||
           ((trial!=0)!=(fallback!=0)))goto done;
        for(j=0;j<2;j++)for(i=0;i<a->n;i++)
            if(!isfinite((double)x[j]->value[i]) ||
               fabs((double)(x[j]->value[i]-truth[j]->value[i]))>1e-8)goto done;
    }
    puts("Two-RHS block CG reference and dependent RHS fallback: PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"Two-RHS block CG reference: FAIL\n");
    for(j=0;j<2;j++){
        if(truth[j])lis_vector_destroy(truth[j]);
        if(x[j])lis_vector_destroy(x[j]);
        if(b[j])lis_vector_destroy(b[j]);
    }
    if(a)lis_matrix_destroy(a);
    return failed;
}


/* Single-vector locally optimal preconditioned CG (LOBPCG block size 1),
 * standard symmetric eigenproblem only. The projected solve is LIS's
 * existing dense symmetric helper; MFAMG is the fixed preconditioner.
 * This is a reference driver, not a new public eigensolver or generalized
 * mass-metric/block implementation. */
static LIS_INT lopcg_orthogonalize(LIS_VECTOR v,LIS_VECTOR q[3],LIS_INT n){
    LIS_INT i,pass,err;
    LIS_SCALAR dot;
    LIS_REAL norm,original;
    err=lis_vector_nrm2(v,&original);if(err)return err;
    if(!isfinite((double)original) || !(original>0))return LIS_BREAKDOWN;
    for(pass=0;pass<2;pass++)for(i=0;i<n;i++){
        err=lis_vector_dot(q[i],v,&dot);if(err)return err;
        err=lis_vector_axpy(-dot,q[i],v);if(err)return err;
    }
    err=lis_vector_nrm2(v,&norm);if(err)return err;
    if(!isfinite((double)norm) || norm<=1e-12*original)return LIS_BREAKDOWN;
    return lis_vector_scale((LIS_SCALAR)(1.0/norm),v);
}
static int check_lopcg_mfamg(void){
    enum { NN=32 };
    LIS_MATRIX a=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR q[3]={NULL,NULL,NULL},aq[3]={NULL,NULL,NULL},r=NULL,z=NULL;
    LIS_INT i,j,k,m,step,err,nsweep,best;
    LIS_SCALAR lambda,dot,projected[9],eval[3],coeff[9];
    LIS_REAL rn,projected_error;
    double expected=2.0-2.0*cos(acos(-1.0)/(NN+1));
    int failed=1,have_p=0;
    char options[]="-i fgmres -p mfamg -scale none -print none";
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&a) ||
       lis_matrix_set_size(a,0,NN))goto done;
    for(i=0;i<NN;i++){
        if(put(a,i,i,2.0))goto done;
        if(i>0 && put(a,i,i-1,-1.0))goto done;
        if(i+1<NN && put(a,i,i+1,-1.0))goto done;
    }
    if(lis_matrix_set_type(a,LIS_MATRIX_CSR) ||
       lis_matrix_assemble(a) || lis_solver_create(&solver) ||
       lis_solver_set_option(options,solver) ||
       lis_solver_set_matrix(a,solver) ||
       lis_vector_duplicate(a,&r) || lis_vector_duplicate(a,&z))goto done;
    for(i=0;i<3;i++)
        if(lis_vector_duplicate(a,&q[i]) || lis_vector_duplicate(a,&aq[i]))goto done;
    if(lis_vector_set_all((LIS_SCALAR)1,z) ||
       lis_solver_set_amg_coarse_basis(solver,1,&z) ||
       lis_solver_set_matrix(a,solver))goto done;
    /* The basis setter resets borrowed solve references. */
    solver->precision=LIS_PRECISION_DOUBLE;
    err=lis_precon_create(solver,&pc);if(err){pc=NULL;goto done;}
    solver->precon=pc;
    for(i=0;i<NN;i++)q[0]->value[i]=(LIS_SCALAR)(1.0+0.1*sin(i+0.3));
    if(lopcg_orthogonalize(q[0],q,0))goto done;
    for(step=0;step<150;step++){
        if(lis_matvec(a,q[0],aq[0]) ||
           lis_vector_dot(q[0],aq[0],&lambda) ||
           lis_vector_copy(aq[0],r) ||
           lis_vector_axpy(-lambda,q[0],r) ||
           lis_vector_nrm2(r,&rn))goto done;
        if(!isfinite((double)lambda) || !isfinite((double)rn))goto done;
        if(rn<=1e-9){
            if(fabs((double)lambda-expected)>1e-8)goto done;
            printf("LOPCG + MFAMG: PASS, lambda %.12g residual %.3e steps %d\n",
                   (double)lambda,(double)rn,(int)step);
            failed=0;goto done;
        }
        if(lis_psolve(solver,r,q[1]) || lopcg_orthogonalize(q[1],q,1))goto done;
        m=2;
        if(have_p){
            err=lopcg_orthogonalize(q[2],q,2);
            if(!err)m=3;
            else if(err!=LIS_BREAKDOWN)goto done;
        }
        for(i=1;i<m;i++)if(lis_matvec(a,q[i],aq[i]))goto done;
        for(i=0;i<m;i++)for(j=i;j<m;j++){
            if(lis_vector_dot(q[i],aq[j],&dot))goto done;
            projected[i*m+j]=projected[j*m+i]=dot;
        }
        nsweep=0;projected_error=0;
        if(lis_eigen_projected_solve(m,projected,eval,coeff,&nsweep,
                                     &projected_error))goto done;
        best=0;
        for(i=0;i<m;i++){
            if(!isfinite((double)eval[i]))goto done;
            if(eval[i]<eval[best])best=i;
        }
        for(i=0;i<NN;i++){
            dot=0;
            for(k=1;k<m;k++)dot+=coeff[k*m+best]*q[k]->value[i];
            q[0]->value[i]=coeff[best]*q[0]->value[i]+dot;
            q[2]->value[i]=dot;
        }
        have_p=1;
        if(lopcg_orthogonalize(q[0],q,0))goto done;
    }
done:
    if(failed)fprintf(stderr,"LOPCG + MFAMG reference: FAIL\n");
    if(solver)solver->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(solver)lis_solver_destroy(solver);
    for(i=0;i<3;i++){
        if(aq[i])lis_vector_destroy(aq[i]);
        if(q[i])lis_vector_destroy(q[i]);
    }
    if(z)lis_vector_destroy(z);
    if(r)lis_vector_destroy(r);
    if(a)lis_matrix_destroy(a);
    return failed;
}


/* Algebraic diagnostic example. The application supplies a candidate
 * (here scalar translation), not an inferred rigid-body basis. A component
 * count or zero diagonal is not a rank estimate. Exact modes are certified
 * with A*q, and a zero row is reported independently. */
static int check_fea_singularity_diagnostics(void){
    enum { NN=5 };
    LIS_MATRIX a=NULL;
    LIS_SOLVER solver=NULL;
    LIS_VECTOR z=NULL,q=NULL,aq=NULL;
    LIS_INT labels[NN],components,i,k,dim,zero_rows=0;
    LIS_COMPONENT_NULLSPACE_DIAGNOSTICS diag;
    LIS_REAL norm;
    double row_sum,max_row=0.0;
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&a) ||
       lis_matrix_set_size(a,0,NN))goto done;
    /* A free spring, an anchored spring and an isolated DOF. */
    if(put(a,0,0,1.0) || put(a,0,1,-1.0) ||
       put(a,1,0,-1.0) || put(a,1,1,1.0) ||
       put(a,2,2,2.0) || put(a,2,3,-1.0) ||
       put(a,3,2,-1.0) || put(a,3,3,1.0) ||
       put(a,4,4,0.0) ||
       lis_matrix_set_type(a,LIS_MATRIX_CSR) ||
       lis_matrix_assemble(a))goto done;
    for(i=0;i<NN;i++){
        row_sum=0;
        for(k=a->ptr[i];k<a->ptr[i+1];k++){
            if(!isfinite((double)a->value[k]))goto done;
            row_sum+=fabs((double)a->value[k]);
        }
        if(row_sum==0.0){
            printf("FEA diagnostic: zero algebraic row %d\n",(int)i);
            zero_rows++;
            if(i!=4)goto done;
        }
        max_row=fmax(max_row,row_sum);
    }
    if(zero_rows!=1 || !(max_row>0) ||
       lis_matrix_connected_components(a,(LIS_REAL)0,labels,&components) ||
       components!=3 || labels[0]!=labels[1] || labels[2]!=labels[3] ||
       labels[0]==labels[2] || labels[4]==labels[0] || labels[4]==labels[2])
        goto done;
    if(lis_solver_create(&solver) || lis_vector_duplicate(a,&z) ||
       lis_vector_duplicate(a,&q) || lis_vector_duplicate(a,&aq) ||
       lis_vector_set_all((LIS_SCALAR)1,z) ||
       lis_solver_classify_component_nullspace_candidates(a,solver,1,&z,
          (LIS_REAL)0,(LIS_REAL)max_row,(LIS_REAL)1e-12,(LIS_REAL)1e-8,
          LIS_NULLSPACE_CANDIDATE_BIND_LEFT,&diag) ||
       diag.component_count!=3 || diag.localized_candidate_count!=3 ||
       diag.classifier.exact_count!=2 ||
       lis_solver_get_nullspace_dim(solver,&dim) || dim!=2)goto done;
    for(i=0;i<dim;i++){
        if(lis_solver_copy_nullspace_vector(solver,i,q) ||
           lis_matvec(a,q,aq) || lis_vector_nrm2(aq,&norm) ||
           !isfinite((double)norm) || norm>1e-11)goto done;
    }
    printf("FEA diagnostics: %d components, %d zero row, %d certified candidate modes\n",
           (int)components,zero_rows,(int)dim);
    failed=0;
done:
    if(failed)fprintf(stderr,"FEA singularity diagnostics: FAIL\n");
    if(solver)lis_solver_destroy(solver);
    if(aq)lis_vector_destroy(aq);
    if(q)lis_vector_destroy(q);
    if(z)lis_vector_destroy(z);
    if(a)lis_matrix_destroy(a);
    return failed;
}

#endif

static int run(int argc,char **argv){
    LIS_MATRIX a=NULL,s=NULL;
    LIS_VECTOR xtrue=NULL,b=NULL,g=NULL,u=NULL,xfull=NULL;
    LIS_VECTOR allmode[NMODES]={NULL,NULL,NULL};
    LIS_VECTOR redmode[NMODES]={NULL,NULL,NULL};
    LIS_SOLVER solver=NULL;
    lis_sc_lis_session *sc=NULL;
    LIS_INT labels[NP],changed_labels[NP],full_labels[N],full_changed[N],i,k,err,iter=0;
    double rr=1.0,rr_exact=1.0;
    int failed=1;
    const char *profile=argc>1?argv[1]:"none";
    char options[220];

    make_map();
    if(!strcmp(profile,"none") && check_managed_session())return 1;
#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
    if(!strcmp(profile,"none") && check_kkt_schur_reference())return 1;
    if(!strcmp(profile,"none") && check_adaptive_mfamg_reference())return 1;
    if(!strcmp(profile,"none") && check_balanced_deflation())return 1;
    if(!strcmp(profile,"none") && check_block2_cg())return 1;
    if(!strcmp(profile,"none") && check_lopcg_mfamg())return 1;
    if(!strcmp(profile,"none") && check_fea_singularity_diagnostics())return 1;
#endif
    if(strcmp(profile,"none") && strcmp(profile,"mfamg") &&
       strcmp(profile,"ca-mfamg") && strcmp(profile,"ilutp") &&
       strcmp(profile,"mfamg_ilutp") && strcmp(profile,"ca-mfamg_ilutp")){
        fprintf(stderr,"Usage: testcondense_lis [none|mfamg|ca-mfamg|ilutp|mfamg_ilutp|ca-mfamg_ilutp]\n");
        return 2;
    }
    err=build_matrix(&a,0.0);if(err)goto done;
    err=lis_vector_duplicate(a,&xtrue);if(err)goto done;
    err=lis_vector_duplicate(a,&b);if(err)goto done;
    err=lis_vector_duplicate(a,&xfull);if(err)goto done;
    for(i=0;i<N;i++){
        err=lis_vector_set_value(LIS_INS_VALUE,i,
               (LIS_SCALAR)(1.2+0.3*sin((double)(i+1)*0.023)),xtrue);
        if(err)goto done;
    }
    err=lis_matvec(a,xtrue,b);if(err)goto done;
    if(lis_sc_lis_create(a,NB,bp,qd,1e-13,&sc)!=LIS_SC_OK)goto done;
    s=lis_sc_lis_matrix(sc);
    if(!s || s->n!=NP)goto done;
    if(run_full_reference(a,b,sc))goto done;
    err=lis_vector_duplicate(s,&g);if(err)goto done;
    err=lis_vector_duplicate(s,&u);if(err)goto done;
    if(lis_sc_lis_rhs(sc,b,g)!=LIS_SC_OK)goto done;

    /* Independent exact solution reconstruction checks the operator before
     * evaluating a Krylov convergence claim. */
    for(i=0;i<NP;i++)u->value[i]=xtrue->value[phys[i]];
    if(lis_sc_lis_reconstruct(sc,u,b,xfull)!=LIS_SC_OK)goto done;
    if(lis_sc_lis_residual(sc,b,xfull,&rr_exact)!=LIS_SC_OK || rr_exact>2e-12)goto done;

    for(i=0;i<N;i++){
        full_labels[i]=-1;
        full_changed[i]=-1;
    }
    for(i=0;i<NP;i++){
        full_labels[phys[i]]=i/80; /* first step: three contact groups */
        full_changed[phys[i]]=i/60; /* second step: four groups */
    }
    /* Short labels buffers must fail without touching the destination. */
    labels[0]=-7777;
    if(lis_sc_lis_labels(sc,full_labels,N-1,labels,NP)!=LIS_SC_BAD_ARGUMENT ||
       labels[0]!=-7777 ||
       lis_sc_lis_labels(sc,full_labels,N,labels,NP-1)!=LIS_SC_BAD_ARGUMENT ||
       labels[0]!=-7777)goto done;
    /* Exercise the actual full->reduced partition projection API. */
    if(lis_sc_lis_labels(sc,full_labels,N,labels,NP)!=LIS_SC_OK ||
       lis_sc_lis_labels(sc,full_changed,N,changed_labels,NP)!=LIS_SC_OK)goto done;
    if(labels[0]!=0 || labels[NP-1]!=2 ||
       changed_labels[0]!=0 || changed_labels[NP-1]!=3)goto done;
    for(k=0;k<NMODES;k++){
        err=lis_vector_duplicate(a,&allmode[k]);if(err)goto done;
        err=lis_vector_duplicate(s,&redmode[k]);if(err)goto done;
        for(i=0;i<NP;i++){
            err=lis_vector_set_value(LIS_INS_VALUE,phys[i],
                (LIS_SCALAR)((i/80==k)?1.0:0.0),allmode[k]);
            if(err)goto done;
        }
    }
    if(lis_sc_lis_modes(sc,NMODES,allmode,redmode)!=LIS_SC_OK)goto done;
    for(i=0;i<NP;i++){
        for(k=0;k<NMODES;k++){
            double want=(i/80==k)?1.0:0.0;
            if(fabs(redmode[k]->value[i]-want)>1e-15)goto done;
        }
    }

    if(!strcmp(profile,"ca-mfamg_ilutp") &&
       check_missing_ca_labels(s,g,redmode))goto done;
    err=lis_solver_create(&solver);if(err)goto done;
    if(!strcmp(profile,"ilutp")){
        strcpy(options,"-i fgmres -p ilut -ilutp 1 -scale none -print none -maxiter 500 -restart 120 -tol 1e-8");
    }else if(!strcmp(profile,"mfamg_ilutp") || !strcmp(profile,"ca-mfamg_ilutp")){
        const char *extra=uses_contact(profile)?" -mfamg_contact_aware 1":"";
        if(snprintf(options,sizeof(options),
            "-i fgmres -p mfamg_ilutp -scale none -print none -maxiter 500 "
            "-restart 120 -tol 1e-8 -ilutp_threshold 0.5 -ilut_drop 0.005 -ilut_rate 8%s",
            extra)>=(int)sizeof(options))goto done;
    }else{
        if(snprintf(options,sizeof(options),
            "-i fgmres -p %s -scale none -print none -maxiter 500 -restart 120 -tol 1e-8",
            profile)>=(int)sizeof(options))goto done;
    }
    err=lis_solver_set_option(options,solver);if(err)goto done;
    if(uses_mfamg(profile)){
        err=lis_solver_set_near_nullspace(solver,NMODES,redmode);if(err)goto done;
    }
    if(uses_contact(profile)){
        err=lis_solver_set_mfamg_contact_partition(solver,NP,labels);if(err)goto done;
    }
    err=lis_solve(s,g,u,solver);if(err){
        fprintf(stderr,"native LIS solve failed, status=%d, profile=%s\n",(int)err,profile);
        goto done;
    }
    if(lis_sc_lis_reconstruct(sc,u,b,xfull)!=LIS_SC_OK)goto done;
    if(lis_sc_lis_residual(sc,b,xfull,&rr)!=LIS_SC_OK || !isfinite(rr) || rr>=1e-6)goto done;
    (void)lis_solver_get_iter(solver,&iter);
    printf("LIS condensation integration: %s PASS; n=%d, nphys=%d, ",profile,N,NP);
    printf("exact reconstruction=%.3e, true residual=%.3e, iters=%d\n",rr_exact,rr,(int)iter);
    /* All objects referring to the previous Schur are destroyed before update.
     * The original full matrix, b and exact solution remain caller-owned. */
    if(lis_sc_lis_update(sc,a,NB,bp,qd,1e-13,LIS_SC_REUSE_ALL)!=LIS_SC_OK ||
       lis_sc_lis_matrix(sc)!=s)goto done;
    lis_solver_destroy(solver);solver=NULL;
    if(check_paired_schur_profile(s,g,redmode,labels,profile,options))goto done;
    lis_vector_destroy(g);g=NULL;
    lis_vector_destroy(u);u=NULL;
    for(k=0;k<NMODES;k++) {lis_vector_destroy(redmode[k]);redmode[k]=NULL;}
    if(run_update_step(sc,xtrue,changed_labels,profile,options))goto done;
    failed=0;
done:
    if(failed)fprintf(stderr,"LIS condensation integration: %s FAIL (last error=%d, true_res=%.3e)\n",profile,(int)err,rr);
    if(solver)lis_solver_destroy(solver);
    for(k=0;k<NMODES;k++){
        if(allmode[k])lis_vector_destroy(allmode[k]);
        if(redmode[k])lis_vector_destroy(redmode[k]);
    }
    if(g)lis_vector_destroy(g);
    if(u)lis_vector_destroy(u);
    if(xfull)lis_vector_destroy(xfull);
    if(b)lis_vector_destroy(b);
    if(xtrue)lis_vector_destroy(xtrue);
    lis_sc_lis_destroy(sc);
    if(a)lis_matrix_destroy(a);
    return failed;
}
int main(int argc,char **argv){
    int status;
    if(lis_initialize(&argc,&argv)!=LIS_SUCCESS)return 1;
#if defined(USE_MPI) || defined(USE_COMPLEX) || defined(_COMPLEX)
    (void)run;
    status=77; /* Automake treats exit code 77 as a genuine SKIP. */
    puts("LIS condensation integration: SKIP (MPI / complex)");
#else
    status=run(argc,argv);
#endif
    lis_finalize();
    return status;
}
