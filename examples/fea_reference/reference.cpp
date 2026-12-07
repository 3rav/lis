/* Optional, standalone reference comparison. No external dependencies
 * are added to LIS. All backends use this exact deterministic CSR fixture. */
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(REFERENCE_LIS)
#include "lis.h"
#elif defined(REFERENCE_PETSC)
#include <petscksp.h>
#elif defined(REFERENCE_BELOS)
#include <Epetra_SerialComm.h>
#include <Epetra_Map.h>
#include <Epetra_CrsMatrix.h>
#include <Epetra_MultiVector.h>
#include <BelosEpetraAdapter.hpp>
#include <BelosLinearProblem.hpp>
#include <BelosBlockGmresSolMgr.hpp>
#include <BelosGCRODRSolMgr.hpp>
#include <Teuchos_ParameterList.hpp>
#include <Teuchos_RCP.hpp>
#else
#error Select one backend
#endif

using Clock=std::chrono::steady_clock;
static constexpr double tol=1e-10;
static constexpr int limit=1000,restart=30;
static void check(int rc,const char *label){if(rc)throw std::runtime_error(std::string(label)+": "+std::to_string(rc));}
#define CK(e) check((e),#e)
struct Fixture {
    int side,n; bool varying;
    std::vector<int> ptr,idx,diag;
    std::vector<double> val,b,truth,x;
    Fixture(int s,bool v):side(s),n(s*s),varying(v),ptr(n+1),diag(n),b(n),truth(n),x(n){
        for(int i=0;i<n;++i){
            ptr[i]=int(idx.size());
            if(i>=side)idx.push_back(i-side);
            if(i%side)idx.push_back(i-1);
            diag[i]=int(idx.size());idx.push_back(i);
            if(i%side+1<side)idx.push_back(i+1);
            if(i+side<n)idx.push_back(i+side);
        }
        ptr[n]=int(idx.size());val.resize(idx.size(),-1.0);fill(0);
    }
    void fill(int step){
        for(int i=0;i<n;++i){
            val[diag[i]]=4.01+0.002*(i%7)+(varying?0.015*step*(1+0.5*std::sin(0.13*i)):0);
            truth[i]=std::sin(0.13*(i%side+1))*std::cos(0.11*(i/side+1))+0.02*step*std::cos(0.07*i);
        }
        for(int i=0;i<n;++i){
            long double z=0;
            for(int k=ptr[i];k<ptr[i+1];++k)z+=(long double)val[k]*truth[idx[k]];
            b[i]=double(z);x[i]=0;
        }
    }
    void report(const char *backend,const std::string& method,bool fresh,int step,int iterations,Clock::time_point start){
        double rn=0,bn=0,en=0,tn=0;
        for(int i=0;i<n;++i){
            long double z=b[i];
            for(int k=ptr[i];k<ptr[i+1];++k)z-=(long double)val[k]*x[idx[k]];
            rn=std::hypot(rn,double(z));bn=std::hypot(bn,b[i]);
            en=std::hypot(en,x[i]-truth[i]);tn=std::hypot(tn,truth[i]);
        }
        double r=bn>0?rn/bn:rn,e=tn>0?en/tn:en;
        if(!std::isfinite(r)||!std::isfinite(e)||r>1e-8||e>1e-6)throw std::runtime_error("physical certificate failed");
        std::cout<<backend<<','<<method<<','<<(varying?"numeric":"fixed")<<','<<(fresh?"fresh":"retained")
                 <<','<<step<<','<<n<<','<<idx.size()<<','<<iterations<<','<<std::setprecision(17)<<r<<','<<e<<','
                 <<std::chrono::duration<double>(Clock::now()-start).count()<<'\n';
    }
};
#if defined(REFERENCE_LIS)
static void run(Fixture& f,bool fresh,bool recycle){
    LIS_MATRIX A=nullptr;LIS_VECTOR b=nullptr,x=nullptr;LIS_SOLVER s=nullptr;
    LIS_INT *ptr=nullptr,*idx=nullptr,status,it;LIS_SCALAR *val=nullptr;
    if(sizeof(LIS_INT)!=sizeof(int)||sizeof(LIS_SCALAR)!=sizeof(double))throw std::runtime_error("requires real double int32 LIS");
    CK(lis_matrix_create(LIS_COMM_WORLD,&A));CK(lis_matrix_set_size(A,0,f.n));
    CK(lis_matrix_malloc_csr(f.n,f.idx.size(),&ptr,&idx,&val));
    std::copy(f.ptr.begin(),f.ptr.end(),ptr);std::copy(f.idx.begin(),f.idx.end(),idx);std::copy(f.val.begin(),f.val.end(),val);
    CK(lis_matrix_set_csr(f.idx.size(),ptr,idx,val,A));CK(lis_matrix_assemble(A));A->is_sorted=LIS_TRUE;
    CK(lis_vector_duplicate(A,&b));CK(lis_vector_duplicate(A,&x));CK(lis_solver_create(&s));
    char fg[]="-i fgmres -p jacobi -scale none -restart 30 -maxiter 1000 -tol 1e-10";
    char gc[]="-i fgcrodr -p jacobi -scale none -restart 30 -maxiter 1000 -tol 1e-10";
    CK(lis_solver_set_option(recycle?gc:fg,s));CK(lis_solver_set_num_threads(s,1));
    CK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    if(f.varying)CK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC));
    if(recycle)CK(lis_solver_set_fgcrodr_recycle(s,6,0.9,0.35));
    for(int step=0;step<4;++step){
        f.fill(step);auto start=Clock::now();
        if(step&&f.varying){std::copy(f.val.begin(),f.val.end(),A->value);CK(lis_matrix_mark_values_changed(A));}
        if(fresh)CK(lis_solver_reset_sequence(s));
        std::copy(f.b.begin(),f.b.end(),b->value);CK(lis_vector_set_all(0,x));
        CK(lis_solve_sequence(A,b,x,s));CK(lis_solver_get_status(s,&status));CK(status);
        CK(lis_solver_get_iter(s,&it));std::copy(x->value,x->value+f.n,f.x.begin());
        f.report("lis",recycle?"fgcrodr":"fgmres",fresh,step,it,start);
    }
    lis_solver_destroy(s);lis_vector_destroy(x);lis_vector_destroy(b);lis_matrix_destroy(A);
}
#elif defined(REFERENCE_PETSC)
static void update(Mat A,const Fixture& f){
    for(int i=0;i<f.n;++i){
        PetscInt row=i,cols[5];PetscScalar v[5];int len=f.ptr[i+1]-f.ptr[i];
        for(int j=0;j<len;++j){cols[j]=f.idx[f.ptr[i]+j];v[j]=f.val[f.ptr[i]+j];}
        CK(MatSetValues(A,1,&row,len,cols,v,INSERT_VALUES));
    }
    CK(MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY));CK(MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY));
}
static void run(Fixture& f,bool fresh,bool recycle){
    if(recycle)throw std::runtime_error("PETSc reference uses FGMRES, not a recycled variant");
    Mat A;Vec b,x;KSP ksp=nullptr;PC pc;PetscInt it;KSPConvergedReason reason;
    if(sizeof(PetscScalar)!=sizeof(double))throw std::runtime_error("requires real double PETSc");
    CK(MatCreateSeqAIJ(PETSC_COMM_SELF,f.n,f.n,5,nullptr,&A));update(A,f);
    CK(VecCreateSeq(PETSC_COMM_SELF,f.n,&b));CK(VecDuplicate(b,&x));
    for(int step=0;step<4;++step){
        f.fill(step);auto start=Clock::now();
        if(step&&f.varying)update(A,f);
        if(fresh&&ksp)CK(KSPDestroy(&ksp));
        if(!ksp){
            CK(KSPCreate(PETSC_COMM_SELF,&ksp));CK(KSPSetType(ksp,KSPFGMRES));CK(KSPGetPC(ksp,&pc));
            CK(PCSetType(pc,PCJACOBI));CK(KSPSetPCSide(ksp,PC_RIGHT));CK(KSPSetNormType(ksp,KSP_NORM_UNPRECONDITIONED));
            CK(KSPGMRESSetRestart(ksp,restart));CK(KSPSetTolerances(ksp,tol,0.0,PETSC_DEFAULT,limit));
            CK(KSPSetInitialGuessNonzero(ksp,PETSC_FALSE));CK(KSPSetOperators(ksp,A,A));
        }else if(f.varying)CK(KSPSetOperators(ksp,A,A));
        CK(KSPSetReusePreconditioner(ksp,(!fresh&&!f.varying)?PETSC_TRUE:PETSC_FALSE));
        PetscScalar *p;const PetscScalar *q;
        CK(VecGetArray(b,&p));std::copy(f.b.begin(),f.b.end(),p);CK(VecRestoreArray(b,&p));
        CK(VecSet(x,0.0));CK(KSPSolve(ksp,b,x));CK(KSPGetConvergedReason(ksp,&reason));
        if(reason<=0)throw std::runtime_error("PETSc nonconvergence");
        CK(KSPGetIterationNumber(ksp,&it));CK(VecGetArrayRead(x,&q));std::copy(q,q+f.n,f.x.begin());CK(VecRestoreArrayRead(x,&q));
        f.report("petsc","fgmres",fresh,step,int(it),start);
    }
    CK(KSPDestroy(&ksp));CK(VecDestroy(&x));CK(VecDestroy(&b));CK(MatDestroy(&A));
}
#elif defined(REFERENCE_BELOS)
using MV=Epetra_MultiVector;using OP=Epetra_Operator;
using Problem=Belos::LinearProblem<double,MV,OP>;
using Manager=Belos::SolverManager<double,MV,OP>;
using Teuchos::RCP;using Teuchos::rcp;
static void update(Epetra_CrsMatrix& A,Epetra_CrsMatrix& P,Fixture& f,bool initial){
    for(int i=0;i<f.n;++i){
        int len=f.ptr[i+1]-f.ptr[i];double inv=1.0/f.val[f.diag[i]];
        if(initial){
            CK(A.InsertGlobalValues(i,len,f.val.data()+f.ptr[i],f.idx.data()+f.ptr[i]));
            CK(P.InsertGlobalValues(i,1,&inv,&i));
        }else{
            CK(A.ReplaceGlobalValues(i,len,f.val.data()+f.ptr[i],f.idx.data()+f.ptr[i]));
            CK(P.ReplaceGlobalValues(i,1,&inv,&i));
        }
    }
    if(initial){CK(A.FillComplete());CK(P.FillComplete());}
}
static void run(Fixture& f,bool fresh,bool recycle){
    Epetra_SerialComm comm;Epetra_Map map(f.n,0,comm);
    RCP<Epetra_CrsMatrix> A=rcp(new Epetra_CrsMatrix(Copy,map,5)),P=rcp(new Epetra_CrsMatrix(Copy,map,1));
    RCP<MV> x=rcp(new MV(map,1)),b=rcp(new MV(map,1));update(*A,*P,f,true);
    RCP<Problem> problem=rcp(new Problem(A,x,b));problem->setRightPrec(P);
    RCP<Manager> solver;RCP<Teuchos::ParameterList> params=rcp(new Teuchos::ParameterList);
    params->set("Num Blocks",restart);params->set("Maximum Iterations",limit);
    params->set("Maximum Restarts",limit);params->set("Convergence Tolerance",tol);
    params->set("Output Stream",rcp(&std::cerr,false));
    if(recycle)params->set("Num Recycled Blocks",6);
    else {params->set("Block Size",1);params->set("Flexible Gmres",true);}
    for(int step=0;step<4;++step){
        f.fill(step);auto start=Clock::now();
        if(step&&f.varying)update(*A,*P,f,false);
        for(int i=0;i<f.n;++i)(*b)[0][i]=f.b[i];
        CK(x->PutScalar(0.0));if(!problem->setProblem())throw std::runtime_error("Belos setProblem");
        if(solver.is_null()||fresh){
            if(recycle)solver=rcp(new Belos::GCRODRSolMgr<double,MV,OP>(problem,params));
            else solver=rcp(new Belos::BlockGmresSolMgr<double,MV,OP>(problem,params));
        }else solver->setProblem(problem);
        if(solver->solve()!=Belos::Converged)throw std::runtime_error("Belos nonconvergence");
        for(int i=0;i<f.n;++i)f.x[i]=(*x)[0][i];
        f.report("belos",recycle?"gcrodr":"fgmres",fresh,step,solver->getNumIters(),start);
    }
}
#endif
int main(int argc,char **argv){
    if(argc!=5){std::cerr<<"usage: reference SIDE fixed|numeric fresh|retained fgmres|recycle\n";return 2;}
    std::string c=argv[2],reuse=argv[3],method=argv[4];char *end;
    long side=std::strtol(argv[1],&end,10);
    if(*end||side<8||side>128||(c!="fixed"&&c!="numeric")||(reuse!="fresh"&&reuse!="retained")||
       (method!="fgmres"&&method!="recycle")||(c=="numeric"&&method=="recycle"))return 2;
#if defined(REFERENCE_LIS)
    int ac=1;char *av[]={argv[0],nullptr},**args=av;CK(lis_initialize(&ac,&args));
#elif defined(REFERENCE_PETSC)
    CK(PetscInitializeNoArguments());
#endif
    int rc=0;
    try{
        Fixture fixture(int(side),c=="numeric");
        std::cout<<"backend,method,case,reuse,step,n,nnz,iterations,relative_residual,relative_forward_error,wall_s\n";
        run(fixture,reuse=="fresh",method=="recycle");
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';rc=1;}
#if defined(REFERENCE_LIS)
    lis_finalize();
#elif defined(REFERENCE_PETSC)
    PetscFinalize();
#endif
    return rc;
}
