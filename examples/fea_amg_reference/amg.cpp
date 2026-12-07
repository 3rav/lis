/* Same exported operator, RHS, near-nullspace and certificate for all backends. */
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <sys/resource.h>
#if defined(REFERENCE_LIS)
#include "lis.h"
extern "C" {
#include "lis_precon.h"
}
#elif defined(REFERENCE_PETSC)
#include <petscksp.h>
#elif defined(REFERENCE_MUELU)
#include <Tpetra_Core.hpp>
#include <Tpetra_CrsMatrix.hpp>
#include <Tpetra_MultiVector.hpp>
#include <MueLu_CreateTpetraPreconditioner.hpp>
#include <BelosTpetraAdapter.hpp>
#include <BelosLinearProblem.hpp>
#include <BelosBlockGmresSolMgr.hpp>
#include <Teuchos_ParameterList.hpp>
#include <Teuchos_Array.hpp>
#else
#error select backend
#endif
using Clock=std::chrono::steady_clock;
static double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
static void check(int rc,const char *label){if(rc)throw std::runtime_error(std::string(label)+": "+std::to_string(rc));}
#define CK(e) check((e),#e)
struct Fixture{
    int dim,side,n,nnz,nm;
    std::vector<int> ptr,idx;
    std::vector<double> val,b,truth,x,q;
    explicit Fixture(const char *path){
        std::ifstream in(path);int len,col;double v;
        if(!(in>>dim>>side>>n>>nnz>>nm)||n<=0||nnz<=0||nm!=(dim==2?3:6))throw std::runtime_error("header");
        ptr.resize(n+1);b.resize(n);truth.resize(n);x.resize(n);q.resize(size_t(n)*nm);
        for(int i=0;i<n;i++){
            ptr[i]=int(idx.size());if(!(in>>len)||len<1||len>81)throw std::runtime_error("row");
            for(int j=0;j<len;j++){
                if(!(in>>col>>v)||col<0||col>=n||!std::isfinite(v)||(j&&col<=idx.back()))throw std::runtime_error("entry");
                idx.push_back(col);val.push_back(v);
            }
        }
        ptr[n]=int(idx.size());if(ptr[n]!=nnz)throw std::runtime_error("nnz");
        for(int i=0;i<n;i++){
            if(!(in>>b[i]>>truth[i]))throw std::runtime_error("vector");
            for(int j=0;j<nm;j++)if(!(in>>q[size_t(j)*n+i]))throw std::runtime_error("basis");
        }
        for(int j=0;j<nm;j++)for(int k=0;k<=j;k++){
            long double z=0;for(int i=0;i<n;i++)z+=(long double)q[size_t(j)*n+i]*q[size_t(k)*n+i];
            if(std::fabs(z-(j==k?1:0))>1e-9)throw std::runtime_error("nonorthogonal basis");
        }
    }
    void report(const std::string& method,int it,double setup,double solve){
        double rn=0,bn=0,en=0,tn=0;struct rusage usage{};
        for(int i=0;i<n;i++){
            long double z=b[i];for(int k=ptr[i];k<ptr[i+1];k++)z-=(long double)val[k]*x[idx[k]];
            rn=std::hypot(rn,double(z));bn=std::hypot(bn,b[i]);en=std::hypot(en,x[i]-truth[i]);tn=std::hypot(tn,truth[i]);
        }
        double rr=rn/bn,ee=en/tn;getrusage(RUSAGE_SELF,&usage);
        bool ok=std::isfinite(rr)&&std::isfinite(ee)&&rr<=1e-8&&ee<=1e-4;
        std::cout<<"AMG_REFERENCE,"<<method<<','<<dim<<','<<side<<','<<n<<','<<nnz<<','<<nm<<','<<it<<','
                 <<std::setprecision(17)<<setup<<','<<solve<<','<<rr<<','<<ee<<','<<usage.ru_maxrss<<','<<(ok?1:0)<<std::endl;
        if(!ok)throw std::runtime_error("physical certificate failed");
    }
};
#if defined(REFERENCE_LIS)
static void run(Fixture& f,const std::string& method){
    if(method!="lis-grouped"&&method!="lis-scalar")throw std::runtime_error("method");
    LIS_MATRIX A=nullptr;LIS_VECTOR b=nullptr,x=nullptr,modes[6]={nullptr};LIS_SOLVER s=nullptr;LIS_PRECON pc=nullptr;
    LIS_INT *ptr=nullptr,*idx=nullptr,status,it;LIS_SCALAR *val=nullptr;
    CK(lis_matrix_create(LIS_COMM_WORLD,&A));CK(lis_matrix_set_size(A,0,f.n));
    CK(lis_matrix_malloc_csr(f.n,f.nnz,&ptr,&idx,&val));
    std::copy(f.ptr.begin(),f.ptr.end(),ptr);std::copy(f.idx.begin(),f.idx.end(),idx);std::copy(f.val.begin(),f.val.end(),val);
    CK(lis_matrix_set_csr(f.nnz,ptr,idx,val,A));CK(lis_matrix_assemble(A));A->is_sorted=LIS_TRUE;
    CK(lis_vector_duplicate(A,&b));CK(lis_vector_duplicate(A,&x));CK(lis_solver_create(&s));
    std::copy(f.b.begin(),f.b.end(),b->value);CK(lis_vector_set_all(0,x));
    char options[]="-i fgmres -p mfamg -scale none -restart 30 -maxiter 1000 -tol 1e-10";
    CK(lis_solver_set_option(options,s));CK(lis_solver_set_num_threads(s,1));
    std::vector<LIS_INT> ids(f.n);for(int i=0;i<f.n;i++)ids[i]=i/f.dim;
    for(int j=0;j<f.nm;j++){
        CK(lis_vector_duplicate(A,&modes[j]));std::copy(f.q.begin()+size_t(j)*f.n,f.q.begin()+size_t(j+1)*f.n,modes[j]->value);
    }
    CK(lis_solver_set_amg_coarse_basis(s,f.nm,modes));CK(lis_solver_set_matrix(A,s));
    auto st=Clock::now();
    if(method=="lis-grouped")CK(lis_precon_create_mfamg_grouped(s,f.n/f.dim,ids.data(),4,&pc));
    else CK(lis_precon_create(s,&pc));
    double setup=elapsed(st);s->precon=pc;
    st=Clock::now();CK(lis_solve_kernel(A,b,x,s,pc));double solve=elapsed(st);
    CK(lis_solver_get_status(s,&status));CK(status);CK(lis_solver_get_iter(s,&it));
    std::copy(x->value,x->value+f.n,f.x.begin());f.report(method,it,setup,solve);
    s->precon=nullptr;lis_precon_destroy(pc);lis_solver_destroy(s);
    for(int j=0;j<f.nm;j++)lis_vector_destroy(modes[j]);
    lis_vector_destroy(x);lis_vector_destroy(b);lis_matrix_destroy(A);
}
#elif defined(REFERENCE_PETSC)
static void run(Fixture& f,const std::string& method){
    if(method!="petsc-gamg"&&method!="hypre-nodal")throw std::runtime_error("method");
    Mat A;Vec b,x,modes[6];MatNullSpace ns;KSP ksp;PC pc;PetscInt it;KSPConvergedReason reason;
    CK(MatCreateSeqAIJ(PETSC_COMM_SELF,f.n,f.n,81,nullptr,&A));CK(MatSetBlockSize(A,f.dim));
    for(int i=0;i<f.n;i++){
        PetscInt row=i,cols[81];PetscScalar v[81];int len=f.ptr[i+1]-f.ptr[i];
        for(int j=0;j<len;j++){cols[j]=f.idx[f.ptr[i]+j];v[j]=f.val[f.ptr[i]+j];}
        CK(MatSetValues(A,1,&row,len,cols,v,INSERT_VALUES));
    }
    CK(MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY));CK(MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY));
    CK(MatCreateVecs(A,&x,&b));CK(VecSet(x,0));
    PetscScalar *p;const PetscScalar *q;
    CK(VecGetArray(b,&p));std::copy(f.b.begin(),f.b.end(),p);CK(VecRestoreArray(b,&p));
    for(int j=0;j<f.nm;j++){
        CK(VecDuplicate(x,&modes[j]));CK(VecGetArray(modes[j],&p));
        std::copy(f.q.begin()+size_t(j)*f.n,f.q.begin()+size_t(j+1)*f.n,p);CK(VecRestoreArray(modes[j],&p));
    }
    CK(MatNullSpaceCreate(PETSC_COMM_SELF,PETSC_FALSE,f.nm,modes,&ns));CK(MatSetNearNullSpace(A,ns));
    CK(KSPCreate(PETSC_COMM_SELF,&ksp));CK(KSPSetOperators(ksp,A,A));CK(KSPSetType(ksp,KSPFGMRES));CK(KSPGetPC(ksp,&pc));
    if(method=="petsc-gamg")CK(PCSetType(pc,PCGAMG));
    else{
        CK(PCSetType(pc,PCHYPRE));CK(PCHYPRESetType(pc,"boomeramg"));
        CK(PetscOptionsSetValue(nullptr,"-pc_hypre_boomeramg_nodal_coarsen","1"));
        CK(PetscOptionsSetValue(nullptr,"-pc_hypre_boomeramg_vec_interp_variant","2"));
        CK(PetscOptionsSetValue(nullptr,"-pc_hypre_boomeramg_max_iter","1"));
        CK(PetscOptionsSetValue(nullptr,"-pc_hypre_boomeramg_tol","0"));
    }
    CK(KSPSetPCSide(ksp,PC_RIGHT));CK(KSPSetNormType(ksp,KSP_NORM_UNPRECONDITIONED));
    CK(KSPGMRESSetRestart(ksp,30));CK(KSPSetTolerances(ksp,1e-10,0,PETSC_DEFAULT,1000));CK(KSPSetFromOptions(ksp));
    auto st=Clock::now();CK(KSPSetUp(ksp));double setup=elapsed(st);
    st=Clock::now();CK(KSPSolve(ksp,b,x));double solve=elapsed(st);
    CK(KSPGetConvergedReason(ksp,&reason));if(reason<=0)throw std::runtime_error("PETSc nonconvergence");
    CK(KSPGetIterationNumber(ksp,&it));CK(VecGetArrayRead(x,&q));std::copy(q,q+f.n,f.x.begin());CK(VecRestoreArrayRead(x,&q));
    f.report(method,int(it),setup,solve);KSPDestroy(&ksp);MatNullSpaceDestroy(&ns);
    for(int j=0;j<f.nm;j++)VecDestroy(&modes[j]);VecDestroy(&x);VecDestroy(&b);MatDestroy(&A);
}
#elif defined(REFERENCE_MUELU)
static void run(Fixture& f,const std::string& method){
    if(method!="muelu")throw std::runtime_error("method");
    using Map=Tpetra::Map<>;using LO=Map::local_ordinal_type;using GO=Map::global_ordinal_type;using Node=Map::node_type;
    using Matrix=Tpetra::CrsMatrix<double,LO,GO,Node>;using MV=Tpetra::MultiVector<double,LO,GO,Node>;using OP=Tpetra::Operator<double,LO,GO,Node>;
    using Teuchos::RCP;using Teuchos::rcp;
    RCP<const Map> map=rcp(new Map(Tpetra::global_size_t(f.n),0,Tpetra::getDefaultComm()));
    if(map->getComm()->getSize()!=1)throw std::runtime_error("one rank only");
    RCP<Matrix> A=rcp(new Matrix(map,81));
    for(int i=0;i<f.n;i++){
        int len=f.ptr[i+1]-f.ptr[i];Teuchos::Array<GO> cols(len);Teuchos::Array<double> vals(len);
        for(int j=0;j<len;j++){cols[j]=f.idx[f.ptr[i]+j];vals[j]=f.val[f.ptr[i]+j];}
        A->insertGlobalValues(GO(i),cols(),vals());
    }
    A->fillComplete();
    RCP<MV> b=rcp(new MV(map,1)),x=rcp(new MV(map,1)),ns=rcp(new MV(map,f.nm));
    {auto a=b->getDataNonConst(0);std::copy(f.b.begin(),f.b.end(),a.begin());}
    for(int j=0;j<f.nm;j++){auto a=ns->getDataNonConst(j);std::copy(f.q.begin()+size_t(j)*f.n,f.q.begin()+size_t(j+1)*f.n,a.begin());}
    x->putScalar(0);
    Teuchos::ParameterList params;params.set("verbosity","none");params.set("number of equations",f.dim);
    params.set("coarse: max size",32);params.sublist("user data").set("Nullspace",ns);
    RCP<OP> op=A;
    auto st=Clock::now();RCP<OP> prec=MueLu::CreateTpetraPreconditioner<double,LO,GO,Node>(op,params);double setup=elapsed(st);
    using Problem=Belos::LinearProblem<double,MV,OP>;
    RCP<Problem> problem=rcp(new Problem(op,x,b));problem->setRightPrec(prec);
    if(!problem->setProblem())throw std::runtime_error("Belos setup");
    auto opts=rcp(new Teuchos::ParameterList);
    opts->set("Block Size",1);opts->set("Num Blocks",30);opts->set("Maximum Iterations",1000);opts->set("Maximum Restarts",1000);
    opts->set("Convergence Tolerance",1e-10);opts->set("Flexible Gmres",true);opts->set("Output Stream",rcp(&std::cerr,false));
    Belos::BlockGmresSolMgr<double,MV,OP> solver(problem,opts);
    st=Clock::now();if(solver.solve()!=Belos::Converged)throw std::runtime_error("Belos nonconvergence");double solve=elapsed(st);
    auto a=x->getData(0);std::copy(a.begin(),a.end(),f.x.begin());f.report(method,solver.getNumIters(),setup,solve);
}
#endif
int main(int argc,char **argv){
    if(argc!=3)return 2;
    std::string method=argv[2],path=argv[1];
#if defined(REFERENCE_LIS)
    int ac=1;char *av[]={argv[0],nullptr},**args=av;CK(lis_initialize(&ac,&args));
#elif defined(REFERENCE_PETSC)
    CK(PetscInitializeNoArguments());
#elif defined(REFERENCE_MUELU)
    Tpetra::ScopeGuard scope(&argc,&argv);
#endif
    int rc=0;try{Fixture f(path.c_str());run(f,method);}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';rc=1;}
#if defined(REFERENCE_LIS)
    lis_finalize();
#elif defined(REFERENCE_PETSC)
    PetscFinalize();
#endif
    return rc;
}
