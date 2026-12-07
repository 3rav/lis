"""Arc-length path, exact fold, cutback and failure contracts."""
import csv
import io
import math
import os
import pathlib
import subprocess
import re
root=pathlib.Path(__file__).parent
exe=root/"fea_arc_length"

def run(*args, expected=0):
    p=subprocess.run([str(exe),"arc-length",*args],capture_output=True,text=True,timeout=120,env=os.environ.copy())
    assert p.returncode==expected,(args,p.returncode,p.stdout,p.stderr)
    return list(csv.DictReader(io.StringIO(p.stdout))),p.stderr

def certify(rows, plane=False, truss=False, alpha=1., start_fold=False):
    def curve(u):
        if truss:
            y=0.5-u
            return 20*y*(1/math.hypot(1,y)-1/math.hypot(1,0.5))
        return u-u**3
    previous_u=(0.5-math.sqrt(math.hypot(1,0.5)**(2/3)-1) if truss else 1/math.sqrt(3)) if start_fold else 0.
    previous_lambda=curve(previous_u)
    for i,r in enumerate(rows):
        assert int(r["step"])==i,r
        for key in ("equilibrium","constraint_error","branch_error","max_linear_residual"):
            assert math.isfinite(float(r[key])) and 0<=float(r[key])<=1e-8,r
        u=float(r["displacement"]);lam=float(r["load_factor"])
        assert abs(lam-curve(u))<=1e-8,r
        du=u-previous_u;dl=lam-previous_lambda;ds=float(r["ds"])
        # Independent metric and predictor direction on the known branch.
        slope=(20*(1/math.hypot(1,0.5)-1/math.hypot(1,0.5-previous_u)**3)
               if truss else 1-3*previous_u**2)
        tu=1/math.sqrt(1+alpha**2*slope**2);tl=slope*tu
        metric=math.hypot(du,alpha*dl)
        projection=tu*du+alpha**2*tl*dl
        assert abs(float(r["tangent_load"])-tl)<1e-7,r
        assert abs(float(r["arc_norm"])-metric)<1e-8,r
        assert abs(float(r["orientation"])-projection)<1e-8 and projection>0,r
        if plane:
            assert abs(projection-ds)<1e-8,r
        else:
            assert abs(metric/ds-1)<1e-8,r
        previous_u,previous_lambda=u,lam

assert subprocess.check_output([str(exe),"--list"],text=True).splitlines()==["arc-length"]
for method in ("spherical","plane"):
    rows,log=run("--constraint",method,"--steps","18","--size","32")
    assert len(rows)==18,rows
    certify(rows,method=="plane")
    u=[float(r["displacement"]) for r in rows]
    lam=[float(r["load_factor"]) for r in rows]
    peak=max(range(len(lam)),key=lam.__getitem__)
    assert 0<peak<len(lam)-1 and u[0]<1/math.sqrt(3)<u[-1],rows
    assert all(b>a for a,b in zip(u,u[1:])),rows
    assert lam[-1]<max(lam)-0.1 and abs(max(lam)-2/(3*math.sqrt(3)))<0.03,rows
    assert float(rows[0]["tangent_load"])>0 and any(float(r["tangent_load"])<0 for r in rows),rows
    print(f"ARC_LENGTH {method} limit point PASS")
    atfold,_=run("--constraint",method,"--start-fold","--steps","4","--size","16")
    certify(atfold,method=="plane",start_fold=True)
    assert abs(float(atfold[0]["tangent_load"]))<1e-8,atfold
    assert float(atfold[0]["displacement"])>1/math.sqrt(3),atfold
    print(f"ARC_LENGTH {method} exact singular tangent PASS")

# The two-bar truss traverses both force extrema and the inverted
# configuration; check both analytical folds and decreasing/increasing load.
fold=0.5-math.sqrt(math.hypot(1,0.5)**(2/3)-1)
for method in ("spherical","plane"):
    rows,log=run("--model","shallow-truss","--constraint",method,"--steps","24","--ds","0.06","--max-ds","0.08")
    certify(rows,method=="plane",True)
    u=[float(r["displacement"]) for r in rows]
    lam=[float(r["load_factor"]) for r in rows]
    slopes=[float(r["tangent_load"]) for r in rows]
    assert len(rows)==24 and u[0]<fold<1-fold<u[-1],rows
    assert all(b>a for a,b in zip(u,u[1:])),rows
    assert max(lam)>0.1 and min(lam)<-0.1,rows
    first_negative=next(i for i,s in enumerate(slopes) if s<-1e-8)
    assert any(s>1e-8 for s in slopes[first_negative+1:]),rows
    atfold,_=run("--model","shallow-truss","--constraint",method,"--start-fold","--steps","4","--ds","0.04","--max-ds","0.06")
    certify(atfold,method=="plane",True,start_fold=True)
    assert abs(float(atfold[0]["tangent_load"]))<1e-8 and float(atfold[0]["displacement"])>fold,atfold
    print(f"ARC_LENGTH {method} shallow two-bar truss snap-through PASS")

for method in ("spherical","plane"):
    rows,_=run("--constraint",method,"--alpha","2.5","--steps","8","--size","128")
    certify(rows,method=="plane",alpha=2.5)
print("ARC_LENGTH independent weighted metric and tangent PASS")

rows,log=run("--steps","4","--ds","0.5","--max-ds","0.5","--corrector-max","2")
certify(rows)
assert len(rows)==4 and sum(int(r["cutbacks"]) for r in rows)>0 and "ARC_REJECT" in log,(rows,log)
for step,ds,u,lam in re.findall(r"ARC_REJECT step=(\d+) ds=([^ ]+) accepted_u=([^ ]+) accepted_lambda=([^\n]+)",log):
    i=int(step)
    previous=(0.,0.) if i==0 else (float(rows[i-1]["displacement"]),float(rows[i-1]["load_factor"]))
    assert abs(float(u)-previous[0])<1e-10 and abs(float(lam)-previous[1])<1e-10,log
print("ARC_LENGTH adaptive cutback rollback PASS")
rows,log=run("--maxiter","1",expected=10)
assert not rows and "ARC_FAILED" in log
rows,log=run("--steps","1","--ds","0.5","--min-ds","0.5","--max-ds","0.5","--corrector-max","1",expected=10)
assert not rows and "ARC_REJECT" in log
run("--ds","nan",expected=2)
run("--min-ds","0.2",expected=2)
run("--constraint","unknown",expected=2)
print("ARC_LENGTH failure and input contracts PASS")

# Independent assembly certificate and exact Schur callback on a growing
# arrowhead graph. Two configurations use the same block-FGMRES recurrence.
def array_rows(*args, expected=0):
    return run(*args,expected=expected)
for method in ("spherical","plane"):
    common=["--model","truss-array","--constraint",method,"--size","64",
            "--steps","24","--ds","0.06","--max-ds","0.08"]
    plain,_=array_rows(*common,"--precon","none")
    bordered,_=array_rows(*common,"--precon","arrowhead")
    certify(plain,method=="plane",True)
    certify(bordered,method=="plane",True)
    for a,b in zip(plain,bordered):
        assert abs(float(a["displacement"])-float(b["displacement"]))<1e-8
        assert abs(float(a["load_factor"])-float(b["load_factor"]))<1e-8
        assert int(b["nnz"])==5*64-1 and int(b["dof"])==65
        assert int(a["pc_applications"])==0 and int(b["pc_applications"])>0
        assert int(b["linear_iterations"])<=2*int(b["linear_calls"])
        assert float(b["element_residual"])<=1e-8 and float(b["tangent_fd"])<=1e-7,b
    assert sum(int(r["linear_iterations"]) for r in bordered)<sum(int(r["linear_iterations"]) for r in plain)
    print(f"ARC_LENGTH {method} identical array path, arrowhead callback PASS")
    folded,_=array_rows("--model","truss-array","--constraint",method,"--precon","arrowhead",
                       "--start-fold","--size","8192","--steps","4","--ds","0.04","--max-ds","0.06")
    certify(folded,method=="plane",True,start_fold=True)
    assert abs(float(folded[0]["tangent_load"]))<1e-8
    assert all(int(r["dof"])==8193 and int(r["nnz"])==40959 for r in folded)
    print(f"ARC_LENGTH {method} 8193 DOF exact fold PASS")
for method in ("spherical","plane"):
    imperfect,_=array_rows("--model","truss-array-imperfect","--constraint",method,
                           "--precon","arrowhead","--size","256","--steps","24","--ds","0.06","--max-ds","0.08")
    assert len(imperfect)==24
    assert max(float(r["max_u"])-float(r["min_u"]) for r in imperfect)>1e-4
    slopes=[float(r["tangent_load"]) for r in imperfect]
    k=next(i for i,s in enumerate(slopes) if s<-1e-8)
    assert any(s>1e-8 for s in slopes[k+1:]),imperfect
    for r in imperfect:
        assert float(r["equilibrium"])<=1e-10 and float(r["constraint_error"])<=1e-10
        assert float(r["element_residual"])<=1e-8 and float(r["tangent_fd"])<=1e-7,r
    print(f"ARC_LENGTH {method} imperfect nonuniform array PASS")
run("--model","truss-array-imperfect","--start-fold",expected=2)
run("--precon","invalid",expected=2)

# Add a non-arrowhead graph. The callback omits complete leaf-to-leaf
# springs, so this is a genuinely approximate preconditioner.
for method in ("spherical","plane"):
    common=["--model","truss-array-network","--constraint",method,"--size","64",
            "--steps","24","--ds","0.06","--max-ds","0.08"]
    plain,_=run(*common,"--precon","none")
    approx,_=run(*common,"--precon","arrowhead")
    assert len(plain)==len(approx)==24
    for a,b in zip(plain,approx):
        assert abs(float(a["displacement"])-float(b["displacement"]))<1e-8
        assert abs(float(a["load_factor"])-float(b["load_factor"]))<1e-8
        assert int(b["nnz"])==7*64-5
        assert float(b["equilibrium"])<=1e-10 and float(b["constraint_error"])<=1e-10
        assert float(b["element_residual"])<=1e-8 and float(b["tangent_fd"])<=1e-7,b
    # This qualification measures, rather than asserts, Krylov work.
    # The approximate graph preconditioner need not improve every system.
    assert all(int(r["pc_applications"])==0 for r in plain)
    assert all(int(r["pc_applications"])>0 for r in approx)
    assert any(int(r["linear_iterations"])>2*int(r["linear_calls"]) for r in approx),approx
    print("ARC_NETWORK_WORK",method,"none",sum(int(r["linear_iterations"]) for r in plain),
          "arrowhead",sum(int(r["linear_iterations"]) for r in approx))
    print(f"ARC_LENGTH {method} approximate network Schur PASS")
large,_=run("--model","truss-array-network","--precon","arrowhead","--size","8192",
            "--steps","24","--ds","0.06","--max-ds","0.08")
assert len(large)==24 and all(int(r["nnz"])==7*8192-5 for r in large)
assert max(float(r["max_u"])-float(r["min_u"]) for r in large)>1e-4
slopes=[float(r["tangent_load"]) for r in large]
k=next(i for i,s in enumerate(slopes) if s<-1e-8)
assert any(s>1e-8 for s in slopes[k+1:])
assert all(float(r["equilibrium"])<=1e-10 and float(r["element_residual"])<=1e-8 for r in large)
print("ARC_LENGTH 8193 DOF non-arrowhead network PASS")
