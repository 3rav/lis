#!/usr/bin/env python3
"""Controlled synthetic study, not a physical GPU performance benchmark.

Use the native benchmark's independent physical residual and explicit OpenCL
trial evidence. Never treat a successful CPU fallback as a device certificate.
Only standard-library Python is needed.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import subprocess

TOL=1e-8
BUDGET=120
RESTART=40
VARIANTS=(
    ("cpu-ilutp",0,4,6,0,0),
    ("isai-4-6",1,4,6,0,0),
    ("isai-6-6",1,6,6,0,0),
    ("isai-6-6-correction",1,6,6,1,0),
    ("isai-6-6-ls",1,6,6,0,1),
    ("isai-6-6-ls-correction",1,6,6,1,1),
    ("isai-6-6-priority-correction",1,6,6,1,2),
    ("isai-6-6-ls-paired",1,6,6,2,1),
    ("isai-6-6-priority-paired",1,6,6,2,2),
    ("mfamg-isai-6-6",1,6,6,0,0),
    ("mfamg-isai-6-6-ls",1,6,6,0,1),
    ("mfamg-isai-6-6-ls-correction",1,6,6,1,1),
    ("isai-6-6-ls-correction-fp32",1,6,6,1,1),
    ("mfamg-isai-6-6-ls-fp32",1,6,6,0,1),
    ("mfamg-isai-6-6-ls-fgcrodr-k4",1,6,6,0,1),
    ("mfamg-isai-6-6-ls-fgcrodr-k8",1,6,6,0,1),
    ("mfamg-isai-6-6-ls-fgcrodr-k4-fp32",1,6,6,0,1),
    ("mfamg-isai-6-6-ls-fgcrodr-k8-fp32",1,6,6,0,1),
    ("mfamg-isai-6-6-priority-fgcrodr-k4",1,6,6,0,2),
    ("mfamg-isai-6-6-priority-fgcrodr-k4-fp32",1,6,6,0,2),
)

def fixture(path,kind,side=16):
    # Dirichlet-boundary reaction-diffusion, optional coefficient jump
    # or positive directional bias. x=ones is manufactured by the C bench.
    n=side*side
    def coeff(i,j):
        return 1e4 if kind=="contrast" and j>=side//2 else 1.
    entries=[]
    for i in range(side):
        for j in range(side):
            row=i*side+j
            k=coeff(i,j)
            diag=0.01*k
            for di,dj in ((-1,0),(1,0),(0,-1),(0,1)):
                ii,jj=i+di,j+dj
                if 0<=ii<side and 0<=jj<side:
                    other=coeff(ii,jj)
                    weight=2*k*other/(k+other)
                    if kind=="nonsymmetric":
                        weight*=1.6 if dj==1 else 0.4 if dj==-1 else 1.
                    entries.append((row+1,ii*side+jj+1,-weight))
                else:
                    weight=k
                diag+=weight
            entries.append((row+1,row+1,diag))
    with path.open("w") as f:
        f.write(f"%%MatrixMarket matrix coordinate real general\n{n} {n} {len(entries)}\n")
        for i,j,v in sorted(entries):
            f.write(f"{i} {j} {v:.17g}\n")
    return n,len(entries)

def elastic_fixture(path,rhs_path,contrast,penalty,side=12):
    """Plane-stress Q4, 2x2 Gauss quadrature, left edge clamped.

    Artificial bilateral penalty ties are not unilateral contact.
    The manufactured displacement is sinusoidal, not a physical load case.
    """
    nu=0.3
    D=[[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]
    D=[[v/(1-nu*nu) for v in row] for row in D]
    signs=((-1,-1),(1,-1),(1,1),(-1,1))
    ke=[[0.0]*8 for _ in range(8)]
    g=1/math.sqrt(3)
    for xi in (-g,g):
        for eta in (-g,g):
            B=[[0.0]*8 for _ in range(3)]
            for q,(sx,sy) in enumerate(signs):
                dx=sx*(1+sy*eta)/2
                dy=sy*(1+sx*xi)/2
                B[0][2*q]=B[2][2*q+1]=dx
                B[1][2*q+1]=B[2][2*q]=dy
            for i in range(8):
                for j in range(8):
                    ke[i][j]+=sum(B[a][i]*D[a][c]*B[c][j]
                                  for a in range(3) for c in range(3))/4
    # Symmetrize only element-rounding noise. Assemble each free pair once.
    for i in range(8):
        for j in range(i):
            ke[i][j]=ke[j][i]=(ke[i][j]+ke[j][i])/2
    free={2*(i*side+j)+d:k for k,(i,j,d) in enumerate(
          (i,j,d) for i in range(side) for j in range(1,side) for d in (0,1))}
    n=len(free)
    entries={}
    def add(i,j,v):
        if i in free and j in free:
            key=(free[i],free[j])
            entries[key]=entries.get(key,0.)+v
    for i in range(side-1):
        for j in range(side-1):
            nodes=(i*side+j,i*side+j+1,(i+1)*side+j+1,(i+1)*side+j)
            dofs=[2*p+d for p in nodes for d in (0,1)]
            young=contrast if j>=(side-1)//2 else 1.
            for k in range(8):
                for l in range(8):
                    add(dofs[k],dofs[l],young*ke[k][l])
    if penalty:
        for i in range(1,side//2):
            a=2*(i*side+side-1)
            b=2*((side-1-i)*side+side//2)
            for k,l,v in ((a,a,penalty),(b,b,penalty),(a,b,-penalty),(b,a,-penalty)):
                add(k,l,v)
    entries={key:v for key,v in entries.items() if v!=0.}
    assert all(entries.get((j,i))==v for (i,j),v in entries.items())
    assert all(entries[i,i]>0. for i in range(n))
    exact=[math.sin(.17*i+.2) for i in range(n)]
    rhs=[0.]*n
    with path.open("w") as f:
        f.write(f"%%MatrixMarket matrix coordinate real general\n{n} {n} {len(entries)}\n")
        for (i,j),v in sorted(entries.items()):
            f.write(f"{i+1} {j+1} {v:.17g}\n")
            rhs[i]+=v*exact[j]
    # LIS plain vector format: one scalar on each line.
    rhs_path.write_text("".join(f"{v:.17g}\n" for v in rhs))
    return n,len(entries)

def rigid_basis(path,side):
    """Three restricted 2D rigid-body interpolation candidates, not nullspace.

    Match elastic_fixture's free-DOF order exactly. Remove the clamped edge
    (j=0), retain Tx, Ty and rotation about the mesh center; normalize each
    column without altering its span. The clamped/penalty system need not
    annihilate these vectors. Never apply them as RHS projections.
    """
    center=(side-1)/2.
    modes=[[],[],[]]
    for i in range(side):
        for j in range(1,side):
            for d in (0,1):
                modes[0].append(float(d==0))
                modes[1].append(float(d==1))
                modes[2].append(-(i-center) if d==0 else j-center)
    n=2*side*(side-1)
    for k,m in enumerate(modes):
        require(len(m)==n,"wrong rigid-mode dimension")
        norm=math.sqrt(math.fsum(v*v for v in m))
        require(math.isfinite(norm) and norm>0.,"invalid rigid mode")
        modes[k]=[v/norm for v in m]
    # Independence check using the known orthonormal translation columns.
    rot=modes[2]
    tx=math.fsum(x*y for x,y in zip(modes[0],rot))
    ty=math.fsum(x*y for x,y in zip(modes[1],rot))
    require(math.fsum((v-tx*x-ty*y)**2
                      for v,x,y in zip(rot,modes[0],modes[1]))>0.1,
            "dependent rotation candidate")
    with path.open("w") as f:
        f.write(f"%%MatrixMarket matrix array real general\n{n} 3\n")
        for m in modes:
            for v in m:
                f.write(f"{v:.17g}\n")
    return n

def require(condition,message):
    if not condition:
        raise RuntimeError(message)

def run_case(bench,root,kind,variant,matrix,n,nnz,rhs='known',ls_budget_pct=100,
             mfamg_basis=None,fine_factor=None,deep_merge=None,mfamg_basis_modes=3,partition_domains=0):
    name,gpu,lcap,ucap,correction,ls=variant
    composite=name.startswith("mfamg-")
    storage="fp32" if name.endswith("-fp32") else "fp64"
    precon="mfamg_ilutp" if composite else "ilut"
    recycled=re.search(r"-fgcrodr-k(\d+)(?:-fp32)?$",name)
    recycle_k=int(recycled[1]) if recycled else 0
    solver="fgcrodr" if recycle_k else "fgmres"
    require(not recycle_k or (composite and 0<recycle_k<min(RESTART,n)),
            "invalid composite recycle dimension")
    # Do not inherit tuning from a previous experiment or caller.
    env={k:v for k,v in os.environ.items()
         if not k.startswith(("LIS_OPENCL","LIS_MFAMG"))}
    env.update(OMP_NUM_THREADS="1",POCL_MAX_PTHREAD_COUNT="4",
               LIS_OPENCL=str(gpu),LIS_OPENCL_GMRES="1",
               LIS_OPENCL_VERBOSE="1",LIS_OPENCL_PROFILE="1",
               LIS_OPENCL_PRECISION="fp64",LIS_OPENCL_ADAPTIVE="0",
               LIS_OPENCL_COMMAND_BUFFER="0",LIS_OPENCL_RECYCLE="0",
               LIS_OPENCL_BENCH_ILUTP_PROFILE="1",
               LIS_OPENCL_BENCH_RESTART=str(RESTART),
               LIS_OPENCL_BENCH_MAXITER=str(BUDGET),
               LIS_OPENCL_TRIAL_MAXITER=str(BUDGET),
               LIS_OPENCL_BENCH_REUSE_REPEATS="1")
    if gpu:
        env.update(LIS_OPENCL_ILU_NATIVE_ISAI="1",
                   LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP=str(lcap),
                   LIS_OPENCL_ILU_NATIVE_ISAI_U_CAP=str(ucap),
                   LIS_OPENCL_ILU_NATIVE_ISAI_TARGET_PCT="20",
                   LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=storage,
                   LIS_OPENCL_ILU_NATIVE_ISAI_LANES="1",
                   LIS_OPENCL_ISAI_BUILD_THREADS="1",
                   LIS_OPENCL_ISAI_DIAG="1",
                   LIS_OPENCL_GMRES_TRACE="1",
                   LIS_OPENCL_ISAI_RESIDUAL_CORRECTION=str(correction),
                   LIS_OPENCL_ISAI_LS=str(ls),
                   LIS_OPENCL_ISAI_LS_BUDGET_PCT=str(ls_budget_pct if ls else 100))
    if composite:
        env.update(LIS_OPENCL_MFAMG_COMPOSITE_ISAI="1",LIS_OPENCL_MFAMG_COARSE="gpu",
                   LIS_MFAMG_SPARSE_TERMINAL="1",LIS_MFAMG_SPARSE_TERMINAL_PASSES="8",
                   LIS_OPENCL_BENCH_MFAMG_SMOOTH_STEPS="1",LIS_MFAMG_DIAG="1")
        if mfamg_basis is None:
            env["LIS_OPENCL_BENCH_MFAMG_BASIS"]="constant"
        else:
            env["LIS_OPENCL_BENCH_MFAMG_BASIS_FILE"]=str(mfamg_basis)
        if fine_factor is not None:
            env["LIS_OPENCL_BENCH_MFAMG_FINE_AGG_FACTOR"]=str(fine_factor)
        if deep_merge is not None:
            env["LIS_OPENCL_BENCH_MFAMG_DEEP_MERGE"]=str(deep_merge)
    if partition_domains:
        require(composite and gpu and not recycle_k and ls and not correction
                and 2<=partition_domains<=16,"invalid partition profile")
        env.update(LIS_OPENCL_MFAMG_PARTITION_ISAI="1",
                   LIS_OPENCL_BENCH_RAS_DOMAINS=str(partition_domains),
                   LIS_ILUT_RAS_DIAG="1")
    if recycle_k:
        env.update(LIS_OPENCL_RECYCLE="1",LIS_OPENCL_RECYCLE_MFAMG_ISAI="1",
                   LIS_OPENCL_BENCH_RECYCLE_K=str(recycle_k))
    logfile=root/f"{kind}-{name}.log"
    with logfile.open("w") as f:
        proc=subprocess.run([str(bench),str(matrix),str(rhs),solver,precon,str(TOL)],
                            env=env,stdout=f,stderr=subprocess.STDOUT,timeout=120)
    log=logfile.read_text()
    print(f"\n===== {kind} {name} exit={proc.returncode} =====\n{log}",flush=True)
    label=f"{kind}/{name}"
    lines=log.splitlines()
    start=next((i for i,line in enumerate(lines) if line.startswith("requested,solver,precon,")),-1)
    require(start>=0,label+": missing benchmark CSV")
    rows=list(csv.DictReader(lines[start:start+2]))
    require(len(rows)==1,label+": missing result")
    row=rows[0]
    require(int(row["rows"])==n and int(row["nnz"])==nnz and row["precon"]==precon
            and row["requested"]==("opencl" if gpu else "cpu") and row["solver"]==solver,label+": wrong problem")
    status=int(row["status"])
    independent=float(row["independent_relative_residual"])
    reported=float(row["relative_residual"])
    require(math.isfinite(independent) and independent>=0 and math.isfinite(reported)
            and reported>=0,label+": nonfinite residual")
    success=(status==0 and independent<=TOL and reported<=TOL)
    require((proc.returncode==0 and success) or (proc.returncode==1 and status==4),
            label+": unexpected numerical or setup failure")
    result=dict(fixture=kind,variant=name,rows=n,nnz=nnz,restart=RESTART,budget=BUDGET,
                exit=proc.returncode,final_status=status,final_iterations=int(row["iterations"]),
                independent_residual=independent,wall_s=float(row["wall_s"]),
                device_certified="",device_iterations="",device_residual="",device_trial_s="",
                device_iteration_s="",fallback="",factor_applications="",factor_launches="",
                setup_s="",factor_nnz_L="",factor_nnz_U="",factor_visits_L="",factor_visits_U="",
                ls_attempts_L="",ls_attempts_U="",ls_improved_L="",ls_improved_U="",
                ls_budget_skips_L="",ls_budget_skips_U="",ls_work_L="",ls_work_U="",ls_budget_pct="",
                correction_reductions="",mfamg_basis="",mfamg_levels="",
                mfamg_first_coarse="",mfamg_terminal_n="",mfamg_weak_transfers="",
                mfamg_sparse_terminal="",isai_storage="",payload_L="",payload_U="",
                solver=solver,recycle_k=recycle_k,recycle_rank="",recycle_updates="")
    if partition_domains:
        marker=re.findall(r"native partition ISAI domains=(\d+) rows=(\d+) L=(\d+) U=(\d+) swaps=(\d+)",log)
        require(len(marker)==1 and int(marker[0][0])==partition_domains and int(marker[0][1])==n
                and int(marker[0][2])+int(marker[0][3])>0,label+": missing partition setup evidence")
        result.update(partition_domains=partition_domains,host_L=int(marker[0][2]),
                      host_U=int(marker[0][3]),pivot_swaps=int(marker[0][4]))
    else:
        require("native partition ISAI domains=" not in log,label+": unexpected partition path")
    if not gpu:
        require("resident FGMRES certified" not in log,label+": CPU control used OpenCL")
        return result
    require(f"native ISAI selected L_cap={lcap} U_cap={ucap} target_pct=20 exact_factor_uploads=0" in log,
            label+": requested factor path did not execute")
    exits=re.findall(r"GMRES trace phase=exit iter=(\d+) budget=(\d+) accepted=(\d+)",log)
    traces=re.findall(r"GMRES trace phase=restart iter=(\d+) relative_residual=(\S+)",log)
    counts=re.findall(r"native ISAI applications=(\d+) spmv_launches=(\d+)",log)
    profiles=re.findall(r"^LIS OpenCL: profile status=(\S+) total_s=(\S+).*?iterations_s=(\S+)",log,re.M)
    require(len(exits)==len(counts)==len(profiles)==1 and traces,label+": missing/ambiguous device evidence")
    iterations,budget,accepted=map(int,exits[0])
    applications,launches=map(int,counts[0])
    device_res=float(traces[-1][1])
    require(budget==BUDGET and 0<iterations<=budget and int(traces[-1][0])==iterations
            and math.isfinite(device_res) and device_res>=0,label+": invalid device trace")
    require(applications==iterations*(1+int(bool(correction) and not composite)) and launches==2*applications,
            label+": factor application accounting mismatch")
    if composite:
        selected=re.findall(r"native MFAMG\+ISAI selected levels=(\d+) smooth_steps=1",log)
        applies=re.findall(r"native MFAMG\+ISAI applications=(\d+) accepted=(\d+)",log)
        require(len(selected)==1 and int(selected[0])>=2 and applies==[(str(iterations),str(accepted))],
                label+": missing multilevel composite evidence")
        result["mfamg_basis"]=("rigid-3d" if mfamg_basis_modes==6 else "rigid-2d") if mfamg_basis is not None else "constant"
        result["mfamg_levels"]=int(selected[0])
        if mfamg_basis is not None:
            require(f"LIS benchmark: MFAMG interpolation basis=file rows={n} modes={mfamg_basis_modes} format=array" in log,
                    label+": missing external rigid basis evidence")
            norms=re.findall(r"MFAMG basis column=(\d+) norm=(\S+)",log)
            require(len(norms)==mfamg_basis_modes and {k for k,_ in norms}=={str(k) for k in range(1,mfamg_basis_modes+1)} and
                    all(abs(float(v)-1.)<1e-12 for _,v in norms),label+": invalid rigid basis norms")
        else:
            require("LIS benchmark: MFAMG interpolation basis=constant" in log,label+": wrong basis")
        # Only the original setup, not any later CPU retry.
        setup_log=log.split("native MFAMG+ISAI selected",1)[0]
        transfers=re.findall(r"LIS_MFAMG_DIAG_TRANSFER level=(\d+) mpi_rank=0 n=(\d+) aggregates=\d+ coarse_n=(\d+) ratio=\S+ modes=(\d+) [^\n]*poor_coarsening=(\d+)",setup_log)
        if transfers:
            levels=[tuple(map(int,t)) for t in transfers]
            require(levels[0][1]==n and all(0<coarse<=rows for _,rows,coarse,_,_ in levels),
                    label+": invalid transfer dimensions")
            result["mfamg_first_coarse"]=levels[0][2]
            result["mfamg_terminal_n"]=levels[-1][2]
            result["mfamg_weak_transfers"]=sum(t[4] for t in levels)
        if mfamg_basis is not None:
            require(bool(transfers) and int(transfers[0][3])==mfamg_basis_modes,label+": missing rigid-mode hierarchy evidence")
        sparse=re.findall(r"MFAMG SPARSE TERMINAL: levels=(\d+) terminal_n=(\d+) dense_limit=\d+ smoother=\S+ passes=(\d+)",setup_log)
        result["mfamg_sparse_terminal"]=int(bool(sparse))
        if sparse:
            require(len(sparse)==1 and int(sparse[0][0])==int(selected[0]) and sparse[0][2]=="8",
                    label+": inconsistent sparse terminal")
            result["mfamg_terminal_n"]=int(sparse[0][1])
    fallback="trial rejected; retrying on CPU" in log
    certificate="resident FGCRO-DR certified" if recycle_k else "resident FGMRES certified"
    require(accepted in (0,1) and fallback==(accepted==0)
            and (certificate in log)==(accepted==1),
            label+": contradictory acceptance/fallback")
    require((accepted and success and device_res<=TOL) or
            (not accepted and iterations==budget),label+": unexpected early device rejection")
    if recycle_k:
        require(f"FGCRO-DR restart={RESTART} recycle_k={recycle_k} intra=1" in log,
                label+": wrong recycle policy")
        if accepted:
            q=re.findall(r"resident FGCRO-DR certified in (\d+) iterations recycle=(\d+) updates=(\d+)",log)
            require(len(q)==1 and int(q[0][0])==iterations and
                    0<int(q[0][1])<=recycle_k and int(q[0][2])>=1,
                    label+": missing certified recycled basis")
            result["recycle_rank"]=int(q[0][1])
            result["recycle_updates"]=int(q[0][2])
    if correction:
        evidence=re.findall(r"native ISAI residual correction attempts=(\d+) updates=(\d+) clipped=(\d+) alpha_min=(\S+) alpha_max=(\S+) accepted=(\d+)",log)
        require(len(evidence)==1,label+": missing correction evidence")
        a,u,c,lo,hi,ok=evidence[0]
        require(int(a)==iterations and 0<int(u)<=int(a) and 0<=int(c)<=int(u)
                and -2<=float(lo)<=float(hi)<=2 and int(ok)==accepted,label+": invalid correction evidence")
    paired=re.findall(r"native ISAI correction paired_reductions=(\d+)",log)
    if correction==2:
        require(len(paired)==1 and int(paired[0])==iterations,label+": missing paired reduction evidence")
        result["correction_reductions"]=int(paired[0])
    else:
        require(not paired,label+": unexpected paired reduction")
        if correction==1:
            result["correction_reductions"]=2*iterations
    factor_builds=re.findall(r"native ISAI factor upper=(\d+) cap=(\d+) nnz=(\d+) visits=(\d+) status=ok",log)
    require(len(factor_builds)==2 and {q[0] for q in factor_builds}=={"0","1"},label+": missing factor build evidence")
    for upper,cap,entries,visits in factor_builds:
        suffix="U" if upper=="1" else "L"
        require(int(cap)==(ucap if upper=="1" else lcap)
                and n<=int(entries)<=n*int(cap) and 0<int(visits)<=200000000,
                label+": invalid factor build accounting")
        result["factor_nnz_"+suffix]=int(entries)
        result["factor_visits_"+suffix]=int(visits)
    payload=re.findall(r"native ISAI storage=(\S+) lanes=(\d+) local=\d+ payload_L=(\d+) payload_U=(\d+)",log)
    require(len(payload)==1 and payload[0][0]==storage and payload[0][1]=="1",
            label+": wrong ISAI storage policy")
    result["isai_storage"]=storage
    for suffix,value in zip(("L","U"),payload[0][2:]):
        expected=(n+1)*4+int(result["factor_nnz_"+suffix])*(8 if storage=="fp32" else 12)
        if storage=="fp32":
            expected+=n*2
        require(int(value)==expected,label+": wrong packed payload size")
        result["payload_"+suffix]=int(value)
    setup=re.findall(r"^LIS OpenCL: profile status=\S+ .*?gpu_precon_setup_s=(\S+)",log,re.M)
    require(len(setup)==1 and math.isfinite(float(setup[0])) and float(setup[0])>=0,
            label+": missing or invalid setup timing")
    result["setup_s"]=float(setup[0])
    if ls:
        result["ls_budget_pct"]=ls_budget_pct
        policies=re.findall(r"ISAI LS policy upper=(\d+) mode=(\d+) budget_pct=(\d+) limit=(\d+)",log)
        require(len(policies)==2 and {q[0] for q in policies}=={"0","1"} and
                all(int(mode)==ls and int(pct)==ls_budget_pct and int(limit)==2000000*ls_budget_pct
                    for _,mode,pct,limit in policies),label+": invalid LS policy")
        evidence=re.findall(r"ISAI fixed-pattern LS upper=(\d+) rows=(\d+) attempts=(\d+) improved=(\d+) budget_skips=(\d+) work=(\d+)",log)
        require(len(evidence)==2 and {q[0] for q in evidence}=={"0","1"},label+": missing LS evidence")
        for upper,nrows,attempts,improved,skipped,work in evidence:
            require(int(nrows)==n and 0<=int(improved)+int(skipped)<=int(attempts)<=n
                    and 0<=int(work)<=2000000*ls_budget_pct,label+": invalid LS accounting")
            suffix="U" if upper=="1" else "L"
            result["ls_attempts_"+suffix]=int(attempts)
            result["ls_improved_"+suffix]=int(improved)
            result["ls_budget_skips_"+suffix]=int(skipped)
            result["ls_work_"+suffix]=int(work)
        require(int(result["ls_improved_L"])+int(result["ls_improved_U"])>0,label+": no LS refinement executed")
    else:
        require("ISAI fixed-pattern LS upper=" not in log,label+": default unexpectedly changed")
    profile_status,total,phase=profiles[0]
    require(profile_status==("accepted" if accepted else "rejected"),label+": profile mismatch")
    result.update(device_certified=accepted,device_iterations=iterations,device_residual=device_res,
                  device_trial_s=float(total),device_iteration_s=float(phase),fallback=int(fallback),
                  factor_applications=applications,factor_launches=launches)
    return result

def main():
    global BUDGET,RESTART
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bench",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--structural-only",action="store_true")
    parser.add_argument("--side",type=int,default=12,help="elastic mesh nodes per side (4..48)")
    parser.add_argument("--budget",type=int,default=BUDGET)
    parser.add_argument("--restart",type=int,default=RESTART)
    parser.add_argument("--variant",choices=[v[0] for v in VARIANTS],action="append")
    parser.add_argument("--ls-budget-pct",type=int,default=100)
    parser.add_argument("--mfamg-basis",choices=("constant","rigid-2d"),default="constant")
    parser.add_argument("--mfamg-fine-factor",type=int,choices=(0,2,3,4))
    parser.add_argument("--mfamg-deep-merge",type=int,choices=(0,1))
    args=parser.parse_args()
    if not 4<=args.side<=48 or not 1<=args.restart<=128 or not args.restart<=args.budget<=500:
        parser.error("require side=4..48 and 1<=restart<=128, restart<=budget<=500")
    if not 1<=args.ls_budget_pct<=100:
        parser.error("require LS budget percent 1..100")
    BUDGET,RESTART=args.budget,args.restart
    variants=[v for v in VARIANTS if (v[0] in args.variant if args.variant else
                                     not v[0].startswith("mfamg-") and not v[0].endswith("-fp32"))]
    if args.mfamg_basis=="rigid-2d" and not args.structural_only:
        parser.error("rigid-2d basis requires --structural-only")
    kinds=("elastic","elastic-contrast","elastic-penalty")
    if not args.structural_only:
        kinds=("diffusion","contrast","nonsymmetric")+kinds
    bench=args.bench.resolve()
    root=args.output.resolve()
    root.mkdir(parents=True,exist_ok=True)
    with (root/"summary.csv").open("w",newline="") as out:
        writer=None
        for kind in kinds:
            matrix=root/f"{kind}.mtx"
            rhs="known"
            if kind.startswith("elastic"):
                rhs=root/f"{kind}.rhs"
                n,nnz=elastic_fixture(matrix,rhs,
                    1e4 if kind!="elastic" else 1.,
                    1e4 if kind=="elastic-penalty" else 0.,side=args.side)
            else:
                n,nnz=fixture(matrix,kind)
            basis=None
            if args.mfamg_basis=="rigid-2d":
                basis=root/f"{kind}.modes.mtx"
                require(rigid_basis(basis,args.side)==n,"basis and matrix size mismatch")
            controls={}
            for variant in variants:
                row=run_case(bench,root,kind,variant,matrix,n,nnz,rhs,args.ls_budget_pct,
                             basis,args.mfamg_fine_factor,args.mfamg_deep_merge)
                if variant[1]:
                    key=(variant[2],variant[3],variant[0].startswith("mfamg-"))
                    pattern=(row["factor_nnz_L"],row["factor_nnz_U"],
                             row["factor_visits_L"],row["factor_visits_U"])
                    if key in controls:
                        require(controls[key]==pattern,
                                f"{kind}/{variant[0]}: factor counts or greedy work changed")
                    controls[key]=pattern
                if writer is None:
                    writer=csv.DictWriter(out,fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                out.flush()
    print((root/"summary.csv").read_text(),flush=True)
    print("PASS: synthetic study evidence and independent certificates; no hardware speedup claim")

if __name__=="__main__":
    main()
