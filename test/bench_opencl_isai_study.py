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
    ("cpu-ilutp",0,4,6,0),
    ("isai-4-6",1,4,6,0),
    ("isai-6-6",1,6,6,0),
    ("isai-6-6-correction",1,6,6,1),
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

def require(condition,message):
    if not condition:
        raise RuntimeError(message)

def run_case(bench,root,kind,variant,matrix,n,nnz):
    name,gpu,lcap,ucap,correction=variant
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
                   LIS_OPENCL_ISAI_BUILD_THREADS="1",
                   LIS_OPENCL_ISAI_DIAG="1",
                   LIS_OPENCL_GMRES_TRACE="1",
                   LIS_OPENCL_ISAI_RESIDUAL_CORRECTION=str(correction))
    logfile=root/f"{kind}-{name}.log"
    with logfile.open("w") as f:
        proc=subprocess.run([str(bench),str(matrix),"known","fgmres","ilut",str(TOL)],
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
    require(int(row["rows"])==n and int(row["nnz"])==nnz and row["precon"]=="ilut"
            and row["requested"]==("opencl" if gpu else "cpu"),label+": wrong problem")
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
                device_iteration_s="",fallback="",factor_applications="",factor_launches="")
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
    require(applications==iterations*(1+correction) and launches==2*applications,
            label+": factor application accounting mismatch")
    fallback="trial rejected; retrying on CPU" in log
    require(accepted in (0,1) and fallback==(accepted==0)
            and ("resident FGMRES certified" in log)==(accepted==1),
            label+": contradictory acceptance/fallback")
    require((accepted and success and device_res<=TOL) or
            (not accepted and iterations==budget),label+": unexpected early device rejection")
    if correction:
        evidence=re.findall(r"native ISAI residual correction attempts=(\d+) updates=(\d+) clipped=(\d+) alpha_min=(\S+) alpha_max=(\S+) accepted=(\d+)",log)
        require(len(evidence)==1,label+": missing correction evidence")
        a,u,c,lo,hi,ok=evidence[0]
        require(int(a)==iterations and 0<int(u)<=int(a) and 0<=int(c)<=int(u)
                and -2<=float(lo)<=float(hi)<=2 and int(ok)==accepted,label+": invalid correction evidence")
    profile_status,total,phase=profiles[0]
    require(profile_status==("accepted" if accepted else "rejected"),label+": profile mismatch")
    result.update(device_certified=accepted,device_iterations=iterations,device_residual=device_res,
                  device_trial_s=float(total),device_iteration_s=float(phase),fallback=int(fallback),
                  factor_applications=applications,factor_launches=launches)
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bench",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    bench=args.bench.resolve()
    root=args.output.resolve()
    root.mkdir(parents=True,exist_ok=True)
    with (root/"summary.csv").open("w",newline="") as out:
        writer=None
        for kind in ("diffusion","contrast","nonsymmetric"):
            matrix=root/f"{kind}.mtx"
            n,nnz=fixture(matrix,kind)
            for variant in VARIANTS:
                row=run_case(bench,root,kind,variant,matrix,n,nnz)
                if writer is None:
                    writer=csv.DictWriter(out,fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                out.flush()
    print((root/"summary.csv").read_text(),flush=True)
    print("PASS: synthetic study evidence and independent certificates; no hardware speedup claim")

if __name__=="__main__":
    main()
