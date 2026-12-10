#!/usr/bin/env python3
"""Final partition controls and matched fresh-process PoCL cost medians.

Never treat CPU fallback as a resident certificate. Times are not physical GPU
performance. All controls share the original CSR, RHS, basis and restart.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import bench_opencl_h8_study as h8
from bench_opencl_isai_study import require

KINDS=("elastic3d","elastic3d-contrast","elastic3d-penalty")
PROFILES=(
    ("cpu-global",0,0,1,100,"fp64"),
    ("cpu-d8",0,8,1,100,"fp64"),
    ("global-priority",1,0,2,5,"fp64"),
    ("d8-full",1,8,1,100,"fp64"),
    ("d8-priority",1,8,2,5,"fp64"),
    ("d8-priority-fp32",1,8,2,5,"fp32"),
)

def env_for(basis,profile):
    name,gpu,domains,ls,pct,storage=profile
    env={k:v for k,v in os.environ.items()
         if not k.startswith(("LIS_OPENCL","LIS_MFAMG","LIS_ILUT_RAS"))}
    env.update(OMP_NUM_THREADS="1",OMP_DYNAMIC="FALSE",POCL_MAX_PTHREAD_COUNT="4",
        LIS_OPENCL=str(gpu),LIS_OPENCL_GMRES="1",LIS_OPENCL_VERBOSE="1",
        LIS_OPENCL_PROFILE="1",LIS_OPENCL_PRECISION="fp64",LIS_OPENCL_ADAPTIVE="0",
        LIS_OPENCL_COMMAND_BUFFER="0",LIS_OPENCL_RECYCLE="0",
        LIS_OPENCL_MFAMG_COMPOSITE_ISAI="1",LIS_OPENCL_MFAMG_COARSE="gpu",
        LIS_MFAMG_SPARSE_TERMINAL="1",LIS_MFAMG_SPARSE_TERMINAL_PASSES="8",
        LIS_OPENCL_BENCH_MFAMG_BASIS_FILE=str(basis),LIS_MFAMG_DIAG="1",
        LIS_OPENCL_BENCH_MFAMG_FINE_AGG_FACTOR="2",LIS_OPENCL_BENCH_MFAMG_DEEP_MERGE="1",
        LIS_OPENCL_BENCH_MFAMG_SMOOTH_STEPS="1",LIS_OPENCL_BENCH_ILUTP_PROFILE="1",
        LIS_OPENCL_BENCH_RESTART="20",LIS_OPENCL_BENCH_MAXITER="240",
        LIS_OPENCL_TRIAL_MAXITER="240",LIS_OPENCL_BENCH_REUSE_REPEATS="1",
        LIS_OPENCL_ILU_NATIVE_ISAI="1",LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP="6",
        LIS_OPENCL_ILU_NATIVE_ISAI_U_CAP="6",LIS_OPENCL_ILU_NATIVE_ISAI_TARGET_PCT="20",
        LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=storage,LIS_OPENCL_ILU_NATIVE_ISAI_LANES="1",
        LIS_OPENCL_ISAI_BUILD_THREADS="1",LIS_OPENCL_ISAI_LS=str(ls),
        LIS_OPENCL_ISAI_LS_BUDGET_PCT=str(pct),LIS_OPENCL_ISAI_CACHE="0",
        LIS_OPENCL_ISAI_REFRESH="0",LIS_OPENCL_ISAI_RESIDUAL_CORRECTION="0",
        LIS_OPENCL_GMRES_TRACE="1",LIS_ILUT_RAS_DIAG="1")
    if domains:
        env["LIS_OPENCL_BENCH_RAS_DOMAINS"]=str(domains)
        if gpu: env["LIS_OPENCL_MFAMG_PARTITION_ISAI"]="1"
    return env

def trial(bench,root,label,fixture,env,expected,partition):
    matrix,rhs,basis,n,nnz=fixture
    proc=subprocess.run([str(bench),str(matrix),str(rhs),"fgmres","mfamg_ilutp","1e-8"],
        env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=180)
    log=proc.stdout
    (root/(label+".log")).write_text(log)
    require(proc.returncode==0,label+": solve failed; see saved log\n"+log[-3500:])
    lines=log.splitlines()
    start=next((i for i,l in enumerate(lines) if l.startswith("requested,solver,precon,")),-1)
    require(start>=0,label+": missing CSV")
    row=list(csv.DictReader(lines[start:start+2]))[0]
    res=float(row["independent_relative_residual"]);reported=float(row["relative_residual"])
    require(int(row["rows"])==n and int(row["nnz"])==nnz and row["precon"]=="mfamg_ilutp"
        and row["solver"]=="fgmres" and row["status"]=="0"
        and math.isfinite(res) and 0<=res<=1e-8 and math.isfinite(reported) and 0<=reported<=1e-8,
        label+": invalid physical certificate")
    require(f"MFAMG interpolation basis=file rows={n} modes=6 format=array" in log,label+": wrong basis")
    domains=int(env.get("LIS_OPENCL_BENCH_RAS_DOMAINS","0"))
    overlap=int(env.get("LIS_OPENCL_BENCH_RAS_OVERLAP","0"))
    schur=int(env.get("LIS_OPENCL_BENCH_RAS_SCHUR","0"))
    if domains:
        require(f"LIS_ILUT_RAS_SETUP rows={n} domains={domains} overlap={overlap} schur={schur}" in log,
            label+": missing native RAS control")
    else:
        require("LIS_ILUT_RAS_SETUP rows=" not in log,label+": unexpected RAS")
    cert="resident FGMRES certified" in log
    fallback="FGMRES trial rejected; retrying on CPU" in log
    marker=re.findall(r"native partition ISAI domains=(\d+) rows=(\d+) L=(\d+) U=(\d+) swaps=(\d+)",log)
    require(bool(marker)==partition and (not marker or
        (len(marker)==1 and int(marker[0][0])==domains and int(marker[0][1])==n)),
        label+": unexpected partition device setup")
    require(cert==(expected=="resident") and fallback==(expected=="rejected"),label+": wrong disposition")
    exits=re.findall(r"GMRES trace phase=exit iter=(\d+) budget=(\d+) accepted=(\d+)",log)
    counts=re.findall(r"native ISAI applications=(\d+) spmv_launches=(\d+)",log)
    timing={}
    if expected in ("resident","rejected"):
        require(len(exits)==len(counts)==1,label+": missing device evidence")
        it,budget,ok=map(int,exits[0]); applies,launches=map(int,counts[0])
        require(0<it<=budget and applies==it and launches==2*it and
            ok==int(expected=="resident"),label+": invalid device accounting")
        if expected=="rejected":
            require(it==budget==1,label+": forced trial did not run exactly one direction")
        p=re.findall(r"^LIS OpenCL: profile status=(\S+) total_s=(\S+).*?iterations_s=(\S+)",log,re.M)
        setup=re.findall(r"^LIS OpenCL: profile status=\S+ .*?gpu_precon_setup_s=(\S+)",log,re.M)
        payload=re.findall(r"native ISAI storage=(\S+) lanes=1 local=\d+ payload_L=(\d+) payload_U=(\d+)",log)
        require(len(p)==len(setup)==len(payload)==1,label+": missing profile")
        require(p[0][0]==("accepted" if expected=="resident" else "rejected"),label+": wrong profile")
        timing=dict(device_trial_s=float(p[0][1]),device_iteration_s=float(p[0][2]),
            setup_s=float(setup[0]),payload_bytes=int(payload[0][1])+int(payload[0][2]))
    else:
        require(not exits and not counts and "native MFAMG+ISAI selected" not in log,label+": unsupported path entered trial")
    out=dict(label=label,rows=n,domains=domains,overlap=overlap,schur=schur,
        disposition=expected,iterations=int(row["iterations"]),residual=res,wall_s=float(row["wall_s"]),
        device_trial_s="",device_iteration_s="",setup_s="",payload_bytes="")
    out.update(timing)
    require(all(math.isfinite(float(out[k])) and float(out[k])>=0
        for k in ("wall_s","device_trial_s","device_iteration_s","setup_s") if out[k]!=""),
        label+": invalid timing")
    print(f"{label} {expected} iter={out['iterations']} residual={res:.3g} wall_s={out['wall_s']:.6g}",flush=True)
    return out

def write(path,rows):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def guards(bench,root):
    root.mkdir(parents=True,exist_ok=True)
    fixture=h8.fixture(root,"elastic3d",6)
    cpu=("cpu",0,2,1,100,"fp64");gpu=("gpu",1,2,1,100,"fp64")
    env=env_for(fixture[2],gpu);base=env_for(fixture[2],cpu)
    rows=[]
    ref=trial(bench,root,"cpu-reference",fixture,base,"cpu",False);rows.append(ref)
    rows.append(trial(bench,root,"resident-positive",fixture,env,"resident",True))
    denied=(
        ("missing-opt-in",{"LIS_OPENCL_MFAMG_PARTITION_ISAI":None}),
        ("invalid-opt-in",{"LIS_OPENCL_MFAMG_PARTITION_ISAI":"invalid"}),
        ("disabled-opt-in",{"LIS_OPENCL_MFAMG_PARTITION_ISAI":"0"}),
        ("weighted",{"LIS_OPENCL_ISAI_RESIDUAL_CORRECTION":"1"}),
        ("no-ls",{"LIS_OPENCL_ISAI_LS":"0"}),
        ("fp16",{"LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE":"fp16"}),
        ("cache",{"LIS_OPENCL_ISAI_CACHE":"1"}),
        ("recycle",{"LIS_OPENCL_RECYCLE":"1"}),
    )
    for name,change in denied:
        e=dict(env)
        for k,v in change.items():
            if v is None:e.pop(k,None)
            else:e[k]=v
        out=trial(bench,root,name,fixture,e,"cpu",False);rows.append(out)
        require(out["iterations"]==ref["iterations"],name+": CPU reference iteration mismatch")
    for name,changes in (("overlap",{"LIS_OPENCL_BENCH_RAS_OVERLAP":"1"}),
                         ("schur",{"LIS_OPENCL_BENCH_RAS_OVERLAP":"1","LIS_OPENCL_BENCH_RAS_SCHUR":"1"})):
        ref2=trial(bench,root,"cpu-"+name,fixture,dict(base,**changes),"cpu",False);rows.append(ref2)
        out=trial(bench,root,name,fixture,dict(env,**changes),"cpu",False);rows.append(out)
        require(out["iterations"]==ref2["iterations"],name+": CPU reference iteration mismatch")
    out=trial(bench,root,"forced-budget",fixture,dict(env,LIS_OPENCL_TRIAL_MAXITER="1"),"rejected",True)
    rows.append(out)
    require(out["iterations"]==ref["iterations"],"fallback did not restore native solve")
    write(root/"guards.csv",rows)
    print("PASS: partition positive, 10 unsupported configurations and forced rejected trial",flush=True)

def costs(bench,root,side):
    root.mkdir(parents=True,exist_ok=True);rows=[];med=[]
    for kind in KINDS:
        fixture=h8.fixture(root,kind,side)
        for repeat in range(3):
            # Rotate order, avoiding a fixed profile always being first.
            order=PROFILES[repeat:]+PROFILES[:repeat]
            for p in order:
                name,gpu,domains,*_=p
                out=trial(bench,root,f"{kind}-{name}-r{repeat}",fixture,env_for(fixture[2],p),
                    "resident" if gpu else "cpu",bool(gpu and domains))
                out.update(fixture=kind,profile=name,repeat=repeat);rows.append(out)
                write(root/"trials.csv",rows)
        for p in PROFILES:
            subset=[r for r in rows if r["fixture"]==kind and r["profile"]==p[0]]
            require(len(subset)==3,"missing repeat")
            require(len({r["iterations"] for r in subset})==1,"iteration drift across repeats")
            result=dict(fixture=kind,rows=fixture[3],profile=p[0],repeats=3,
                iterations=subset[0]["iterations"],max_residual=max(r["residual"] for r in subset))
            for key in ("wall_s","device_trial_s","setup_s","device_iteration_s","payload_bytes"):
                vals=[r[key] for r in subset if r[key]!=""]
                result[key+"_median"]=statistics.median(vals) if vals else ""
                if key=="wall_s":
                    result["wall_s_min"]=min(vals);result["wall_s_max"]=max(vals)
            med.append(result)
            write(root/"medians.csv",med)
    print((root/"medians.csv").read_text(),flush=True)
    require(len(rows)==54,"incomplete repeated study")
    print("PASS: 54 matched fresh-process controls; timing descriptive only",flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bench",type=Path);parser.add_argument("output",type=Path)
    parser.add_argument("--side",type=int,choices=(8,10),default=8)
    parser.add_argument("--guards",action="store_true")
    args=parser.parse_args()
    if args.guards:guards(args.bench.resolve(),args.output.resolve())
    else:costs(args.bench.resolve(),args.output.resolve(),args.side)
if __name__=="__main__":main()
