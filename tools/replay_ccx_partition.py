#!/usr/bin/env python3
"""Private CalculiX physical AMD replay; no input upload or manufactured RHS."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys
import time

PROFILES = {
    "cpu-ilutp": (0,0,"ilut",2,5,"fp64"),
    "cpu-global": (0,0,"mfamg_ilutp",2,5,"fp64"),
    "cpu-d8": (0,8,"mfamg_ilutp",2,5,"fp64"),
    "gpu-global-priority": (1,0,"mfamg_ilutp",2,5,"fp64"),
    "gpu-d8-priority": (1,8,"mfamg_ilutp",2,5,"fp64"),
    "gpu-d8-full": (1,8,"mfamg_ilutp",1,100,"fp64"),
    "gpu-d8-priority-fp32": (1,8,"mfamg_ilutp",2,5,"fp32"),
}
DEFAULT = ("cpu-ilutp","cpu-d8","gpu-d8-priority","gpu-global-priority")
TOL=1e-8

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
    return h.hexdigest()

def environment(profile,basis,device):
    gpu,domains,precon,ls,pct,storage=PROFILES[profile]
    env={k:v for k,v in os.environ.items()
         if not k.startswith(("LIS_OPENCL","LIS_MFAMG","LIS_ILUT_RAS"))}
    env.update(OMP_NUM_THREADS="1",OMP_DYNAMIC="FALSE",
        LIS_OPENCL=str(gpu),LIS_OPENCL_GMRES="1",LIS_OPENCL_VERBOSE="1",
        LIS_OPENCL_PROFILE="1",LIS_OPENCL_PRECISION="fp64",LIS_OPENCL_ADAPTIVE="0",
        LIS_OPENCL_COMMAND_BUFFER="0",LIS_OPENCL_RECYCLE="0",
        LIS_OPENCL_BENCH_ILUTP_PROFILE="1",LIS_OPENCL_BENCH_RESTART="120",
        LIS_OPENCL_BENCH_MAXITER="500",LIS_OPENCL_TRIAL_MAXITER="500",
        LIS_OPENCL_BENCH_REUSE_REPEATS="1",LIS_OPENCL_GMRES_TRACE="1")
    if precon=="mfamg_ilutp":
        env.update(LIS_OPENCL_BENCH_MFAMG_BASIS_FILE=str(basis),
            LIS_OPENCL_BENCH_MFAMG_FINE_AGG_FACTOR="2",LIS_OPENCL_BENCH_MFAMG_DEEP_MERGE="1",
            LIS_OPENCL_BENCH_MFAMG_SMOOTH_STEPS="1",LIS_MFAMG_SPARSE_TERMINAL="1",
            LIS_MFAMG_SPARSE_TERMINAL_PASSES="8",LIS_MFAMG_DIAG="1")
    if domains:
        env.update(LIS_OPENCL_BENCH_RAS_DOMAINS=str(domains),LIS_ILUT_RAS_DIAG="1")
    if gpu:
        env.update(LIS_OPENCL_MFAMG_COMPOSITE_ISAI="1",LIS_OPENCL_MFAMG_COARSE="gpu",
            LIS_OPENCL_ILU_NATIVE_ISAI="1",LIS_OPENCL_ILU_NATIVE_ISAI_L_CAP="6",
            LIS_OPENCL_ILU_NATIVE_ISAI_U_CAP="6",LIS_OPENCL_ILU_NATIVE_ISAI_TARGET_PCT="20",
            LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=storage,LIS_OPENCL_ILU_NATIVE_ISAI_LANES="1",
            LIS_OPENCL_ISAI_LS=str(ls),LIS_OPENCL_ISAI_LS_BUDGET_PCT=str(pct),
            LIS_OPENCL_ISAI_BUILD_THREADS="1",LIS_OPENCL_ISAI_CACHE="0",
            LIS_OPENCL_ISAI_REFRESH="0",LIS_OPENCL_ISAI_RESIDUAL_CORRECTION="0")
        if domains:env["LIS_OPENCL_MFAMG_PARTITION_ISAI"]="1"
        if device is not None:env["LIS_OPENCL_DEVICE"]=device
    return env

def parse(log,rc,profile,rows,nnz):
    gpu,domains,precon,ls,pct,storage=PROFILES[profile]
    out=dict(disposition="no-result",accepted=False,wall_s=None,iterations=None,
             residual=None,device=None,device_trial_s=None,setup_s=None,payload_bytes=None)
    lines=log.splitlines()
    devices=re.findall(r"^LIS OpenCL: device type=(\S+) vendor=(.*?) name=(.*?) driver=(.*)$",log,re.M)
    if devices:out["device"]=[list(x) for x in devices]
    cert=re.findall(r"resident FGMRES certified in (\d+) iterations",log)
    fallback="trial rejected; retrying on CPU" in log
    markers=re.findall(r"native partition ISAI domains=(\d+) rows=(\d+) L=(\d+) U=(\d+) swaps=(\d+)",log)
    start=next((i for i,l in enumerate(lines) if l.startswith("requested,solver,precon,")),-1)
    if start<0:return out
    try:
        row=list(csv.DictReader(lines[start:start+2]))[0]
        if (row["requested"],row["solver"],row["precon"],int(row["rows"]),int(row["nnz"]))!=(
            "opencl" if gpu else "cpu","fgmres",precon,rows,nnz):
            out["disposition"]="wrong-problem";return out
        res=float(row["independent_relative_residual"]);reported=float(row["relative_residual"])
        wall=float(row["wall_s"]);it=int(row["iterations"])
        out.update(residual=res if math.isfinite(res) else None,wall_s=wall if math.isfinite(wall) else None,iterations=it)
        solved=rc==0 and row["status"]=="0" and 0<=res<=TOL and 0<=reported<=TOL and math.isfinite(wall) and wall>=0
        if not solved:out["disposition"]="uncertified";return out
        if domains and f"LIS_ILUT_RAS_SETUP rows={rows} domains={domains} overlap=0 schur=0" not in log:
            out["disposition"]="missing-native-domains";return out
        if precon=="mfamg_ilutp" and not re.search(rf"MFAMG interpolation basis=file rows={rows} modes=\d+ format=",log):
            out["disposition"]="missing-basis";return out
        if not gpu:
            if cert or markers:out["disposition"]="unexpected-device";return out
            out.update(disposition="cpu-certified",accepted=True);return out
        if not cert:
            out["disposition"]="cpu-fallback" if fallback else "device-not-certified"
            return out
        physical=bool(devices) and all(t=="GPU" and ("amd" in v.lower() or "advanced micro devices" in v.lower())
                                       for t,v,_,_ in devices)
        counts=re.findall(r"native ISAI applications=(\d+) spmv_launches=(\d+)",log)
        exits=re.findall(r"GMRES trace phase=exit iter=(\d+) budget=(\d+) accepted=(\d+)",log)
        good_marker=(len(markers)==1 and int(markers[0][0])==domains and int(markers[0][1])==rows
                     and int(markers[0][2])+int(markers[0][3])>0) if domains else not markers
        setup=re.findall(r"^LIS OpenCL: profile status=accepted .*?gpu_precon_setup_s=(\S+)",log,re.M)
        total=re.findall(r"^LIS OpenCL: profile status=accepted total_s=(\S+)",log,re.M)
        payload=re.findall(r"native ISAI storage=(\S+) lanes=1 local=\d+ payload_L=(\d+) payload_U=(\d+)",log)
        policies=re.findall(r"ISAI LS policy upper=(\\d+) mode=(\\d+) budget_pct=(\\d+) limit=(\\d+)",log)
        good_policy=(len(policies)==2 and {r[0] for r in policies}=={"0","1"} and
                     all(int(m)==ls and int(p)==pct for _,m,p,_ in policies) and
                     "native ISAI selected L_cap=6 U_cap=6 target_pct=20 exact_factor_uploads=0" in log)
        if not (physical and good_policy and not fallback and it>0 and cert==[str(it)] and counts==[(str(it),str(2*it))]
                and exits==[(str(it),"500","1")] and good_marker and "native MFAMG+ISAI selected" in log
                and len(setup)==len(total)==len(payload)==1 and payload[0][0]==storage):
            out["disposition"]="device-evidence-rejected";return out
        t=float(total[0]);s=float(setup[0])
        if not (math.isfinite(t) and t>=0 and math.isfinite(s) and s>=0):
            out["disposition"]="invalid-profile";return out
        out.update(disposition="amd-resident-certified",accepted=True,device_trial_s=t,setup_s=s,
                   payload_bytes=int(payload[0][1])+int(payload[0][2]))
    except (ValueError,KeyError,IndexError,TypeError):
        out["disposition"]="malformed-result"
    return out

def save(path,data):
    temp=path.with_suffix(".tmp")
    temp.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    temp.replace(path)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bench",required=True,type=Path)
    p.add_argument("--matrix",required=True,type=Path)
    p.add_argument("--rhs",required=True,type=Path)
    p.add_argument("--basis",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--profile",choices=PROFILES,action="append")
    p.add_argument("--repeats",type=int,default=3,choices=range(1,11))
    p.add_argument("--timeout",type=int,default=300)
    p.add_argument("--rows",type=int,default=60265)
    p.add_argument("--nnz",type=int,default=3629759)
    p.add_argument("--device",help="explicit LIS OpenCL device ordinal")
    p.add_argument("--revision",required=True,help="source commit used for the benchmark binary")
    a=p.parse_args()
    if a.timeout<1 or a.rows<1 or a.nnz<1:p.error("positive timeout/dimensions required")
    files={k:getattr(a,k).resolve(strict=True) for k in ("bench","matrix","rhs","basis")}
    if not all(v.is_file() for v in files.values()) or len(set(files.values()))!=4:p.error("four distinct input files required")
    a.output.mkdir(parents=True,exist_ok=False)
    hashes={k:digest(v) for k,v in files.items()}
    profiles=tuple(dict.fromkeys(a.profile or DEFAULT))
    report=dict(revision=a.revision,platform=platform.platform(),machine=platform.machine(),
        input_sha256=hashes,rows=a.rows,nnz=a.nnz,tolerance=TOL,restart=120,budget=500,
        repeats=a.repeats,profiles=profiles,complete=False,trials=[],medians={})
    path=a.output/"report.json";save(path,report)
    for rep in range(a.repeats):
        shift=rep%len(profiles)
        for profile in profiles[shift:]+profiles[:shift]:
            if any(digest(v)!=hashes[k] for k,v in files.items()):
                raise RuntimeError("input changed; report remains incomplete")
            env=environment(profile,files["basis"],a.device)
            cmd=[str(files["bench"]),str(files["matrix"]),str(files["rhs"]),"fgmres",PROFILES[profile][2],str(TOL)]
            logpath=a.output/f"{profile}-{rep}.log"
            started=time.monotonic()
            with logpath.open("w") as out:
                try:rc=subprocess.run(cmd,env=env,stdout=out,stderr=subprocess.STDOUT,timeout=a.timeout).returncode
                except subprocess.TimeoutExpired:rc=124
            result=parse(logpath.read_text(errors="replace"),rc,profile,a.rows,a.nnz)
            if rc==124:result.update(disposition="timeout",accepted=False)
            result.update(profile=profile,repeat=rep,exit=rc,process_s=time.monotonic()-started,log=logpath.name)
            report["trials"].append(result);save(path,report)
            print(profile,rep,result["disposition"],result["wall_s"],result["residual"],flush=True)
    if any(digest(v)!=hashes[k] for k,v in files.items()):raise RuntimeError("input changed during replay")
    for profile in profiles:
        trials=[r for r in report["trials"] if r["profile"]==profile]
        if len(trials)==a.repeats and all(r["accepted"] for r in trials):
            report["medians"][profile]=dict(wall_s=statistics.median(r["wall_s"] for r in trials),
                max_residual=max(r["residual"] for r in trials),min_s=min(r["wall_s"] for r in trials),
                max_s=max(r["wall_s"] for r in trials))
    baseline=report["medians"].get("cpu-ilutp")
    if baseline:
        for profile,v in report["medians"].items():
            if v["wall_s"]>0:v["speedup_vs_cpu_ilutp"]=baseline["wall_s"]/v["wall_s"]
    report["complete"]=True;save(path,report)
    return 0 if len(report["medians"])==len(profiles) else 1

if __name__=="__main__":sys.exit(main())
