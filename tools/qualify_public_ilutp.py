#!/usr/bin/env python3
"""Public-matrix cold-start audit. No private input, no silent exclusions."""
import argparse
import hashlib
import json
import pathlib
import subprocess
import tarfile
import sys
import shutil
import importlib.util
import math

ROOT=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("tune",ROOT/"ilutp_budget_tune.py")
tune=importlib.util.module_from_spec(spec)
spec.loader.exec_module(tune)

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()

def extract_matrix(archive, dest, name):
    # Extract only the expected regular matrix member; ignore RHS and
    # other members, never call extractall on an external archive.
    with tarfile.open(archive,"r:gz") as tf:
        member=tf.getmember(name+"/"+name+".mtx")
        if not member.isfile() or not 0<member.size<=512*2**20:
            raise ValueError("unexpected archive member")
        with tf.extractfile(member) as src,dest.open("wb") as dst:
            shutil.copyfileobj(src,dst)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("name")
    p.add_argument("--worker",type=pathlib.Path,required=True)
    p.add_argument("--workdir",type=pathlib.Path,required=True)
    p.add_argument("--ranking",choices=["index","numeric"],required=True)
    p.add_argument("--memory-gib",type=float,default=2)
    p.add_argument("--timeout",type=int,default=45)
    p.add_argument("--tol",type=float,default=1e-10)
    p.add_argument("--threads",type=int,nargs="+",default=[1,4])
    p.add_argument("--multipliers",type=int,nargs="+",default=[1,4,16])
    p.add_argument("--repetitions",type=int,default=2)
    a=p.parse_args()
    if not (0<a.memory_gib<=64 and 0<a.tol<1 and 1<=a.timeout<=600
            and 1<=a.repetitions<=5 and all(1<=x<=64 for x in a.threads)
            and all(1<=x<=1000 for x in a.multipliers)):
        p.error("invalid limits")
    entries=json.loads((ROOT/"public_matrix_manifest.json").read_text())
    m=next((x for x in entries if x["name"]==a.name),None)
    if m is None:p.error("unknown public matrix")
    a.workdir.mkdir(parents=True,exist_ok=True)
    output=a.workdir/f"{a.name}-{a.ranking}.json"
    report={"matrix":m,"ranking":a.ranking,"memory_gib":a.memory_gib,
            "tol":a.tol,"maxiter":500,"restart":50,"rhs":"manufactured",
            "repetitions":a.repetitions,"trials":[],"selected":None}
    def finish(state,rc):
        report["state"]=state
        output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
        print("PUBLIC_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="trials"}),flush=True)
        return rc
    archive=a.workdir/(a.name+".tar.gz")
    matrix=a.workdir/(a.name+".mtx")
    try:
        # Use the collection's published Matrix Market download route.
        # Fail explicitly if unavailable; never substitute a synthetic matrix.
        if not archive.exists():
            temp=archive.with_suffix(".partial")
            subprocess.run(["curl","--fail","--location","--retry","2",
                            "--connect-timeout","15","--max-time","120",
                            "--max-filesize",str(128*2**20),"-o",str(temp),m["archive"]],
                           check=True)
            temp.replace(archive)
        report["archive_sha256"]=sha(archive)
        extract_matrix(archive,matrix,a.name)
        report["matrix_sha256"]=sha(matrix)
    except (OSError,ValueError,KeyError,tarfile.TarError,subprocess.SubprocessError) as e:
        report["error"]=str(e)
        return finish("download_or_extract_failed",1)
    budget=int(a.memory_gib*2**30)
    worker=str(a.worker.resolve())
    raw=tune.run_trial([worker,"inspect",str(matrix.resolve())],budget,a.timeout)
    try:
        info=tune.fields(raw["stdout"],"TUNE_INPUT")
        n,nnz,off=(int(info[k]) for k in ("n","nnz","offdiag"))
        if raw["returncode"] or n!=m["n"] or nnz!=m["nnz"] or not 0<=off<=nnz or off%2:
            raise ValueError("input mismatch")
    except (KeyError,ValueError):
        report["inspect_failure"]=raw
        return finish("input_rejected",1)
    report["input"]={"n":n,"nnz":nnz,"offdiag":off}
    base=list(tune.candidates(off,budget,.75,sorted(set(a.multipliers)),[2,1],[3,2],False))
    configs=[(md,mode,cap,t) for md,mode,cap in base for t in sorted(set(a.threads))]
    report["candidate_count"]=len(configs)
    # Record every attempted configuration including numerical failures.
    # Rotate ordering in each repetition to reduce order bias.
    for rep in range(a.repetitions):
        for md,mode,cap,t in (configs if rep%2==0 else list(reversed(configs))):
            cmd=[worker,"solve",str(matrix.resolve()),"-",str(md),str(mode),str(cap),
                 str(report["maxiter"]),str(report["restart"]),str(a.tol)]
            raw=tune.run_trial(cmd,budget,a.timeout,t)
            result=tune.evaluate(raw,md,mode,cap,off,budget,a.tol,report["maxiter"],1,t)
            trial={"rep":rep,"md":md,"mode":mode,"cap":cap,"threads":t,
                   "returncode":raw["returncode"],"peak_kib":raw["peak_kib"],**result}
            # Preserve even a failed solve's available numerical output.
            if not result["accepted"]:
                trial["log"]=raw
                trial["reported_result"]=tune.fields(raw["stdout"],"TUNE_RESULT")
            report["trials"].append(trial)
            print("PUBLIC_TRIAL "+json.dumps(trial,allow_nan=False),flush=True)
            # Checkpoint after every trial, including timeouts.
            output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    from statistics import median
    accepted=[]
    for md,mode,cap,t in configs:
        ts=[r for r in report["trials"] if (r["md"],r["mode"],r["cap"],r["threads"])==(md,mode,cap,t)]
        if len(ts)==a.repetitions and all(r["accepted"] for r in ts):
            accepted.append({"md":md,"mode":mode,"cap":cap,"threads":t,
                             "median_total_s":median(r["score_s"] for r in ts),
                             "max_peak_kib":max(r["peak_kib"] for r in ts),
                             "max_residual":max(r["residual"] for r in ts),
                             "max_known_error":max(r["known_error"] for r in ts)})
    report["certified_configurations"]=len(accepted)
    report["accepted_trials"]=sum(r["accepted"] for r in report["trials"])
    report["selected"]=min(accepted,key=lambda r:(r["median_total_s"],r["max_peak_kib"],r["cap"])) if accepted else None
    # Absence of convergence is a result, not a harness failure. Abnormal
    # process exit is separately marked as an execution failure.
    abnormal=any(r["returncode"] not in (0,1,124) for r in report["trials"])
    return finish("execution_failure" if abnormal else "completed",1 if abnormal else 0)

if __name__=="__main__":
    raise SystemExit(main())
