#!/usr/bin/env python3
"""PoCL qualification, synthetic scalar spring model (not a CalculiX export).
Run after building test/bench_opencl_native with LIS_OPENCL_TEST_CPU_DEVICE.
"""
import csv
import json
import math
import os
import pathlib
import re
import statistics
import subprocess
import sys

ROOT = pathlib.Path(os.environ.get("POC_DIR", "/tmp/lis-lazy-poc"))
ROOT.mkdir(parents=True, exist_ok=True)
BENCH = sys.argv[1]
TOL = 1e-8
REPS = int(os.environ.get("POC_REPS", "3"))

def generate(springs):
    """Two grounded grids, positive spring energy; 300 interface edges when closed."""
    W, H = (30,20) if springs==40 else (200,150)
    N = 2*W*H
    x = [1.0 + 0.25 * math.sin(i * 0.017) + 0.10 * math.cos(i * 0.071) for i in range(N)]
    rows = [dict() for _ in range(N)]
    def edge(i, j, k):
        rows[i][j] = rows[i].get(j, 0.) - k
        rows[j][i] = rows[j].get(i, 0.) - k
    for body in range(2):
        off = body*W*H
        for y in range(H):
            for col in range(W):
                i = off + y*W+col
                if col+1 < W: edge(i, i+1, 1.0)
                if y+1 < H: edge(i, i+W, 1.0)
    if springs:
        for y in range(H):
            left=y*W+W-1
            right=W*H+y*W
            right_shift=W*H+((y+1)%H)*W
            edge(left,right,4.0)
            edge(left,right_shift,1.0)
    for i, row in enumerate(rows):
        row[i]=1.25 - sum(row.values())
    nnz=sum(map(len,rows))
    a=ROOT/f"A_{springs}.mtx"; b=ROOT/f"b_{springs}.mtx"
    with a.open("w") as f, b.open("w") as g:
        f.write(f"%%MatrixMarket matrix coordinate real general\n{N} {N} {nnz}\n")
        g.write(f"%%MatrixMarket vector coordinate real general\n{N}\n")
        for i,row in enumerate(rows):
            for j,value in sorted(row.items()):
                f.write(f"{i+1} {j+1} {value:.17g}\n")
            g.write(f"{i+1} {sum(value*x[j] for j,value in row.items()):.17g}\n")
    return a,b,nnz

DATA={s:generate(s) for s in (0,300,40)}
pattern=re.compile(r"GMRES basis lazy=(\d+) v=(\d+) z=(\d+) bytes=(\d+) capacity=(\d+) accepted=(\d+) budget_reject=(\d+) allocation_reject=(\d+)")
records=[]
def trial(springs,pc,m,lazy,rep,cap=None):
    a,b,nnz=DATA[springs]
    env=os.environ.copy()
    env.update(LIS_OPENCL="1",LIS_OPENCL_GMRES="1",LIS_OPENCL_DEVICE="0",
        LIS_OPENCL_VERBOSE="1",LIS_OPENCL_GMRES_BASIS_TRACE="1",
        LIS_OPENCL_GMRES_LAZY=str(lazy),LIS_OPENCL_GMRES_CGS2="1",
        LIS_OPENCL_GMRES_BATCH_UPDATE="1",LIS_OPENCL_GMRES_FUSED_NORM="1",
        LIS_OPENCL_GMRES_REUSE_NORM="1",LIS_OPENCL_BENCH_RESTART=str(m),
        LIS_OPENCL_BENCH_MAXITER="400",LIS_OPENCL_TRIAL_MAXITER="400",
        LIS_OPENCL_ADAPTIVE="0",OMP_NUM_THREADS="1",POCL_MAX_PTHREAD_COUNT="4")
    if pc=="mfamg": env["LIS_OPENCL_BENCH_MFAMG_BASIS"]="constant"
    if cap is not None: env["LIS_OPENCL_GMRES_LAZY_MAX_BYTES"]=str(cap)
    else: env.pop("LIS_OPENCL_GMRES_LAZY_MAX_BYTES",None)
    cmd=[BENCH,str(a),str(b),"fgmres",pc,str(TOL)]
    # RSS means host process RSS, not VRAM. Separate processes, same PoCL cache.
    run=subprocess.run(["/usr/bin/time","-f","POC_RSS_KIB=%M"]+cmd,env=env,text=True,
        stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=240)
    log=ROOT/f"{springs}_{pc}_{m}_{lazy}_{rep}_{cap}.log"
    log.write_text(run.stdout+"\n"+run.stderr)
    lines=pattern.findall(run.stderr)
    row=next((x for x in reversed(run.stdout.splitlines()) if x.startswith("opencl,fgmres,")),None)
    if not row:
        print("POC_NO_RESULT",springs,pc,m,lazy,rep,run.returncode,run.stderr[-2000:],flush=True)
        return None
    f=row.split(",")
    rss=re.search(r"POC_RSS_KIB=(\d+)",run.stderr)
    if len(f)!=13: raise RuntimeError(f)
    rec=dict(springs=springs,precon=pc,restart=m,lazy=lazy,repeat=rep,cap_bytes=cap,
        n=int(f[3]),nnz=int(f[4]),status=int(f[5]),iter=int(f[6]),
        reported=float(f[7]),residual=float(f[8]),wall_s=float(f[9]),solver_s=float(f[10]),
        iter_s=float(f[11]),precon_s=float(f[12]),rss_kib=int(rss.group(1)) if rss else None,
        exit=run.returncode)
    if len(lines)==1:
        mode,v,z,basis,capacity,accepted,budget,alloc=map(int,lines[0])
        rec.update(actual_lazy=mode,v=v,z=z,basis_bytes=basis,capacity=capacity,accepted=accepted,budget_reject=budget,allocation_reject=alloc)
    else: rec.update(actual_lazy=None,v=None,z=None,basis_bytes=None,capacity=None,accepted=0,budget_reject=None,allocation_reject=None)
    records.append(rec)
    print("POC_ROW "+json.dumps(rec,separators=(",",":")),flush=True)
    return rec

def certified(r):
    return r and r["exit"]==0 and r["status"]==0 and r["residual"]<=TOL and math.isfinite(r["residual"])

def pair(case):
    s,pc,m=case
    # Warm the kernel compiler on both modes, excluded from timed summaries.
    warm=[trial(s,pc,m,lazy,-1) for lazy in (0,1)]
    if not all(certified(r) and r["accepted"]==1 for r in warm):
        print("POC_CASE_NOT_RESIDENT",s,pc,m,flush=True)
        return None
    results=[[],[]]
    for i in range(REPS):
        for lazy in (i%2,1-i%2): results[lazy].append(trial(s,pc,m,lazy,i))
    if not all(certified(r) and r["accepted"]==1 and r["actual_lazy"]==l for l,rr in enumerate(results) for r in rr):
        print("POC_CASE_NOT_RESIDENT",s,pc,m,flush=True)
        return None
    e,l=results
    assert len({r["iter"] for r in e+l})==1, (e,l)
    assert len({r["basis_bytes"] for r in e})==len({r["basis_bytes"] for r in l})==1
    e0,l0=e[0],l[0]
    N=e0["n"]
    assert e0["basis_bytes"]==(2*e0["capacity"]+1)*N*8
    assert l0["basis_bytes"]==(l0["v"]+l0["z"])*N*8
    assert l0["basis_bytes"]<=e0["basis_bytes"]
    assert (l0["v"],l0["z"])==(min(l0["capacity"],l0["iter"])+1,min(l0["capacity"],l0["iter"]))
    summary=dict(springs=s,precon=pc,restart=m,n=N,nnz=e0["nnz"],iterations=e0["iter"],
        eager_bytes=e0["basis_bytes"],lazy_bytes=l0["basis_bytes"],
        saving_pct=100*(1-l0["basis_bytes"]/e0["basis_bytes"]),
        eager_median_s=statistics.median(r["wall_s"] for r in e),
        lazy_median_s=statistics.median(r["wall_s"] for r in l),
        eager_residual=max(r["residual"] for r in e),lazy_residual=max(r["residual"] for r in l),
        eager_host_rss_kib=statistics.median(r["rss_kib"] for r in e),
        lazy_host_rss_kib=statistics.median(r["rss_kib"] for r in l),
        repeats=REPS)
    print("POC_SUMMARY "+json.dumps(summary,separators=(",",":")),flush=True)
    return summary

# Jacobi baseline, full-restart negative control, and FEA-relevant MFAMG.
cases=[(0,"jacobi",80),(300,"jacobi",80),(300,"jacobi",8),(300,"ilut",80),
       (300,"mfamg",80),(40,"mfamg",80)]
summaries=[]
failed=[]
try:
    for case in cases:
        r=pair(case)
        if r is None: failed.append(case)
        else: summaries.append(r)
    cap=4*60000*8 # V0,Z0,V1,Z1; V2 must fail during step 2
    fallback=trial(300,"jacobi",80,1,REPS,cap)
    assert certified(fallback) and fallback["actual_lazy"]==1 and fallback["accepted"]==0 and fallback["budget_reject"]==1 and fallback["basis_bytes"]==cap
    assert any(r["saving_pct"]>0 for r in summaries)
    assert any(r["restart"]==8 and r["saving_pct"]==0 for r in summaries)
    assert not any(c[1]=="jacobi" for c in failed), failed
    print("POC_FALLBACK_PASS",flush=True)
    if failed: print("POC_OPTIONAL_UNSUPPORTED "+json.dumps(failed),flush=True)
finally:
    if records:
        with (ROOT/"results.csv").open("w") as f:
            w=csv.DictWriter(f,fieldnames=sorted({k for r in records for k in r}))
            w.writeheader();w.writerows(records)
    (ROOT/"summary.json").write_text(json.dumps(summaries,indent=2))
