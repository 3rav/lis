"""Compare exact same fixtures; no performance acceptance thresholds."""
import argparse
import csv
import io
import json
import os
import pathlib
import random
import statistics
import subprocess
import time

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--out",type=pathlib.Path,required=True)
p.add_argument("--bin-dir",type=pathlib.Path,required=True)
p.add_argument("--reps",type=int,default=3)
p.add_argument("--side",type=int,default=32)
p.add_argument("--backends",nargs="+",choices=("lis","petsc","belos"),default=["lis","petsc","belos"])
a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_DYNAMIC="FALSE")
jobs=[]
for backend in a.backends:
    for case in ("fixed","numeric"):
        for reuse in ("fresh","retained"):
            for rep in range(a.reps):
                jobs.append((backend,case,reuse,"fgmres",rep))
    if backend!="petsc":
        for reuse in ("fresh","retained"):
            for rep in range(a.reps):
                jobs.append((backend,"fixed",reuse,"recycle",rep))
random.Random(295297).shuffle(jobs)
raw=[];runs=[]
for backend,case,reuse,method,rep in jobs:
    binary=a.bin_dir.resolve()/("reference_"+backend)
    cmd=[str(binary),str(a.side),case,reuse,method]
    start=time.monotonic()
    q=subprocess.run(cmd,text=True,capture_output=True,env=env,timeout=120)
    wall=time.monotonic()-start
    name="-".join((backend,case,reuse,method,str(rep)))
    (a.out/(name+".log")).write_text(q.stderr)
    (a.out/(name+".csv")).write_text(q.stdout)
    if q.returncode:raise RuntimeError((cmd,q.returncode,q.stderr))
    rows=list(csv.DictReader(io.StringIO(q.stdout)))
    assert len(rows)==4 and all(float(r["relative_residual"])<=1e-8 for r in rows),rows
    raw.extend({"rep":rep,**r} for r in rows)
    runs.append(dict(backend=backend,case=case,reuse=reuse,mode=method,rep=rep,
                     process_wall_s=wall,reported_iterations=sum(int(r["iterations"]) for r in rows),
                     maximum_residual=max(float(r["relative_residual"]) for r in rows),command=json.dumps(cmd)))
def write(name,data):
    with (a.out/name).open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]))
        writer.writeheader();writer.writerows(data)
write("raw.csv",raw);write("runs.csv",runs)
summary=[]
for key in sorted({(r["backend"],r["case"],r["reuse"],r["mode"]) for r in runs}):
    group=[r for r in runs if (r["backend"],r["case"],r["reuse"],r["mode"])==key]
    summary.append(dict(backend=key[0],case=key[1],reuse=key[2],mode=key[3],reps=len(group),
                        iterations_median=statistics.median(r["reported_iterations"] for r in group),
                        process_wall_median_s=statistics.median(r["process_wall_s"] for r in group),
                        maximum_residual=max(r["maximum_residual"] for r in group)))
write("summary.csv",summary)
print(f"REFERENCE_COMPARE {len(runs)} certified process runs PASS")
