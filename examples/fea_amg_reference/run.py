"""Same exported input, three independent process runs per setting."""
import csv, hashlib, os, pathlib, random, statistics, subprocess, time, sys
root=pathlib.Path(sys.argv[1]).resolve();out=pathlib.Path(sys.argv[2]).resolve()
out.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_DYNAMIC="FALSE")
cases=[(2,24),(2,72),(3,8),(3,15)]
methods={"lis-grouped":"lis","lis-scalar":"lis","petsc-gamg":"petsc","hypre-nodal":"petsc","muelu":"muelu"}
tasks=[];fixtures={}
for dim,side in cases:
    path=out/f"q1-{dim}-{side}.dat"
    subprocess.run([str(root/"export_q1"),str(dim),str(side),str(path)],check=True,env=env)
    fixtures[dim,side]=(path,hashlib.sha256(path.read_bytes()).hexdigest())
    for method in methods:
        for rep in range(3):tasks.append((dim,side,method,rep))
random.Random(295297).shuffle(tasks)
fields="method dim side n nnz rbm iterations setup_s solve_s residual error rss_kib certified".split()
rows=[];fail=[]
for dim,side,method,rep in tasks:
    path,sha=fixtures[dim,side];label=f"{method}-{dim}-{side}-{rep}"
    cmd=[str(root/("reference_"+methods[method])),str(path),method];st=time.monotonic()
    try:
        p=subprocess.run(cmd,capture_output=True,text=True,env=env,timeout=240)
        log=p.stdout+"\n"+p.stderr
        marker=[l for l in p.stdout.splitlines() if l.startswith("AMG_REFERENCE,")]
        if p.returncode or len(marker)!=1:raise RuntimeError(f"exit={p.returncode}\n{log}")
        values=marker[0].split(",")[1:];assert len(values)==len(fields)
        row=dict(zip(fields,values));assert row["certified"]=="1"
        assert float(row["residual"])<=1e-8 and float(row["error"])<=1e-4
        rows.append(dict(rep=rep,input_sha256=sha,process_wall_s=time.monotonic()-st,**row))
        print(label,"PASS",flush=True)
    except (RuntimeError,subprocess.TimeoutExpired,AssertionError,OSError) as e:
        fail.append(label);log=str(e);print(label,"FAIL",flush=True)
    (out/(label+".log")).write_text(log)
def write(name,data):
    if data:
        with (out/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
write("raw.csv",rows)
summary=[]
for dim,side in cases:
    for method in methods:
        a=[r for r in rows if int(r["dim"])==dim and int(r["side"])==side and r["method"]==method]
        if a:
            summary.append(dict(dim=dim,side=side,n=a[0]["n"],method=method,reps=len(a),
                iterations=statistics.median(int(r["iterations"]) for r in a),
                setup_median_s=statistics.median(float(r["setup_s"]) for r in a),
                solve_median_s=statistics.median(float(r["solve_s"]) for r in a),
                total_median_s=statistics.median(float(r["setup_s"])+float(r["solve_s"]) for r in a),
                rss_median_kib=statistics.median(int(r["rss_kib"]) for r in a),
                max_residual=max(float(r["residual"]) for r in a)))
write("summary.csv",summary);(out/"failures.txt").write_text("\n".join(fail))
(out/"fixtures.sha256").write_text("".join(f"{sha}  {path.name}\n" for path,sha in fixtures.values()))
for path,sha in fixtures.values():path.unlink()
print(f"AMG comparison: {len(rows)}/{len(tasks)} certified runs")
if fail:sys.exit(1)
