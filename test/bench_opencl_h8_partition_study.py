#!/usr/bin/env python3
"""Native LIS H8 partition ILUTP controls, CPU only, not OpenCL qualification."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import bench_opencl_h8_study as h8
import bench_opencl_isai_study as study

PROFILES = [(p, d, 1) for p in ("ilut", "mfamg_ilutp") for d in (0, 2, 4, 8)]
PROFILES += [(p, 8, 4) for p in ("ilut", "mfamg_ilutp")]
KINDS = ("elastic3d", "elastic3d-contrast", "elastic3d-penalty")
PART = re.compile(r"LIS_ILUT_RAS_PART id=(\d+) start=(\d+) end=(\d+) local=(\d+) matrix_nnz=(\d+) L=(\d+) U=(\d+) pivot=(\d+) rcm=(\d+) row_scale=(\d+) col_scale=(\d+) swaps=(\d+)")
require = study.require

def run_case(bench, root, kind, matrix, rhs, basis, n, nnz, precon, domains, threads):
    label = f"{kind}-{precon}-d{domains}-t{threads}"
    env = {k:v for k,v in os.environ.items()
           if not k.startswith(("LIS_OPENCL","LIS_MFAMG","LIS_ILUT_RAS"))}
    env.update(LIS_OPENCL="0", OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
               LIS_OPENCL_BENCH_ILUTP_PROFILE="1", LIS_OPENCL_BENCH_RESTART="80",
               LIS_OPENCL_BENCH_MAXITER="240", LIS_ILUT_RAS_DIAG="1")
    if domains:
        env["LIS_OPENCL_BENCH_RAS_DOMAINS"] = str(domains)
    if precon == "mfamg_ilutp":
        env.update(LIS_OPENCL_BENCH_MFAMG_BASIS_FILE=str(basis),
                   LIS_OPENCL_BENCH_MFAMG_FINE_AGG_FACTOR="2",
                   LIS_OPENCL_BENCH_MFAMG_DEEP_MERGE="1",
                   LIS_OPENCL_BENCH_MFAMG_SMOOTH_STEPS="1",
                   LIS_MFAMG_SPARSE_TERMINAL="1", LIS_MFAMG_SPARSE_TERMINAL_PASSES="8",
                   LIS_MFAMG_DIAG="1")
    proc = subprocess.run([str(bench), str(matrix), str(rhs), "fgmres", precon, "1e-8"],
                          env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, timeout=120)
    log=proc.stdout
    (root/(label+".log")).write_text(log)
    print(f"\n===== {label} exit={proc.returncode} =====\n{log}",flush=True)
    lines=log.splitlines()
    start=next((i for i,line in enumerate(lines) if line.startswith("requested,solver,precon,")),-1)
    require(start>=0,label+": missing benchmark CSV")
    row=list(csv.DictReader(lines[start:start+2]))[0]
    require(row["requested"]=="cpu" and row["solver"]=="fgmres" and row["precon"]==precon
            and int(row["rows"])==n and int(row["nnz"])==nnz,label+": wrong problem")
    res=float(row["independent_relative_residual"]); reported=float(row["relative_residual"])
    status=int(row["status"]); it=int(row["iterations"])
    require(math.isfinite(res) and res>=0 and math.isfinite(reported) and reported>=0
            and 0<it<=240,label+": invalid result")
    success=(status==0 and res<=1e-8 and reported<=1e-8)
    require((proc.returncode==0 and success) or (proc.returncode==1 and status==4),
            label+": unexpected numerical/setup failure")
    if precon=="mfamg_ilutp":
        require(f"MFAMG interpolation basis=file rows={n} modes=6 format=array" in log,
                label+": wrong mechanical basis")
        require(re.search(r"LIS_MFAMG_DIAG_TRANSFER level=0 mpi_rank=0 n=\d+ aggregates=\d+ coarse_n=\d+ ratio=\S+ modes=6 ",log),
                label+": no mechanical hierarchy")
    setups=re.findall(r"LIS_ILUT_RAS_SETUP rows=(\d+) domains=(\d+) overlap=(\d+) schur=(\d+)",log)
    parts=[tuple(map(int,m)) for m in PART.findall(log)]
    if domains:
        require(setups==[(str(n),str(domains),"0","0")] and len(parts)==domains,label+": missing actual local factors")
        for d,p in enumerate(parts):
            ident,l,u,local,entries,ln,un,pivot,rcm,rs,cs,swaps=p
            require((ident,l,u,local)==(d,d*n//domains,(d+1)*n//domains,((d+1)*n//domains-d*n//domains))
                    and entries>0 and ln+un>0 and (pivot,rcm,rs,cs)==(1,1,1,1),
                    label+": incorrect extracted domain or factor maps")
    else:
        require(not setups and not parts,label+": global control used RAS")
    result=dict(fixture=kind,rows=n,nnz=nnz,precon=precon,domains=domains,threads=threads,
                status=status,certified=int(success),iterations=it,residual=res,
                wall_s=float(row["wall_s"]),precon_s=float(row["precon_s"]),
                iteration_s=float(row["iteration_s"]),
                max_domain_rows=max((p[3] for p in parts),default=0),
                local_matrix_nnz=sum(p[4] for p in parts),
                factor_L_nnz=sum(p[5] for p in parts),factor_U_nnz=sum(p[6] for p in parts),
                pivot_swaps=sum(p[11] for p in parts),
                split_node_boundaries=sum(p[2]%3!=0 for p in parts))
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bench",type=Path); parser.add_argument("output",type=Path)
    parser.add_argument("--side",type=int,choices=(6,8),default=8)
    args=parser.parse_args(); root=args.output.resolve(); root.mkdir(parents=True,exist_ok=True)
    rows=[]
    for kind in KINDS:
        matrix,rhs,basis,n,nnz=h8.fixture(root,kind,args.side)
        for precon,domains,threads in PROFILES:
            rows.append(run_case(args.bench.resolve(),root,kind,matrix,rhs,basis,n,nnz,precon,domains,threads))
            with (root/"summary.csv").open("w",newline="") as out:
                w=csv.DictWriter(out,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print((root/"summary.csv").read_text(),flush=True)
    require(len(rows)==30,"incomplete H8 native partition study")
    print(f"Native H8 CPU certificates: {sum(r['certified'] for r in rows)}/{len(rows)}",flush=True)
    require(all(r["certified"] for r in rows if r["precon"]=="mfamg_ilutp" or not r["domains"]),
            "global or composite native qualification failed")
    print("PASS: native H8 partition study; standalone budget rejections are not certificates")

if __name__=="__main__":
    main()
