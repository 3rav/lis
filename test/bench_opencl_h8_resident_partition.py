#!/usr/bin/env python3
"""Explicit resident MFAMG + partitioned fixed-weight ISAI on H8; PoCL only."""
import argparse
import csv
from pathlib import Path
import bench_opencl_h8_study as h8
import bench_opencl_isai_study as study
from bench_opencl_h8_composite_study import check_pair

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bench",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--side",type=int,choices=(6,8),default=8)
    args=parser.parse_args()
    root=args.output.resolve();root.mkdir(parents=True,exist_ok=True)
    study.RESTART=20;study.BUDGET=240
    rows=[]
    for kind in ("elastic3d","elastic3d-contrast","elastic3d-penalty"):
        matrix,rhs,basis,n,nnz=h8.fixture(root,kind,args.side)
        for domains in (2,4,8):
            for ls,pct in ((1,100),(2,5)):
                matched=[]
                for storage in ("fp64","fp32"):
                    name=f"mfamg-partition-d{domains}-ls{ls}"+("-fp32" if storage=="fp32" else "")
                    row=study.run_case(args.bench.resolve(),root,kind,(name,1,6,6,0,ls),
                        matrix,n,nnz,rhs,pct,basis,2,1,mfamg_basis_modes=6,partition_domains=domains)
                    rows.append(row);matched.append(row)
                    with (root/"summary.csv").open("w",newline="") as out:
                        w=csv.DictWriter(out,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
                check_pair(*matched)
                study.require(all(matched[0][k]==matched[1][k] for k in
                    ("partition_domains","host_L","host_U","pivot_swaps")),"unmatched native partition factors")
    print((root/"summary.csv").read_text(),flush=True)
    accepted=sum(r["device_certified"]==1 and r["fallback"]==0 for r in rows)
    print(f"H8 partition composite: {accepted}/{len(rows)} resident certificates",flush=True)
    study.require(len(rows)==36 and accepted==len(rows),"partition composite qualification incomplete")
    print("PASS: H8 partition composite resident certificates, no physical GPU claim")
if __name__=="__main__":
    main()
