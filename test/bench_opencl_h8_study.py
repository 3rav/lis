#!/usr/bin/env python3
"""H8 elasticity: independent manufactured RHS, explicit node DOFs and six modes.

The 3x3 block controls qualify existing LIS paths, not ViennaCL itself.
The synthetic penalty ties are bilateral and do not simulate contact.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import bench_opencl_isai_study as study

SIGNS=tuple((x,y,z) for z in (-1,1) for y in (-1,1) for x in (-1,1))
require=study.require

def modes(x,y,z):
    return ((1.,0.,0.),(0.,1.,0.),(0.,0.,1.),
            (0.,-z,y),(z,0.,-x),(-y,x,0.))

def element_stiffness():
    nu=.3
    mu=1/(2*(1+nu))
    lam=nu/((1+nu)*(1-2*nu))
    D=[[0.]*6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            D[i][j]=lam+(2*mu if i==j else 0.)
        D[3+i][3+i]=mu
    K=[[0.]*24 for _ in range(24)]
    g=1/math.sqrt(3)
    for xi in (-g,g):
        for eta in (-g,g):
            for zeta in (-g,g):
                B=[[0.]*24 for _ in range(6)]
                for q,(sx,sy,sz) in enumerate(SIGNS):
                    dx=sx*(1+sy*eta)*(1+sz*zeta)/4
                    dy=sy*(1+sx*xi)*(1+sz*zeta)/4
                    dz=sz*(1+sx*xi)*(1+sy*eta)/4
                    a=3*q
                    B[0][a]=dx;B[1][a+1]=dy;B[2][a+2]=dz
                    B[3][a]=dy;B[3][a+1]=dx
                    B[4][a+1]=dz;B[4][a+2]=dy
                    B[5][a]=dz;B[5][a+2]=dx
                DB=[[math.fsum(D[i][j]*B[j][k] for j in range(6))
                     for k in range(24)] for i in range(6)]
                for i in range(24):
                    for j in range(i,24):
                        K[i][j]+=math.fsum(B[k][i]*DB[k][j] for k in range(6))/8
    for i in range(24):
        for j in range(i):
            K[i][j]=K[j][i]
    # Check all six unrestrained element modes independently before assembly.
    require(all(K[i][i]>0 for i in range(24)),"invalid element diagonal")
    for k in range(6):
        v=[d for x,y,z in SIGNS for d in modes(x/2,y/2,z/2)[k]]
        require(max(abs(math.fsum(a*b for a,b in zip(row,v))) for row in K)<1e-12,
                "H8 element fails rigid-mode patch check")
    return K

def fixture(root,kind,side):
    K=element_stiffness()
    contrast=1. if kind=="elastic3d" else 1e4
    penalty=1e4 if kind=="elastic3d-penalty" else 0.
    # x=0 clamped; order is node-major x/y/z, x varies fastest.
    nodes=[(x,y,z) for z in range(side) for y in range(side) for x in range(1,side)]
    free={node:i for i,node in enumerate(nodes)}
    n=3*len(nodes)
    entries={}
    for z in range(side-1):
        for y in range(side-1):
            for x in range(side-1):
                ids=[free.get((x+(sx+1)//2,y+(sy+1)//2,z+(sz+1)//2),-1)
                     for sx,sy,sz in SIGNS]
                dofs=[3*i+d if i>=0 else -1 for i in ids for d in range(3)]
                young=contrast if x>=(side-1)//2 else 1.
                for i,a in enumerate(dofs):
                    if a<0: continue
                    for j,b in enumerate(dofs):
                        if b<0: continue
                        key=(a,b)
                        entries[key]=entries.get(key,0.)+young*K[i][j]
    if penalty:
        for i in range(1,side-1):
            a=3*free[(side-1,i,1)]
            b=3*free[(side//2,side-1-i,side-2)]
            for j,k,v in ((a,a,penalty),(b,b,penalty),(a,b,-penalty),(b,a,-penalty)):
                entries[j,k]=entries.get((j,k),0.)+v
    entries={key:v for key,v in entries.items() if v!=0.}
    require(n==3*side*side*(side-1) and n%3==0,"wrong nodal DOF count")
    require(all(math.isfinite(v) and entries.get((j,i))==v for (i,j),v in entries.items()),
            "nonfinite or asymmetric H8 matrix")
    require(all(entries[i,i]>0 for i in range(n)),"nonpositive global diagonal")
    matrix=root/f"{kind}.mtx";rhs_path=root/f"{kind}.rhs";basis=root/f"{kind}.modes.mtx"
    exact=[math.sin(.17*i+.2) for i in range(n)]
    rhs=[0.]*n
    with matrix.open("w") as f:
        f.write(f"%%MatrixMarket matrix coordinate real general\n{n} {n} {len(entries)}\n")
        for (i,j),v in sorted(entries.items()):
            f.write(f"{i+1} {j+1} {v:.17g}\n")
            rhs[i]+=v*exact[j]
    require(math.fsum(a*b for a,b in zip(exact,rhs))>0,"invalid manufactured elastic energy")
    rhs_path.write_text("".join(f"{v:.17g}\n" for v in rhs))
    # Center at the free-node centroid; the three translations and
    # rotations are restricted interpolation candidates, not null vectors.
    columns=[[] for _ in range(6)]
    for x,y,z in nodes:
        for k,m in enumerate(modes(x-side/2,y-(side-1)/2,z-(side-1)/2)):
            columns[k].extend(m)
    with basis.open("w") as f:
        f.write(f"%%MatrixMarket matrix array real general\n{n} 6\n")
        normalized=[]
        for m in columns:
            norm=math.sqrt(math.fsum(v*v for v in m))
            require(len(m)==n and norm>0. and math.isfinite(norm),"invalid H8 mode")
            col=[v/norm for v in m]
            require(all(abs(math.fsum(a*b for a,b in zip(col,q)))<1e-12 for q in normalized),
                    "dependent/nonorthogonal H8 mode")
            normalized.append(col)
            for v in col:f.write(f"{v:.17g}\n")
    return matrix,rhs_path,basis,n,len(entries)

BLOCKS=(("jacobi",None,None),("block3-local","block3-local","Jacobi"),
        ("block3-lu","block3-lu","LU"),("block3-ilu0","block3-ilu0","ILU0"))

def block_case(bench,root,kind,variant,matrix,rhs,n,nnz):
    name,policy,marker=variant
    env={k:v for k,v in os.environ.items() if not k.startswith(("LIS_OPENCL","LIS_MFAMG"))}
    env.update(OMP_NUM_THREADS="1",POCL_MAX_PTHREAD_COUNT="4",LIS_OPENCL="1",
               LIS_OPENCL_GMRES="1",LIS_OPENCL_VERBOSE="1",LIS_OPENCL_PROFILE="1",
               LIS_OPENCL_PRECISION="fp64",LIS_OPENCL_ADAPTIVE="0",
               LIS_OPENCL_GMRES_TRACE="1",LIS_OPENCL_BENCH_RESTART=str(study.RESTART),
               LIS_OPENCL_BENCH_MAXITER=str(study.BUDGET),LIS_OPENCL_TRIAL_MAXITER=str(study.BUDGET),
               LIS_OPENCL_BENCH_REUSE_REPEATS="1")
    if policy:env["LIS_OPENCL_PRECON_AUTO"]=policy
    logfile=root/f"{kind}-{name}.log"
    with logfile.open("w") as f:
        proc=subprocess.run([str(bench),str(matrix),str(rhs),"fgmres","jacobi",str(study.TOL)],
                            env=env,stdout=f,stderr=subprocess.STDOUT,timeout=120)
    log=logfile.read_text()
    print(f"\n===== {kind} {name} exit={proc.returncode} =====\n{log}",flush=True)
    label=f"{kind}/{name}"
    lines=log.splitlines()
    start=next((i for i,line in enumerate(lines) if line.startswith("requested,solver,precon,")),-1)
    require(start>=0,label+": missing result")
    rows=list(csv.DictReader(lines[start:start+2]))
    require(len(rows)==1,label+": missing CSV row")
    row=rows[0]
    require(row["requested"]=="opencl" and row["solver"]=="fgmres" and row["precon"]=="jacobi" and
            int(row["rows"])==n and int(row["nnz"])==nnz,label+": wrong problem")
    status=int(row["status"]);residual=float(row["independent_relative_residual"])
    require(math.isfinite(residual) and residual>=0,label+": nonfinite independent residual")
    success=status==0 and residual<=study.TOL and float(row["relative_residual"])<=study.TOL
    require((proc.returncode==0 and success) or (proc.returncode==1 and status==4),
            label+": unexpected numerical/setup failure")
    result=dict(fixture=kind,variant=name,rows=n,nnz=nnz,restart=study.RESTART,budget=study.BUDGET,
                exit=proc.returncode,final_status=status,final_iterations=int(row["iterations"]),
                independent_residual=residual,wall_s=float(row["wall_s"]),device_certified=0,
                device_iterations="",device_residual="",device_trial_s="",device_iteration_s="",
                fallback="",block_path="not-executed",block_levels_L="",block_levels_U="",
                block_launches="")
    selected=re.findall(r"native block (Jacobi|LU|ILU0) selected dof=(\d+) blocks=(\d+)",log)
    exits=re.findall(r"GMRES trace phase=exit iter=(\d+) budget=(\d+) accepted=(\d+)",log)
    traces=re.findall(r"GMRES trace phase=restart iter=(\d+) relative_residual=(\S+)",log)
    certified="resident FGMRES certified" in log
    if not exits:
        # Explicitly classify absent device execution, not a successful GPU run.
        require(not certified,label+": certificate without a device trace")
        result["block_path"]="setup-declined" if not selected else "trial-not-executed"
        return result
    require(len(exits)==1 and traces,label+": invalid device trace")
    iterations,budget,accepted=map(int,exits[0]);device_res=float(traces[-1][1])
    require(budget==study.BUDGET and 0<iterations<=budget and int(traces[-1][0])==iterations and
            math.isfinite(device_res) and device_res>=0 and accepted in (0,1),label+": invalid trace")
    require(certified==(accepted==1) and
            ("trial rejected; retrying on CPU" in log)==(accepted==0),label+": contradictory fallback")
    require((accepted and success and device_res<=study.TOL) or
            (not accepted and iterations==budget),label+": unexpected early device rejection")
    if marker:
        require(selected==[(marker,"3",str(n//3))],label+": wrong block policy")
        if policy=="block3-local":
            require("native block Jacobi local-only dof=3" in log,label+": wrong local mode")
        if marker=="ILU0":
            levels=re.findall(r"native block ILU0 selected dof=3 blocks=\d+ nnzb=\d+ levels_L=(\d+) levels_U=(\d+)",log)
            require(len(levels)==1,label+": missing levels")
            result["block_levels_L"],result["block_levels_U"]=map(int,levels[0])
        if accepted:
            m=re.findall(r"native block "+marker+r" certified dof=3 iterations=(\d+) applications=(\d+)(?: (?:spmv|level)_launches=(\d+))?",log)
            require(len(m)==1 and int(m[0][0])==int(m[0][1])==iterations,label+": missing block action")
            if m[0][2]:result["block_launches"]=int(m[0][2])
            if marker=="ILU0":
                require(result["block_launches"]==iterations*(result["block_levels_L"]+result["block_levels_U"]),
                        label+": level launch accounting mismatch")
    else:require(not selected,label+": scalar Jacobi selected a block path")
    profiles=re.findall(r"^LIS OpenCL: profile status=(\S+) total_s=(\S+).*?iterations_s=(\S+)",log,re.M)
    require(len(profiles)==1 and profiles[0][0]==("accepted" if accepted else "rejected"),label+": profile mismatch")
    result.update(device_certified=accepted,device_iterations=iterations,device_residual=device_res,
                  device_trial_s=float(profiles[0][1]),device_iteration_s=float(profiles[0][2]),
                  fallback=int(not accepted),block_path="executed")
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bench",type=Path);parser.add_argument("output",type=Path)
    parser.add_argument("--side",type=int,choices=(6,8),default=6)
    args=parser.parse_args()
    root=args.output.resolve();root.mkdir(parents=True,exist_ok=True)
    bench=args.bench.resolve()
    study.RESTART=80;study.BUDGET=240
    rows=[]
    for kind in ("elastic3d","elastic3d-contrast","elastic3d-penalty"):
        matrix,rhs,basis,n,nnz=fixture(root,kind,args.side)
        for variant in study.VARIANTS:
            if variant[0] in ("cpu-ilutp","isai-6-6-ls-correction","mfamg-isai-6-6-ls"):
                rows.append(study.run_case(bench,root,kind,variant,matrix,n,nnz,rhs,
                                           100,basis,2,1,mfamg_basis_modes=6))
        for variant in BLOCKS:
            rows.append(block_case(bench,root,kind,variant,matrix,rhs,n,nnz))
        fields=list(dict.fromkeys(k for row in rows for k in row))
        with (root/"summary.csv").open("w",newline="") as out:
            writer=csv.DictWriter(out,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    print((root/"summary.csv").read_text(),flush=True)
    print("PASS: H8 study evidence; setup declines and research rejections are not device certificates")

if __name__=="__main__":
    main()
