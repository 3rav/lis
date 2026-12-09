#!/usr/bin/env python3
"""Compare cold and warm resident solves in one process (no extra packages)."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys

from benchmark_opencl import digest, read_result
from qualify_opencl import gpu_only


def samples(stdout, stderr, solver, precon, tol, count, returncode, precision="fp64", require_gpu=True):
    lines = stdout.splitlines()
    headers = [i for i, line in enumerate(lines) if line.startswith("requested,solver,precon,rows,nnz,")]
    certs = re.findall(r"^LIS OpenCL: resident (CG|BiCGSTAB|GMRES|FGMRES) certified in (\d+) iterations(?: \((FP32|mixed)\))?$", stderr, re.M)
    if len(headers) != count or len(certs) != count or returncode or (require_gpu and not gpu_only(stderr)):
        raise ValueError("missing certified repeated solves or failed process")
    if precision == "fp64" and stderr.count("LIS OpenCL: profile status=accepted") != count:
        raise ValueError("missing accepted profiling records")
    out = []
    label={"fp64":"","fp32":"FP32","mixed":"mixed"}[precision]
    for i, (start, (method, iterations, actual_precision)) in enumerate(zip(headers, certs)):
        if start + 1 >= len(lines) or int(iterations) <= 0 or actual_precision != label:
            raise ValueError("incomplete CSV or certification")
        row = read_result("\n".join(lines[start:start+2]),
                          f"LIS OpenCL: resident {method} certified in {iterations} iterations",
                          "opencl", solver, tol, returncode)
        if not row["valid"] or row["precon"] != precon or int(row["iterations"]) != int(iterations):
            raise ValueError("invalid resident sample")
        out.append(row)
    if len({(r["rows"], r["nnz"]) for r in out}) != 1:
        raise ValueError("matrix dimensions changed")
    return out


def cpu_samples(stdout, stderr, solver, precon, tol, count, returncode):
    lines=stdout.splitlines()
    headers=[i for i,line in enumerate(lines) if line.startswith("requested,solver,precon,rows,nnz,")]
    if len(headers)!=count or returncode or re.search(r"^LIS OpenCL: resident .* certified",stderr,re.M):
        raise ValueError("invalid CPU repeated solve sequence")
    rows=[read_result("\n".join(lines[i:i+2]),stderr,"cpu",solver,tol,returncode) for i in headers]
    if any(not row["valid"] or row["precon"]!=precon for row in rows) or len({(row["rows"],row["nnz"]) for row in rows})!=1:
        raise ValueError("invalid CPU sample")
    return rows

def isai_cache_evidence(log, count, enabled, storage, lanes):
    """Require ordered builder/hit and real application witnesses for every solve."""
    events = re.findall(r"^LIS OpenCL: (?:exact ISAI cache (hit|miss)|native ISAI factor upper=([01]).* status=(ok|rejected)|resident (FGMRES) certified in [1-9]\d* iterations|native ISAI applications=(\d+) spmv_launches=(\d+))$", log, re.M)
    observed = []
    for hit, upper, status, cert, applications, launches in events:
        if hit:
            observed.append(hit)
        elif upper:
            if status != "ok":
                raise ValueError("rejected inverse build")
            observed.append("build"+upper)
        elif cert:
            observed.append("cert")
        else:
            if int(applications) <= 0 or int(launches) != 2*int(applications):
                raise ValueError("missing actual inverse applications")
            observed.append("apply")
    expected = []
    for i in range(count):
        if enabled:
            expected += ["miss","build0","build1"] if i == 0 else ["hit"]
        else:
            expected += ["build0","build1"]
        expected += ["cert","apply"]
    if observed != expected:
        raise ValueError(f"unexpected ordered inverse cache events: {observed}")
    if log.count(f"native ISAI storage={storage} lanes={lanes} ") != count:
        raise ValueError("missing requested inverse format/lane witnesses")
    if log.count("ISAI cache candidate") != (count if enabled else 0):
        raise ValueError("unexpected retained inverse snapshots")
    if "trial rejected" in log:
        raise ValueError("rejected resident trial")
    devices = sorted(set(re.findall(r"^LIS OpenCL: device type=([^\r\n]+)",log,re.M)))
    if len(devices) != 1 or devices[0].split()[0] not in ("GPU","CPU"):
        raise ValueError("missing or inconsistent runtime device identity")
    return dict(inverse_hits=count-1 if enabled else 0,
                inverse_builds=2*(1 if enabled else count), device=devices[0])


def sequence_choice(summary, count):
    """Advisory cold + warm model for identical-matrix solves, not runtime dispatch."""
    if type(count) is not int or not 1 <= count <= 1000000:
        raise ValueError("invalid sequence length")
    if summary.get("errors") or summary.get("comparison") != "inverse-cache":
        raise ValueError("missing controlled inverse-cache comparison")
    cases=summary["cases"]
    names=("cpu","inverse-cache-0","inverse-cache-1")
    costs={}
    shape=None
    for name in names:
        case=cases[name]
        rows=case["samples"]
        if len(rows)<2 or any(not row["valid"] for row in rows):
            raise ValueError("missing certified samples")
        for row in rows:
            key=(row["rows"],row["nnz"])
            if shape is None:shape=key
            if key!=shape:raise ValueError("inconsistent matrix dimensions")
        times=[float(row["wall_s"]) for row in rows]
        if any(not math.isfinite(t) or t<=0 for t in times):
            raise ValueError("invalid timing sample")
        costs[name]=times[0]+(count-1)*statistics.median(times[1:])
    if any(not math.isfinite(v) for v in costs.values()):
        raise ValueError("invalid sequence estimate")
    # CPU-only OpenCL evidence may inform experiments, never recommend GPU.
    physical=summary.get("physical_gpu") is True
    best=min(names,key=lambda name:costs[name])
    eligible=names if physical else ("cpu",)
    selected=min(eligible,key=lambda name:costs[name])
    return dict(solves=count,estimated_seconds=costs,lowest_measured_model=best,
                recommended_candidate=selected,physical_gpu=physical,
                scope="identical matrix; advisory only; no automatic dispatch")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("matrix", type=Path)
    p.add_argument("--solver", choices=("cg", "bicgstab", "gmres", "fgmres"), default="cg")
    p.add_argument("--precon", choices=("none", "jacobi", "ilu", "ilut", "mfamg"), default="jacobi")
    p.add_argument("--tol", type=float, default=1e-10)
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--precision", choices=("fp64","fp32","mixed"), default="fp64")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--compare-cpu", action="store_true")
    p.add_argument("--allow-software", action="store_true", help="CI only: allow CPU OpenCL runtime")
    p.add_argument("--timeout", type=float, default=600)
    p.add_argument("--tune", action="store_true", help="enable measured CG SpMV selection and its cache in cache-on process")
    p.add_argument("--isai-cache", action="store_true", help="compare inverse cache off/on with context reuse enabled in both processes")
    p.add_argument("--isai-storage", choices=("fp64","fp32","fp16","bf16"), default="fp64")
    p.add_argument("--isai-lanes", type=int, choices=(1,2,4,8,16,32,64), default=1)
    p.add_argument("--isai-build-threads", type=int, choices=range(1,17), default=1)
    p.add_argument("--rhs",type=Path,help="local LIS-readable RHS vector; default generated known solution")
    p.add_argument("--out", type=Path, default=Path("opencl-reuse"))
    p.add_argument("--sequence-solves",type=int,help="advisory identical-matrix cost model; requires --isai-cache --compare-cpu")
    a = p.parse_args()
    if a.sequence_solves is not None and (not 1<=a.sequence_solves<=1000000 or not a.isai_cache or not a.compare_cpu):
        p.error("--sequence-solves requires --isai-cache --compare-cpu and 1..1000000 solves")
    if not 2 <= a.repeats <= 1000 or a.threads<1 or not math.isfinite(a.tol) or a.tol <= 0 or not math.isfinite(a.timeout) or a.timeout <= 0:
        p.error("invalid repeats, tolerance or timeout")
    if not a.binary.is_file() or not a.matrix.is_file() or (a.rhs is not None and not a.rhs.is_file()):
        p.error("missing executable, matrix or RHS")
    if a.tune and a.solver != "cg":
        p.error("--tune requires CG")
    if a.isai_cache and (a.solver!="fgmres" or a.precon!="ilut" or a.precision!="fp64" or a.threads!=1 or a.tune):
        p.error("--isai-cache requires FGMRES, ILUT, FP64 solver arithmetic and one native factorization thread")
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        p.error("output directory must be empty")
    env = os.environ.copy()
    if a.isai_cache:
        # Keep only explicit device selection from inherited OpenCL settings.
        # Neither unrelated tuning nor prior refresh/recycling flags may
        # change the controlled inverse-cache comparison.
        env = {k:v for k,v in env.items() if not k.startswith("LIS_OPENCL") or k=="LIS_OPENCL_DEVICE"}
    for key in ("LIS_OPENCL_DEVICES", "LIS_OPENCL_SPIRV", "LIS_OPENCL_FP32_SPIRV", "LIS_OPENCL_ADAPTIVE",
                "LIS_OPENCL_MPI_CG", "LIS_OPENCL_MPI_BICGSTAB", "LIS_OPENCL_MPI_GMRES"):
        env.pop(key, None)
    env.update(LIS_OPENCL="1", LIS_OPENCL_CG="1", LIS_OPENCL_BICGSTAB="1", LIS_OPENCL_GMRES="1",
               LIS_OPENCL_VERBOSE="1", LIS_OPENCL_PROFILE="1", LIS_OPENCL_TRIAL_MAXITER="0",
               LIS_OPENCL_SPMV="auto", LIS_OPENCL_CG_SPMV_TUNE="1" if a.tune else "0",
               LIS_OPENCL_PRECISION=a.precision, LIS_OPENCL_FP32_SPMV="tune" if a.tune and a.precision!="fp64" else "scalar",
               LIS_OPENCL_BENCH_REUSE_REPEATS=str(a.repeats), OMP_NUM_THREADS=str(a.threads))
    if a.tune:
        env.setdefault("LIS_OPENCL_CG_FUSED_SPMV", "1")
    if a.isai_cache:
        env.update(LIS_OPENCL_ADAPTIVE="0", LIS_OPENCL_COMMAND_BUFFER="0",
                   LIS_OPENCL_ILU_NATIVE_ISAI="1", LIS_OPENCL_ISAI_REFRESH="0",
                   LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE=a.isai_storage,
                   LIS_OPENCL_ILU_NATIVE_ISAI_LANES=str(a.isai_lanes),
                   LIS_OPENCL_ISAI_BUILD_THREADS=str(a.isai_build_threads), OMP_DYNAMIC="FALSE")
    cmd = [str(a.binary.resolve()), str(a.matrix.resolve()), str(a.rhs.resolve()) if a.rhs is not None else "known", a.solver, a.precon, format(a.tol, ".17g")]
    summary = dict(binary_sha256=digest(a.binary), matrix_sha256=digest(a.matrix),
                   rhs_sha256=digest(a.rhs) if a.rhs is not None else None, command=cmd,
                   settings={k: v for k, v in env.items() if k.startswith(("LIS_OPENCL", "LIS_MFAMG")) or k == "OMP_NUM_THREADS"},
                   errors=[], cases={}, precision=a.precision, software_allowed=a.allow_software,
                   comparison="inverse-cache" if a.isai_cache else "context-cache")
    for enabled in (0, 1, -1) if a.compare_cpu else (0, 1):
        name = "cpu" if enabled<0 else f"cache-{enabled}"
        if a.isai_cache and enabled>=0:
            name=f"inverse-cache-{enabled}"
        csv_path, log_path = a.out / (name+".csv"), a.out / (name+".log")
        try:
            settings=dict(env, LIS_OPENCL="0" if enabled<0 else "1", LIS_OPENCL_CONTEXT_CACHE=str(max(0,enabled)),
                          LIS_OPENCL_TUNE_CACHE=str(max(0,enabled)), LIS_OPENCL_FP32_CSR_CACHE=str(max(0,enabled)),
                          LIS_OPENCL_FP32_WORK_CACHE=str(max(0,enabled)))
            if a.isai_cache:
                settings.update(LIS_OPENCL_CONTEXT_CACHE="1" if enabled>=0 else "0",
                                LIS_OPENCL_TUNE_CACHE="0", LIS_OPENCL_ISAI_CACHE="1" if enabled==1 else "0",
                                LIS_OPENCL_ILU_NATIVE_ISAI="1" if enabled>=0 else "0")
            with csv_path.open("wb") as out, log_path.open("wb") as log:
                proc = subprocess.run(cmd, stdout=out, stderr=log, timeout=a.timeout, env=settings)
            log = log_path.read_text(errors="replace")
            output=csv_path.read_text(errors="replace")
            rows=cpu_samples(output,log,a.solver,a.precon,a.tol,a.repeats,proc.returncode) if enabled<0 else samples(output,log,a.solver,a.precon,a.tol,a.repeats,proc.returncode,a.precision,not a.allow_software)
            hits=log.count("LIS OpenCL: context cache hit" if a.precision=="fp64" else "LIS OpenCL: FP32 context cache hit")
            expected_context = int(enabled>=0) if a.isai_cache else max(0,enabled)
            if hits != expected_context*(a.repeats-1):
                raise ValueError(f"unexpected context cache hits: {hits}")
            evidence = isai_cache_evidence(log,a.repeats,enabled,a.isai_storage,a.isai_lanes) if a.isai_cache and enabled>=0 else {}
            times = [float(r["wall_s"]) for r in rows]
            summary["cases"][name] = dict(cold_s=times[0], warm_median_s=statistics.median(times[1:]),
                                          context_hits=hits, tune_hits=log.count("CG SpMV tune reused selected="),
                                          zero_csr_upload_solves=log.count("FP32 CSR uploads=0"),
                                          zero_work_allocation_solves=len(re.findall(r"FP32 work allocations=0 reuses=[1-9]",log)), samples=rows,
                                          **evidence)
        except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
            summary["errors"].append(f"{name}: {exc}")
    if not summary["errors"] and a.isai_cache:
        off,on=(summary["cases"][f"inverse-cache-{i}"] for i in (0,1))
        if off["device"]!=on["device"]:
            summary["errors"].append("different devices in inverse-cache comparison")
        elif [int(x["iterations"]) for x in off["samples"]]!=[int(x["iterations"]) for x in on["samples"]]:
            summary["errors"].append("inverse-cache comparison changed iteration counts")
        else:
            summary["device_type"]=on["device"].split()[0]
            summary["physical_gpu"]=summary["device_type"]=="GPU"
            summary["inverse_cache_warm_speedup"]=off["warm_median_s"]/on["warm_median_s"]
            if a.compare_cpu:
                summary["cpu_exact_ilut_to_opencl_isai_warm_ratio"]=summary["cases"]["cpu"]["warm_median_s"]/on["warm_median_s"]
    elif not summary["errors"]:
        summary["warm_speedup"] = summary["cases"]["cache-0"]["warm_median_s"] / summary["cases"]["cache-1"]["warm_median_s"]
        if a.compare_cpu:
            summary["cpu_to_gpu_warm_speedup"]=summary["cases"]["cpu"]["warm_median_s"]/summary["cases"]["cache-1"]["warm_median_s"]
            summary["cpu_to_gpu_cold_speedup"]=summary["cases"]["cpu"]["cold_s"]/summary["cases"]["cache-1"]["cold_s"]
    if a.sequence_solves is not None and not summary["errors"]:
        try:
            summary["sequence_choice"]=sequence_choice(summary,a.sequence_solves)
        except (ValueError, KeyError, TypeError) as exc:
            summary["errors"].append(f"sequence model: {exc}")
    (a.out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, allow_nan=False))
    return int(bool(summary["errors"]))


if __name__ == "__main__":
    sys.exit(main())
