#!/usr/bin/env python3
"""Paired physical-GPU qualification for explicit native SELL order or tiling."""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys

from benchmark_opencl import digest
from benchmark_opencl_reuse import samples


def schedule(rounds, tiling=False):
    """Balanced AB/BA pairs and a separate A/A noise control."""
    if rounds < 2 or rounds > 10 or rounds % 2:
        raise ValueError("rounds must be even, in 2..10")
    a, b = ("monolithic", "tiled") if tiling else ("row", "column")
    pairs = [("ab" if i % 2 == 0 else "ba",
              (a, b) if i % 2 == 0 else (b, a)) for i in range(rounds)]
    pairs.insert(rounds // 2, ("aa", (a, a)))
    return pairs


def witness(log, order, precision, count, vendor, name):
    lines = re.findall(r"^LIS OpenCL: device type=(\w+) vendor=(.*?) name=(.*?) driver=(.*?)$", log, re.M)
    unique = set(lines)
    if len(unique) != 1:
        raise ValueError("missing or ambiguous device identity")
    kind, actual_vendor, actual_name, driver = next(iter(unique))
    if (kind != "GPU" or not driver or driver == "unknown" or
            actual_vendor in ("","unknown") or actual_name in ("","unknown") or
            vendor.casefold() not in actual_vendor.casefold() or
            name.casefold() not in actual_name.casefold()):
        raise ValueError("unexpected physical GPU identity")
    records = re.findall(r"^LIS OpenCL: SELL order witness precision=(fp64|fp32) order=(row|column) launches=(\d+) fallback=(\d+)$", log, re.M)
    expected = "fp64" if precision == "fp64" else "fp32"
    if (len(records) != count or any(p != expected or o != order or int(n) <= 0 or int(f) != 0
                                     for p, o, n, f in records)):
        raise ValueError("missing actual SELL order, unexpected precision or CSR fallback")
    return dict(vendor=actual_vendor, name=actual_name, driver=driver), [int(n) for _, _, n, _ in records]


def tile_witness(log, precision, launches, request):
    records = re.findall(r"^LIS OpenCL: SELL tiles precision=(fp64|fp32) budget_bytes=(\d+) tiled_calls=(\d+) tile_launches=(\d+)$", log, re.M)
    if request == "0":
        if records:
            raise ValueError("unexpected tile policy in monolithic session")
        return []
    expected = "fp64" if precision == "fp64" else "fp32"
    if len(records) != len(launches):
        raise ValueError("missing tiled SELL witness")
    result = []
    for (p, budget, calls, tiles), total in zip(records, launches):
        budget, calls, tiles = int(budget), int(calls), int(tiles)
        if (p != expected or budget <= 0 or calls != total or
                not 2*calls <= tiles <= 64*calls or
                (request != "auto" and budget != int(request)*1024)):
            raise ValueError("tiled SELL not used for every witnessed product")
        result.append(dict(budget_bytes=budget, tiled_calls=calls, tile_launches=tiles))
    if len({r["budget_bytes"] for r in result}) != 1:
        raise ValueError("tile budget changed within session")
    return result


def describe(values):
    if not values or any(not math.isfinite(x) or x <= 0 for x in values):
        raise ValueError("invalid timing data")
    q = statistics.quantiles(values, n=4, method="inclusive") if len(values) > 1 else values * 3
    return dict(count=len(values), median=statistics.median(values), minimum=min(values),
                maximum=max(values), q1=q[0], q3=q[2], iqr=q[2]-q[0])


def ratio(a, b):
    value = a / b
    if not math.isfinite(value) or value <= 0:
        raise ValueError("invalid ratio")
    return value


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("matrix", type=Path)
    p.add_argument("--rhs", default="known", help="known or Matrix Market vector path")
    p.add_argument("--solver", choices=("cg", "bicgstab", "gmres", "fgmres"), default="cg")
    p.add_argument("--precon", choices=("none", "jacobi"), default="jacobi")
    p.add_argument("--precision", choices=("fp64", "fp32", "mixed"), default="fp64")
    p.add_argument("--tol", type=float, default=1e-10)
    p.add_argument("--repeats", type=int, default=10)
    p.add_argument("--rounds", type=int, default=4)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--device", type=int, default=0)
    p.add_argument("--expect-vendor", required=True)
    p.add_argument("--expect-device-name", required=True)
    p.add_argument("--cache", choices=("0", "1"), default="1")
    p.add_argument("--c", type=int, choices=(16,32,64), default=32)
    p.add_argument("--sigma", type=int, default=256)
    p.add_argument("--timeout", type=float, default=600)
    p.add_argument("--llc-mib", type=float, help="declared capacity, not queried or reserved")
    p.add_argument("--tile-budget", help="compare monolithic vs tiled with this KiB budget or auto")
    p.add_argument("--tile-order", choices=("row","column"), default="column",
                   help="fixed order when comparing tiled vs monolithic")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args(argv)
    try:
        pairs = schedule(a.rounds, a.tile_budget is not None)
        if a.tile_budget is not None and a.tile_budget != "auto":
            if not re.fullmatch(r"[0-9]{1,6}",a.tile_budget) or not 1 <= int(a.tile_budget) <= 262144:
                raise ValueError("tile budget must be auto or integer KiB in 1..262144")
    except ValueError as exc:
        p.error(str(exc))
    if (not 5 <= a.repeats <= 1000 or a.threads < 1 or a.device < 0 or
            not a.c <= a.sigma <= 4096 or a.sigma % a.c or
            not math.isfinite(a.tol) or a.tol <= 0 or
            not math.isfinite(a.timeout) or a.timeout <= 0 or
            not a.expect_vendor.strip() or not a.expect_device_name.strip() or
            (a.llc_mib is not None and (not math.isfinite(a.llc_mib) or a.llc_mib <= 0))):
        p.error("invalid benchmark settings")
    files = {"binary": a.binary.resolve(), "matrix": a.matrix.resolve()}
    if a.rhs != "known":
        files["rhs"] = Path(a.rhs).resolve()
    if any(not path.is_file() for path in files.values()):
        p.error("missing binary, matrix or RHS")
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        p.error("output directory must be empty")
    args = vars(a).copy()
    args.update({k: str(v) for k, v in args.items() if isinstance(v, Path)})
    env = {k:v for k,v in os.environ.items() if not k.startswith(("LIS_OPENCL", "LIS_MFAMG"))}
    settings = dict(LIS_OPENCL="1", LIS_OPENCL_CG="1", LIS_OPENCL_BICGSTAB="1", LIS_OPENCL_GMRES="1",
                    LIS_OPENCL_VERBOSE="1", LIS_OPENCL_PROFILE="1", LIS_OPENCL_TRIAL_MAXITER="0",
                    LIS_OPENCL_ADAPTIVE="0", LIS_OPENCL_CG_SPMV_TUNE="0", LIS_OPENCL_CG_FUSED_SPMV="0",
                    LIS_OPENCL_PRECISION=a.precision, LIS_OPENCL_SPMV="sell", LIS_OPENCL_FP32_SPMV="sell",
                    LIS_OPENCL_SELL_C=str(a.c), LIS_OPENCL_SELL_SIGMA=str(a.sigma),
                    LIS_OPENCL_DEVICE=str(a.device), LIS_OPENCL_CONTEXT_CACHE=a.cache,
                    LIS_OPENCL_SELL_CACHE=a.cache, LIS_OPENCL_FP32_CSR_CACHE=a.cache,
                    LIS_OPENCL_FP32_WORK_CACHE=a.cache, LIS_OPENCL_SELL_TUNE_CACHE="0",
                    LIS_OPENCL_BENCH_REUSE_REPEATS=str(a.repeats), OMP_NUM_THREADS=str(a.threads),
                    OMP_DYNAMIC="FALSE")
    env.update(settings)
    settings = {k:v for k,v in env.items() if k.startswith(("LIS_OPENCL","LIS_MFAMG","OMP_"))}
    command = [str(files["binary"]), str(files["matrix"]), str(files.get("rhs","known")),
               a.solver, a.precon, format(a.tol,".17g")]
    report = dict(schema=1, args=args, command=command, settings=settings,
                  host=platform.platform(), hardware_cache_hits_measured=False,
                  comparison="tiling" if a.tile_budget is not None else "order",
                  errors=[], pairs=[], summary=None)
    rc = 0
    try:
        hashes = {k:digest(v) for k,v in files.items()}
        report["sha256"] = hashes
        identity = None
        shape = None
        selected_budget = None
        for index, (label, orders) in enumerate(pairs):
            pair = dict(kind=label, sessions=[])
            report["pairs"].append(pair)
            for position, variant in enumerate(orders):
                order = a.tile_order if a.tile_budget is not None else variant
                budget = a.tile_budget if variant == "tiled" else "0"
                stem = a.out / f"{index:02d}-{label}-{position}-{variant}"
                with stem.with_suffix(".csv").open("xb") as out, stem.with_suffix(".log").open("xb") as err:
                    proc = subprocess.run(command, env=dict(env,LIS_OPENCL_SELL_ORDER=order,LIS_OPENCL_SELL_LLC_KIB=budget),
                                          stdout=out, stderr=err, timeout=a.timeout)
                if proc.returncode:
                    raise ValueError(f"{stem.name}: native process returned {proc.returncode}")
                log = stem.with_suffix(".log").read_text(errors="replace")
                rows = samples(stem.with_suffix(".csv").read_text(errors="replace"),log,
                               a.solver,a.precon,a.tol,a.repeats,0,a.precision,True)
                device, launches = witness(log,order,a.precision,a.repeats,a.expect_vendor,a.expect_device_name)
                tiles = tile_witness(log,a.precision,launches,budget)
                if tiles:
                    observed = tiles[0]["budget_bytes"]
                    if selected_budget is not None and selected_budget != observed:
                        raise ValueError("tile budget changed between sessions")
                    selected_budget = observed
                    report["selected_tile_budget_bytes"] = observed
                if identity is not None and identity != device:
                    raise ValueError("device identity changed between sessions")
                identity = device
                report["device"] = device
                dimensions = {(int(r["rows"]),int(r["nnz"])) for r in rows}
                if len(dimensions) != 1 or min(next(iter(dimensions))) <= 0:
                    raise ValueError("invalid matrix dimensions")
                dims = next(iter(dimensions))
                if shape is not None and dims != shape:
                    raise ValueError("matrix dimensions changed")
                shape = dims
                hits = log.count("LIS OpenCL: context cache hit" if a.precision=="fp64" else "LIS OpenCL: FP32 context cache hit")
                if hits != int(a.cache)*(a.repeats-1):
                    raise ValueError("requested context cache behavior not observed")
                if any(digest(v) != hashes[k] for k,v in files.items()):
                    raise ValueError("benchmark input changed")
                times = [float(r["wall_s"]) for r in rows]
                iterations = [int(r["iterations"]) for r in rows]
                warm = times[1:]
                per = [t/i for t,i in zip(warm,iterations[1:])]
                session = dict(variant=variant, order=order, tile_budget_request=budget,
                               tile_witnesses=tiles, logs=stem.name, cold_s=times[0],
                               wall=describe(warm), per_iteration=describe(per), samples=rows,
                               iterations=iterations, sell_launches=launches, context_hits=hits)
                pair["sessions"].append(session)
            first, second = pair["sessions"]
            baseline, candidate = (second,first) if label=="ba" else (first,second)
            pair["wall_ratio"] = ratio(baseline["wall"]["median"],candidate["wall"]["median"])
            pair["per_iteration_ratio"] = ratio(baseline["per_iteration"]["median"],candidate["per_iteration"]["median"])
            pair["identical_warm_iterations"] = len(set(baseline["iterations"][1:]+candidate["iterations"][1:])) == 1
        comparisons = [pair for pair in report["pairs"] if pair["kind"]!="aa"]
        control = next(pair for pair in report["pairs"] if pair["kind"]=="aa")
        wall = [x["wall_ratio"] for x in comparisons]
        per = [x["per_iteration_ratio"] for x in comparisons]
        counts = {i for x in comparisons for session in x["sessions"] for i in session["iterations"][1:]}
        report["summary"] = dict(wall_ratio=describe(wall), per_iteration_ratio=describe(per),
            strict_iteration_ratio=describe(per) if len(counts)==1 else None,
            control_wall_ratio=control["wall_ratio"],control_per_iteration_ratio=control["per_iteration_ratio"],
            interpretation="descriptive paired process medians; no hardware cache hit-rate or statistical significance claim")
        report["matrix"] = dict(rows=shape[0],nnz=shape[1],
            estimated_csr_bytes=4*(shape[0]+1)+(12 if a.precision=="fp64" else 8)*shape[1])
    except KeyboardInterrupt:
        report["errors"].append("interrupted")
        rc = 130
    except (OSError,ValueError,TypeError,KeyError,OverflowError,ZeroDivisionError,subprocess.TimeoutExpired) as exc:
        report["errors"].append(str(exc))
        rc = 1
    try:
        serialized = json.dumps(report,indent=2,allow_nan=False)
    except (ValueError,TypeError) as exc:
        serialized = json.dumps(dict(errors=["report serialization rejected: "+str(exc)],summary=None))
        rc = 1
    (a.out/"sell-order.json").write_text(serialized+"\n",encoding="utf-8")
    print(f"Results: {a.out/'sell-order.json'}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
