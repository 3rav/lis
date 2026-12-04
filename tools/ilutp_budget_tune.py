#!/usr/bin/env python3
"""Linux local budget tuning: bounded independent trials, no upload."""
import argparse
import json
import math
import os
import pathlib
import re
import resource
import signal
import subprocess
import tempfile

def fields(out, prefix):
    lines = [line for line in out.splitlines() if line.startswith(prefix + " ")]
    if len(lines) != 1:
        return {}
    return dict(re.findall(r"(\w+)=([^\s]+)", lines[0]))

def run_trial(cmd, memory_bytes, timeout, threads=1):
    def limit():
        _, hard = resource.getrlimit(resource.RLIMIT_AS)
        ceiling = memory_bytes if hard == resource.RLIM_INFINITY else min(memory_bytes, hard)
        resource.setrlimit(resource.RLIMIT_AS, (ceiling, ceiling))
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE")
    with tempfile.TemporaryDirectory() as d:
        rssfile = pathlib.Path(d) / "rss"
        argv = ["/usr/bin/time", "-f", "%M", "-o", str(rssfile), *cmd]
        try:
            p = subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                 text=True, env=env, preexec_fn=limit, start_new_session=True)
            try:
                out, err = p.communicate(timeout=timeout)
                rc = p.returncode
            except subprocess.TimeoutExpired:
                os.killpg(p.pid, signal.SIGKILL)
                out, err = p.communicate()
                rc = 124
        except (OSError, subprocess.SubprocessError) as e:
            return {"returncode": 125, "peak_kib": None, "stdout": "", "stderr": str(e)}
        rss = None
        if rssfile.exists():
            last = rssfile.read_text().splitlines()
            if last and last[-1].isdigit():
                rss = int(last[-1])
        return {"returncode": rc, "peak_kib": rss, "stdout": out, "stderr": err}

def candidates(input_entries, memory_bytes, fraction, multipliers, modes, orders, include_max):
    # Entry cap is independent of the OS virtual-address ceiling.
    seen = set()
    for mult in [*multipliers, *([None] if include_max else [])]:
        for mode in modes:
            maxcap = min(2147483647, int(memory_bytes*fraction)//(8 if mode == 2 else 12))
            if maxcap < max(1, input_entries):
                continue
            cap = maxcap if mult is None else min(maxcap, max(1, input_entries*mult))
            for md in orders:
                key = (md, mode, cap)
                if key not in seen:
                    seen.add(key)
                    yield key

def evaluate(raw, md, mode, cap, input_entries, budget, tol, maxiter, expected, threads=1):
    info = fields(raw["stdout"], "TUNE_RESULT")
    if raw["returncode"] != 0:
        return {"accepted": False, "reason": "timeout" if raw["returncode"] == 124 else "worker_failed"}
    try:
        if [int(info[k]) for k in ("md","mode","cap")] != [md,mode,cap]:
            raise ValueError("configuration mismatch")
        if int(info.get("threads", "1")) != threads:
            raise ValueError("thread configuration mismatch")
        fill, it, status = (int(info[k]) for k in ("fill","iter","solver_status"))
        setup, solve, residual, error = (float(info[k]) for k in ("setup_s","solve_s","residual","known_error"))
        if not (all(math.isfinite(v) for v in (setup,solve,residual,error))
                and setup >= 0 and solve >= 0 and residual >= 0 and error >= -1
                and input_entries <= fill <= cap and 0 <= it <= maxiter):
            raise ValueError("invalid result")
        if status != 0 or residual > tol:
            return {"accepted": False, "reason": "not_certified"}
        rss = raw["peak_kib"]
        if rss is None or rss <= 0 or rss*1024 > budget:
            return {"accepted": False, "reason": "missing_or_excess_rss"}
        score = setup + expected*solve
        if not math.isfinite(score):
            raise ValueError("invalid score")
        return {"accepted": True, "fill": fill, "iterations": it,
                "setup_s": setup, "solve_s": solve, "residual": residual,
                "known_error": None if error < 0 else error, "score_s": score}
    except (KeyError, ValueError, OverflowError):
        return {"accepted": False, "reason": "invalid_worker_result"}

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("matrix", type=pathlib.Path)
    p.add_argument("--worker", type=pathlib.Path, required=True)
    p.add_argument("--rhs", type=pathlib.Path, help="LIS-supported vector file; default: manufactured RHS")
    p.add_argument("--memory-gib", type=float, default=4)
    p.add_argument("--factor-fraction", type=float, default=.75)
    p.add_argument("--multipliers", type=int, nargs="+", default=[1,4,16])
    p.add_argument("--include-max", action="store_true", help="also trial maximum factor payload cap")
    p.add_argument("--precision", choices=["both","fp32","fp64"], default="both")
    p.add_argument("--ordering", choices=["both","nd","md","budget","all"], default="both")
    p.add_argument("--threads", type=int, nargs="+", default=[1])
    p.add_argument("--expected-solves", type=int, default=1)
    p.add_argument("--max-trials", type=int, default=12)
    p.add_argument("--timeout", type=int, default=180)
    p.add_argument("--maxiter", type=int, default=300)
    p.add_argument("--restart", type=int, default=40)
    p.add_argument("--tol", type=float, default=1e-12)
    p.add_argument("--output", type=pathlib.Path, required=True)
    a = p.parse_args()
    if not (0 < a.memory_gib <= 1024 and 0 < a.factor_fraction <= 1
            and 0 < a.tol < 1 and 1 <= a.maxiter <= 1000000 and 2 <= a.restart <= 10000
            and 1 <= a.expected_solves <= 1000000 and 1 <= a.max_trials <= 100
            and 1 <= a.timeout <= 86400 and all(1 <= v <= 64 for v in a.threads)
            and all(1 <= v <= 2147483647 for v in a.multipliers)):
        p.error("invalid limits")
    if not a.matrix.is_file() or not a.worker.is_file() or (a.rhs and not a.rhs.is_file()):
        p.error("matrix, worker or RHS does not exist")
    memory = int(a.memory_gib*2**30)
    worker = str(a.worker.resolve())
    matrix = str(a.matrix.resolve())
    rhs = str(a.rhs.resolve()) if a.rhs else "-"
    report = {"memory_gib": a.memory_gib, "factor_fraction": a.factor_fraction,
              "address_space_limit_bytes": memory, "manufactured_rhs": not bool(a.rhs),
              "expected_solves": a.expected_solves, "tol": a.tol, "maxiter": a.maxiter,
              "restart": a.restart, "trials": [], "selected": None}
    def finish(rc):
        a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        print(json.dumps({k:v for k,v in report.items() if k != "trials"},indent=2))
        return rc
    raw = run_trial([worker,"inspect",matrix], memory, a.timeout)
    try:
        if raw["returncode"] != 0:
            raise ValueError("inspect failed")
        info = fields(raw["stdout"], "TUNE_INPUT")
        n, nnz, input_entries = (int(info[k]) for k in ("n","nnz","offdiag"))
        if not (0<n and 0<=input_entries<=nnz and input_entries%2==0):
            raise ValueError("invalid input summary")
    except (ValueError, KeyError):
        report["inspect_failure"] = raw
        return finish(1)
    report["input"] = {"n":n,"nnz":nnz,"offdiag":input_entries}
    modes = [2,1] if a.precision=="both" else [2 if a.precision=="fp32" else 1]
    orders = {"both":[2,1],"nd":[2],"md":[1],"budget":[3],"all":[3,2,1]}[a.ordering]
    base = list(candidates(input_entries,memory,a.factor_fraction,
                              sorted(set(a.multipliers)),modes,orders,a.include_max))
    # Compare each requested thread count before moving to the next cap.
    configs = [(md,mode,cap,t) for md,mode,cap in base for t in sorted(set(a.threads))]
    report["candidate_count"] = len(configs)
    report["requested_thread_counts"] = sorted(set(a.threads))
    for md, mode, cap, threads in configs[:a.max_trials]:
        cmd = [worker,"solve",matrix,rhs,str(md),str(mode),str(cap),
               str(a.maxiter),str(a.restart),str(a.tol)]
        raw = run_trial(cmd,memory,a.timeout,threads)
        result = evaluate(raw,md,mode,cap,input_entries,memory,a.tol,a.maxiter,a.expected_solves,threads)
        trial = {"threads":threads,"md":md,"mode":mode,"cap":cap,"peak_kib":raw["peak_kib"],
                 "returncode":raw["returncode"],**result}
        if not result["accepted"]:
            trial["log"] = raw
        report["trials"].append(trial)
        print("TUNE_TRIAL "+json.dumps(trial,allow_nan=False),flush=True)
    accepted = [t for t in report["trials"] if t["accepted"]]
    if accepted:
        report["selected"] = min(accepted,key=lambda t:(t["score_s"],t["peak_kib"],t["cap"]))
        t = report["selected"]
        report["environment"] = {"OMP_NUM_THREADS": str(t["threads"]), "OMP_DYNAMIC": "FALSE"}
        report["solver_options"] = ("-i fgmres -p ilut -ilutp_full 0 -ilutp_threshold 0 "
             "-ilutp_symbolic 2 -ilutp_reuse 0 -scale none "
             f"-ilutp_md {t['md']} -ilutp {t['mode']} -ilutp_full_limit {t['cap']} "
             f"-maxiter {a.maxiter} -restart {a.restart} -tol {a.tol}")
    report["selection_scope"] = "best measured certified trial, not global optimum"
    return finish(0 if accepted else 1)

if __name__ == "__main__":
    raise SystemExit(main())
