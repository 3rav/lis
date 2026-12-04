#!/usr/bin/env python3
"""Local structural preflight; never allocate numerical LU factors."""
import argparse
import json
import pathlib
import re
import subprocess
import tempfile

def fields(line):
    return dict(re.findall(r"(\w+)=([^\s]+)", line))

def run(cmd, timeout):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        return p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        return 124, "", "timeout"

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("graph", type=pathlib.Path)
    p.add_argument("--audit", required=True, type=pathlib.Path)
    p.add_argument("--levels", required=True, type=pathlib.Path)
    p.add_argument("--budget-gib", type=float, default=4.0)
    p.add_argument("--fraction", type=float, default=.75,
                   help="maximum fraction of budget reserved for factor payload")
    p.add_argument("--analysis-cap", type=int, default=2147483647,
                   help="symbolic cap, independent of payload budget")
    p.add_argument("--timeout", type=int, default=180)
    p.add_argument("--output", type=pathlib.Path)
    a = p.parse_args()
    if not (0 < a.budget_gib < 1e6 and 0 < a.fraction <= 1
            and 2 <= a.analysis_cap <= 2147483647 and a.timeout > 0):
        p.error("invalid budget, fraction, cap or timeout")
    # int32 index + FP64 numeric value per off-diagonal entry.
    # This is deliberately only a payload screen, not an RSS guarantee.
    budget_bytes = int(a.budget_gib * 2**30 * a.fraction)
    payload_cap = budget_bytes // 12
    report = {"budget_gib": a.budget_gib, "factor_fraction": a.fraction,
              "payload_cap": payload_cap, "analysis_cap": a.analysis_cap,
              "scope": "symbolic full LU, factor off-diagonal payload only",
              "results": []}
    with tempfile.TemporaryDirectory() as tmp:
        for mode, cap in [("md", a.analysis_cap), ("native", a.analysis_cap),
                          ("guarded", a.analysis_cap),
                          ("guarded", min(payload_cap, a.analysis_cap))]:
            item = {"mode": mode, "cap": cap}
            perm = pathlib.Path(tmp) / "perm"
            perm.unlink(missing_ok=True)
            rc, stdout, stderr = run([str(a.audit.resolve()), str(a.graph.resolve()),
                                       mode, str(cap), str(perm)], a.timeout)
            item.update(returncode=rc, log=stdout.strip(), stderr=stderr.strip())
            result = next((fields(line) for line in stdout.splitlines()
                           if line.startswith("RESULT ")), {})
            if rc == 0 and result.get("status") == "exact":
                fill = int(result["factor_offdiag"])
                item.update(factor_offdiag=fill, payload_bytes=12*fill,
                            payload_fits=12*fill <= budget_bytes,
                            status="exact")
                lc, ls, le = run([str(a.levels.resolve()), str(a.graph.resolve()),
                                  str(perm)], a.timeout)
                item["level_returncode"] = lc
                level = next((fields(line) for line in ls.splitlines()
                              if line.startswith("LEVELS ")), {})
                if lc == 0 and int(level.get("factor_offdiag", "-1")) == fill:
                    item["levels"] = {k:int(v) for k,v in level.items()}
                else:
                    item["level_error"] = ls + le
            elif rc == 1 and result.get("status") == "over_cap":
                item.update(status="over_cap", factor_lower_bound=int(result["factor_offdiag"]))
            else:
                item["status"] = "timeout" if rc == 124 else "ordering_failed_or_invalid"
            report["results"].append(item)
    text = json.dumps(report, indent=2)
    if a.output:
        a.output.write_text(text+"\n", encoding="utf-8")
    print(text)
    # This is a report, not a numerical solver. A budget rejection is valid.
    return 0 if all(i["returncode"] in (0,1) and
                    (i["returncode"] != 0 or "levels" in i)
                    for i in report["results"]) else 1

if __name__ == "__main__":
    raise SystemExit(main())
