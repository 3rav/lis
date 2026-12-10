#!/usr/bin/env python3
"""Matched H8 composite cost study, software OpenCL only; no GPU speed claim."""
import argparse
import csv
from pathlib import Path
import bench_opencl_h8_study as h8
import bench_opencl_isai_study as study

# Full LS and constrained priority LS; preserve identical factors, basis and
# solver budget within each comparison. FGMRES priority controls are local
# benchmark profiles, not new runtime defaults.
PROFILES = (
    ("mfamg-isai-6-6-ls", 100),
    ("mfamg-isai-6-6-ls-fp32", 100),
    ("mfamg-isai-6-6-ls-fgcrodr-k4", 100),
    ("mfamg-isai-6-6-ls-fgcrodr-k4-fp32", 100),
    ("mfamg-isai-6-6-ls-fgcrodr-k8", 100),
    ("mfamg-isai-6-6-ls-fgcrodr-k8-fp32", 100),
    ("mfamg-isai-6-6-priority", 5),
    ("mfamg-isai-6-6-priority-fp32", 5),
    ("mfamg-isai-6-6-priority-fgcrodr-k4", 5),
    ("mfamg-isai-6-6-priority-fgcrodr-k4-fp32", 5),
)
VARIANTS = {v[0]: v for v in study.VARIANTS}
for name in ("mfamg-isai-6-6-priority", "mfamg-isai-6-6-priority-fp32"):
    VARIANTS[name] = (name, 1, 6, 6, 0, 2)

def check_pair(a, b):
    # Storage width alone must not alter host construction or hierarchy.
    # Do not require identical Krylov iteration counts.
    keys = ("rows", "nnz", "restart", "budget", "solver", "recycle_k",
            "mfamg_basis", "mfamg_levels", "mfamg_first_coarse",
            "mfamg_terminal_n", "mfamg_weak_transfers", "mfamg_sparse_terminal",
            "ls_budget_pct")
    keys += tuple(prefix + "_" + suffix
                  for prefix in ("factor_nnz", "factor_visits", "ls_attempts",
                                 "ls_improved", "ls_budget_skips", "ls_work")
                  for suffix in ("L", "U"))
    study.require(all(a[k] == b[k] for k in keys),
                  a["fixture"] + ": unmatched FP64/FP32 setup")
    study.require(a["isai_storage"] == "fp64" and b["isai_storage"] == "fp32",
                  a["fixture"] + ": wrong storage pair")
    study.require(sum(b["payload_"+s] for s in ("L","U")) <
                  sum(a["payload_"+s] for s in ("L","U")),
                  a["fixture"] + ": FP32 payload did not shrink")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bench", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--side", type=int, choices=(6, 8), default=8)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=True)
    study.RESTART = 20
    study.BUDGET = 240
    rows = []
    for kind in ("elastic3d", "elastic3d-contrast", "elastic3d-penalty"):
        matrix, rhs, basis, n, nnz = h8.fixture(root, kind, args.side)
        matched = {}
        for name, pct in PROFILES:
            row = study.run_case(args.bench.resolve(), root, kind,
                                 VARIANTS[name], matrix, n, nnz, rhs,
                                 pct, basis, 2, 1, mfamg_basis_modes=6)
            matched[name] = row
            rows.append(row)
            # Save each completed trial, including rejected device trials.
            with (root / "summary.csv").open("w", newline="") as out:
                writer = csv.DictWriter(out, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
        for name, _ in PROFILES:
            if not name.endswith("-fp32"):
                check_pair(matched[name], matched[name+"-fp32"])
    study.require(len(rows) == 30, "incomplete H8 comparison")
    print((root / "summary.csv").read_text(), flush=True)
    accepted = sum(row["device_certified"] == 1 and row["fallback"] == 0
                   for row in rows)
    print(f"H8 composite: {accepted}/{len(rows)} resident certificates", flush=True)
    # A rejected device trial may be useful research evidence, but must
    # never turn a green workflow into an apparent device qualification.
    study.require(accepted == len(rows), "H8 composite qualification incomplete")
    print("PASS: H8 matched composite certificates; no hardware speedup claim")

if __name__ == "__main__":
    main()
