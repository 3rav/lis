#!/usr/bin/env python3
"""Experimental symmetric RCM reordering and certified OpenCL locality comparison."""
import argparse
from array import array
from collections import deque
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import time

from benchmark_opencl import digest


def entries(stream, max_rows, max_entries):
    header = stream.readline().lower().split()
    if header[:4] != ["%%matrixmarket", "matrix", "coordinate", "real"] or len(header) != 5 or header[4] not in ("general", "symmetric"):
        raise ValueError("expected real coordinate general or symmetric Matrix Market")
    symmetric = header[4] == "symmetric"
    lines = (line.split() for line in stream if line.strip() and not line.lstrip().startswith("%"))
    try:
        n, m, count = map(int, next(lines))
    except StopIteration:
        raise ValueError("missing dimensions") from None
    if not 0 < n == m <= max_rows or n > 2**32-1 or not 0 < count <= max_entries:
        raise ValueError("non-square, empty or over-budget matrix")

    def records():
        seen = 0
        for fields in lines:
            if len(fields) != 3 or seen >= count:
                raise ValueError("invalid entry count or fields")
            i, j = int(fields[0])-1, int(fields[1])-1
            if not (0 <= i < n and 0 <= j < n) or (symmetric and j > i):
                raise ValueError("invalid coordinate (symmetric input must be lower triangular)")
            if not math.isfinite(float(fields[2])):
                raise ValueError("nonfinite coefficient")
            seen += 1
            yield i, j, fields[2]
        if seen != count:
            raise ValueError("truncated matrix")
    return n, count, symmetric, records()


def rcm(graph):
    """Deterministic component-wise RCM; map old index to new index."""
    n = len(graph)
    degree = [len(row) for row in graph]
    visited = bytearray(n)
    perm = array("I", [0])*n
    pos = 0
    for root in sorted(range(n), key=lambda i: (degree[i], i)):
        if visited[root]:
            continue
        queue = deque([root])
        visited[root] = 1
        component = []
        while queue:
            i = queue.popleft()
            component.append(i)
            for j in sorted(graph[i], key=lambda j: (degree[j], j)):
                if not visited[j]:
                    visited[j] = 1
                    queue.append(j)
        for i in reversed(component):
            perm[i] = pos
            pos += 1
    return perm


def reorder(source, target, mapping, max_rows, max_entries):
    """Preserve every coefficient and the symmetry declaration. Never modify input."""
    before_hash = digest(source)
    with source.open(encoding="ascii") as f:
        n, stored, symmetric, rows = entries(f, max_rows, max_entries)
        graph = [array("I") for _ in range(n)]
        nnz = 0
        for i, j, _ in rows:
            nnz += 2 if symmetric and i != j else 1
            if i != j:
                graph[i].append(j)
                graph[j].append(i)
    perm = rcm(graph)
    del graph
    bandwidth = [0, 0]
    distance = [0, 0]
    with source.open(encoding="ascii") as f, target.open("x", encoding="ascii", newline="\n") as out:
        n2, stored2, symmetric2, rows = entries(f, max_rows, max_entries)
        if (n2, stored2, symmetric2) != (n, stored, symmetric):
            raise ValueError("input changed")
        out.write("%%MatrixMarket matrix coordinate real " + ("symmetric" if symmetric else "general") + "\n")
        out.write(f"{n} {n} {stored}\n")
        for i, j, value in rows:
            a, b = perm[i], perm[j]
            for k, d in enumerate((abs(i-j), abs(a-b))):
                bandwidth[k] = max(bandwidth[k], d)
                distance[k] += d
            if symmetric and a < b:
                a, b = b, a
            out.write(f"{a+1} {b+1} {value}\n")
    if digest(source) != before_hash:
        raise ValueError("input changed during reordering")
    with mapping.open("x", encoding="ascii", newline="\n") as f:
        f.write("old,new\n")
        for i, j in enumerate(perm):
            f.write(f"{i+1},{j+1}\n")
    return dict(rows=n, stored_entries=stored, expanded_entries=nnz, source_sha256=before_hash,
                reordered_sha256=digest(target), bandwidth_before=bandwidth[0], bandwidth_after=bandwidth[1],
                mean_index_distance_before=distance[0]/stored, mean_index_distance_after=distance[1]/stored,
                csr_fp64_bytes=4*(n+1)+12*nnz, csr_fp32_bytes=4*(n+1)+8*nnz)


def synthetic(path, n, width, seed):
    """Scrambled SPD band matrix, with deterministic symmetric permutation."""
    if n < 3 or not 3 <= width <= n or width % 2 != 1:
        raise ValueError("invalid synthetic rows or odd width")
    k = (width-1)//2
    count = n + k*n - k*(k+1)//2
    perm = list(range(n))
    random.Random(seed).shuffle(perm)
    with path.open("x", encoding="ascii", newline="\n") as f:
        f.write(f"%%MatrixMarket matrix coordinate real symmetric\n{n} {n} {count}\n")
        for i, a in enumerate(perm):
            f.write(f"{a+1} {a+1} {2*k+1+(i%17)/32:.8f}\n")
            for j in range(max(0, i-k), i):
                b = perm[j]
                f.write(f"{max(a,b)+1} {min(a,b)+1} -1\n")


def device_signature(log):
    """Match reported GPU/driver identities, not hardware cache occupancy."""
    prefix = "LIS OpenCL: device type="
    devices = {line for line in log.splitlines() if line.startswith(prefix)}
    if not devices or any(not line.startswith(prefix+"GPU ") for line in devices):
        raise ValueError("missing or non-GPU device identity")
    return sorted(devices)


def paired_ratios(old, new, rows, nnz):
    if old["binary_sha256"] != new["binary_sha256"] or old["settings"] != new["settings"]:
        raise ValueError("benchmark configuration changed")
    if old["device_signatures"] != new["device_signatures"]:
        raise ValueError("reported device/driver identity changed")
    result = {}
    for mode in ("cpu", "cache-0", "cache-1"):
        lhs, rhs = old["cases"][mode], new["cases"][mode]
        if {(r["rows"], r["nnz"]) for r in lhs["samples"]+rhs["samples"]} != {(str(rows), str(nnz))}:
            raise ValueError("benchmark matrix dimensions or entry counts differ")
        a, b = lhs["warm_median_s"], rhs["warm_median_s"]
        if not (math.isfinite(a) and math.isfinite(b) and a > 0 and b > 0):
            raise ValueError("invalid warm solve time")
        ratio = a/b
        if not math.isfinite(ratio) or ratio <= 0:
            raise ValueError("invalid solve-time ratio")
        result[mode] = ratio
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--matrix", type=Path)
    source.add_argument("--synthetic-rows", type=int)
    p.add_argument("--width", type=int, default=9)
    p.add_argument("--seed", type=int, default=20261212)
    p.add_argument("--max-rows", type=int, default=500000)
    p.add_argument("--max-entries", type=int, default=5000000)
    p.add_argument("--binary", type=Path, help="bench_opencl_native; omit for generation only")
    p.add_argument("--solver", choices=("cg", "bicgstab", "gmres", "fgmres"), default="cg")
    p.add_argument("--precision", choices=("fp64", "fp32", "mixed"), default="fp64")
    p.add_argument("--tol", type=float, default=1e-10)
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--timeout", type=float, default=600)
    p.add_argument("--reverse-order", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if not 0 < a.max_rows <= 2**32-1 or a.max_entries <= 0 or not 2 <= a.repeats <= 1000 or a.threads < 1 or not math.isfinite(a.tol) or a.tol <= 0 or not math.isfinite(a.timeout) or a.timeout <= 0:
        p.error("invalid limits or benchmark arguments")
    if a.matrix and not a.matrix.is_file() or a.binary and not a.binary.is_file():
        p.error("missing matrix or executable")
    if a.synthetic_rows is not None:
        n, k = a.synthetic_rows, (a.width-1)//2
        if not 3 <= a.width <= n <= a.max_rows or a.width % 2 != 1 or n+k*n-k*(k+1)//2 > a.max_entries:
            p.error("synthetic matrix exceeds limits or has invalid dimensions")
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        p.error("output directory must be empty")
    original = a.matrix.resolve() if a.matrix else a.out/"original.mtx"
    candidate = a.out/"rcm.mtx"
    report = dict(errors=[], measurements={}, ratio=None, hardware_cache_hits_measured=False)
    try:
        if a.matrix is None:
            synthetic(original, a.synthetic_rows, a.width, a.seed)
        start = time.perf_counter()
        report.update(reorder(original, candidate, a.out/"permutation.csv", a.max_rows, a.max_entries))
        report["offline_reorder_wall_s"] = time.perf_counter()-start
        report.update(original=str(original.resolve()), reordered=str(candidate.resolve()),
                      synthetic_seed=a.seed if a.matrix is None else None, precision=a.precision)
        if a.binary:
            helper = Path(__file__).with_name("benchmark_opencl_reuse.py")
            cases = [("original", original), ("rcm", candidate)]
            if a.reverse_order:
                cases.reverse()
            for name, matrix in cases:
                dest = a.out/name
                cmd = [sys.executable, str(helper), str(a.binary), str(matrix), "--solver", a.solver,
                       "--precon", "jacobi", "--precision", a.precision, "--tol", str(a.tol),
                       "--threads", str(a.threads), "--repeats", str(a.repeats), "--timeout", str(a.timeout),
                       "--compare-cpu", "--out", str(dest)]
                run = subprocess.run(cmd)
                data = json.loads((dest/"summary.json").read_text(encoding="utf-8"))
                expected = report["source_sha256" if name == "original" else "reordered_sha256"]
                if run.returncode or data["errors"] or data["matrix_sha256"] != expected or digest(matrix) != expected or data["software_allowed"]:
                    raise ValueError(f"{name}: uncertified or changed benchmark input")
                data["device_signatures"] = {mode: device_signature((dest/(mode+".log")).read_text(errors="replace"))
                                             for mode in ("cache-0", "cache-1")}
                if data["device_signatures"]["cache-0"] != data["device_signatures"]["cache-1"]:
                    raise ValueError(f"{name}: device identity changed between cache modes")
                report["measurements"][name] = data
            old, new = (report["measurements"][k] for k in ("original", "rcm"))
            if digest(original) != report["source_sha256"] or digest(candidate) != report["reordered_sha256"]:
                raise ValueError("matrix changed during paired benchmark")
            # These are solve-time ratios, not cache-hit rates or kernel bandwidth.
            report["ratio"] = paired_ratios(old, new, report["rows"], report["expanded_entries"])
    except (OSError, ValueError, KeyError, TypeError, ZeroDivisionError) as exc:
        report["errors"].append(str(exc))
    (a.out/"locality.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(f"Results: {a.out/'locality.json'}")
    return int(bool(report["errors"]))


if __name__ == "__main__":
    sys.exit(main())
