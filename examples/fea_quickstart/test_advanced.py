"""Independent workflow acceptance, including cold baselines and failures."""
import csv
import io
import math
import os
import pathlib
import re
import subprocess
import sys

binary = pathlib.Path(__file__).with_name("fea_advanced")
profiles = {"thermal-transient", "dynamic-newmark", "nonlinear-inexact",
            "contact-adaptive", "multi-load-recycle"}

def run(*args, expected=0):
    p = subprocess.run([str(binary), *args], text=True, capture_output=True,
                       timeout=90, env=os.environ.copy())
    if p.returncode != expected:
        raise AssertionError((args, p.returncode, p.stdout, p.stderr))
    return p

def rows(p):
    data = list(csv.DictReader(io.StringIO(p.stdout)))
    assert data, p.stdout
    for r in data:
        for key in ("linear_tol", "linear_residual", "state_error", "equilibrium", "wall_s"):
            assert math.isfinite(float(r[key])) and float(r[key]) >= 0, r
        assert float(r["linear_residual"]) <= 1.011 * float(r["linear_tol"]), r
        assert int(r["attempts"]) >= 1, r
    return data

assert set(run("--list").stdout.splitlines()) == profiles
assert len(run("--describe").stdout.splitlines()) == len(profiles)
for profile in sorted(profiles):
    for reuse in (None, "fresh"):
        args = [profile, "--size", "64"]
        if reuse:
            args += ["--reuse", reuse]
        p = run(*args)
        data = rows(p)
        assert {int(r["step"]) for r in data} == set(range(4))
        for step in range(4):
            last = [r for r in data if int(r["step"]) == step][-1]
            assert float(last["state_error"]) <= 1e-8, last
            assert float(last["equilibrium"]) <= 1e-8, last
        if profile in ("nonlinear-inexact", "contact-adaptive"):
            assert len(re.findall(r"^FEA_STEP .* PASS$", p.stderr, re.M)) == 4, p.stderr
            if profile == "nonlinear-inexact":
                assert len({r["linear_tol"] for r in data}) > 1
            if profile == "contact-adaptive":
                assert re.findall(r"active=(\d) PASS", p.stderr) == ["0","1","0","1"]
                assert {int(r["nnz"]) for r in data} == {190,192}
                if reuse is None:
                    assert {"0","1"} <= {r["action"] for r in data}
        if profile == "multi-load-recycle" and reuse is None:
            assert max(int(r["recycle_dim"]) for r in data) > 0, data
        print(f"ADVANCED {profile} {reuse or 'default'} PASS")
run("unknown", expected=2)
run("thermal-transient", "--size", "3", expected=2)
run("contact-adaptive", "--reuse", "numeric", expected=2)
run("dynamic-newmark", "--maxiter", "1", expected=10)
print("ADVANCED invalid arguments and exhausted solve PASS")
