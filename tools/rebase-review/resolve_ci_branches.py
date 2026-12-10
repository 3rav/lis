#!/usr/bin/env python3
"""Resolve only additive, single-line push branch lists in known CI workflows."""
import pathlib
import re
import subprocess
import sys

ALLOWED = {".github/workflows/" + name for name in
           ("opencl-native.yml", "opencl-fp32-smoke.yml", "opencl-distribution.yml",
            "opencl-experimental-native-isai.yml")}
LINE = re.compile(r"    branches: \[([A-Za-z0-9._/-]+(?:, [A-Za-z0-9._/-]+)*)\]")

def git(*args):
    return subprocess.check_output(["git", *args], text=True)

def branches(lines):
    if len(lines) != 1:
        raise ValueError("multi-line conflict")
    m = LINE.fullmatch(lines[0])
    if not m:
        raise ValueError("not a literal push branch list")
    names = m.group(1).split(", ")
    if len(set(names)) != len(names):
        raise ValueError("duplicate branch")
    return names

def main(allowed_removals=frozenset()):
    paths = git("diff", "--name-only", "--diff-filter=U").splitlines()
    if not paths or any(p not in ALLOWED for p in paths):
        return 2
    before = {}
    replacements = {}
    try:
        for name in paths:
            p = pathlib.Path(name)
            before[name] = p.read_bytes()
            subprocess.run(["git", "checkout", "--conflict=diff3", "--", name], check=True)
            lines = p.read_text().splitlines(keepends=True)
            output = []
            n = 0
            i = 0
            while i < len(lines):
                if not lines[i].startswith("<<<<<<< "):
                    output.append(lines[i])
                    i += 1
                    continue
                j = next(k for k in range(i+1, len(lines)) if lines[k].startswith("||||||| "))
                k = next(k for k in range(j+1, len(lines)) if lines[k].rstrip("\n") == "=======")
                end = next(t for t in range(k+1, len(lines)) if lines[t].startswith(">>>>>>> "))
                left, base, right = (branches([v.rstrip("\n") for v in group]) for group in
                                     (lines[i+1:j], lines[j+1:k], lines[k+1:end]))
                removed=(set(base)-set(left)) | (set(base)-set(right))
                if not removed <= allowed_removals:
                    raise ValueError("branch removal or rename requires review")
                if removed:
                    print("Reviewed temporary branch reintroduction:", sorted(removed))
                # Require the list to follow the push mapping, not another YAML mapping.
                if not output or output[-1].strip() != "push:":
                    raise ValueError("not the push mapping")
                output.append("    branches: [" + ", ".join(dict.fromkeys(left + right)) + "]\n")
                n += 1
                i = end+1
            if n != 1:
                raise ValueError("expected exactly one conflict")
            replacements[name] = "".join(output)
    except (ValueError, StopIteration, OSError, subprocess.CalledProcessError) as exc:
        for name, data in before.items():
            pathlib.Path(name).write_bytes(data)
        print("Unresolved additive CI list:", exc)
        return 2
    for name, value in replacements.items():
        pathlib.Path(name).write_text(value)
    subprocess.run(["git", "add", "--", *paths], check=True)
    for name in paths:
        print("AUDITED ADDITIVE CI BRANCH UNION:", name)
    return 0

if __name__ == "__main__":
    sys.exit(main())
