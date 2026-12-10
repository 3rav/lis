#!/usr/bin/env python3
"""Resolve ONLY the audited upstream ISAI prepare safety deltas.

The common ancestor -> replayed/upstream side must equal the exact
transformations below, byte-for-byte, in each diff3 hunk. The same
transformation must be applicable to the incoming side; otherwise stop.
No general ours/theirs preference. No other file or function is eligible.
"""
import pathlib
import subprocess
import sys
import re
import difflib

PATH="src/matvec/lis_opencl_ilu.h"
guard="    if(lanes<1 || (lanes&(lanes-1)))return 0;"
safe_guard="    if(p->ready || p->isai_enabled || p->isai_kernel || lanes<1 || (lanes&(lanes-1)))return 0;"
# Each line of a multi-line failure condition ends at the audited failure
# site, not at an arbitrary 'return 0'. Keep pre-allocation checks intact.
def cleanup_line(line):
    if line.endswith("return 0;") and any(
            x in line for x in ("!p->isai_kernel)", "p->isai_local<(size_t)lanes)",
                "!p->isai_tmp[k])", "!lis_native_isai_factor(s,n,1,")):
        return line[:-len("return 0;")]+"goto fail;"
    return line
def transforms(lines):
    out=[]
    guard_count=cleanup_count=0
    for line in lines:
        if line==guard:
            out.append(safe_guard);guard_count+=1
        else:
            t=cleanup_line(line)
            cleanup_count+=int(t!=line);out.append(t)
    return out,(guard_count,cleanup_count)

def run(*args):
    return subprocess.check_output(["git",*args],text=True)
def main():
    if run("diff","--name-only","--diff-filter=U").splitlines()!=[PATH]:
        return 2
    p=pathlib.Path(PATH);original=p.read_bytes()
    try:
        # Use the actual stage-1 ancestor in the working conflict markers.
        subprocess.run(["git","checkout","--conflict=diff3","--",PATH],check=True)
        src=p.read_text().splitlines();i=0;out=[];count=0;in_prepare=False
        while i<len(src):
            line=src[i]
            if line.startswith("static inline int lis_native_isai_prepare("):
                in_prepare=True
            if line=="}":in_prepare=False
            if not line.startswith("<<<<<<< "):
                out.append(line);i+=1;continue
            if not in_prepare:
                raise ValueError("outside audited prepare function")
            j=i+1
            while j<len(src) and not src[j].startswith("||||||| "):j+=1
            k=j+1
            while k<len(src) and src[k]!="=======":k+=1
            m=k+1
            while m<len(src) and not src[m].startswith(">>>>>>> "):m+=1
            if not i<j<k<m<len(src):raise ValueError("invalid diff3 hunk")
            ours,ancestor,incoming=src[i+1:j],src[j+1:k],src[k+1:m]
            expected,delta=transforms(ancestor)
            merged,applied=transforms(incoming)
            if expected!=ours or delta==(0,0) or applied!=delta:
                raise ValueError("not exclusively an audited safety delta")
            out.extend(merged);i=m+1;count+=1
        if not count:raise ValueError("no conflict hunks")
        p.write_text("\n".join(out)+"\n")
        subprocess.run(["git","add",PATH],check=True)
        print("AUDITED ISAI SAFETY DELTA:",run("rev-parse","REBASE_HEAD").strip(),count,"hunks")
        return 0
    except (ValueError,subprocess.CalledProcessError) as e:
        p.write_bytes(original)
        print("Unresolved (manual review required):",e)
        return 2
if __name__=="__main__":sys.exit(main())
