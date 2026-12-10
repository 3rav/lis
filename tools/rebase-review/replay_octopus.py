#!/usr/bin/env python3
"""Recreate one verified octopus merge using pairwise merges and exact CI unions.

Validate original merge tree first. Unknown conflicts fail closed. Final
commit keeps the rebased first parent and all four rebased side parents;
temporary pairwise commits are not retained in the final parent list.
"""
import os
import pathlib
import subprocess
import sys
import tempfile
import re

TARGET="f8fb433408e93f6eaf4ed5651aeef002e3805d66"
ORIGINAL_PARENTS=[
    "462da71f4ff66b3959b272180f10c040c75314e8",
    "c08693c4c2501c26427d04128f5aeef03c42a282",
    "d7f3065dfda9fd6ed04309bc08655d81cb6e82f2",
    "c279c62b1260cdf97b04f298eebddeff8f7f5053",
    "c949f979d581354c015bec252ccd554712e4130d",
]
UPSTREAM="9191db1ce9bc0775963acfd06074dc3950c524ac"
ROOT=pathlib.Path(__file__).resolve().parent

def git(*args, input=None, env=None):
    return subprocess.check_output(["git",*args],text=True,input=input,env=env).strip()

def commit(tree,parents,message,env=None):
    return git("commit-tree",tree,*[v for p in parents for v in ("-p",p)],
               input=message,env=env)

def ancestor(a,b):
    subprocess.run(["git","merge-base","--is-ancestor",a,b],check=True)

def merge_pair(acc,p):
    if git("rev-parse","HEAD")!=acc or git("status","--porcelain"):
        raise ValueError("unexpected pairwise merge state")
    rc=subprocess.run(["git","merge","--no-ff","--no-commit","-s","ort",p]).returncode
    if rc:
        paths=git("diff","--name-only","--diff-filter=U")
        if not paths or subprocess.run([sys.executable,str(ROOT/"resolve_ci_branches.py")]).returncode:
            raise ValueError("unreviewed octopus pairwise conflict")
    if git("diff","--name-only","--diff-filter=U"):
        raise ValueError("unresolved pairwise conflict")
    subprocess.run(["git","diff","--cached","--check"],check=True)
    tree=git("write-tree")
    nxt=commit(tree,[acc,p],"Temporary rebased pairwise merge\n")
    subprocess.run(["git","reset","--hard",nxt],check=True)
    return nxt

def main():
    if len(sys.argv)!=6 or sys.argv[1]!=TARGET:
        raise ValueError("unapproved octopus target")
    if git("status","--porcelain"):
        raise ValueError("dirty worktree before octopus")
    if git("show","-s","--format=%P",TARGET).split()!=ORIGINAL_PARENTS:
        raise ValueError("unexpected original parents")
    # Reconstruct the original merge in an isolated worktree. Original
    # octopus commits can contain manual CI branch-list resolutions too.
    # Require identical final content, except proven ordering-only changes
    # in known CI push lists; report everything else and stop.
    expected=git("rev-parse",TARGET+"^{tree}")
    start=pathlib.Path.cwd()
    with tempfile.TemporaryDirectory(prefix="rebase-original-octopus-") as tmp:
        work=pathlib.Path(tmp)/"original"
        subprocess.run(["git","worktree","add","--detach",str(work),ORIGINAL_PARENTS[0]],check=True)
        try:
            os.chdir(work)
            acc=ORIGINAL_PARENTS[0]
            for p in ORIGINAL_PARENTS[1:]:
                acc=merge_pair(acc,p)
            actual=git("rev-parse",acc+"^{tree}")
            delta=subprocess.check_output(["git","diff",expected,actual],text=True)
            pathlib.Path("/tmp/rebase-evidence/octopus-original-tree.diff").write_text(delta)
            if actual!=expected:
                paths=git("diff","--name-only",expected,actual).splitlines()
                from resolve_ci_branches import ALLOWED, LINE
                def normalized(tree,path):
                    lines=git("show",tree+":"+path).splitlines()
                    n=0
                    for i,line in enumerate(lines):
                        m=LINE.fullmatch(line)
                        if m and i and lines[i-1].strip()=="push:":
                            names=m.group(1).split(", ")
                            if len(names)!=len(set(names)):
                                raise ValueError("duplicate branch in original verification")
                            lines[i]="    branches: ["+", ".join(sorted(names))+"]"
                            n+=1
                    if n!=1:
                        raise ValueError("not a single push list")
                    return lines
                if any(path not in ALLOWED or normalized(expected,path)!=normalized(actual,path)
                       for path in paths):
                    print(delta[:55000],flush=True)
                    raise ValueError("original merge tree differs beyond CI branch order")
                print("OCTOPUS ORIGINAL CI ORDER ONLY:",*paths,flush=True)
        finally:
            os.chdir(start)
            subprocess.run(["git","worktree","remove","--force",str(work)],check=True)
    print("OCTOPUS ORIGINAL TREE VERIFIED:",expected,flush=True)
    parents=[git("rev-parse","HEAD")]+[
        git("rev-parse","refs/rewritten/"+label) for label in sys.argv[2:]]
    if len(set(parents))!=5:
        raise ValueError("unexpected rebased parent identities")
    for old,new in zip(ORIGINAL_PARENTS,parents):
        ancestor(UPSTREAM,new)
        fmt="%an%x00%ae%x00%aI%x00%s"
        if git("show","-s","--format="+fmt,old)!=git("show","-s","--format="+fmt,new):
            raise ValueError("rebased parent metadata mismatch: "+old)
    print("OCTOPUS PARENTS VERIFIED:",*parents,flush=True)
    acc=parents[0]
    for p in parents[1:]:
        acc=merge_pair(acc,p)
    tree=git("rev-parse",acc+"^{tree}")
    name,email,date=git("show","-s","--format=%an%x00%ae%x00%aI",TARGET).split("\0")
    env=dict(os.environ,GIT_AUTHOR_NAME=name,GIT_AUTHOR_EMAIL=email,GIT_AUTHOR_DATE=date)
    message=git("show","-s","--format=%B",TARGET)+"\n"
    final=commit(tree,parents,message,env)
    if git("show","-s","--format=%P",final).split()!=parents:
        raise ValueError("final octopus parent mismatch")
    subprocess.run(["git","reset","--hard",final],check=True)
    print("OCTOPUS REPLAY VERIFIED:",final,tree,flush=True)
    pathlib.Path("/tmp/rebase-evidence/octopus-"+TARGET[:7]+".txt").write_text(
        f"original={TARGET}\noriginal_tree={expected}\nrebased={final}\nrebased_tree={tree}\nparents={' '.join(parents)}\n")
    return 0

if __name__=="__main__":
    try:sys.exit(main())
    except (ValueError,subprocess.CalledProcessError) as exc:
        print("Octopus replay stopped:",exc,flush=True)
        sys.exit(2)
