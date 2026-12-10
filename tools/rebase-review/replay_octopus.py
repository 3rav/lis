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
DOC="doc/opencl-unified-experimental.md"
DOC_BLOB="d565184c07a8a9d73952d595523431fc86003090"
DOC_BASE=ORIGINAL_PARENTS[0]
FIRST_TARGET=TARGET
THIRD_TARGET="d18d379f68f1d8558eb17dfc94c529f3ca153cee"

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
        paths=git("diff","--name-only","--diff-filter=U").splitlines()
        if not paths:
            raise ValueError("merge failed without conflict index")
        if DOC in paths:
            # All parent documentation was verified unchanged by rebase.
            # The reviewed original merge document includes every parent's
            # complete appended section plus the original integration note.
            subprocess.run(["git","restore","--source="+TARGET,"--staged","--worktree","--",DOC],check=True)
            print("OCTOPUS ORIGINAL DOCUMENT RESTORED:",DOC_BLOB,flush=True)
            paths.remove(DOC)
        if paths:
            if TARGET==THIRD_TARGET:
                # The first parent consolidated distributed SELL already.
                # Reintroduce only that reviewed branch temporarily for the
                # pairwise union; the verified final merge removes it again.
                from resolve_ci_branches import main as resolve_ci
                result=resolve_ci({"feature/opencl-distributed-sell"})
            else:
                result=subprocess.run([sys.executable,str(ROOT/"resolve_ci_branches.py")]).returncode
            if result:
                print(git("diff","--cc")[:55000],flush=True)
                raise ValueError("unreviewed octopus pairwise conflict")
    if git("diff","--name-only","--diff-filter=U"):
        raise ValueError("unresolved pairwise conflict")
    subprocess.run(["git","diff","--cached","--check"],check=True)
    tree=git("write-tree")
    nxt=commit(tree,[acc,p],"Temporary rebased pairwise merge\n")
    subprocess.run(["git","reset","--hard",nxt],check=True)
    return nxt

def main():
    global TARGET, ORIGINAL_PARENTS, DOC_BLOB, DOC_BASE
    if len(sys.argv)>1 and sys.argv[1]=="04759f293832162527f2945ff1e0f2a5afee7f12":
        TARGET=sys.argv[1]
        ORIGINAL_PARENTS=["d0747d1e1ad15b97442290ff1fe923231af478e1","6720b202178a15905ef01ff0252ec3eafd9287a5","e32beb4dec54f691ea2f25c48b42f579a5259f67"]
        DOC_BLOB="34d84271577d75a716093c8d4b559b8694a81136"
        DOC_BASE=FIRST_TARGET
    if len(sys.argv)>1 and sys.argv[1]==THIRD_TARGET:
        TARGET=sys.argv[1]
        ORIGINAL_PARENTS=["8cd71f23131cc4abe893c34ced852766f93a161b","61aa4bf402b5bd866de2d8bce8af1e21d406334f","85abe787dd08e40c6717b106c23a426b71200ee6","8ccb1162bc6663cdbcd3f510a577045490996afa"]
        DOC_BLOB="f4d1109e5613d5781cefa7e321e56058eff58c47"
        DOC_BASE="04759f293832162527f2945ff1e0f2a5afee7f12"
    if len(sys.argv)!=len(ORIGINAL_PARENTS)+1 or sys.argv[1]!=TARGET:
        raise ValueError("unapproved octopus target")
    if git("status","--porcelain"):
        raise ValueError("dirty worktree before octopus")
    if git("show","-s","--format=%P",TARGET).split()!=ORIGINAL_PARENTS:
        raise ValueError("unexpected original parents")
    parents=[git("rev-parse","HEAD")]+[
        git("rev-parse","refs/rewritten/"+label) for label in sys.argv[2:]]
    if len(set(parents))!=len(ORIGINAL_PARENTS):
        raise ValueError("unexpected rebased parent identities")
    for old,new in zip(ORIGINAL_PARENTS,parents):
        ancestor(UPSTREAM,new)
        fmt="%an%x00%ae%x00%aI%x00%s"
        if git("show","-s","--format="+fmt,old)!=git("show","-s","--format="+fmt,new):
            raise ValueError("rebased parent metadata mismatch: "+old)
    print("OCTOPUS PARENTS VERIFIED:",*parents,flush=True)
    # This file is research-only; no upstream documentation is replaced.
    if subprocess.run(["git","cat-file","-e",UPSTREAM+":"+DOC],capture_output=True).returncode==0:
        raise ValueError("upstream also owns research document")
    if git("rev-parse",TARGET+":"+DOC)!=DOC_BLOB:
        raise ValueError("unexpected original merge document")
    original_docs=[subprocess.check_output(["git","show",old+":"+DOC]) for old in ORIGINAL_PARENTS]
    final_doc=subprocess.check_output(["git","show",TARGET+":"+DOC])
    baseline=subprocess.check_output(["git","show",DOC_BASE+":"+DOC])
    if not final_doc.startswith(original_docs[0]) or not final_doc.startswith(baseline):
        raise ValueError("original merge did not preserve base documentation")
    for old,new,doc in zip(ORIGINAL_PARENTS,parents,original_docs):
        # The third original merge reorders appended sections (FP32, FP64,
        # pencil) while preserving every complete paragraph. Other merges
        # retain their stricter contiguous-suffix requirement.
        suffix=doc[len(baseline):]
        if TARGET==THIRD_TARGET:
            paragraphs=suffix.strip().split(b"\n\n")
            retained=all(b"\n\n"+p+b"\n\n" in final_doc for p in paragraphs if p)
        else:
            retained=suffix in final_doc
        if not doc.startswith(baseline) or not retained:
            raise ValueError("original parent documentation not preserved: "+old)
        if subprocess.check_output(["git","show",new+":"+DOC])!=doc:
            raise ValueError("rebased research documentation changed: "+new)
    print("OCTOPUS DOCUMENT VERIFIED:",DOC_BLOB,flush=True)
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
            subprocess.run(["git","restore","--source="+TARGET,"--staged","--worktree","--",DOC],check=True)
            actual=git("write-tree")
            delta=subprocess.check_output(["git","diff",expected,actual],text=True)
            pathlib.Path("/tmp/rebase-evidence/octopus-"+TARGET[:7]+"-original-tree.diff").write_text(delta)
            policies={}
            if actual!=expected:
                paths=git("diff","--name-only",expected,actual).splitlines()
                from resolve_ci_branches import ALLOWED, LINE
                common={"feature/opencl-sell-autotune","feature/opencl-parilut-sparse","feature/opencl-iterative-pencils"}
                expected_removed={
                    ".github/workflows/opencl-distribution.yml":common|{"feature/opencl-evidence-policy"},
                    ".github/workflows/opencl-fp32-smoke.yml":common|{"feature/opencl-evidence-policy"},
                    ".github/workflows/opencl-experimental-native-isai.yml":common,
                    ".github/workflows/opencl-native.yml":common,
                }
                added={"feature/opencl-v40-research-integration"}
                if TARGET!=FIRST_TARGET:
                    expected_removed={path:{"feature/opencl-parilut-fgmres","feature/opencl-block-sell"} for path in expected_removed}
                    added=set()
                if TARGET==THIRD_TARGET:
                    removed={"feature/opencl-distributed-sell","feature/opencl-persistent-tuning-fp32",
                             "feature/opencl-persistent-tuning-fp64","feature/fea-block-inverse-pencil-api"}
                    expected_removed={path:removed.copy() for path in expected_removed}
                    added=set()
                def split_push(content):
                    lines=content.splitlines(keepends=True)
                    matches=[(i,LINE.fullmatch(line.rstrip("\n"))) for i,line in enumerate(lines)
                             if i and lines[i-1].strip()=="push:"]
                    matches=[(i,m) for i,m in matches if m]
                    if len(matches)!=1:raise ValueError("not a single push list")
                    i,m=matches[0]
                    names=m.group(1).split(", ")
                    if len(names)!=len(set(names)):raise ValueError("duplicate branch")
                    rest=lines[:i]+["<verified push list>\n"]+lines[i+1:]
                    return names,rest,i,lines
                if set(paths)!=set(expected_removed):
                    print(delta[:55000],flush=True)
                    raise ValueError("unexpected original merge delta paths")
                for path in paths:
                    before,rest,_,_=split_push(subprocess.check_output(["git","show",actual+":"+path],text=True))
                    after,rest2,_,_=split_push(subprocess.check_output(["git","show",expected+":"+path],text=True))
                    if rest!=rest2 or set(before)-set(after)!=expected_removed[path] or set(after)-set(before)!=added:
                        print(delta[:55000],flush=True)
                        raise ValueError("original merge delta is not reviewed branch consolidation")
                    policies[path]=(set(before),expected_removed[path],added)
                    subprocess.run(["git","restore","--source="+TARGET,"--staged","--worktree","--",path],check=True)
                if git("write-tree")!=expected:
                    raise ValueError("original tree after reviewed CI consolidation mismatch")
                print("OCTOPUS ORIGINAL CI CONSOLIDATION VERIFIED:",*paths,flush=True)
        finally:
            os.chdir(start)
            subprocess.run(["git","worktree","remove","--force",str(work)],check=True)
    print("OCTOPUS ORIGINAL TREE VERIFIED:",expected,flush=True)
    acc=parents[0]
    for p in parents[1:]:
        acc=merge_pair(acc,p)
    subprocess.run(["git","restore","--source="+TARGET,"--staged","--worktree","--",DOC],check=True)
    subprocess.run(["git","diff","--cached","--check"],check=True)
    for path,(original_names,removed,added) in policies.items():
        p=pathlib.Path(path)
        names,_,i,lines=split_push(p.read_text())
        if not original_names<=set(names):
            raise ValueError("rebased CI list lost original branches: "+path)
        # Replay the original branch-only delta; all upstream-only names survive.
        retained=[n for n in names if n not in removed]
        for n in sorted(added):
            if n not in retained:retained.append(n)
        if set(retained)!=(set(names)-removed)|added:
            raise ValueError("unexpected rebased branch consolidation")
        lines[i]="    branches: ["+", ".join(retained)+"]\n"
        p.write_text("".join(lines))
        subprocess.run(["git","add",path],check=True)
    subprocess.run(["git","diff","--cached","--check"],check=True)
    tree=git("write-tree")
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
