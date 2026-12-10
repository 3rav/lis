#!/usr/bin/env python3
"""Replay reviewed exact conflict resolutions. Unknown states are left untouched."""
import json
import pathlib
import subprocess
import sys
import difflib

ROOT=pathlib.Path(__file__).resolve().parent
def run(*args):
    return subprocess.check_output(["git",*args],text=True).strip()
def stage(n,path):
    return run("rev-parse",f":{n}:{path}")
def resolve_hunks(path,hunks):
    src=path.read_text().splitlines();out=[];i=0;k=0
    while i<len(src):
        if not src[i].startswith("<<<<<<< "):
            out.append(src[i]);i+=1;continue
        j=i+1
        while j<len(src) and src[j]!="=======":j+=1
        m=j+1
        while m<len(src) and not src[m].startswith(">>>>>>> "):m+=1
        if j>=len(src) or m>=len(src) or k>=len(hunks):
            raise ValueError("Unexpected conflict hunk: "+str(path))
        h=hunks[k]
        if src[i+1:j]!=h["left"] or src[j+1:m]!=h["right"]:
            raise ValueError("Hunk text changed: "+str(path)+":"+str(k+1))
        out.extend(h["resolved"]);i=m+1;k+=1
    if k!=len(hunks):raise ValueError("Hunk count mismatch: "+str(path))
    return ("\n".join(out)+"\n").encode()
def main():
    sha=run("rev-parse","REBASE_HEAD")
    # This pinned repair is already represented by the intact parent CI
    # blocks selected at the preceding merge. Preserve its history entry,
    # but never auto-accept other empty commits.
    if sha=="be9f1afe9971b55703aed8ce1b8c5d57a21a0d8d":
        path=".github/workflows/opencl-experimental-native-isai.yml"
        if run("status","--porcelain") or run("diff-tree","--no-commit-id","--name-only","-r",sha)!=path:
            raise ValueError("unexpected state for empty workflow repair")
        entries=json.loads((ROOT/"9af0a17.json").read_text())
        entry=next(e for e in entries if e["path"]==path)
        witness="\n".join(entry["hunks"][0]["resolved"])
        current=pathlib.Path(path).read_text()
        original=run("show",sha+":"+path)
        if current.count(witness)!=1 or original.count(witness)!=1:
            raise ValueError("repaired workflow witness mismatch")
        subprocess.run(["git","commit","--allow-empty","-C",sha],check=True)
        print("REVIEWED EMPTY REPAIR PRESERVED:",sha)
        return 0
    if sha=="99e741a68129be7f7c20dba3f04850bb2cec34e0":
        entries=json.loads((ROOT/"99e741a/manifest.json").read_text())+json.loads((ROOT/"99e741a/hunks.json").read_text())
    else:
        mf=ROOT/(sha[:7]+".json")
        if not mf.exists():return 2
        entries=json.loads(mf.read_text())
    unresolved=run("diff","--name-only","--diff-filter=U").splitlines()
    if sorted(unresolved)!=sorted(e["path"] for e in entries):
        raise ValueError("Unexpected conflict path set")
    output=[]
    for e in entries:
        path=pathlib.Path(e["path"])
        if stage(2,e["path"])!=e["ours"] or stage(3,e["path"])!=e["theirs"]:
            raise ValueError("Unexpected conflict stage: "+e["path"])
        if "source" in e:
            content=(ROOT/e["source"].removeprefix("tools/rebase-review/")).read_bytes()
        else:content=resolve_hunks(path,e["hunks"])
        output.append((path,content))
    # Git can auto-merge the same OpenCL kernel at two insertion sites.
    # This one known duplicate must be removed exactly, not by fuzzy match.
    post=ROOT/(sha[:7]+".post.json")
    if post.exists():
        spec=json.loads(post.read_text())
        if spec["commit"]!=sha:raise ValueError("post-check commit mismatch")
        path=pathlib.Path(spec["path"])
        content=path.read_text()
        block=spec["exact_duplicate"]
        if content.count(block)!=spec["required_count"]:
            raise ValueError("unexpected duplicate kernel count")
        first=content.find(block);second=content.find(block,first+len(block))
        content=content[:second]+content[second+len(block):]
        if content.count(block)!=1:raise ValueError("duplicate removal failed")
        output.append((path,content.encode()))
    dedup=ROOT/(sha[:7]+".dedup.json")
    if dedup.exists():
        spec=json.loads(dedup.read_text())
        if spec["commit"]!=sha:raise ValueError("dedup commit mismatch")
        staged=dict(output)
        for rule in spec["rules"]:
            path=pathlib.Path(rule["path"])
            content=staged.get(path,path.read_bytes()).decode()
            marker=rule["marker"];block=rule["block"]
            count=content.count(marker)
            if count==2:
                if content.count(block)==2:
                    first=content.find(block)
                    pos=content.find(block,first+len(block))
                elif content.count(block)==1:
                    pos=content.find(block)
                else:raise ValueError("unexpected duplicate block: "+str(path))
                content=content[:pos]+content[pos+len(block):]
                if content.count(marker)!=1:raise ValueError("dedup failed: "+str(path))
            elif count!=1:raise ValueError("unexpected marker count: "+str(path)+" "+str(count))
            staged[path]=content.encode()
        output=list(staged.items())
    edits=ROOT/(sha[:7]+".edits.json")
    if edits.exists():
        spec=json.loads(edits.read_text())
        if spec["commit"]!=sha:raise ValueError("edits commit mismatch")
        staged=dict(output)
        for edit in spec["edits"]:
            path=pathlib.Path(edit["path"])
            content=staged.get(path,path.read_bytes()).decode()
            if content.count(edit["old"])!=1:
                raise ValueError("reviewed edit anchor mismatch: "+str(path))
            content=content.replace(edit["old"],edit["new"],1)
            staged[path]=content.encode()
        output=list(staged.items())
    for path,content in output:
        path.write_bytes(content)
        subprocess.run(["git","add",str(path)],check=True)
        print("REVIEWED RESOLUTION:",path)
    return 0
if __name__=="__main__":
    try:sys.exit(main())
    except (ValueError,subprocess.CalledProcessError) as e:
        print("Unresolved (manual review required):",e);sys.exit(2)
