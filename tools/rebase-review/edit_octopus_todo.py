#!/usr/bin/env python3
"""Replace one audited octopus replay with an explicit topology-preserving merge."""
import pathlib
import shlex
import sys
TARGETS={"f8fb433408e93f6eaf4ed5651aeef002e3805d66":4,"04759f293832162527f2945ff1e0f2a5afee7f12":2,"d18d379f68f1d8558eb17dfc94c529f3ca153cee":3}
p=pathlib.Path(sys.argv[1])
lines=p.read_text().splitlines(keepends=True)
matches={}
root=pathlib.Path(__file__).resolve().parent
pathlib.Path("/tmp/rebase-evidence/original-todo.txt").write_text("".join(lines))
for i,line in enumerate(lines):
    fields=line.split("#",1)[0].split()
    if len(fields)<3 or fields[:2]!=["merge","-C"]:
        continue
    for target,n in TARGETS.items():
        if target.startswith(fields[2]):
            labels=fields[3:]
            if target in matches or len(labels)!=n or len(set(labels))!=n or any(not x or x.startswith("-") for x in labels):
                raise SystemExit("Unexpected pinned merge labels: "+target)
            matches[target]=i
            lines[i]="exec python3 "+shlex.join([str(root/"replay_octopus.py"),target,*labels])+"\n"
if set(matches)!=set(TARGETS):
    raise SystemExit("Missing pinned octopus merge")
p.write_text("".join(lines))
pathlib.Path("/tmp/rebase-evidence/reviewed-todo.txt").write_text("".join(lines))
