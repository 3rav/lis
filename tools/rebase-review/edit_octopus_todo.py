#!/usr/bin/env python3
"""Replace one audited octopus replay with an explicit topology-preserving merge."""
import pathlib
import shlex
import sys
TARGET="f8fb433408e93f6eaf4ed5651aeef002e3805d66"
p=pathlib.Path(sys.argv[1])
lines=p.read_text().splitlines(keepends=True)
matches=[]
for i,line in enumerate(lines):
    fields=line.split("#",1)[0].split()
    if len(fields)>=3 and fields[:2]==["merge","-C"] and TARGET.startswith(fields[2]):
        matches.append((i,fields[3:]))
if len(matches)!=1 or len(matches[0][1])!=4:
    raise SystemExit("Expected exactly one pinned five-parent merge")
i,labels=matches[0]
if len(set(labels))!=4 or any(not x or x.startswith("-") for x in labels):
    raise SystemExit("Unexpected merge labels")
root=pathlib.Path(__file__).resolve().parent
pathlib.Path("/tmp/rebase-evidence/original-todo.txt").write_text("".join(lines))
lines[i]="exec python3 "+shlex.join([str(root/"replay_octopus.py"),TARGET,*labels])+"\n"
p.write_text("".join(lines))
pathlib.Path("/tmp/rebase-evidence/reviewed-todo.txt").write_text("".join(lines))
