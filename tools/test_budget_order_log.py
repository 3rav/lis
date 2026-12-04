#!/usr/bin/env python3
"""Check selected structural score against actual factor arrays."""
import re
import sys
def fields(s):
    return dict(re.findall(r"(\w+)=([^\s]+)",s))
pending=None
checks=0
for line in open(sys.argv[1]):
    if line.startswith("BUDGET_ORDER "):
        pending=fields(line)
    elif line.startswith("BUDGET_ACTUAL "):
        assert pending is not None,line
        actual=fields(line)
        p=pending
        assert p["n"]==actual["n"] and p["cap"]==actual["cap"]
        def key(prefix):
            return tuple(int(p[prefix+"_"+x]) for x in ("work","levels","fill"))
        expected="nd" if key("nd")<key("natural") else "natural"
        assert p["selected"]==("native" if expected=="nd" else "natural"),p
        assert tuple(int(actual[x]) for x in ("work","levels","fill"))==key(expected),(p,actual)
        assert int(actual["fill"])<=int(actual["cap"]),actual
        checks+=1
        pending=None
assert checks==int(sys.argv[2]),checks
print(f"PASS {checks} exact selected budget scores")
