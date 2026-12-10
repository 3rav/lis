#!/usr/bin/env python3
"""Permit only the four observed trailing spaces emitted by Automake 1.18.1."""
import re
import subprocess
import sys
p=subprocess.run(['git','diff','--check',*sys.argv[1:],'--','test/Makefile.in'],capture_output=True,text=True)
assert not p.stderr,p.stderr
lines=p.stdout.splitlines()
allowed={' +@ENABLE_OPENCL_TRUE@test_opencl_isai_ls_LDADD ='.lstrip()+' '}
for name in ('test_opencl_isai_ls','test_opencl_native_isai','test_opencl_partition'):
    allowed.add(f'+{name}$(EXEEXT): $({name}_OBJECTS) $({name}_DEPENDENCIES) $(EXTRA_{name}_DEPENDENCIES) ')
if p.returncode:
    assert p.returncode==2 and len(lines)%2==0,p.stdout
    for a,b in zip(lines[::2],lines[1::2]):
        assert re.fullmatch(r'test/Makefile\.in:\d+: trailing whitespace\.',a) and b in allowed,(a,b)
        allowed.remove(b)
    print(f'PASS: exact Automake whitespace exceptions ({len(lines)//2})')
else:
    assert not lines,p.stdout
