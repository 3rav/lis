#!/usr/bin/env python3
"""Repair exact qualification failures of candidate 9cd571e; fail closed."""
from pathlib import Path
import subprocess

path = Path("src/matvec/lis_opencl_context.h")
source = path.read_text()
body = "static void lis_opencl_sell_invalidate(lis_opencl_state *s)\n{\n    int i;\n    for(i=0;i<4;++i) {\n        if(s->sell_buffers[i]) s->cl.clReleaseMemObject(s->sell_buffers[i]);\n        s->sell_buffers[i]=NULL;\n    }\n    free(s->sell_csr_to_slot); s->sell_csr_to_slot=NULL;\n    free(s->sell_host_values); s->sell_host_values=NULL;\n    s->sell_attempted=0;\n    s->sell_values_dirty=0;\n    s->sell_slots=0;\n}\n"
assert source.count("static void lis_opencl_sell_invalidate(") == 2
assert source.count(body) == 2, "SELL definitions are not identical; manual review required"
last = source.rindex(body)
path.write_text(source[:last] + source[last+len(body):])
assert path.read_text().count("static void lis_opencl_sell_invalidate(") == 1

missing = [
    "doc/opencl-ccx-partition-replay.md",
    "doc/opencl-viennacl-reference.md",
    "test/bench_opencl_h8_composite_study.py",
    "test/bench_opencl_h8_partition_study.py",
    "test/bench_opencl_h8_resident_partition.py",
    "test/bench_opencl_h8_study.py",
    "test/bench_opencl_isai_study.py",
    "test/bench_opencl_partition_finalize.py",
    "test/test_opencl_isai_ls.c",
    "test/test_opencl_partition.c"
]
makefile = Path("Makefile.am")
src = makefile.read_text()
for name in missing:
    assert Path(name).is_file() and name not in src, name
    subprocess.run(["git","ls-files","--error-unmatch",name],check=True)
makefile.write_text(src.rstrip() + "\n\n# OpenCL diagnostics and reproducible research witnesses.\nEXTRA_DIST += " + (" " + chr(92) + "\n              ").join(missing) + "\n")
