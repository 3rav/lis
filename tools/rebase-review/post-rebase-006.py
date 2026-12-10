#!/usr/bin/env python3
"""Drop only the redundant blanket exclusion in the qualified recycling dispatcher."""
from pathlib import Path
p=Path("src/matvec/lis_matvec_csr.c")
s=p.read_text()
start=s.index("static int lis_opencl_gcrodr_requested(LIS_SOLVER solver)")
end=s.index("int lis_opencl_recycle_candidate_allowed(",start)
part=s[start:end]
for guard in ('if(fsai) {','if(tns) {','getenv("LIS_OPENCL_RECYCLE_TNS")','getenv("LIS_OPENCL_RECYCLE_FSAI")','solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGCRODR','lis_opencl_policy_on("LIS_OPENCL_ADAPTIVE",1)','getenv("LIS_OPENCL_DEVICES")'):
    assert guard in part,guard
old='        !getenv("LIS_OPENCL_FSAI_CAP") && !getenv("LIS_OPENCL_ILU_TNS_DEGREE") &&\n'
assert part.count(old)==1
p.write_text(s[:start]+part.replace(old,"")+s[end:])
