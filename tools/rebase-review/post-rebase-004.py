#!/usr/bin/env python3
"""Align strict test witnesses with the integrated safety guards and expanded tests."""
from pathlib import Path
def edit(path, pairs):
    p=Path(path);s=p.read_text()
    for old,new in pairs:
        assert s.count(old)==1,(path,old[:150],s.count(old))
        s=s.replace(old,new)
    p.write_text(s)

edit("test/test_opencl_csr.c",[
    ("""        if(lis_native_isai_prepare(s,N,lc,li,lv,uc,ui,uv,d) ||
           !lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
""",
     """        /* Command-buffer policy must exclude adaptive preparation, even
         * when the driver cannot record a command buffer. The ordinary
         * command-buffer-disabled test exercises the positive path below. */
        if(s->ilu.cmd_policy){
            if(lis_native_isai_prepare(s,N,lc,li,lv,uc,ui,uv,d) ||
               lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
               !s->ilu.ready || s->ilu.isai_enabled || s->ilu.isai_kernel ||
               s->ilu.tri[0].ptr!=exact_l || s->ilu.tri[1].ptr!=exact_u ||
               s->ilu.diag!=diag)goto done;
            puts("PASS: adaptive ISAI excluded by command-buffer policy without changing exact schedule");
            ok=1;goto done;
        }
        if(lis_native_isai_prepare(s,N,lc,li,lv,uc,ui,uv,d) ||
           !lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
"""),
])
edit(".github/workflows/opencl-experimental-native-isai.yml",[
    ("""          test "$(grep -c '^TNS degree=.* PASS' tns-poly.log)" = 5
""",
     """          test "$(grep -c '^TNS degree=.* PASS' tns-poly.log)" = 6
          for degree in 0 1 2 3 4 16; do
            grep -Fx "TNS degree=$degree polynomial and alias PASS" tns-poly.log
          done
"""),
    ("""          grep -q '^FSAI asymmetric and local non-SPD rejection PASS' fsai-factor.log
""",
     """          grep -Fx 'FSAI asymmetric, local non-SPD, work budget and allocation retry PASS' fsai-factor.log
          grep -Fx 'PASS: FSAI private CSR sorting, unchanged input and duplicate rejection' fsai-factor.log
"""),
])
