#!/usr/bin/env python3
from pathlib import Path
p=Path('test/test_opencl_partition.c');s=p.read_text();s=s.replace('static int run(int scaled,int mode,int fp32)','static int run(int scaled,int mode,int fp32,int host_only)');assert s.count('    s.cache_allowed=0;')==1;s=s.replace('    s.cache_allowed=0;', '''    if(host_only) {
        /* Exercise the owned export after its original factor is gone. */
        for(k=0;k<RHS;k++) {
            for(i=0;i<N;i++) rhs[i]=k==RHS-1?(i<4?sin(.4*(i+1)):0.):
                sin(.31*(i+1)*(k+1))+.15*k;
            if(!lis_ilut_ras_export_apply(&p,rhs,got)) goto done;
            for(i=0;i<N;i++)
                if(!isfinite(got[i]) || fabs(got[i]-want[k][i])>1e-12*(1+fabs(want[k][i]))) goto done;
        }
        printf("PARTITION_HOST scaled=%d rhs=%d PASS\\n",scaled,RHS);
        rc=0;goto done;
    }
    s.cache_allowed=0;''');s=s.replace('    int mode,fp32,rc;','    int mode,fp32,rc,host_only=argc==2 && !strcmp(argv[1],"--host-only");\n    if(argc!=1 && !host_only)return 2;');s=s.replace('rc=run(0,mode,fp32) | run(1,mode,fp32);','rc=run(0,mode,fp32,host_only) | run(1,mode,fp32,host_only);');p.write_text(s)
p=Path('test/Makefile.am');s=p.read_text();s=s.replace('  TESTS += test_opencl_pencil_cpu.sh','''  TESTS += test_opencl_pencil_cpu.sh
  test_PROGRAMS += test_opencl_partition
  test_opencl_partition_SOURCES = test_opencl_partition.c
  test_opencl_partition_CPPFLAGS = $(AM_CPPFLAGS) -I$(top_srcdir)/src/matvec/opencl_headers
  TESTS += test_opencl_partition_host.sh''');s=s.replace('EXTRA_DIST += test_opencl_pencil_cpu.sh','EXTRA_DIST += test_opencl_pencil_cpu.sh test_opencl_partition_host.sh');p.write_text(s)
p=Path('test/test_opencl_partition_host.sh');p.write_text('''#!/bin/sh
# Portable native RAS export regression; strict device tests run separately.
set -eu
binary="'''+ '$' +'''{top_builddir:-..}/test/test_opencl_partition"
if [ ! -x "$binary" ] && [ -x "$binary.exe" ]; then binary="$binary.exe"; fi
OMP_NUM_THREADS=1 LIS_OPENCL=0 exec "$binary" --host-only
''');p.chmod(0o755)
p=Path('.github/workflows/opencl-distribution.yml');s=p.read_text();s=s.replace("          historical = historical_reports | {p for p in expected if p.startswith('tools/opencl_experimental_v9_v15/')}\n          assert historical, 'missing research archive inventory'", "          historical_prototypes = {p for p in tracked if p.startswith('tools/opencl_experimental_v9_v15/')}\n          assert historical_prototypes, 'missing tracked prototype inventory'\n          assert historical_prototypes <= expected, historical_prototypes - expected\n          historical = historical_reports | historical_prototypes");s=s.replace('test_opencl_isai_ls test_opencl_native_isai\n','test_opencl_isai_ls test_opencl_native_isai test_opencl_partition\n');s=s.replace("TESTS='test_opencl_isai_ls test_opencl_pencil_cpu.sh'","TESTS='test_opencl_isai_ls test_opencl_pencil_cpu.sh test_opencl_partition_host.sh'");p.write_text(s)
files={'ccx-replay-report':[], 'h8-twolevel-research':[], 'h8-native-partition-study':['src/precon/lis_precon_ilut.c','src/precon/lis_precon_mfamg.c'], 'opencl-ccx-h8-study':['src/matvec/lis_opencl_ilu.h','src/matvec/lis_opencl_gmres.h','src/matvec/lis_matvec_csr.c','src/precon/lis_precon_mfamg_ilutp.c','test/bench_opencl_native.c'], 'opencl-ccx-synthetic-study':['src/matvec/lis_opencl_context.h','src/matvec/lis_opencl_kernels.h','test/bench_opencl_native.c'], 'opencl-h8-resident-partition':['src/matvec/lis_opencl_ilu.h','src/matvec/lis_opencl_gmres.h','src/precon/lis_precon_ilut_ras.c'], 'opencl-partition-action':['src/matvec/lis_opencl_ilu.h','src/matvec/lis_opencl_context.h','src/matvec/lis_opencl_kernels.h','test/test_opencl_partition_host.sh','test/Makefile.am']}
for name,extra in files.items():
 p=Path('.github/workflows')/(name+'.yml');s=p.read_text();a=s.index('  workflow_dispatch:');start=s.find('  pull_request:');start=a if start<0 else start
 push=s[s.index('    paths:\n'):start]; paths=[l.strip()[2:].strip("'\"") for l in push.splitlines() if l.startswith('      - ')];assert paths and all('*' not in x for x in paths)
 if extra: paths+=extra+['configure.ac','configure-opencl.sh']
 pr='  pull_request:\n    paths:\n'+''.join("      - '"+x+"'\n" for x in dict.fromkeys(paths));p.write_text(s[:start]+pr+s[a:])
