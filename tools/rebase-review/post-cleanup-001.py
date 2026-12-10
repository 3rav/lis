#!/usr/bin/env python3
"""Narrow cleanup; never remove a solver, policy, compatibility symbol, or evidence file."""
from pathlib import Path
def edit(path,old,new):
    p=Path(path);s=p.read_text();assert s.count(old)==1,(path,old[:120],s.count(old));p.write_text(s.replace(old,new))
p=Path('src/matvec/lis_matvec_csr.c');s=p.read_text()
a=s.index('/* First v40 runtime policy:');b=s.index('/* Called only after the native initial-residual helper succeeded. */',a)
body=s[a:b];assert body.count('static int lis_opencl_precon_auto_tns(')==1 and body.count('static int lis_opencl_adaptive_multi_trial(')==1
p.write_text(s[:a]+'#include "lis_opencl_adaptive.inc"\n\n'+s[b:])
p=Path('src/matvec/lis_opencl_adaptive.inc');assert not p.exists()
p.write_text('''/* Private FP64 adaptive preconditioner implementation.
 * Included once by lis_matvec_csr.c in the serial OpenCL section.
 * Keep the existing exclusive context/cache ownership in that translation
 * unit; do not compile this file independently until the context API is
 * separated from its static implementation. No public API is introduced.
 */

'''+body.rstrip()+'\n')
edit('src/matvec/Makefile.am','                 lis_opencl_krylov_ops.h lis_opencl_ilu.h lis_opencl_partition.h \\\n','                 lis_opencl_krylov_ops.h lis_opencl_ilu.h lis_opencl_partition.h \\\n                 lis_opencl_adaptive.inc \\\n')
edit('src/matvec/lis_opencl_context.h','''static void lis_opencl_ilu_cmd_release(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;
''','''static void lis_opencl_ilu_cmd_release_owned(lis_opencl_state *s,lis_opencl_ilu *p)
{
''')
edit('src/matvec/lis_opencl_context.h','''static void lis_opencl_ilu_destroy(lis_opencl_state *s)
{
    lis_opencl_ilu *p=&s->ilu;
    int k;
    lis_opencl_ilu_cmd_release(s);
''','''static void lis_opencl_ilu_cmd_release(lis_opencl_state *s)
{
    lis_opencl_ilu_cmd_release_owned(s,&s->ilu);
}

/* The caller owns p exclusively and has completed its queued operations.
 * p may be the active factor or an independently owned pilot candidate. */
static void lis_opencl_ilu_destroy_owned(lis_opencl_state *s,lis_opencl_ilu *p)
{
    int k;
    lis_opencl_ilu_cmd_release_owned(s,p);
''')
edit('src/matvec/lis_opencl_context.h','''    memset(p,0,sizeof(*p));
}

static inline void lis_opencl_block_ilu0_device_free''','''    memset(p,0,sizeof(*p));
}

static void lis_opencl_ilu_destroy(lis_opencl_state *s)
{
    lis_opencl_ilu_destroy_owned(s,&s->ilu);
}

static inline void lis_opencl_block_ilu0_device_free''')
edit('src/matvec/lis_opencl_adaptive.inc','''        lis_opencl_adaptive_ilu_swap(p,&alternate);
        lis_opencl_ilu_destroy(s);
        lis_opencl_adaptive_ilu_swap(p,&alternate);
''','''        lis_opencl_ilu_destroy_owned(s,&alternate);
''')
edit('src/matvec/lis_opencl_adaptive.inc','    if(bytes>LIS_OPENCL_PRECON_KEY_MAX-*used || (bytes && !src))return 0;','''    if(*used>LIS_OPENCL_PRECON_KEY_MAX || bytes>LIS_OPENCL_PRECON_KEY_MAX-*used ||
       (bytes && !src))return 0;''')
p=Path('test/test_opencl_csr.c');s=p.read_text();a=s.index('static int test_isai_setup_retry(')
p.write_text(s[:a]+'''/* Detached pilot cleanup must not release or mutate the active factor. */
static unsigned int detached_mem_releases,detached_kernel_releases;
static int detached_bad_release;
static cl_int CL_API_CALL detached_release_mem(cl_mem mem)
{
    if(mem!=(cl_mem)(uintptr_t)2)detached_bad_release=1;
    ++detached_mem_releases;return CL_SUCCESS;
}
static cl_int CL_API_CALL detached_release_kernel(cl_kernel kernel)
{
    if(kernel!=(cl_kernel)(uintptr_t)3)detached_bad_release=1;
    ++detached_kernel_releases;return CL_SUCCESS;
}
static int test_detached_ilu_cleanup(void)
{
    lis_opencl_state state={0};
    lis_opencl_ilu alternate={0};
    unsigned char before[sizeof(state.ilu)],empty[sizeof(alternate)]={0};
    detached_mem_releases=detached_kernel_releases=0;detached_bad_release=0;
    state.cl.clReleaseMemObject=detached_release_mem;
    state.cl.clReleaseKernel=detached_release_kernel;
    state.ilu.ready=1;state.ilu.n=5;state.ilu.diag=(cl_mem)(uintptr_t)1;
    memcpy(before,&state.ilu,sizeof(before));
    alternate.diag=(cl_mem)(uintptr_t)2;
    alternate.level=(cl_kernel)(uintptr_t)3;
    alternate.tri[0].offset=malloc(sizeof(*alternate.tri[0].offset));
    if(!alternate.tri[0].offset)return 0;
    lis_opencl_ilu_destroy_owned(&state,&alternate);
    lis_opencl_ilu_destroy_owned(&state,&alternate);
    return !detached_bad_release && detached_mem_releases==1 && detached_kernel_releases==1 &&
        !memcmp(before,&state.ilu,sizeof(before)) && !memcmp(empty,&alternate,sizeof(empty));
}

'''+s[a:])
edit('test/test_opencl_csr.c','    CHECK(test_ilu_hybrid_plan());','    CHECK(test_detached_ilu_cleanup());\n    puts("PASS: detached ILU ownership and idempotent cleanup (mock)");\n    CHECK(test_ilu_hybrid_plan());')
paths=['src/matvec/**','src/solver/**','src/precon/**','src/esolver/**','include/**','test/**','tools/**','Makefile.am','**/Makefile.am','configure.ac','configure','Makefile.in','**/Makefile.in','configure-opencl.sh']
for name in ['opencl-native','opencl-fp32-smoke','opencl-distribution','opencl-experimental-native-isai']:
    p=Path('.github/workflows')/(name+'.yml');s=p.read_text();a=s.index('  workflow_dispatch:')
    pr='  pull_request:\n    paths:\n'+''.join("      - '"+x+"'\n" for x in paths+[str(p)])
    if '  pull_request:\n' in s:
        start=s.index('  pull_request:\n');s=s[:start]+pr+s[a:]
    else:s=s[:a]+pr+s[a:]
    if name=='opencl-experimental-native-isai':
        old="      - 'src/matvec/lis_opencl_*.h'\n";assert s.count(old)==1;s=s.replace(old,old+"      - 'src/matvec/lis_opencl_adaptive.inc'\n")
    p.write_text(s)
edit('doc/opencl-unified-experimental.md','No public eigensolver dispatch or ABI change. Test 32 rows','No existing eigensolver dispatch or ABI layout change; the new exported experimental inverse-pencil function extends the public API/ABI. Test 32 rows')
p=Path('doc/opencl-unified-experimental.md');p.write_text(p.read_text()+'\n### Timing-dependent research policies\n\nThe timing-based adaptive policies are opt-in. The same matrix, RHS and configuration may select different preconditioners as device load, driver scheduling, or measured setup cost changes. Certification and fallback are independent of the selected operator; the selected method and iteration count are not promised to be bitwise deterministic. Use an explicit factor policy for reproducible selection. The historical CI reports in this document predate the post-rebase qualification and are not current performance claims.\n')
p=Path('.github/workflows/opencl-distribution.yml');s=p.read_text();i=s.index('      - name: Generate configure using the tracked macro versions');j=s.index('  archive:',i)
s=s[:i]+'''      - name: Install pinned upstream Autotools
        run: sh tools/install_opencl_autotools.sh /tmp/lis-autotools
      - name: Generate configure using the tracked macro versions
        run: |
          set -euo pipefail
          export PATH="/tmp/lis-autotools/bin:$PATH"
          autoconf -f
          printf 'MINIMAL_CONFIGURE %s\\n' "$(git hash-object configure)"
          git diff --binary -- configure > /tmp/opencl-configure-only.patch
          git diff --no-ext-diff -- configure
          git restore -- configure
      - name: Regenerate project templates with the upstream toolchain
        run: |
          set -euo pipefail
          export PATH="/tmp/lis-autotools/bin:$PATH"
          autoconf --version
          automake --version
          sh tools/regenerate_opencl_autotools.sh
          git status --short
          git diff --stat
          git diff --binary > /tmp/opencl-autotools.patch
      - name: Save generated patch for review
        uses: actions/upload-artifact@v4
        with:
          name: opencl-autotools-patch
          path: |
            /tmp/opencl-autotools.patch
            /tmp/opencl-configure-only.patch
          if-no-files-found: error
      - name: Require all tracked files to match regeneration
        run: git diff --exit-code
      - name: Require configure to match tracked macro versions
        run: test ! -s /tmp/opencl-configure-only.patch
'''+s[j:]
old='          sh configure-opencl.sh --enable-test';assert s.count(old)==1
p.write_text(s.replace(old,'          ./configure --enable-opencl --enable-option-checking=fatal --enable-test'))
p=Path('Makefile.am');p.write_text(p.read_text()+'\nEXTRA_DIST += tools/install_opencl_autotools.sh tools/regenerate_opencl_autotools.sh\n')
