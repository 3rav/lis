#!/usr/bin/env python3
"""Exact post-rebase test deduplication and robust version reporting."""
from pathlib import Path
import re
p = Path("test/test_opencl_csr.c")
s = p.read_text()
funcs = [
  {
    "name": "test_spmv_sell",
    "body": "static int test_spmv_sell(lis_opencl_state *s)\n{\n    enum { N=257, NP=N+2, MAXNNZ=256*12 };\n    int ptr[N+1],idx[MAXNNZ],i,j,nnz=0,pass,ok=0;\n    int previous=s->spmv_policy, old_c=s->sell_c, old_sigma=s->sell_sigma;\n    size_t calls=s->sell_calls,builds=s->sell_builds,falls=s->sell_fallbacks;\n    size_t scalar=s->spmv_scalar_calls,refreshes=s->sell_refreshes;\n    cl_mem mirror[4]={0};\n    int *map=NULL;\n    double val[MAXNNZ],x[NP],ref[N],y[N];\n    for(i=0;i<NP;++i) x[i]=(double)(i%11-5);\n    for(i=0;i<N;++i) {\n        ptr[i]=nnz;\n        for(j=0;j<4*(i%4);++j) {\n            idx[nnz]=(i+j*17+2)%NP;\n            val[nnz]=(double)(j%7-3)*0.125;\n            ++nnz;\n        }\n    }\n    ptr[N]=nnz;\n    s->spmv_policy=4;s->sell_c=32;s->sell_sigma=256;\n    lis_opencl_sell_invalidate(s);\n    /* New vector and unchanged values reuse the mirror. Numeric-only\n     * changes write the existing values buffer; structural changes repack. */\n    for(pass=0;pass<8;++pass) {\n        if(pass==1) x[0]+=1;\n        if(pass==2) val[0]+=1;\n        if(pass==3) val[0]=0;\n        if(pass==5) idx[1]=NP-1;\n        if(pass==6) ++ptr[2]; /* shift one stored entry to preceding row */\n        if(pass==7) val[nnz-1]-=2;\n        for(i=0;i<N;++i) {\n            ref[i]=0;\n            for(j=ptr[i];j<ptr[i+1];++j) ref[i]+=val[j]*x[idx[j]];\n        }\n        if(!lis_opencl_csr_spmv_local(s,N,NP,nnz,ptr,idx,val,x,y) ||\n           !matches(y,ref,N) || s->sell_calls!=calls+(size_t)pass+1 ||\n           s->sell_builds!=builds+(size_t)(pass>=6?3:pass>=5?2:1) ||\n           s->sell_refreshes!=refreshes+(size_t)(pass>=7?3:pass>=3?2:pass>=2?1:0) ||\n           s->sell_fallbacks!=falls || s->spmv_scalar_calls!=scalar || s->sell_values_dirty)\n            goto done;\n        if(pass==0 || pass==5 || pass==6) {\n            memcpy(mirror,s->sell_buffers,sizeof(mirror));\n            map=s->sell_csr_to_slot;\n        } else {\n            if(map!=s->sell_csr_to_slot) goto done;\n            for(j=0;j<4;++j) if(mirror[j]!=s->sell_buffers[j]) goto done;\n        }\n    }\n    /* One long row and many empty rows must exceed the padding cap.\n     * Two calls must both use scalar CSR, without a new SELL build. */\n    nnz=64;\n    for(i=0;i<N;++i) { ptr[i]=0;ref[i]=0; }\n    ptr[N]=nnz;\n    for(j=0;j<nnz;++j) ref[N-1]+=val[j]*x[idx[j]];\n    for(pass=0;pass<2;++pass)\n        if(!lis_opencl_csr_spmv_local(s,N,NP,nnz,ptr,idx,val,x,y) ||\n           !matches(y,ref,N) || s->sell_calls!=calls+8 ||\n           s->sell_builds!=builds+3 || s->sell_refreshes!=refreshes+3 ||\n           s->sell_fallbacks!=falls+(size_t)pass+1 ||\n           s->spmv_scalar_calls!=scalar+(size_t)pass+1)\n            goto done;\n    puts(\"PASS: actual SELL SpMV, numeric-only refresh, structural rebuild and padding fallback\");\n    ok=1;\ndone:\n    lis_opencl_sell_invalidate(s);\n    s->spmv_policy=previous;s->sell_c=old_c;s->sell_sigma=old_sigma;\n    return ok;\n}\n"
  },
  {
    "name": "test_sell_host_refresh",
    "body": "static int test_sell_host_refresh(void)\n{\n    enum { N=258, NP=N+2, MAXNNZ=N*12 };\n    int ptr[N+1],col[MAXNNZ],nnz=0,c,sigma,i,j,pass,slot,ok=0;\n    double value[MAXNNZ],x[NP],reference[N],actual[N];\n    lis_sell m={0}, fresh={0};\n    for(i=0;i<NP;++i) x[i]=(i%13-6)*0.25;\n    for(i=0;i<N;++i) {\n        ptr[i]=nnz;\n        for(j=0;j<4*(i%4);++j) {\n            col[nnz]=(i+j*17+2)%NP;\n            value[nnz]=(j%7-3)*0.125;\n            ++nnz;\n        }\n    }\n    ptr[N]=nnz;\n    for(c=16;c<=64;c*=2) for(sigma=128;sigma<=512;sigma*=2) {\n        if(!lis_sell_pack(&m,N,nnz,ptr,col,value,c,sigma)) goto done;\n        if(m.nnz!=nnz) goto done;\n        for(pass=0;pass<6;++pass) {\n            for(j=0;j<nnz;++j) value[j]=(j+pass)%5?((j%17)-8)*0.25*(pass+1):-0.0;\n            lis_sell_refresh_values(nnz,m.csr_to_sell,value,m.value);\n            if(!lis_sell_pack(&fresh,N,nnz,ptr,col,value,c,sigma)) goto done;\n            if(m.slots!=fresh.slots || m.nslices!=fresh.nslices ||\n               memcmp(m.offset,fresh.offset,((size_t)m.nslices+1)*sizeof(int)) ||\n               memcmp(m.row,fresh.row,(size_t)N*sizeof(int)) ||\n               memcmp(m.col,fresh.col,(size_t)m.slots*sizeof(int)) ||\n               memcmp(m.csr_to_sell,fresh.csr_to_sell,(size_t)nnz*sizeof(int)) ||\n               memcmp(m.value,fresh.value,(size_t)m.slots*sizeof(double))) goto done;\n            for(j=0;j<nnz;++j) {\n                slot=m.csr_to_sell[j];\n                if(slot<0 || slot>=m.slots || m.col[slot]!=col[j]) goto done;\n            }\n            for(i=0;i<m.slots;++i)\n                if(m.col[i]<0 && (m.value[i]!=0.0 || signbit(m.value[i]))) goto done;\n            for(i=0;i<N;++i) {\n                reference[i]=0;actual[i]=NAN;\n                for(j=ptr[i];j<ptr[i+1];++j) reference[i]+=value[j]*x[col[j]];\n            }\n            for(i=0;i<N;++i) {\n                double sum=0;\n                size_t k=(size_t)m.offset[i/c]+(size_t)(i%c);\n                for(;k<(size_t)m.offset[i/c+1];k+=(size_t)c) {\n                    if(m.col[k]<0) break;\n                    sum+=m.value[k]*x[m.col[k]];\n                }\n                actual[m.row[i]]=sum;\n            }\n            for(i=0;i<N;++i) if(actual[i]!=reference[i]) goto done;\n            lis_sell_free(&fresh);\n        }\n        lis_sell_free(&m);\n    }\n    /* Badly padded and malformed input must leave no owned allocations. */\n    for(i=0;i<N;++i) ptr[i]=0;\n    ptr[N]=64;\n    if(lis_sell_pack(&m,N,64,ptr,col,value,32,256) ||\n       m.offset || m.row || m.col || m.value || m.csr_to_sell) goto done;\n    ptr[0]=1;\n    if(lis_sell_pack(&m,N,64,ptr,col,value,32,256)) goto done;\n    ok=1;\ndone:\n    lis_sell_free(&fresh);lis_sell_free(&m);\n    return ok;\n}\n"
  }
]
for item in funcs:
    name, body = item["name"], item["body"]
    anchor = "static int " + name + "("
    assert s.count(anchor) == 2, name
    assert s.count(body) == 2, "nonidentical duplicated tests: " + name
    pos = s.rindex(body)
    s = s[:pos] + s[pos+len(body):]
    assert s.count(anchor) == 1
    assert len(re.findall(r"CHECK\("+name+r"\(",s)) >= 1, name
p.write_text(s)
# Version display must not abort with a producer SIGPIPE under pipefail.
# Do not alter generator commands, diffs, or assertions.
p = Path(".github/workflows/opencl-distribution.yml")
s = p.read_text()
for cmd in ("autoconf","automake","libtoolize"):
    old = cmd + " --version | head -n 1"
    assert s.count(old) == 1, old
    s = s.replace(old, cmd + " --version")
p.write_text(s)
