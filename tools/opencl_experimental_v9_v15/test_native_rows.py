"""Independent checks of the actual native ISAI row builder, without a driver."""
import argparse
import ctypes as C
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np


def run(path):
    s=path.read_text(); start=s.index('#define LIS_NATIVE_ISAI_CAP'); end=s.find('/* Encode a finite normalized magnitude',start)
    if end<0: end=s.find('static inline int lis_native_isai_factor(',start)
    code=s[start:end if end>=0 else len(s)].rstrip()+'\n'
    wrapper='''int rows(int n,int upper,int cap,double target,const int *counts,int *const *indices,double *const *values,const double *di,int *mp,int *mj,double *mv,uint64_t *visits){return lis_native_isai_rows(n,upper,cap,target,counts,indices,values,di,mp,mj,mv,visits);}
int option(const char *v,int def,int lo,int hi){return lis_native_isai_option(v,def,lo,hi);}
int rows_threads(int n,int upper,int cap,double target,const int *counts,int *const *indices,double *const *values,const double *di,int *mp,int *mj,double *mv,uint64_t *visits,int threads,int *actual){return lis_native_isai_rows_threads(n,upper,cap,target,counts,indices,values,di,mp,mj,mv,visits,threads,actual);}
int refresh_rows(int n,int upper,int cap,double target,const int *counts,int *const *indices,double *const *values,const double *di,int *mp,int *mj,double *mv,uint64_t *visits,int threads,int *actual,int nnz,uint64_t initial){return lis_native_isai_rows_impl(n,upper,cap,target,counts,indices,values,di,mp,mj,mv,visits,threads,actual,nnz,initial);}
'''
    prefix='#include <stdlib.h>\n#include <stdint.h>\n#include <limits.h>\n#include <math.h>\n#include <string.h>\n'
    IP=C.POINTER(C.c_int); DP=C.POINTER(C.c_double)
    def build(d,body,name,parallel=False):
        src=d/(name+'.c'); so=d/(name+'.so');src.write_text(prefix+body+wrapper)
        subprocess.run(['gcc','-std=c99','-Wall','-Wextra','-Werror','-O2','-fPIC','-shared','-fsanitize=undefined','-fno-sanitize-recover=all','-ffp-contract=off',*(['-fopenmp'] if parallel else []),str(src),'-lm','-o',str(so)],check=True)
        lib=C.CDLL(str(so));lib.rows.argtypes=[C.c_int,C.c_int,C.c_int,C.c_double,IP,C.POINTER(IP),C.POINTER(DP),DP,IP,IP,DP,C.POINTER(C.c_uint64)];lib.rows.restype=C.c_int
        lib.rows_threads.argtypes=lib.rows.argtypes+[C.c_int,IP];lib.rows_threads.restype=C.c_int
        lib.refresh_rows.argtypes=lib.rows_threads.argtypes+[C.c_int,C.c_uint64];lib.refresh_rows.restype=C.c_int
        lib.option.argtypes=[C.c_char_p,C.c_int,C.c_int,C.c_int];lib.option.restype=C.c_int
        return lib
    def call(lib,T,upper,cap,target,rng,mutate=None,parallel=None):
        n=len(T);di=1/np.diag(T) if upper else np.ones(n);indices=[];values=[];counts=[]
        for i in range(n):
            j=np.flatnonzero(T[i]);j=j[j!=i];rng.shuffle(j);a=T[i,j].copy()
            if len(j) and i%3==0: # duplicate strict entries; sum is unchanged
                a[0]*=.5;j=np.r_[j,j[0]];a=np.r_[a,a[0]]
            indices.append(np.array(j,dtype=np.int32));values.append(np.array(a,dtype=np.float64));counts.append(len(j))
        if mutate:mutate(indices,values,counts,di)
        ci=np.array(counts,dtype=np.int32);ip=(IP*n)(*[j.ctypes.data_as(IP) for j in indices]);dp=(DP*n)(*[a.ctypes.data_as(DP) for a in values]);p=np.full(n+1,-1,np.int32);j=np.full(n*max(1,cap),-1,np.int32);v=np.full(len(j),np.nan);work=C.c_uint64()
        args=[n,int(upper),cap,target,ci.ctypes.data_as(IP),ip,dp,np.ascontiguousarray(di).ctypes.data_as(DP)]
        rc=lib.rows(*args,p.ctypes.data_as(IP),j.ctypes.data_as(IP),v.ctypes.data_as(DP),C.byref(work))
        if parallel is not None:
            for threads in (2,4):
                pp=np.full_like(p,-1);jj=np.full_like(j,-1);vv=np.full_like(v,np.nan);ww=C.c_uint64();actual=C.c_int()
                rr=parallel.rows_threads(*args,pp.ctypes.data_as(IP),jj.ctypes.data_as(IP),vv.ctypes.data_as(DP),C.byref(ww),threads,C.byref(actual))
                assert rr==rc
                if rc:
                    assert actual.value==threads
                    assert np.array_equal(p,pp) and np.array_equal(j[:p[-1]],jj[:p[-1]]) and np.array_equal(v[:p[-1]].view(np.uint64),vv[:p[-1]].view(np.uint64))
                    assert ww.value==work.value
                    checks['parallel_bitwise_rows']+=n
                else:
                    assert ww.value<=200_000_000
                    checks['parallel_rejections']+=1
        return rc,p,j,v,work.value
    rng=np.random.default_rng(20261210);checks={'restricted_rows':0,'full_inverse':0,'target_or_cap':0,'invalid':0,'budget':0,'option':0,'parallel_bitwise_rows':0,'parallel_rejections':0,'parallel_budget':0,'refresh_rows':0,'refresh_bitwise':0,'refresh_reject':0,'refresh_budget':0}
    maxerr=0.
    with tempfile.TemporaryDirectory() as td:
        d=Path(td);lib=build(d,code,'rows');parallel=build(d,code,'parallel',True)
        for n in (1,7,17,65):
            for upper in (False,True):
                raw=rng.uniform(-.3,.3,(n,n))*(rng.random((n,n))<.25);T=(np.triu(raw,1) if upper else np.tril(raw,-1))+np.diag(rng.uniform(.8,2,n) if upper else np.ones(n))
                for cap in (1,4,16,64):
                    for target in (0.,.2,.8):
                        rc,p,j,v,work=call(lib,T,upper,cap,target,rng,parallel=parallel);assert rc and 0<work<=200_000_000 and p[0]==0
                        for i in range(n):
                            cols=j[p[i]:p[i+1]];x=v[p[i]:p[i+1]];assert 1<=len(cols)<=cap and np.all(np.diff(cols)>0) and i in cols
                            ref=np.linalg.solve(T[np.ix_(cols,cols)].T,(cols==i).astype(float));err=float(np.max(np.abs(x-ref)));maxerr=max(maxerr,err);assert np.allclose(x,ref,rtol=2e-12,atol=2e-12);checks['restricted_rows']+=1
                            rhs=np.eye(n)[i];defect=np.linalg.norm(rhs-x@T[cols,:]);assert len(cols)==cap or defect<=target+2e-12;checks['target_or_cap']+=1
                            if cap>=n and target==0.:assert defect<=2e-12;checks['full_inverse']+=1
        # Frozen patterns: real native arithmetic on perturbed strict factors,
        # independently checked against dense restricted solves.
        for upper in (False,True):
            n=17;cap=8;raw=rng.uniform(-.12,.12,(n,n))
            T=(np.triu(raw,1) if upper else np.tril(raw,-1))+np.diag(np.linspace(1.,1.4,n) if upper else np.ones(n))
            ok,mp,mj,_,_=call(lib,T,upper,cap,.05,rng);assert ok
            nnz=int(mp[-1]);mj=mj[:nnz].copy()
            T1=T.copy()
            for i in range(n):
                for k in range(n):
                    if i!=k:T1[i,k]*=1.001
            if upper:T1[np.diag_indices(n)]*=1.0001
            ix=[np.flatnonzero(T1[i]).astype(np.int32) for i in range(n)]
            ix=[j[j!=i] for i,j in enumerate(ix)]
            va=[np.ascontiguousarray(T1[i,j]) for i,j in enumerate(ix)]
            co=np.array([len(j) for j in ix],np.int32)
            ii=(IP*n)(*[j.ctypes.data_as(IP) for j in ix]);vv=(DP*n)(*[v.ctypes.data_as(DP) for v in va])
            di=np.ascontiguousarray(1/np.diag(T1) if upper else np.ones(n))
            args=[n,int(upper),cap,1.,co.ctypes.data_as(IP),ii,vv,di.ctypes.data_as(DP)]
            def refresh(lib,threads,pp=mp,jj=mj,target=1.,initial=0):
                out=np.full(nnz,np.nan);work=C.c_uint64();actual=C.c_int()
                aa=args.copy();aa[3]=target
                ok=lib.refresh_rows(*aa,pp.ctypes.data_as(IP),jj.ctypes.data_as(IP),out.ctypes.data_as(DP),C.byref(work),threads,C.byref(actual),nnz,initial)
                return ok,out,work.value,actual.value
            rc,v,visits,_=refresh(lib,1);assert rc
            for i in range(n):
                cols=mj[mp[i]:mp[i+1]];x=v[mp[i]:mp[i+1]]
                want=np.linalg.solve(T1[np.ix_(cols,cols)].T,(cols==i).astype(float))
                assert np.allclose(x,want,rtol=2e-12,atol=2e-12)
                assert np.linalg.norm(np.eye(n)[i]-x@T1[cols,:])<=1.+2e-12
                checks['refresh_rows']+=1
            for threads in (2,4):
                rr,y,ww,actual=refresh(parallel,threads)
                assert rr and actual==threads and ww==visits and np.array_equal(v.view(np.uint64),y.view(np.uint64))
                checks['refresh_bitwise']+=n
            bad=mp.copy();bad[0]=1;assert not refresh(lib,1,pp=bad)[0];checks['refresh_reject']+=1
            bad=mj.copy();bad[0]=-1;assert not refresh(lib,1,jj=bad)[0];checks['refresh_reject']+=1
            assert not refresh(lib,1,target=0.)[0];checks['refresh_reject']+=1
            for threads in (1,4):
                rr,_,ww,_=refresh(parallel,threads,initial=199_999_999)
                assert not rr and ww<=200_000_000;checks['refresh_budget']+=1
        T=np.eye(4)+np.tril(np.ones((4,4))*.1,-1)
        for cap,target,mutation in [(0,.2,None),(65,.2,None),(4,-.1,None),(4,float('nan'),None),(4,.2,lambda j,v,c,d:d.__setitem__(0,0.)),(4,.2,lambda j,v,c,d:c.__setitem__(0,-1)),(4,.2,lambda j,v,c,d:j[1].__setitem__(0,4)),(4,.2,lambda j,v,c,d:v[1].__setitem__(0,float('inf')))]:
            assert call(lib,T,False,cap,target,rng,mutation,parallel=parallel)[0]==0;checks['invalid']+=1
        for value,want in [(None,12),(b'1',1),(b'64',64),(b'65',-1),(b'',-1),(b'-1',-1),(b'1x',-1),(b'999999999999999',-1)]:
            assert lib.option(value,12,1,64)==want;checks['option']+=1
        small=build(d,code.replace('UINT64_C(200000000)','UINT64_C(16)',1),'small')
        rc,_,_,_,work=call(small,T,False,4,0.,rng);assert not rc and work<=16;checks['budget']+=1
        small_parallel=build(d,code.replace('UINT64_C(200000000)','UINT64_C(16)',1),'small_parallel',True)
        # Validation consumes ten visits; the remaining aggregate budget cannot finish all rows.
        rc,_,_,_,work=call(small,T,False,4,0.,rng,parallel=small_parallel);assert not rc and work<=16;checks['parallel_budget']+=2
    return {'source_sha256':hashlib.sha256(code.encode()).hexdigest(),'checks':checks,'max_abs_error':maxerr,'native_lis':False,'physical_gpu':False}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,default=Path(__file__).resolve().parents[2]/'src/matvec/lis_opencl_ilu.h');p.add_argument('--out',type=Path);a=p.parse_args();r=run(a.source);s=json.dumps(r,indent=2,allow_nan=False);print(s)
    if a.out:a.out.write_text(s+'\n')
