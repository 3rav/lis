"""Independent test of actual native ISAI packing code, not a GPU test."""
import argparse, ctypes as C, hashlib, json, subprocess, tempfile
from pathlib import Path
import numpy as np

def run(root):
    ilu=(root/'src/matvec/lis_opencl_ilu.h').read_text()
    amg=(root/'src/matvec/lis_opencl_mfamg.h').read_text()
    a=ilu.index('static inline uint16_t lis_native_isai_half(')
    b=ilu.index('static inline int lis_native_isai_upload_values(',a) if 'static inline int lis_native_isai_upload_values(' in ilu[a:] else ilu.index('static inline int lis_native_isai_factor(',a)
    c=amg.index('static inline double lis_opencl_half_value(')
    d=amg.index('\n}',c)+2
    body=amg[c:d]+'\n'+ilu[a:b]
    wrapper='uint16_t encode(double x){return lis_native_isai_half(x);}\nint pack(int n,int mode,const int *mp,const int *mj,const double *mv,void *out,int16_t *e){return lis_native_isai_pack(n,mode,mp,mj,mv,out,e);}\n'
    rng=np.random.default_rng(20261209)
    with tempfile.TemporaryDirectory() as td:
        src=Path(td)/'pack.c'; so=Path(td)/'pack.so'
        src.write_text('#include <math.h>\n#include <stdint.h>\n'+body+wrapper)
        subprocess.run(['gcc','-std=c99','-O2','-Wall','-Wextra','-Werror','-shared','-fPIC','-fsanitize=undefined','-fno-sanitize-recover=all',str(src),'-o',str(so),'-lm'],check=True)
        lib=C.CDLL(str(so));lib.encode.argtypes=[C.c_double];lib.encode.restype=C.c_uint16
        lib.pack.argtypes=[C.c_int,C.c_int]+[C.c_void_p]*5;lib.pack.restype=C.c_int
        h=np.arange(0x3c01,dtype=np.uint16).view(np.float16).astype(np.float64);m=(h[:-1]+h[1:])*.5
        x=np.concatenate([h,m,np.nextafter(m,0),np.nextafter(m,np.inf),np.ldexp(rng.random(20000),rng.integers(-32,1,20000))]);x=np.r_[x,-x]
        ref=x.astype(np.float16).view(np.uint16);out=np.array([lib.encode(float(v)) for v in x],dtype=np.uint16)
        assert np.array_equal(ref,out)
        checks=0;bad=0
        for mode in (1,2):
            for n in (1,7,17,65):
                for k in range(50):
                    p=np.arange(n+1,dtype=np.int32)*n;j=np.tile(np.arange(n,dtype=np.int32),n)
                    a=np.ldexp(rng.uniform(-1,1,(n,n)),rng.integers(-900,901,(n,1)))
                    a[np.arange(n),np.arange(n)]=np.max(abs(a),axis=1)
                    v=a.ravel();e=np.empty(n,np.int16);o=np.empty(n*n,np.float32 if mode==1 else np.float16)
                    assert lib.pack(n,mode,*[q.ctypes.data for q in (p,j,v,o,e)])
                    _,exp=np.frexp(np.max(abs(a),axis=1));want=np.ldexp(a,-exp[:,None]).astype(o.dtype).ravel()
                    dtype=np.uint32 if mode==1 else np.uint16
                    assert np.array_equal(o.view(dtype),want.view(dtype))
                    assert np.array_equal(e,exp);checks+=1
            for cols,vals in [([1],[1.]),([0],[0.]),([0],[float('nan')]),([0],[float('inf')]),([0,1],[np.nextafter(0.,1.),1.]),([0],[np.finfo(float).max])]:
                p=np.array([0,len(cols)],np.int32);j=np.array(cols,np.int32);v=np.array(vals,np.float64);o=np.empty(len(cols),np.float32 if mode==1 else np.float16);e=np.empty(1,np.int16)
                assert lib.pack(1,mode,*[q.ctypes.data for q in (p,j,v,o,e)])==0;bad+=1
    return {'source_sha256':hashlib.sha256(body.encode()).hexdigest(),'half_encoding_bitwise':len(x),'packed_row_array_bitwise':checks,'invalid_pack_rejected':bad,'max_abs_bit_difference':0,'physical_gpu':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--out',type=Path);a=p.parse_args()
    r=run(a.root);s=json.dumps(r,indent=2,allow_nan=False);print(s)
    if a.out:a.out.write_text(s+'\n')
