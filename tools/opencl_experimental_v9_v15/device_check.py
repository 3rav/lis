"""Standalone OpenCL primitive tests. CPU emulation is the default.
--device requests real OpenCL, GPU-only unless --allow-cpu is explicit.
No silent fallback and no claim of native LIS integration.
"""
import argparse, ctypes as C, ctypes.util, json, os, subprocess, tempfile, sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.linalg as la
from research import inverse,pack,block_spmm

ROOT=Path(__file__).resolve().parent
P=C.c_void_p; I=C.c_int32; U=C.c_uint32; Q=C.c_uint64; Z=C.c_size_t

class OpenCL:
    def __init__(self,ordinal,allow_cpu=False):
        self.stack=[];self.queue=None;self.program=None
        lib='OpenCL.dll' if os.name=='nt' else ctypes.util.find_library('OpenCL') or 'libOpenCL.so.1'
        self.lib=(C.WinDLL if os.name=='nt' else C.CDLL)(lib)
        sig={'clGetPlatformIDs':(I,[U,C.POINTER(P),C.POINTER(U)]),'clGetDeviceIDs':(I,[P,Q,U,C.POINTER(P),C.POINTER(U)]),'clGetDeviceInfo':(I,[P,U,Z,P,C.POINTER(Z)]),'clCreateContext':(P,[P,U,C.POINTER(P),P,P,C.POINTER(I)]),'clCreateCommandQueue':(P,[P,P,Q,C.POINTER(I)]),'clCreateProgramWithSource':(P,[P,U,C.POINTER(C.c_char_p),C.POINTER(Z),C.POINTER(I)]),'clBuildProgram':(I,[P,U,C.POINTER(P),C.c_char_p,P,P]),'clGetProgramBuildInfo':(I,[P,P,U,Z,P,C.POINTER(Z)]),'clCreateKernel':(P,[P,C.c_char_p,C.POINTER(I)]),'clCreateBuffer':(P,[P,Q,Z,P,C.POINTER(I)]),'clSetKernelArg':(I,[P,U,Z,P]),'clEnqueueNDRangeKernel':(I,[P,P,U,C.POINTER(Z),C.POINTER(Z),C.POINTER(Z),U,P,P]),'clEnqueueReadBuffer':(I,[P,P,U,Z,Z,P,U,P,P]),'clFinish':(I,[P])}
        sig.update({f'clRelease{k}':(I,[P]) for k in ('MemObject','Kernel','Program','CommandQueue','Context')})
        for k,(ret,args) in sig.items():f=getattr(self.lib,k);f.restype=ret;f.argtypes=args
        try:
            count=U();self.check(self.lib.clGetPlatformIDs(0,None,C.byref(count)),'platform enumeration')
            if not 0<count.value<=256:raise RuntimeError('platform count')
            platforms=(P*count.value)();self.check(self.lib.clGetPlatformIDs(count,platforms,None),'platform list');devices=[]
            for p in platforms:
                count=U();rc=self.lib.clGetDeviceIDs(p,6 if allow_cpu else 4,0,None,C.byref(count))
                if rc==-1:continue
                self.check(rc,'device enumeration')
                if not 0<count.value<=1024:raise RuntimeError('device count')
                ds=(P*count.value)();self.check(self.lib.clGetDeviceIDs(p,6 if allow_cpu else 4,count,ds,None),'device list');devices.extend(ds)
            if not 0<=ordinal<len(devices):raise RuntimeError('device ordinal unavailable')
            self.device=devices[ordinal];dv=P(self.device);typ=self.num(0x1000)
            if not (typ&4) and not (allow_cpu and typ&2):raise RuntimeError('unexpected device type')
            if not self.num(0x1032):raise RuntimeError('FP64 unavailable')
            endian=U();self.check(self.lib.clGetDeviceInfo(self.device,0x1026,C.sizeof(endian),C.byref(endian),None),'endianness')
            if bool(endian.value)!=(sys.byteorder=='little'):raise RuntimeError('host/device byte order differs')
            self.max_alloc=self.num(0x1010);self.cap=min(128*1024**2,self.num(0x101f)//4)
            self.meta={'backend':'OpenCL','device_type':'GPU' if typ&4 else 'CPU','name':self.info(0x102b),'driver':self.info(0x102d)}
            ctx=self.create('Context',None,1,C.byref(dv),None,None);self.ctx=ctx;self.queue=self.create('CommandQueue',ctx,dv,0)
            source=(ROOT/'experimental.cl').read_bytes()+b'\n'+(ROOT/'device_ops.cl').read_bytes();s=C.c_char_p(source);length=Z(len(source))
            self.program=self.create('ProgramWithSource',ctx,1,C.byref(s),C.byref(length),release='Program')
            rc=self.lib.clBuildProgram(self.program,1,C.byref(dv),b'-cl-std=CL1.2',None,None)
            if rc:
                buf=C.create_string_buffer(65536);self.lib.clGetProgramBuildInfo(self.program,dv,0x1183,len(buf),buf,None)
                raise RuntimeError(f'build {rc}: {buf.value.decode(errors="replace")}')
        except BaseException:self.close();raise
    @staticmethod
    def check(rc,name):
        if rc:raise RuntimeError(f'{name}: {rc}')
    def num(self,param):
        x=Q();self.check(self.lib.clGetDeviceInfo(self.device,param,C.sizeof(x),C.byref(x),None),'numeric info');return x.value
    def info(self,param):
        n=Z();self.check(self.lib.clGetDeviceInfo(self.device,param,0,None,C.byref(n)),'info length')
        if not 0<n.value<=4096:raise RuntimeError('info length')
        b=C.create_string_buffer(n.value);self.check(self.lib.clGetDeviceInfo(self.device,param,n,b,None),'device info');return b.value.decode(errors='replace')
    def create(self,kind,*args,release=None):
        err=I();h=getattr(self.lib,'clCreate'+kind)(*args,C.byref(err))
        if h:self.stack.append((release or kind,h))
        self.check(err.value,kind)
        if not h:raise RuntimeError('null '+kind)
        return h
    def release(self,start):
        errors=[]
        while len(self.stack)>start:
            kind,h=self.stack.pop();rc=getattr(self.lib,'clRelease'+kind)(h)
            if rc:errors.append(f'{kind}: {rc}')
        if errors:raise RuntimeError('; '.join(errors))
    def close(self):
        try:
            if self.queue:self.check(self.lib.clFinish(self.queue),'finish')
        finally:self.release(0);self.queue=None
    def __enter__(self):return self
    def __exit__(self,*args):self.close()
    def run(self,arrays,launches,outputs):
        """All buffers are private to this trial. Launch arguments are ints or
        array names. Only explicit outputs are downloaded after all launches."""
        start=len(self.stack);buffers={}
        try:
            if any(not a.flags.c_contiguous or not a.nbytes or a.nbytes>self.max_alloc for a in arrays.values()) or sum(a.nbytes for a in arrays.values())>self.cap:raise RuntimeError('buffer budget/shape')
            for name,a in arrays.items():buffers[name]=self.create('Buffer',self.ctx,1|32,a.nbytes,P(a.ctypes.data),release='MemObject')
            for name,size,args in launches:
                if not 0<size<=8_000_000:raise RuntimeError('launch size')
                k=self.create('Kernel',self.program,name.encode())
                for i,x in enumerate(args):
                    v=I(x) if isinstance(x,int) else P(buffers[x]);self.check(self.lib.clSetKernelArg(k,i,C.sizeof(v),C.byref(v)),'kernel arg')
                g=Z(size);self.check(self.lib.clEnqueueNDRangeKernel(self.queue,k,1,None,C.byref(g),None,0,None,None),'enqueue '+name)
            for name in outputs:
                a=arrays[name];self.check(self.lib.clEnqueueReadBuffer(self.queue,buffers[name],1,0,a.nbytes,P(a.ctypes.data),0,None,None),'read '+name)
            self.check(self.lib.clFinish(self.queue),'finish trial')
        except BaseException:
            self.close();raise
        finally:
            if self.queue:self.release(start)

class Emulated:
    def __init__(self):
        self.tmp=tempfile.TemporaryDirectory();d=Path(self.tmp.name);src=d/'kernels.c';so=d/'kernels.so'
        src.write_text('#include <stddef.h>\n#include <math.h>\n#include <stdint.h>\n#define __kernel\n#define __global\ntypedef uint16_t ushort;typedef uint32_t uint;typedef uint8_t uchar;\nstatic size_t emulated_gid;\n#define get_global_id(x) emulated_gid\nvoid set_gid(size_t x){emulated_gid=x;}\n'+(ROOT/'experimental.cl').read_text()+'\n'+(ROOT/'device_ops.cl').read_text())
        subprocess.run(['gcc','-std=c99','-Wall','-Wextra','-Werror','-O2','-fPIC','-shared','-fsanitize=undefined','-fno-sanitize-recover=all','-ffp-contract=off',str(src),'-lm','-o',str(so)],check=True)
        self.lib=C.CDLL(str(so));self.lib.set_gid.argtypes=[Z];self.lib.set_gid.restype=None;self.meta={'backend':'C emulation','device_type':'none'}
    def run(self,arrays,launches,outputs):
        for name,size,args in launches:
            f=getattr(self.lib,name);f.restype=None;f.argtypes=[I if isinstance(x,int) else P for x in args]
            values=[x if isinstance(x,int) else arrays[x].ctypes.data for x in args]
            for i in range(size):self.lib.set_gid(i);f(*values)
    def __enter__(self):return self
    def __exit__(self,*args):self.tmp.cleanup()

def tests(session):
    rng=np.random.default_rng(20261209);counts={};max_error={}
    def compare(name,a,b,tol=2e-12):
        if not np.isfinite(a).all() or not np.allclose(a,b,rtol=tol,atol=tol):raise AssertionError(name)
        counts[name]=counts.get(name,0)+1;max_error[name]=max(max_error.get(name,0.),float(np.max(np.abs(a-b))))
    for n in (1,17,257,513):
        e=np.ones(n);A=sp.diags([-e[:-1],4*e,-.5*e[:-1]],[-1,0,1],shape=(n,n),format='csr') if n>1 else sp.csr_matrix([[4.]])
        base={'p':A.indptr,'j':A.indices,'a':A.data}
        for r in (1,3,4,7,16,32):
            X=rng.normal(size=(n,r));Y=np.full_like(X,np.nan);session.run({**base,'X':X,'Y':Y},[('block_csr_spmm4',n*((r+3)//4),[n,r,'p','j','a','X','Y'])],['Y']);compare('block_spmm4',Y,block_spmm(A,X))
        for upper in (False,True):
            T=(sp.triu(A) if upper else sp.tril(A)).tocsr();T.sort_indices();M,_,_=inverse(T,upper,cap=8,target=.1)
            N=M.copy();N.data.fill(np.nan);status=np.full(n,-1,np.int32)
            arrays={'tp':T.indptr,'tj':T.indices,'tv':T.data,'mp':M.indptr,'mj':M.indices,'out':N.data,'s':status}
            session.run(arrays,[('isai_refresh',n,[n,int(upper),'tp','tj','tv','mp','mj','out','s'])],['out','s'])
            if np.any(status!=0):raise AssertionError('row status')
            compare('isai_refresh',N.data,M.data)
            for bits in (16,32):
                D,v,ex=pack(M,'fp'+str(bits));x=rng.normal(size=n);y=np.full(n,np.nan);session.run({'p':M.indptr,'j':M.indices,'v':v,'ex':ex,'x':x,'y':y},[('packed_isai_spmv',n,[n,bits,'p','j','v','ex','x','y'])],['y']);compare('packed_fp'+str(bits),y,D@x)
        for dim in sorted(set([1,min(n,4),min(n,16)])):
            V=rng.normal(size=(n,dim));C,_=la.qr(A@V,mode='economic');V=np.ascontiguousarray(la.solve_triangular(la.qr(A@V,mode='economic')[1],V.T,trans='T').T);C=np.ascontiguousarray(C)
            z=rng.normal(size=n);y=A@z;chunks=(n+255)//256;p=np.full((chunks,dim),np.nan);alpha=np.full(dim,np.nan);zp=np.full(n,np.nan);yp=np.full(n,np.nan)
            session.run({'V':V,'C':C,'z':z,'y':y,'p':p,'a':alpha,'zp':zp,'yp':yp},[('recycle_dot',chunks*dim,[n,dim,chunks,'C','y','p']),('recycle_reduce',dim,[dim,chunks,'p','a']),('recycle_update',n,[n,dim,'V','C','z','y','a','zp','yp'])],['a','zp','yp'])
            coeff=C.T@y;compare('recycle_coeff',alpha,coeff);compare('recycle_z',zp,z-V@coeff);compare('recycle_y',yp,y-C@coeff);compare('recycle_Az',A@zp,yp,1e-10)
    bits=np.array([0x0001,0x03ff,0x0400,0x3c00,0x8001,0x8000,0x7bff],np.uint16)
    ex=np.array([-400,-100,0,50,400,-20,-100],np.int16);n=len(bits);y=np.full(n,np.nan)
    session.run({'p':np.arange(n+1,dtype=np.int32),'j':np.arange(n,dtype=np.int32),'v':bits,'ex':ex,'x':np.ones(n),'y':y},[('packed_isai_spmv',n,[n,16,'p','j','v','ex','x','y'])],['y'])
    compare('half_extremes',y,np.ldexp(bits.view(np.float16).astype(float),ex.astype(int)),0.)
    return {'device':session.meta,'checks':counts,'max_abs_error':max_error,'native_lis':False,'physical_gpu':session.meta['device_type']=='GPU'}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--device',type=int);p.add_argument('--allow-cpu',action='store_true');p.add_argument('--out',type=Path);a=p.parse_args()
    if a.allow_cpu and a.device is None:p.error('--allow-cpu requires --device')
    with (Emulated() if a.device is None else OpenCL(a.device,a.allow_cpu)) as s:r=tests(s)
    data=json.dumps(r,indent=2,allow_nan=False);print(data)
    if a.out:a.out.write_text(data+'\n')
