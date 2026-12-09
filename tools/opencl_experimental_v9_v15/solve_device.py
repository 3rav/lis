"""Persistent OpenCL ISAI + host GMRES qualification (not resident/native LIS).
Matrix and inverse CSR buffers live across RHS. Only Krylov input/output
vectors cross the device boundary per operator application. No CPU fallback.
"""
import argparse, ctypes as C, json, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from device_check import OpenCL, Emulated, P, I, U, Z
from research import matrix, inverse, pack, Reject
from parilut_reference import make_matrices


class Operator:
    def __init__(self, session, A, L, R, precision):
        self.s = session
        self.n = n = A.shape[0]
        self.start = len(session.stack) if isinstance(session, OpenCL) else None
        self.arrays = {}
        self.buffers = {}; self.kernels = {}; self.closed = False
        self.calls = self.upload_bytes = self.download_bytes = 0
        self.launches = 0
        self.decode = []
        self.steps = []
        try:
            for name, M in [('A', A), ('L', L), ('U', R)]:
                M = matrix(M)
                if M.shape != A.shape: raise Reject('operator size mismatch')
                self.arrays[name+'p'] = np.ascontiguousarray(M.indptr, dtype=np.int32)
                self.arrays[name+'j'] = np.ascontiguousarray(M.indices, dtype=np.int32)
                if name == 'A' or precision == 'fp64':
                    self.arrays[name+'v'] = np.ascontiguousarray(M.data)
                    self.steps.append(('block_csr_spmm', n, [n,1,name+'p',name+'j',name+'v', {'A':'z','L':'x','U':'t'}[name], {'A':'y','L':'t','U':'z'}[name]]))
                    if name != 'A': self.decode.append(M)
                else:
                    D, v, ex = pack(M, precision)
                    self.decode.append(D)
                    self.arrays[name+'v'] = np.ascontiguousarray(v)
                    self.arrays[name+'e'] = np.ascontiguousarray(ex)
                    self.steps.append(('packed_isai_spmv', n, [n,int(precision[2:]),name+'p',name+'j',name+'v',name+'e', {'L':'x','U':'t'}[name], {'L':'t','U':'z'}[name]]))
            self.steps = self.steps[1:]+self.steps[:1]
            self.static_bytes = sum(a.nbytes for a in self.arrays.values())
            for name in ('x','t','z','y'): self.arrays[name] = np.full(n,np.nan)
            if isinstance(session, OpenCL):
                if sum(a.nbytes for a in self.arrays.values())>session.cap or any(not a.nbytes or a.nbytes>session.max_alloc for a in self.arrays.values()):raise Reject('persistent buffer budget')
                session.lib.clEnqueueWriteBuffer.restype=I
                session.lib.clEnqueueWriteBuffer.argtypes=[P,P,U,Z,Z,P,U,P,P]
                for name,a in self.arrays.items(): self.buffers[name]=session.create('Buffer',session.ctx,1|32,a.nbytes,P(a.ctypes.data),release='MemObject')
                for name,size,args in self.steps:
                    if name not in self.kernels:self.kernels[name]=session.create('Kernel',session.program,name.encode())
                self.upload_bytes=sum(a.nbytes for a in self.arrays.values())
        except BaseException:
            self.close();raise

    def close(self):
        if self.closed:return
        self.closed=True
        if self.start is not None:
            try:
                self.s.check(self.s.lib.clFinish(self.s.queue),'persistent finish')
            finally:self.s.release(self.start)
    def __enter__(self):return self
    def __exit__(self,*args):self.close()

    def apply(self,x,with_A=True):
        if self.closed:raise Reject('closed operator')
        x=np.ascontiguousarray(x,dtype=np.float64)
        if x.shape!=(self.n,) or not np.isfinite(x).all():raise Reject('invalid Krylov vector')
        steps=self.steps if with_A else self.steps[:2]
        out='y' if with_A else 'z';self.arrays['x'][:]=x
        if self.start is None:
            self.arrays[out].fill(np.nan)
            self.s.run(self.arrays,steps,[out])
        else:
            s=self.s;a=self.arrays['x'];s.check(s.lib.clEnqueueWriteBuffer(s.queue,self.buffers['x'],1,0,a.nbytes,P(a.ctypes.data),0,None,None),'Krylov upload')
            self.upload_bytes+=a.nbytes
            for name,size,args in steps:
                k=self.kernels[name]
                for i,arg in enumerate(args):
                    v=I(arg) if isinstance(arg,int) else P(self.buffers[arg]);s.check(s.lib.clSetKernelArg(k,i,C.sizeof(v),C.byref(v)),'persistent arg')
                g=Z(size);s.check(s.lib.clEnqueueNDRangeKernel(s.queue,k,1,None,C.byref(g),None,0,None,None),'persistent enqueue')
            a=self.arrays[out];s.check(s.lib.clEnqueueReadBuffer(s.queue,self.buffers[out],1,0,a.nbytes,P(a.ctypes.data),0,None,None),'Krylov download')
            self.download_bytes+=a.nbytes
        self.calls+=1;self.launches+=len(steps)
        y=self.arrays[out].copy()
        if not np.isfinite(y).all():raise Reject('nonfinite operator result')
        return y


def solve(A,b,op,rtol=1e-8,restart=64,cycles=8):
    n=A.shape[0];b=np.asarray(b,dtype=float)
    if b.shape!=(n,) or not np.isfinite(b).all() or not 0<rtol<1 or not 1<=cycles<=16 or not 1<=restart<=128:raise Reject('solver policy')
    bn=np.linalg.norm(b)
    if not np.isfinite(bn) or bn==0:raise Reject('rhs norm')
    history=[];before=op.calls;start=time.perf_counter()
    M=sla.LinearOperator(A.shape,matvec=op.apply,dtype=float)
    y,info=sla.gmres(M,b,restart=min(n,restart),maxiter=cycles,rtol=rtol*.1,atol=0,callback=history.append,callback_type='pr_norm')
    x=op.apply(y,False);elapsed=time.perf_counter()-start
    residual=float(np.linalg.norm(b-A@x)/bn)
    return x,{'accepted':bool(info==0 and np.isfinite(residual) and residual<=rtol),'info':int(info),'iterations':len(history),'residual':residual,'operator_calls':op.calls-before,'wall_s_diagnostic':elapsed}


def qualify(s):
    rng=np.random.default_rng(20261210);runs=[];checks=0;operators=[]
    for name,A in make_matrices():
        if name=='reaction':continue
        n=A.shape[0];ilu=sla.spilu(A.tocsc(),drop_tol=.005,fill_factor=8,permc_spec='NATURAL',diag_pivot_thresh=0.)
        if not np.array_equal(ilu.perm_r,np.arange(n)) or not np.array_equal(ilu.perm_c,np.arange(n)):raise Reject('unexpected factor permutation')
        L,_,_=inverse(ilu.L,False,12,.25);R,_,_=inverse(ilu.U,True,24,.15)
        b0=rng.normal(size=n);b1=rng.normal(size=n)
        for precision in ('fp64','fp32','fp16'):
            start=time.perf_counter()
            with Operator(s,A,L,R,precision) as op:
                setup=time.perf_counter()-start
                probe=rng.normal(size=n);l,u=op.decode
                assert np.allclose(op.apply(probe),A@(u@(l@probe)),rtol=2e-12,atol=2e-12);checks+=1
                first=None
                for label,b in [('b0',b0),('b1',b1),('minus_b0',-b0)]:
                    x,r=solve(A,b,op)
                    if not r['accepted']:raise Reject(f'uncertified {name} {precision} {label}: {r}')
                    if label=='b0':first=x.copy()
                    if label=='minus_b0':
                        assert np.allclose(x,-first,rtol=2e-10,atol=2e-10);checks+=1
                    runs.append({'matrix':name,'precision':precision,'rhs':label,**r})
                # Explicit budget rejection; this must not be counted as a pass.
                _,r=solve(A,b1,op,restart=1,cycles=1)
                assert not r['accepted'] and r['iterations']==1;checks+=1
                if op.start is not None:
                    initial=op.static_bytes+4*n*8
                    assert op.upload_bytes==initial+op.calls*n*8 and op.download_bytes==op.calls*n*8;checks+=1
                operators.append({'matrix':name,'precision':precision,'static_payload_bytes':op.static_bytes,'setup_wall_s_diagnostic':setup,'calls':op.calls,'launches':op.launches,'upload_bytes':op.upload_bytes,'download_bytes':op.download_bytes})
            if isinstance(s,OpenCL):
                assert len(s.stack)==op.start;checks+=1
    return {'device':s.meta,'native_lis':False,'resident_krylov':False,'physical_gpu':s.meta['device_type']=='GPU','checks':checks,'runs':runs,'operators':operators}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--device',type=int);p.add_argument('--allow-cpu',action='store_true');p.add_argument('--out',type=Path);a=p.parse_args()
    if a.allow_cpu and a.device is None:p.error('--allow-cpu requires --device')
    with (Emulated() if a.device is None else OpenCL(a.device,a.allow_cpu)) as s:r=qualify(s)
    data=json.dumps(r,indent=2,allow_nan=False);print(data)
    if a.out:a.out.write_text(data+'\n')
