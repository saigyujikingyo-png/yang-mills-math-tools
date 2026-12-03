"""Independent complex matrices and direct rotated-stencil products."""
from pathlib import Path
import tempfile,importlib.util
import numpy as np
import generate,measure
spec=importlib.util.spec_from_file_location('base_matrix',generate.prior/'fixture.py')
base=importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
def tape(f,o):
    out=[]
    for i in range(5):
        tmp=[]
        for b in (o,o+4):
            for sign in (-1,1):
                l=f[(b-sign*(i//2))%8]
                r=f[(b+sign*((i+1)//2))%8]
                for k in range(3):
                    v=l[...,k,:];w=r[...,k,:]
                    tmp.append([np.mean(v*(np.roll(w,-j,axis=2-k)+np.roll(w,j,axis=2-k)))/2
                             for j in range(4)])
        out.append(np.mean(tmp,axis=0))
    return np.array(out)
def direct(f):
    parts=[]
    # Sum over the entire circle here to verify time-stationary identities.
    for k in range(3):
        u=f[...,k,:]
        def X(t,x=0):
            return np.roll(u,(-t,-x),axis=(0,3-k))
        def g(t):return (X(t,1)-X(t,2))/np.sqrt(2)
        def F(t,s):return X(t,s)-2*X(2*t)
        def h(t):return (F(t,1)-X(t,2)+2*X(2*t,3))/np.sqrt(2)
        D=F(1,0)*F(-1,0)
        C=(F(1,1)*F(-1,1)+F(1,-1)*F(-1,-1))/2-D
        A=h(1)*h(-1)
        L0=g(0)*(h(1)+h(-1))/2
        L1=(g(-1)*h(1)+g(1)*h(-1))/2
        K=g(0)**2;N=g(0)*(g(-1)+g(1))/2
        B=.054*L0-.027**2*K
        parts.append([v.mean() for v in (D,C,A,L0,L1,K,N,B)])
    return np.mean(parts,axis=0)
def main():
    raw_err=0.;direct_err=0.;entries=0;checks=0
    with tempfile.TemporaryDirectory() as tmp:
        for n in (8,12):
            exe=Path(tmp)/('box%d'%n);generate.build(exe,n)
            for i in range(4):
                v=generate.one(exe,i,2)
                q=v[:-40].reshape(4,8,n,n,n,4,4)
                assert np.max(abs((q*q).sum(-1)-1))<2e-13
                cut=np.arange(8)%4==i%4
                changes=np.any(q[1:]!=q[:-1],axis=-1)
                expected=np.ones_like(changes);expected[:,cut,...,1:]=False
                assert np.array_equal(expected,changes)
                f=base.sources(q)
                m=f[0].copy();m[~cut]=f[1:,~cut].mean(0)
                check=np.stack([tape(f[0],i),tape(m,i)])
                raw_err=max(raw_err,float(np.max(abs(v[-40:]-check.ravel()))))
                entries+=40
                for y in [f[0],m]:
                    a=np.mean([tape(y,j) for j in range(4)],axis=0)
                    v0=a[:,0]-a[:,1]
                    R=measure.read(a[None])[0]
                    predicted=np.r_[R[[0,8,9,5]],R[15]+.029*R[5],v0[:2],R[10]]
                    direct_err=max(direct_err,float(np.max(abs(predicted-direct(y)))))
                    checks+=8
    assert entries==320 and checks==128 and raw_err<2.e-14 and direct_err<1.e-14
    print(dict(entries=entries,direct=checks,raw_error=raw_err,direct_error=direct_err))
if __name__=='__main__':main()
