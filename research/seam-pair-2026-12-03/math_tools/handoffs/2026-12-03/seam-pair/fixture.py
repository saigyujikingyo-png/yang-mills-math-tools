"""Reconstruct signed matrices by trigonometry from independent complex plaquettes."""
import numpy as np
import tempfile,sys,subprocess as sp
from pathlib import Path
import generate
# Load only the old plaquette and gauge routines, leaving the new builder in place.
old=generate.load_old('fixture')
def read(g,o,t):
    vals=[]
    for l in (o,o+4):
        for k in range(3):
            shift=lambda f,j=1:old.shifted(f,k,j)
            x=g[l,k];y=shift(x);z=shift(x,2)
            a=(x*x-2*y*y+z*z)/4;b=y*(x-z)/2
            r=np.hypot(a,b)
            assert np.max(r)<=1+1e-14
            ang=np.arcsin(np.minimum(r,1.))
            t0=sum((1.-j/128)*np.sin(j*ang)/j for j in range(1,128,2))*1.273
            for _ in range(3):t0=(3*t0-t0**3)/2
            h=np.divide(t0,r,out=np.zeros_like(a),where=r>0)
            u,v=g[(l-t)%8,k],g[(l+t)%8,k]
            def vec(f):return np.stack([f,shift(f)],axis=-1)
            def trace(d,e,move):
                Z=np.stack((d,e,e,-d),axis=-1).reshape(d.shape+(2,2))
                def prod(u,v,Z):return np.einsum('...i,...ij,...j->...',vec(u),Z,vec(v))
                if move:
                    return (prod(u,v,Z-np.roll(Z,1,axis=-3-k))).mean()/4
                return (prod(u,v,Z)-prod(shift(u),shift(v),Z)).mean()/4
            zero=0*x
            out=[(u*v).mean(),((u*shift(v)+v*shift(u))/2).mean(),((u*shift(v,2)+v*shift(u,2))/2).mean()]
            for move in [False,True]:
                for d,e in [(a*h,zero),(zero,b*h),(a,zero),(zero,b)]:out.append(trace(d,e,move))
            out.append(((abs(x)>abs(y))*(u*v-shift(u*v))).mean())
            vals.append(out)
    return np.mean(vals,axis=0)
def run():
    maxerr=0.;count=0
    with tempfile.TemporaryDirectory() as tmp:
        ex=Path(tmp)/'mat'
        generate.build(ex)
        for i in range(8):
            c=np.frombuffer(sp.check_output([ex,str(i),'1']),dtype='<f8')
            q=c[:-48].reshape(4,8,6,6,6,4,4)
            o=i%4;slots=[o,o+4]
            assert np.all(q[:,slots,...,1:,:]==q[:1,slots,...,1:,:])
            assert np.all(np.max(abs(q[1:,...,0,:]-q[:-1,...,0,:]),axis=(2,3,4,5))>1.e-5)
            x=old.matrices(q)
            g=old.field(x)
            assert np.max(abs(old.field(old.gauge(x))-g))<4e-14
            mean=g[1:].mean(axis=0);mean[slots]=g[0,slots]
            z=np.array([[read(a,o,t) for t in [1,2]] for a in [g[0],mean]]).ravel()
            maxerr=max(maxerr,np.max(abs(c[-48:]-z)));count+=z.size
    assert maxerr<8e-14
    return dict(entries=count,error=float(maxerr))
if __name__=='__main__':print(run())
