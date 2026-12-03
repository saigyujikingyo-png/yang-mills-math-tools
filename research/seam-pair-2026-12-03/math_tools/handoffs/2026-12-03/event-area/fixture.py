"""Independent complex matrices, time-slice orientation, and a one-link gauge check."""
import numpy as np
import generate,independent,sys,tempfile
from pathlib import Path

def matrices(q):
    a=q[...,0]+1j*q[...,1];b=q[...,2]+1j*q[...,3]
    return np.stack((a,b,-b.conj(),a.conj()),axis=-1).reshape(a.shape+(2,2))
def shifted(x,k,j):return np.roll(x,-j,axis=-1-k)
def field(q):
    # axes: sample, time, z, y, x, mu, row, column
    def P(a,b):
        x=q[...,a+1,:,:]
        y=q[...,b+1,:,:]
        around=x@np.roll(y,-1,axis=4-a)@np.swapaxes(np.roll(x,-1,axis=4-b).conj(),-2,-1)@np.swapaxes(y.conj(),-2,-1)
        return .5*(around[...,0,0].real+around[...,1,1].real)
    a=[P(1,2),P(2,0),P(0,1)]
    out=[]
    for k in range(3):
        y=(a[(k+2)%3]-a[(k+1)%3])*.5
        out.append((y-shifted(y,(k+1)%3,1))*.5)
    return np.stack(out,axis=2)
def gauge(q):
    rng=np.random.default_rng(995212)
    a=rng.normal(size=q.shape[:-3]+(4,))
    g=matrices(a/np.linalg.norm(a,axis=-1,keepdims=True))
    u=np.empty_like(q)
    for k in range(4):
        r=np.roll(g,-1,axis=1 if k==0 else 5-k)
        u[...,k,:,:]=g@q[...,k,:,:]@np.swapaxes(r.conj(),-2,-1)
    return u
def read(g,o,t):
    vals=[]
    for b in (o,o+4):
        for k in range(3):
            a,c=g[(b-t)%8,k],g[(b+t)%8,k]
            v=g[b,k];z=a*c;h=g[(b+4)%8,k]
            w=lambda y,j: (np.abs(y)>np.abs(shifted(y,k,j))).astype(float)
            diff=lambda y,j:np.mean(w(y,j)*(z-shifted(z,k,j)))
            row=[np.mean(z)]+[np.mean((a*shifted(c,k,j)+c*shifted(a,k,j))/2) for j in (1,2,3)]
            row.extend([diff(v,j) for j in (1,2,3)])
            row.extend(np.mean(z*(w(v,j)-shifted(w(v,j),k,-j))) for j in (1,2,3))
            row.extend([diff(h,1),diff(v+h,1)])
            vals.append(row)
    return np.mean(vals,axis=0)
def run():
    count=0;error=0
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'event'
        for compile_source in (generate.build,independent.build):
            compile_source(p)
            for i in range(4):
                o=i%4
                data=np.frombuffer(generate.get(p,i,True),dtype='<f8')
                q=data[:-48].reshape(4,8,6,6,6,4,4)
                slots=[o,o+4]
                assert np.all(q[:,slots,...,1:,:]==q[:1,slots,...,1:,:])
                assert np.all(np.max(abs(q[1:,...,0,:]-q[:-1,...,0,:]),axis=(2,3,4,5))>1.e-5)
                x=matrices(q)
                g=field(x)
                np.testing.assert_allclose(field(gauge(x)),g,rtol=0,atol=4e-14)
                # Keep exact boundary values, avoid a spurious change at ties.
                mean=g[1:].mean(axis=0);mean[slots]=g[0,slots]
                z=np.array([[read(a,o,t) for t in (1,2)] for a in (g[0],mean)]).ravel()
                error=max(error,np.max(abs(data[-48:]-z)))
                count+=len(z)
    assert error<5e-14
    print(count,'entries, max abs',error)
if __name__=='__main__':run()
