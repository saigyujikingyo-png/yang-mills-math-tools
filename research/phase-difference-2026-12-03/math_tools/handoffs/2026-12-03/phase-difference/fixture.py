"""Independent quaternion matrix products and space-time shift convention."""
import numpy as np
import lines, produce
from pathlib import Path
from tempfile import TemporaryDirectory
def field(q):
    # Frames, t, z, y, x, direction, quaternion.
    v=q[...,1:,:]
    a=v[...,0]+1j*v[...,1]
    b=v[...,2]+1j*v[...,3]
    u=np.stack([a,b,-b.conj(),a.conj()],axis=-1).reshape(a.shape+(2,2))
    def face(i,j):
        x=u[...,i,:,:]@np.roll(u[...,j,:,:],-1,axis=4-i)
        y=u[...,j,:,:]@np.roll(u[...,i,:,:],-1,axis=4-j)
        return np.sum((x*y.conj()).real,axis=(-1,-2))*.5
    f=np.stack((face(1,2),face(2,0),face(0,1)),axis=-1)
    return (np.roll(f,1,axis=-1)-np.roll(f,-1,axis=-1))/2
def observe(data,off):
    # On each arm, reflect one copy in time to make the two orientations agree.
    u=np.roll(data,-off,axis=0)
    l=u[0:6]
    r=u[(-np.arange(6))%10]
    def cross(n):
        i=n//2;j=n-i
        return [(a[x],b[y]) for a,b in [(l,r),(r,l)] for x,y in [(i,j),(5-i,5-j)]]
    def shift(x,s):
        return np.stack([np.roll(x[...,k],s,axis=2-k) for k in range(3)],axis=-1)
    def second(x):
        return (shift(x,-1)-2*x+shift(x,1))/np.sqrt(6.)
    lag=[];lap=[]
    for n in range(1,6):
        pairs=cross(n)
        lag.append([np.mean([a*shift(b,h) for a,b in pairs for h in (s,-s)]) for s in range(6)])
        lap.append(np.mean([second(a)*second(b) for a,b in pairs]))
    lag=np.asarray(lag)
    assert np.max(abs(lap-(lag[:,0]-4*lag[:,1]/3+lag[:,2]/3)))<2.e-14
    return np.r_[lag[:,0],lap],lag.ravel()
def test():
    total=0;maxerr=0.
    with TemporaryDirectory() as tmp:
        for gen in (produce,lines):
            exe=Path(tmp)/'test'
            gen.build(exe)
            for i in range(5):
                raw=np.frombuffer(produce.run(exe,i,True),dtype='=f8')
                a=raw[:4*10000*16].reshape(4,10,10,10,10,4,4)
                assert np.max(abs((a*a).sum(-1)-1))<2e-13
                for t in range(10):
                    for d in range(4):
                        frozen=d>0 and t%5==i
                        v=a[:,t,:,:,:,d,:]
                        changed=np.linalg.norm(np.diff(v,axis=0),axis=-1)
                        assert np.all(changed==0) if frozen else np.all(changed>0)
                m=field(a)
                base,_=observe(m[0],i)
                avg,lag=observe(m[1:].mean(axis=0),i)
                expected=np.r_[base,avg] if gen is produce else np.r_[base[:5],lag]
                err=np.max(abs(raw[a.size:]-expected))
                maxerr=max(err,maxerr);total+=len(expected)
                assert err<2.e-14
    print('matrix fixture',total,'entries, max error',maxerr)
if __name__=='__main__':test()
