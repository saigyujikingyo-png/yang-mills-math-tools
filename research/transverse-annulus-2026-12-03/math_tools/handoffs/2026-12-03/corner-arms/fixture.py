"""Independent Python check of the C++ transversely telescoped curl."""
from pathlib import Path
import sys,subprocess as sp,json
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'shear-corners'))
from corners import expand
sys.path.insert(0,str(base.parent/'odd-curl'))
from frames import obs
def direct(x):
    allterms=[]
    for i in range(3):
        # Transpose coordinates and links in the same order.
        a=[(i+j)%3+1 for j in range(3)]
        axes=[0]+[4-j for j in a[::-1]]+[4,5]
        u=x.transpose(axes)[...,[0]+a,:]
        y=obs(u).transpose(np.argsort(axes[:4]))
        allterms.append(y)
    y=np.stack(allterms,axis=1)
    assert np.max(abs(y.sum(1)))<3e-14
    for i in range(3):
        assert np.max(abs(y[:,i].sum(axis=tuple(j for j in (1,2,3) if j!=3-i))))<1e-12
    return y
def measured(y,offset):
    test=[]
    for r in (1,2):
        vt=[]
        for u in (offset,offset+4):
            a=y[(u-r)%8];b=y[(u+r)%8]
            h=(a*b).mean()
            d=g=0.
            for i in range(3):
                axes=tuple(2-(i+j)%3 for j in range(3))
                d+=sum(float(c)*np.mean(a[i]*np.roll(b[i],tuple(2*v for v in p),axis=axes)) for p,c in expand())/3
                k=np.arange(6)
                l=4*np.sin(np.pi*k/6)**2
                z=l[:,None]+l
                z[0,0]=np.inf
                A,B=[np.fft.fftn(t[i].transpose(axes),axes=(1,2),norm='ortho') for t in (a,b)]
                g+=np.mean((A.conj()*B).real/z)/3
            vt.append([h,d,g])
        test.extend(np.mean(vt,0))
    return test
def run(exe):
    worst=np.zeros(3)
    for i in range(4):
        data=sp.check_output([exe,str(i),'1','7','2','1','99180003','1'])
        v=np.frombuffer(data,dtype=np.float64)
        n=8*6**3
        raw=v[:n*32].reshape(2,8,6,6,6,4,4)
        a,b=v[n*32:-12].reshape(2,8,3,6,6,6)
        for t in (i,i+4):
            np.testing.assert_array_equal(raw[0,t,...,1:,:],raw[1,t,...,1:,:])
        result=[]
        for j,f in enumerate(raw):
            y=direct(f)
            y[[i,i+4]]=0
            err=np.max(abs(y-(b if j else a)))
            worst[j]=max(worst[j],err)
            result.extend(measured(y,i))
        worst[2]=max(worst[2],np.max(abs(v[-12:]-result)))
    assert max(worst)<3e-13,worst
    return dict(checkpoints=4,raw_error=worst[0],arm_error=worst[1],row_error=worst[2])
if __name__=='__main__':print(json.dumps(run(sys.argv[1]),indent=2))
