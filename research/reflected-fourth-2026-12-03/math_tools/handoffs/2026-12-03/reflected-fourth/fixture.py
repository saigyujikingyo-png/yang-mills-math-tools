"""Independent ledger check from exported time series and conditional samples."""
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import numpy as np
import orbit,cyclic
from controls import weights
from measure import D,CFG


def check0(L):
    with TemporaryDirectory() as p:
        exe=orbit.build(Path(p),L)
        lines=subprocess.check_output([exe,"-1","1","0","1",str(CFG["outer_seed"]),str(D["inner_seed"])]).splitlines()
    a=np.loadtxt(BytesIO(b"\n".join(lines[:-1])),delimiter=",")
    values=np.fromstring(lines[-1].decode(),sep=",")[2:]
    orig=a[198:].reshape(288,3,3)*L**1.5
    raw=a[:198].reshape(6,3,11,3)
    M,R,F=orig.transpose(2,0,1)
    U=R.mean(axis=1,keepdims=True)
    J=(M+R)/64
    def time(x,n):return np.roll(x,-n,axis=0)
    y=time(F,8)-time(J,4)
    l=-time(F,-10)-time(J,-4)
    loc=5+48*np.arange(6)
    assert np.max(abs(raw[:,:,0]-np.stack([y,l,time(l,-8)],axis=1)[loc]))<1e-11
    rows=[*(l.T@y/288).ravel()]
    for n in range(5):rows.append((U*time(U,n)).mean()/4096)
    for g in (M,R,R-U,np.broadcast_to(U,R.shape),M+R):
        h=time(g,8)
        rows.extend([(g*g).mean(),(g*h).mean(),(g**4).mean(),((g*h)**2).mean(),
            (.5*g*(l+y-time(l,-8)-time(y,8))).mean()])
    mean=raw.mean(2)
    for i in [1,2]:
        rows.extend([(mean[:,0]*mean[:,i]).mean(),(mean[:,0].mean(1)*mean[:,i].mean(1)).mean()])
    extra=[]
    for mode in range(6):
        p=np.array(weights(mode))
        A,B=(raw[:,:,p[:,i]] for i in range(2))
        a=A.mean(-1,keepdims=True)
        b=B.mean(-1,keepdims=True)
        total=(A*B).mean(2)
        u=np.broadcast_to((a*b).mean(2),total.shape)
        c=((A-a)*(B-b)).mean(2)
        m=total-u-c
        rows.append(total.mean())
        for r in [1,2]:
            def dot(x,y):return (x[:,0]*y[:,r]).mean()
            rows.extend([dot(u,u),dot(m,m),dot(c,c),dot(u,m)+dot(m,u),
                         dot(u,c)+dot(c,u),dot(m,c)+dot(c,m),dot(total,total)])
            extra.extend((total[:,0].T@total[:,r]/6).ravel())
    err=np.max(abs(values[16:]-np.r_[rows,extra]))
    assert err<1e-10
    return float(err)


def run():
    with TemporaryDirectory() as t:cyclic.fixture(cyclic.build(Path(t)))
    for side in (4,6):print("fixture",side,"241 columns maximum",check0(side),flush=True)


if __name__=="__main__":run()
