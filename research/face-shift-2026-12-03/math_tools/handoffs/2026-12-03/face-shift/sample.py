"""Old ordinary 6^3 x 8 orbit rows. Only unnormalized comparisons."""
import hashlib,json
import numpy as np
from pathlib import Path

data=Path(__file__).with_name("pair.csv")
def events():
    assert hashlib.sha256(data.read_bytes()).hexdigest()=='dda61e778dd99199cfc45e2a3db9c7ec7976ebc33fddf673f6ab483e5f016576'
    rows=np.loadtxt(data,delimiter=',')
    assert rows.shape==(6144,20)
    result={}
    for typ,kind in enumerate(('plaquette','winding')):
        for n in (1,2):
            v=rows[(rows[:,1]==typ)&(rows[:,2]==n)].reshape(16,96,20)
            assert np.all(v[:,:,0]==np.arange(16)[:,None])
            a=v[:,:,3:].transpose(2,0,1)
            D=a[0]
            c1=(a[1]+a[15])/2
            c2=(a[2]+a[16])/2
            assert np.max(abs(2*(D-c1)-a[5]))<1.e-12
            assert np.max(abs(2*(D-c2)-a[6]))<1.e-12
            def stat(f):
                y=f.mean(axis=1)
                return dict(mean=float(y.mean()),chain_se=float(y.std(ddof=1)/4),
                            cold=float(y[::2].mean()),hot=float(y[1::2].mean()),
                            chains=y.tolist())
            stats=dict(D=stat(D),D_minus_c1=stat(D-c1),V2_D_lower=stat((D-c2)/2),
                       W0=stat(a[3]),Wn=stat((a[4]+a[14])/2),W2n=stat(a[5]),F2=stat(a[13]))
            for m,score in enumerate(('sign','polynomial')):
                left,right,direct=a[7+3*m:10+3*m]
                assert np.max(abs(left+right-direct))<1.e-12
                stats[score+'_diagonal']=stat(left/4)
                stats[score+'_cross']=stat(right/4)
                stats[score]=stat(direct/4)
            if typ==0:
                beta=2.510363;A=4/beta
                true=2/(513*beta*2881**n)
                raw=A*(a[4]+a[14])/8
                stats.update(reference=stat(raw),reference_cost=stat(D+A*A),
                             reference_linear=stat(raw-true*(D+A*A)))
            result[f'{kind}-{n}']=stats
    return result
if __name__=='__main__':print(json.dumps(events(),indent=2,sort_keys=True))
