"""Ceiling with a fixed central conditional response. All pilot values are descriptive."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh

HERE=Path(__file__).resolve().parent
PILOT=HERE.parent/'gradient-probe/pilot-parity.npz'
ARMS=HERE.parent/'transported-slab-control/arm-gram.npz'


def expand(row,n):
    a=np.zeros((n,n))
    a[np.triu_indices(n)]=row
    return a+np.triu(a,1).T


def cap(y,d):
    assert 0<=y<1 and d>=1
    b=y/(2*(1-y))
    if b>=d-1:
        return (y/(2-y))**d
    return b*(1-1/d)**(d-1)/d


def check():
    total=0
    for d in (1,2,3,4,8,16,32):
        for b in (Q(1,20),Q(1,4),Q(1),Q(2),Q(12),Q(40)):
            x0=max(Q(d-1),b)
            c=(x0/(1+x0))**d
            slope=d*x0**(d-1)/(1+x0)**(d+1)
            for i in range(101):
                u=Q(i,100)
                if u<1:
                    x=u/(1-u)
                    assert u**d<=c+slope*(x-x0)
                    total+=1
            y=2*b/(1+2*b)
            assert abs(float(c+slope*(b-x0))-cap(float(y),d))<1e-13
    # Exact two-state witnesses for the single-gap extremum (d=1).
    for u in (Q(1,10),Q(1,3),Q(2,3),Q(9,10)):
        L=(1-u*u)/(1+u*u)
        G=L
        noise=2*u*u*(1-u*u)/(1+u*u)**2
        assert G-L**2==noise and cap(noise/G,1)==u*u
    return total


def real():
    assert sha256(PILOT.read_bytes()).hexdigest()=='e23e3a574f8946bddebcc3faa0b856490e643a7770814dd6aee56bd3f732e21b'
    assert sha256(ARMS.read_bytes()).hexdigest()=='45ff9b1fac28af999e181e02b404451c89e6fa3bde86a14c3511f8484cac0eb7'
    with np.load(PILOT,allow_pickle=False) as z:
        x=z['frames']
    with np.load(ARMS,allow_pickle=False) as z:
        y=z['gram']
    assert x.shape==(2,12,48,42) and y.shape==(2,12,2,666)
    boxes={}
    for i,L in enumerate(('4','6')):
        G=np.array([expand(r,3) for r in x[i,:,:,12:18].mean(axis=1)])
        H=np.array([expand(r,3) for r in x[i,:,:,24:30].mean(axis=1)])
        Y=np.array([expand(r,36)[:3,:3] for r in y[i].sum(axis=1)])
        def calc(ids):
            g=G[ids].mean(axis=0)
            assert eigvalsh(g)[0]>0
            return eigvalsh(Y[ids].mean(axis=0),g)
        vals=calc(np.arange(12))
        high=vals[-1]
        loo=[calc(np.delete(np.arange(12),j))[-1] for j in range(12)]
        se=x[i].mean(axis=1).std(axis=0,ddof=1)
        factors=se[6:12]/se[24:30]
        boxes[L]=dict(arm_over_original=vals.tolist(),max_deleted_range=[min(loo),max(loo)],
                      central_only_screen={str(d):cap(high,d) for d in (1,2,4,8,32)},
                      white_H=eigvalsh(H.mean(axis=0),G.mean(axis=0)).tolist(),
                      gradient_noise_factors=factors.tolist())
    return boxes


def report():
    return dict(contact_checks=check(),pilot_only=real(),threshold={
         str(d):(.4 if d==1 else .5/(.5+(1-1/d)**(d-1)/d)) for d in (1,2,4,8,32)})


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
