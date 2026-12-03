"""Independent vectorized closure of both physical seams from the unpermuted links."""
from pathlib import Path
import numpy as np
from scipy.special import i1
BETA=2.299188
def inv(x):
    return x*np.array([1.,-1.,-1.,-1.])
def mul(a,b):
    v=a[...,1:];w=b[...,1:]
    u=a[...,:1];t=b[...,:1]
    return np.concatenate([u*t-(v*w).sum(-1,keepdims=True),u*w+t*v+np.cross(v,w)],axis=-1)
def z(x):
    r=BETA*np.sqrt((x*x).sum(-1))
    return np.log(2*i1(r)/r)
def single(field):
    L=12
    raw=np.fromfile(field,dtype='<f8').reshape(-1,4)
    assert np.max(np.abs((raw*raw).sum(-1)-1))<1e-10
    spatial=raw[:36*L**3].reshape(2,6,L,L,L,3,4)
    time=raw[36*L**3:].reshape(16,L,L,L,4)
    odd=np.indices((L,L,L)).sum(0)%2==1
    total=np.zeros(3)
    for t,g in [(2,4),(5,12)]:
        for c in (0,1):
            T=time[g+c]
            H=[]
            for r in (c,1-c):
                h=np.zeros_like(T)
                whole=0.
                for k in range(3):
                    axis=2-k
                    a=spatial[c,t,...,k,:]
                    b=spatial[r,(t+1)%6,...,k,:]
                    neighbor=np.roll(T,-1,axis)
                    p=mul(mul(a,neighbor),inv(b))
                    m=np.roll(mul(mul(inv(a),T),b),1,axis)
                    h+=p+m
                    whole+=(mul(T,b)*mul(a,neighbor)).sum()
                assert abs((T[odd]*h[odd]).sum()-whole)<5e-10
                H.append(h[odd])
            a,b=H
            la,lb=z(a),z(b)
            total+=np.array([BETA*((b-a)*T[odd]).sum(),(lb-la).sum(),
                             ((la+lb)/2-z((a+b)/2)).sum()])
    return total
def verify(d):
    rows=np.loadtxt(Path(__file__).with_name('paths.csv'),skiprows=1,delimiter=',')
    actual=np.stack([single(d/f'f{i}') for i in range(24)])
    expected=rows[rows[:,2]==1,4:7].reshape(24,4,3)
    error=np.max(np.abs(actual[:,None,:]-expected),axis=(0,1))
    assert max(error)<5e-9
    print('Independent seam errors',error,flush=True)
if __name__=='__main__':
    import sys
    verify(Path(sys.argv[1]))
