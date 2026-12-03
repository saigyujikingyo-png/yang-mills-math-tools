"""Conditional moments of the actual unpropagated spatial plaquette shear."""
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import json
from orbit import mul,inv,BETA
HERE=Path(__file__).resolve().parent

def staples(x,j):
    # first axis after sample is t. Array axes are n,t,z,y,x,d,q.
    a=x[...,1,:];b=x[...,j,:]
    axis=(1,None,3,2)[j]
    c=np.roll(a,-1,axis=axis)
    d=np.roll(b,-1,axis=4)
    return mul(mul(b,c),inv(d)),np.roll(mul(mul(inv(b),a),d),1,axis=axis)

def mean_r(r):
    # (2 I_1(r)/r)' / (2 I_1(r)/r), positive series, no division by r here.
    t=r*r/4
    a=np.ones_like(t);z=a.copy();w=a.copy()/2
    for k in range(1,64):
        a*=t/(k*(k+1));z+=a;w+=a/(k+2)
    return w/(2*z)

def data():
    beta=F("2.299188")
    c=3/((4+6*beta)*(3+12*beta))
    out={"c":str(c)}
    with np.load(HERE/"strips.npz",allow_pickle=False) as f:
        for L in (4,6):
            X=f[f"links{L}"]
            p,q=staples(X,3)
            b=p[:,4]+q[:,4]
            u=X[:,4,...,1,:]
            # Either staple counts each xz plane once.
            assert np.max(abs(((p[:,4]-q[:,4])*u).sum(axis=(-1,-2,-3,-4))))<1e-11
            h=BETA*sum((sum(staples(X,j))[:,4] for j in (0,2,3)))
            r=np.linalg.norm(h,axis=-1);assert 0<r.min() and r.max()<=6*BETA+1e-11
            transverse=mean_r(r)
            longitudinal=1-3*transverse-(r*transverse)**2
            assert min(longitudinal.min(),transverse.min())>float(c)
            par=((b*h).sum(-1)/r)**2
            obj=(transverse*((b*b).sum(-1)-par)+longitudinal*par)/L**6
            z,y,x=np.indices((L,L,L))
            if L==4:mult=np.ones_like(x)
            else:mult=sum(((z%3!=s)&(y%3!=s)).astype(int) for s in range(3))
            mult_mean=F(1) if L==4 else F(4,3)
            assert mult.sum()==mult_mean*L**3
            row=(mult*obj).sum(axis=(-1,-2,-3))/2
            low=c*mult_mean/L**3
            out[str(L)]={"theorem":str(low),"floor_times_1e12":int(low*10**12),
                "rows":row.round(14).tolist(),"sample_mean":round(float(row.mean()),14),
                "chain_se":round(float(row.std(ddof=1)/4),14)}
    return out

if __name__=="__main__":print(json.dumps(data(),sort_keys=True,indent=2))
