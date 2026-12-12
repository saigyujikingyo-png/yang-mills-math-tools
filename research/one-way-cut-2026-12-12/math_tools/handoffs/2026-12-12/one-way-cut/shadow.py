#!/usr/bin/env python3
"""Read the frozen 16 fields. No change to any field. Analytic costs for a last colour."""
import argparse
from hashlib import sha256
from pathlib import Path
import urllib.request
import numpy as np
from scipy.special import ive

EXPECTED = "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
URL = ("https://raw.githubusercontent.com/saigyujikingyo-png/"
       "yang-mills-math-tools/2b672016df9d3f885dc0aa5091b8de0029455426/"
       "research/two-cut-gap-2026-12-12/scalar/mixed_paired_cover_probe_data/")
AXIS = (0,3,2,1)
CONJ = np.array([1.,-1.,-1.,-1.])
BETA = 2.299188
SHAPE = (6,12,12,12)

def qmul(x,y):
    a,b,c,d = np.moveaxis(x,-1,0)
    w,i,j,k = np.moveaxis(y,-1,0)
    return np.stack([a*w-b*i-c*j-d*k, b*w+a*i+c*k-d*j,
                     c*w+a*j+d*i-b*k, d*w+a*k+b*j-c*i], axis=-1)


def step(x,mu,r=1):
    return np.roll(x,-r,axis=AXIS[mu])


def dot(x,y):
    return np.einsum("...i,...i->...",x,y)


def forward(x,mu,nu):
    return qmul(qmul(x[nu],step(x[mu],nu)),step(x[nu],mu)*CONJ)



def setup(L):
    ix=np.arange(L**3).reshape(L,L,L)
    heads=np.stack([np.roll(ix,-1,axis=2-k) for k in range(3)]).ravel()
    tails=np.tile(ix.ravel(),3)
    tree=[]
    levels=[]
    for lev in range(1,3*L-2):
        ids=[]
        for z,y,x in zip(*np.where(np.indices(ix.shape).sum(0)==lev)):
            if x: v=ix[z,y,x-1]
            elif y:v=L**3+ix[z,y-1,x]
            else: v=2*L**3+ix[z-1,y,x]
            ids.append(v)
        tree+=ids
        levels.append((len(tree)-len(ids),len(tree)))
    tree=np.array(tree,dtype=int)
    rest=np.setdiff1d(np.arange(len(heads)),tree)
    assert np.array_equal(np.sort(heads[tree]),np.arange(1,L**3))
    assert len(tree)==L**3-1 and len(rest)==2*L**3+1
    return heads,tails,tree,rest,levels


def read(buf):
    u=np.frombuffer(buf,"<f4").astype(float).reshape(*SHAPE,4,4)
    norm=np.linalg.norm(u,axis=-1,keepdims=True)
    assert abs(norm-1).max()<2e-6
    return np.moveaxis(u/norm,-2,0)



def backward(x,mu,nu):
    b=step(x[nu],nu,-1)
    return qmul(qmul(b*CONJ,step(x[mu],nu,-1)),step(b,mu))


def transport(x,a,h):
    # Transport an adjacent z-link or staple field to the central z-link.
    if h==1:
        b=x[0]
    elif h==-1:
        b=step(x[0],0,-1)*CONJ
    else: raise ValueError("one step only")
    return qmul(qmul(b,step(a,0,h)),step(b,3)*CONJ)


def unit(rng,n,d):
    v=rng.normal(size=(n,d))
    return v/np.linalg.norm(v,axis=1)[:,None]


def heat(rng,s):
    # Density exp(s.u) on S^3. For r>=1 propose 1-u0 by a gamma(3/2,r).
    n=len(s)
    v=np.zeros((n,4))
    r=np.linalg.norm(s,axis=1)
    big=np.where(r>=1.)[0]
    tiny=np.where(r<1.)[0]
    while big.size:
        g=rng.gamma(1.5,size=len(big))/r[big]
        ok=(rng.random(len(big))**2<1.-g*.5)
        ids=big[ok]
        w=1-g[ok]
        a=np.column_stack((w,unit(rng,len(ids),3)*np.sqrt(1-w*w)[:,None]))
        v[ids]=qmul(s[ids]/r[ids,None],a)
        big=big[~ok]
    while tiny.size:
        y=unit(rng,len(tiny),4)
        ok=(rng.random(len(tiny))<np.exp(dot(y,s[tiny])-r[tiny]))
        v[tiny[ok]]=y[ok]
        tiny=tiny[~ok]
    assert abs(dot(v,v)-1).max()<1e-12
    return v


def loga(s):
    r=np.linalg.norm(s,axis=1)
    out=np.zeros(len(r))
    ok=(r>1e-9)
    out[ok]=np.log(2*ive(1,r[ok])/r[ok])+r[ok]
    return out


def rows(w):
    sp=sum(forward(w,3,i)+backward(w,3,i) for i in (1,2))
    plus=forward(w,3,0)
    minus=backward(w,3,0)
    assert np.max(abs(plus-transport(w,w[3],1)))<1e-13
    assert np.max(abs(minus-transport(w,w[3],-1)))<1e-13
    for h in (-1,1):
        assert np.max(abs(transport(w,transport(w,w[3],-h),h)-w[3]))<1e-13
    # No other selected edge is in the four spatial staples.
    z,y,x=np.indices((12,12,12))
    which=(x+y)%2==1
    assert which.sum()==864
    keep=setup(12)[3]
    assert np.all(np.isin(2*12**3+np.where(which.ravel())[0],keep))
    cut=lambda f:f[[1,4]][:,which].reshape(-1,4)
    # Five staples at each neighbour with its central plaquette removed.
    return [BETA*cut(f) for f in (sp,transport(w,sp+minus,-1),transport(w,sp+plus,1))]+[cut(minus),cut(plus)]


def report(getter):
    rng=np.random.default_rng(611291)
    seen=sha256()
    costs=[]
    for c in range(8):
        for draw in (16,48):
            buf=getter("chain%d_draw%d.f32"%(c,draw))
            seen.update(buf)
            w=read(buf)
            d,lo,hi,a,b=rows(w)
            s=d+BETA*(a+b)
            assert np.linalg.norm(s,axis=1).max()<=6*BETA+1e-9
            price=[]
            for j in range(5):
                if j>0:
                    # Draw a NEW central link. The old centre is integrated in the score.
                    z=heat(rng,d+BETA*(a+b))
                    a=heat(rng,lo+BETA*z)
                    b=heat(rng,hi+BETA*z)
                if j not in (0,1,4):continue
                t=d+BETA*(a+b)
                for gamma in (0.,1.,1.25):
                    val=np.expm1(loga(s+t-gamma*d)+loga(gamma*d)-loga(s)-loga(t))
                    assert np.isfinite(val).all()
                    if j==0:assert val.min()>-1e-12
                    price.append(val)
            costs.append(price)
    assert seen.hexdigest()==EXPECTED
    costs=np.array(costs)
    assert costs.shape==(16,9,1728)
    print("raw aggregate SHA256",seen.hexdigest())
    print("12^3 x 6, beta 2.299188, 8 old chains x 2 draws x 2 cuts x 864 last-colour chords")
    print("No new chain. All conditioning uses the same pair and order.")
    tab=costs.mean(axis=2).reshape(8,2,9).mean(1)
    for k,(depth,gamma) in enumerate((j,g) for j in (0,1,4) for g in (0.,1.,1.25)):
        vals=tab[:,k]
        print("depth %d spatial %.2f  mean %.7f chain-SE %.7f  negative fraction %.6f"%(
            depth,gamma,vals.mean(),vals.std(ddof=1)/np.sqrt(8),(costs[:,k]<0).mean()))
    print("Diagnostics only, not mutual information or an upper confidence bound.")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument("--fields",type=Path,help="folder with chain{0..7}_draw{16,48}.f32")
    group.add_argument("--published",action="store_true",help="read 16 fixed public inputs in RAM")
    opt=p.parse_args()
    if opt.fields:
        getter=lambda fn:(opt.fields/fn).read_bytes()
    else:
        def getter(fn):
            with urllib.request.urlopen(URL+fn,timeout=35) as f:
                return f.read()
    report(getter)
