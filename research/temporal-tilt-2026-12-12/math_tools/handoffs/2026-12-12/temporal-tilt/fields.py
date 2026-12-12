#!/usr/bin/env python3
"""Descriptive finite Wilson replay of (2) on the same ordinary circle."""
import argparse
from hashlib import sha256
from itertools import product
from pathlib import Path
import urllib.request

import numpy as np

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


def roll(x,d):
    return np.roll(x,tuple(-i for i in d),axis=AXIS)


def dot(x,y):
    return np.einsum("...i,...i->...",x,y)



def report(getter):
    h=sha256()
    rows=[]
    for chain in range(8):
        for draw in (16,48):
            b=getter("chain%d_draw%d.f32"%(chain,draw))
            h.update(b)
            u=np.frombuffer(b,"<f4").astype(float).reshape(*SHAPE,4,4)
            n=np.linalg.norm(u,axis=-1,keepdims=True)
            assert np.max(abs(n-1))<2e-6
            u/=n
            y,z=u[...,2,:],u[...,3,:]
            f=dot(qmul(y,step(z,2)),qmul(z,step(y,3)))
            assert np.max(abs(f))<=1+1e-12
            g=2*np.arctanh(f/32)
            scores=[]
            for parity in (0,1):
                sign=(-1.)**(parity*np.arange(12))
                m=np.stack([(g[:,a::2,b::2,:]*sign).sum(axis=(1,2,3))
                            for a,b in product((0,1),repeat=2)])
                for k in (1,2,3):
                    d=m-np.roll(m,-k,axis=1)
                    # Synchronize both signs; average the exponential, not the action.
                    scores.append(np.cosh(d).mean())
                    assert abs(d.mean())<2e-14
            rows.append(scores)
    assert h.hexdigest()==EXPECTED
    print("aggregate SHA256",h.hexdigest())
    # Original yz faces at all x and at even y,z: one disjoint set, 432 faces.
    p=1/32
    D=((1+4/BETA)**4-1)/4
    bound=432*np.log1p(2*p*p*D/(1-p)**2)
    x=np.array(rows).reshape(8,2,6).mean(axis=1)
    for j,label in enumerate(("uniform","alternating-x")):
        for k in (1,2,3):
            a=x[:,3*j+k-1]
            # Standard error on the logarithmic scale by the delta method.
            print(label,"k",k,"empirical log average %.9f +/- %.5f"%(
                  np.log(a.mean()),a.std(ddof=1)/np.sqrt(8.)/a.mean()),
                  "analytic log bound %.7f"%(k*bound))
    print("retrospective, eight chain units, no confidence claim")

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
