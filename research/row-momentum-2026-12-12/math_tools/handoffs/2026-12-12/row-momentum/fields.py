#!/usr/bin/env python3
"""Row-momentum convention checks on 16 ordinary SU(2) configurations."""
import argparse
from hashlib import sha256
from pathlib import Path
import urllib.request
import numpy as np

EXPECTED = "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
URL = ("https://raw.githubusercontent.com/saigyujikingyo-png/"
       "yang-mills-math-tools/2b672016df9d3f885dc0aa5091b8de0029455426/"
       "research/two-cut-gap-2026-12-12/scalar/mixed_paired_cover_probe_data/")
AXIS = (0,3,2,1)
CONJ = np.array([1.,-1.,-1.,-1.])
SHAPE = (6,12,12,12)



def qmul(x,y):
    a,b,c,d = np.moveaxis(x,-1,0)
    w,i,j,k = np.moveaxis(y,-1,0)
    return np.stack([a*w-b*i-c*j-d*k, b*w+a*i+c*k-d*j,
                     c*w+a*j+d*i-b*k, d*w+a*k+b*j-c*i], axis=-1)


def step(x,mu,r=1):
    return np.roll(x,-r,axis=AXIS[mu])



def measure(U):
    x=np.moveaxis(U,-2,0)
    p=qmul(qmul(x[1],step(x[3],1)),step(x[1],3)*CONJ)
    p=(p*x[3]).sum(axis=-1)
    assert np.abs(p).max()<=1+1e-12
    v=(p-step(p,3))/2
    all_rows=[]
    maxerr=0.
    for w in (v,v*step(v,3,4)):
        f=np.fft.fft(w,axis=1)/12
        for s in (0,1,2,3,4,5,6):
            row=step(w,2,s)
            val=(f.conj()*step(f,2,s)).real.mean(axis=(0,2,3))
            same=(w*row).mean()
            maxerr=max(maxerr,abs(val.sum()-same))
            if s==0: assert val.min()>=-1e-15
            for k in range(1,6):
                assert abs(val[k]-val[12-k])<1e-13
            for b in (1,2,3,4,6):
                D1=.25*((w-step(w,3,b))*(row-step(row,3,b))).mean()
                D2=.0625*((2*w-step(w,3,b)-step(w,3,-b))
                          *(2*row-step(row,3,b)-step(row,3,-b))).mean()
                mul=np.sin(np.arange(12)*np.pi*b/12)**2
                maxerr=max(maxerr,abs(D1-val@mul),abs(D2-val@(mul*mul)))
            for j in (-2,-1,0,1,2):
                # diagonal translation followed by a cancelling y move
                diag=step(step(row,2,j),3,j)
                assert np.array_equal(step(diag,2,-j),step(row,3,j))
            all_rows.append(val[:7])
    assert maxerr<1e-13
    return np.array(all_rows).reshape(2,7,7)


def report(getter):
    rows=[]
    seen=sha256()
    for c in range(8):
        for draw in (16,48):
            buf=getter("chain%d_draw%d.f32"%(c,draw))
            seen.update(buf)
            u=np.frombuffer(buf,"<f4").astype(float).reshape(*SHAPE,4,4)
            norm=np.linalg.norm(u,axis=-1,keepdims=True)
            assert abs(norm-1).max()<2e-6
            rows.append(measure(u/norm))
    assert seen.hexdigest()==EXPECTED
    print("aggregate SHA256",seen.hexdigest())
    print("ordinary SU2 beta=2.299188 12^3 x 6; bare z differences")
    print("2240 centred multipliers; Fourier errors below 1e-13")
    mean=np.array(rows).reshape(8,2,2,7,7).mean(axis=1)
    # For the one-point difference the zero mode is identically zero.
    assert np.max(abs(mean[:,0,:,0]))<1e-24
    print("unfolded means and one chain-unit SE, each times 1e6")
    for a,group in enumerate(("single","pair")):
        print(group,"frequency     y=0              y=1              y=6")
        for k in range(1-a,7):
            seq=[]
            for s in (0,1,6):
                col=1e6*mean[:,a,s,k]
                seq.append("%.6f(%.6f)"%(col.mean(),col.std(ddof=1)/np.sqrt(8)))
            print(k,*seq)
    print("Non-positive empirical entries are retained. No spectral sign or scaling inference.")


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
