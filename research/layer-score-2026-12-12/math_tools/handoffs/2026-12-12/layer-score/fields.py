#!/usr/bin/env python3
"""Same-circle local conditional and polynomial scores on the unmodified s=1 Wilson measure."""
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


def backward(x,mu,nu):
    return step(qmul(qmul(x[nu]*CONJ,x[mu]),step(x[nu],mu)),nu,-1)
    

def A(z):
    x=np.asarray(z)
    return ive(2,x)/ive(1,x)


def layer(U):
    w=np.moveaxis(U,-2,0)
    # Last columns: raw score, quadratic score, conditional electric,
    # both conditional. Two orientations for the selected normal bond.
    out=np.zeros((2,6,4))
    beta=BETA
    amin=float(A(beta))
    mag=np.zeros(6)
    echeck=np.zeros((2,6))
    for i in (1,2,3):
        x=w[i]
        sq=[(forward(w,i,j),backward(w,i,j)) for j in (1,2,3) if i!=j]
        chi=sum(a+b for a,b in sq)/4
        v=dot(x,chi)
        for j in range(i+1,4):
            mag+=dot(x,forward(w,i,j)).sum((1,2,3))
        left,right=backward(w,i,0),forward(w,i,0)
        assert abs(dot(x,left)-step(dot(x,right),0,-1)).max()<1e-13
        assert abs(dot(x,right)-dot(w[0],forward(w,0,i))).max()<1e-13
        for j,(q,b) in enumerate(((left,right),(right,left))):
            u=dot(x,q)
            h=beta*(b+4*chi)
            norm=np.linalg.norm(beta*q+h,axis=-1)
            assert norm.min()>1e-9
            avg=(beta*q+h)*(A(norm)/norm)[...,None]
            psi=dot(x,h)
            # This is conditional integration given all links apart from x.
            raw=beta*(amin-u)
            cond=beta*(amin-dot(avg,q))
            poly=(beta**2*(1-u)**2+3*beta*u+dot(h,h)-psi*psi-3*psi)/(2*beta)-beta*(1-amin)
            assert cond.min()>-2 and cond.max()<(9+np.sqrt(17))*beta
            mag0=beta*(v-1)
            mag1=beta*(dot(avg,chi)-1)
            arr=np.stack([raw+mag0,poly+mag0,cond+mag0,cond+mag1],axis=-1)
            out[j]+=arr.sum((1,2,3))
            echeck[j]+=u.sum((1,2,3))
    ed=3*12**3
    # Direct count of all magnetic squares once vs four separate shares.
    assert abs(out[:,:,0]-beta*(ed*(amin-1)-echeck+mag)).max()<1e-9
    # Anchor x at k and y at k+3, theta reflects about k.
    # Case 0: A=k, B=k+1.  Case 1: A=k+1, B=k+2.
    return np.stack([np.stack([np.roll(out[0],-i,axis=0),np.roll(out[1],i,axis=0)],axis=1)
        for i in (1,2)],axis=0)/ed


def cross(values):
    # values indexed by chain, draw, placement, anchor, side, score.
    f,b=values[...,0,:],values[...,1,:]
    n=len(f)
    selfprod=np.einsum("ndpti,ndptj->pij",f,b)/(n*values.shape[1]*values.shape[3])
    f,b=f.mean((1,3)),b.mean((1,3))
    total=np.einsum("pi,pj->pij",f.sum(0),b.sum(0))
    other=(total-np.einsum("npi,npj->pij",f,b))/(n*(n-1))
    c=selfprod-other
    return (c+c.transpose(0,2,1))/2


def report(getter):
    seen=sha256()
    rows=[]
    for c in range(8):
        for d in (16,48):
            buf=getter("chain%d_draw%d.f32"%(c,d))
            seen.update(buf)
            u=np.frombuffer(buf,"<f4").astype(float).reshape(*SHAPE,4,4)
            norm=np.linalg.norm(u,axis=-1,keepdims=True)
            assert abs(norm-1).max()<2e-6
            rows.append(layer(u/norm))
    assert seen.hexdigest()==EXPECTED
    print("aggregate SHA256",seen.hexdigest())
    print("unmodified s=1, beta",BETA,"SU2 12^3 x 6, eight chains, two draws per chain")
    print("scores divided by number of spatial edges",3*12**3)
    print("oriented local checks",2*3*int(np.prod(SHAPE))*len(rows))
    v=np.reshape(rows,(8,2,2,6,2,4))
    names=["raw","quadratic","electric","both"]
    z=v[:,:,0].reshape(-1,4)
    for name,w in zip(names,z.T):
        print("%10s mean %+.8f pooled rms about mean %.8f"%(name,w.mean(),w.std()))
    mat=cross(v)
    omit=np.stack([cross(np.delete(v,j,axis=0)) for j in range(8)])
    se=omit.std(0,ddof=0)*np.sqrt(7)
    print("arm covariance matrices x 1e6, symmetrised, cross-chain centering; then delete-one-chain SE")
    for j in (0,1):
        print("offset",j,"raw quadratic electric both")
        for name,m in (("cov",mat[j]),("SE",se[j])):
            for line in m*1e6:
                print(name," ".join("%+.5f"%x for x in line))
    print("Only s=1. No s,t integral or pressure exponent was estimated.")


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
