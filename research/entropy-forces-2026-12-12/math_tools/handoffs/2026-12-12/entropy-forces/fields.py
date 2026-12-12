#!/usr/bin/env python3
"""Gauge-tree prefix log costs on 16 ordinary SU(2) configurations."""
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


def roll(x,d):
    return np.roll(x,tuple(-i for i in d),axis=AXIS)


def dot(x,y):
    return np.einsum("...i,...i->...",x,y)


def forward(x,mu,nu):
    return qmul(qmul(x[nu],step(x[mu],nu)),step(x[nu],mu)*CONJ)


def backward(x,mu,nu):
    return step(qmul(qmul(x[nu]*CONJ,x[mu]),step(x[nu],mu)),nu,-1)



def rank_map():
    # Order x,y,z. The tree consists of nonwrap x lines, then y at
    # x=0, then z at x=y=0. Gauge coordinates are kept in the prefix.
    z,y,x=np.indices(SHAPE[1:])
    tree=[x<11,(x==0)&(y<11),(x==0)&(y==0)&(z<11)]
    assert sum(mask.sum() for mask in tree)==12**3-1
    rank=np.arange(3*12**3).reshape(3,1,12,12,12)
    for i in range(3):
        rank[i,0][tree[i]]=-1
    g=[None]+list(rank)
    active=[None]+[x>=0 for x in rank]
    used={}
    count=np.zeros((3,1,12,12,12),dtype=int)
    for i in (1,2,3):
        for j in (1,2,3):
            if i==j: continue
            a=np.maximum.reduce([step(g[i],j),g[j],step(g[j],i)])
            f=g[i]>a
            bwd=np.maximum.reduce([g[i],g[j],step(g[j],i)])
            r=g[i]>step(bwd,j,-1)
            count[i-1]+=f+r.astype(int)
            used[i,j]=f,r
    assert count.sum()==3*12**3
    counts=np.bincount(count[np.asarray(active[1:])],minlength=5)
    assert counts.sum()==2*12**3+1 and counts@np.arange(5)==3*12**3
    return used,active,counts


def logz(a):
    b=np.maximum(a,1e-12)
    return np.where(a>1e-6, np.log(2*ive(1,b)/b)+b, a*a/8)


def diag(u,used,active):
    x=np.moveaxis(u,-2,0)
    rows=[]
    for i in (1,2,3):
        staple=np.zeros_like(x[i])
        old=np.zeros_like(x[i])
        for j in range(4):
            if i==j: continue
            f,b=forward(x,i,j),backward(x,i,j)
            staple+=f+b
            if j:
                p,q=used[i,j]
                old+=p[...,None]*f+q[...,None]*b
        H=BETA*staple
        h=np.linalg.norm(H,axis=-1)
        A=ive(2,h)/ive(1,h)
        mean=H*(A/h)[...,None]
        raw=dot(H,x[i])
        cost=h*A-logz(h)
        cols=[cost]+[cost-lam*BETA*dot(mean,old)+logz(lam*BETA*np.linalg.norm(old,axis=-1))
                     for lam in (0.5,1,1.5,2)]
        cols += [h*h-raw*raw,3*raw,3*h*A, np.linalg.norm(old,axis=-1)]
        a=np.stack(cols,axis=-1)
        assert a[...,:5].min()>-1e-9
        mask=np.broadcast_to(active[i],h.shape)
        rows.append(a[mask])
    return np.vstack(rows).mean(axis=0)


def report(getter):
    seen=sha256()
    used,active,counts=rank_map()
    rows=[]
    for c in range(8):
        for draw in (16,48):
            buf=getter("chain%d_draw%d.f32"%(c,draw))
            seen.update(buf)
            u=np.frombuffer(buf,"<f4").astype(float).reshape(*SHAPE,4,4)
            norm=np.linalg.norm(u,axis=-1,keepdims=True)
            assert abs(norm-1).max()<2e-6
            u/=norm
            rows.append(diag(u,used,active))
    assert seen.hexdigest()==EXPECTED
    print("aggregate SHA256",seen.hexdigest())
    print("active links",counts.sum(),"newly closed spatial plaquettes 0..4",*counts)
    a=np.asarray(rows).reshape(8,2,-1).mean(axis=1)
    print("per-link costs, chain-average and one chain-unit SE")
    names=["Haar","prefix-0.5","prefix-1","prefix-1.5","prefix-2",
           "force2","minus-Laplacian","conditional-force2","prefix-staple-norm"]
    for i,k in enumerate(names):
        print(k,"%.8f +/- %.8f"%(a[:,i].mean(),a[:,i].std(ddof=1)/np.sqrt(8)))
    print("total cost proxy at fixed prefix-1 %.4f"%(a[:,2].mean()*counts.sum()))
    cap=6*BETA
    print("Haar deterministic cap per edge %.9f"%(cap*ive(2,cap)/ive(1,cap)-logz(np.array(cap))))
    print("No conditioned two-arm samples. Retrospective raw costs only.")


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
