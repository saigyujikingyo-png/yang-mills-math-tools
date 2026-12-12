#!/usr/bin/env python3
"""Triangular electric-current checks on 16 ordinary SU(2) configurations."""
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





BETA=2.299188
THETA=(.125,.25,.5,.75,.875)
RAD=3.


def loops(U):
    x,z=U[1],U[3]
    def take(x): return x[:,::2,:,::2]
    return tuple(take(v) for v in (x,step(z,1),step(x,3)*CONJ,z*CONJ))


def tr(a,b,c,d):
    return qmul(qmul(qmul(a,b),c),d)[...,0]


def smooth(mu):
    # E h(G), h(g)=g/R*exp((1-|g|^2/R^2)/2), G~N(mu,I4).
    r=RAD
    return mu*(np.exp(.5-(mu*mu).sum(-1,keepdims=True)/(2*(1+r*r)))*
               r**5/(1+r*r)**3)


def row(A,B,theta):
    H=[smooth(np.sqrt(BETA*theta)*(a+b)) for a,b in zip(A,B)]
    D=[np.sqrt(BETA*(1-theta))*(a-b) for a,b in zip(A,B)]
    assert max((z*z).sum(-1).max() for z in H)<1.
    v=[]
    for j in range(4):
        V=H.copy(); V[j]=D[j]
        v.append(tr(*V))
    return sum(v)/2


def measure(U):
    V=np.moveaxis(U,-2,0)
    g=V[0]
    W={r:qmul(qmul(g,step(V[r],0)),step(g,r)*CONJ) for r in (1,3)}
    P,Q=loops(V),loops(W)
    p,q=tr(*P),tr(*Q)
    assert p.shape==(6,6,12,6)
    assert abs(step(p,0)-q).max()<1e-12
    # Common frame gauge check with deterministic, site-dependent Haar coordinates.
    h=V[2]
    rot=[]
    for Z in (V,W):
        rot.append(loops({r:qmul(qmul(h,Z[r]),step(h,r)*CONJ) for r in (1,3)}))
    u=(p-q)/2
    out=[]
    for theta in THETA:
        v=row(P,Q,theta)
        assert abs(v+row(Q,P,theta)).max()<2e-12
        assert abs(v-row(*rot,theta)).max()<2e-12
        # Both u and v are odd under exchanging the two complete slices.
        # True reflection sends an oriented cut at j to the reverse of cut -1-j.
        # Include both orientations of the analytic cross coefficient.
        c=[np.mean(u*u),np.mean(v*v),np.mean(u*v)]
        for d in (0,1,2):
            rev=step(v,0,d+1)
            old=step(u,0,d+1)
            c.extend([-np.mean(u*old),-np.mean(v*rev),
                      -.5*np.mean(u*rev+v*old)])
        out.append(c)
    return np.array(out)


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
    print("ordinary SU2 12^3 x 6; beta=2.299188, radial parameter 3")
    print("432 disjoint xz plaquettes, 16 fields, 6 origins and 5 splittings, 207360 local checks")
    aux=np.array(rows).reshape(8,2,len(THETA),12).mean(axis=1)
    print("Mean and one chain-unit SE, all entries times 1e6")
    print("theta / raw or reflection shift / UU VV sym(UV)")
    for j,t in enumerate(THETA):
        for l,label in enumerate(('raw','d0','d1','d2')):
            block=aux[:,j,3*l:3*l+3]*1e6
            print("%.3f"%t,label,*["%.4f(%.4f)"%(z.mean(),z.std(ddof=1)/np.sqrt(8))
                               for z in block.T])
    print("Raw is the equal-cut product. Signs have been retained in all reflected entries.")
    print("No Gaussian noise sampled. These are diagnostics without a common estimation event.")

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
