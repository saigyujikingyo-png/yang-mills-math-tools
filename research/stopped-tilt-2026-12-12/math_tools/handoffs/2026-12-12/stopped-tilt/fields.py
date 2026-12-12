#!/usr/bin/env python3
"""Raw-cut adaptive cost checks on 16 ordinary SU(2) configurations."""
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
B=((1+4/BETA)**4-1)/4
S=(1/128,1/32,1/16,1/8,1/4,.35,.4,.5)
EYE=np.eye(4)
RIGHT=qmul(EYE[None,:,:],EYE[:,None,:]).swapaxes(-1,-2)

def right(x):
    return qmul(EYE,x[...,None,:]).swapaxes(-1,-2)


def both(P,Q):
    """Exactly sum 5^4 differentiated/ordinary edge pairs by a 4x4 recursion."""
    C=np.outer(EYE[0],EYE[0])
    for x,y in zip(P,Q):
        avg=sum(G@C@G.T for G in RIGHT)/BETA
        C=right(x)@C@right(y).swapaxes(-1,-2)+avg
    return C[...,0,0]


def loops(U):
    def fix(u): return u[:,::2,:,::2,:]
    x,z=U[1],U[3]
    return tuple(fix(v) for v in (x,step(z,1),step(x,3)*CONJ,z*CONJ))


def plaquette(K):
    a,b,c,d=K
    return qmul(qmul(qmul(a,b),c),d)[...,0]


def measure(U):
    V=np.moveaxis(U,-2,0)
    # Bring the future links to the old frame with the actual time links.
    g=V[0]
    W={r:qmul(qmul(g,step(V[r],0)),step(g,r)*CONJ) for r in (1,3)}
    P,Q=loops(V),loops(W)
    X,Y=plaquette(P),plaquette(Q)
    assert abs(step(X,0)-Y).max()<1e-12
    assert abs(both(P,P)-X**2-B).max()<1e-11
    cross=both(P,Q)
    assert abs(cross-X*Y).max()<=B+1e-11
    def word(A):
        return A[...,::2]*(1+A[...,1::2])/2
    def fee(A):
        return B*((1+A[...,1::2])**2+A[...,::2]**2+B)/4
    a,b=word(X),word(Y)
    dx,dy=fee(X),fee(Y)
    G=cross[...,::2]*(1+X[...,1::2]+Y[...,1::2]+cross[...,1::2])/4-a*b
    assert (G**2<=dx*dy+1e-9).all()
    assert a.shape==(6,6,12,3)
    out=[]
    for s in S:
        u=s/4
        h=np.log((1+u)/(1-u))
        def on(v):
            c=.5*np.log1p(2*u*u*v/(1-u)**2)
            active=(c<=2*h)
            assert np.array_equal(active,v<=4*(1+u*u)/(u*(1-u)**2))
            return active, np.where(active,c,h), np.minimum(c,2*h)
        A,r,c=on(dx)
        C,p,q=on(dy)
        ax=u*A
        by=u*C
        damp=np.exp(-r-p)
        same=0
        for sign in (-1,1):
            numerator=(1+sign*ax*b)*(1+sign*by*a)+2*ax*by*G
            aa=damp*numerator/((1+sign*ax*a)*(1+sign*by*b))
            same=max(same,abs(aa).max())
        assert same<=1+1e-12
        ab=damp*(1+by*a)*(1-ax*b)/((1-ax*a)*(1+by*b))
        log_r=np.log1p(u*a)-np.log1p(-u*a)-np.log1p(u*b)+np.log1p(-u*b)
        assert (np.log(ab)+c+q>=log_r-1e-12).all()
        assert (abs(log_r-s*(a-b)/2)<=s**3/45+1e-12).all()
        D=np.minimum(s*dx/9,16/15)+np.minimum(s*dy/9,16/15)
        assert ((c+q)/s<=D+1e-12).all()
        out.append([(~A).mean(),(A!=C).mean(),(c+q).mean()/s,D.mean(),
                    np.minimum(((c+q)/s).mean(axis=(1,2,3)),1).mean(),((a-b)/2).var()])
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
    print("ordinary SU2 beta=2.299188 12^3 x 6, 8 chains x 2 configurations")
    print("216 disjoint words per time slice. Path length k=1. 165888 mixed comparisons")
    print("lambda     off     one-off    exact/s   simple/s    cap_exact    Var V (within field)")
    summary=np.array(rows).reshape(8,2,len(S),6).mean(axis=1)
    for j,s in enumerate(S):
        entries=["%.7f(%.7f)"%(z.mean(),z.std(ddof=1)/np.sqrt(8))
                 for z in summary[:,j].T]
        print("%.3f"%s,*entries)
    print("One chain-unit standard error. Exploratory checks only, no physical limit.")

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
