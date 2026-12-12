#!/usr/bin/env python3
"""Mixed single-link conditional law and adjacent centre bit on 16 ordinary SU(2) configurations."""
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




from scipy.special import expit

def logz(h):
    s=np.linalg.norm(h,axis=-1)
    return np.log(2*ive(1,s)/s)+s

def staples(x,i):
    return [fn(x,i,j) for j in range(4) if i!=j for fn in (forward,backward)]

def read(U):
    u=np.moveaxis(U,-2,0)
    i=1
    # e=(z0,x) and b=(z0,t). Their shared square is counted once.
    v=forward(u,i,0)
    wb=forward(u,0,i)
    raw=dot(v,u[i])
    assert np.max(abs(raw-dot(wb,u[0])))<2e-14
    other=BETA*(sum(staples(u,i))-v)
    E=BETA*dot(u[0],sum(staples(u,0))-wb)
    # Given the link b up to centre, the sign + is the saved representative.
    # Test both representatives, averaging before summarising the field.
    a=dot(v,other)
    perp=np.linalg.norm(other-a[...,None]*v,axis=-1)
    lp,lm=logz(other+BETA*v),logz(other-BETA*v)
    pp=expit(2*E+lp-lm)
    sel=(slice(None),[0,3,6,9],[1,4,7,10],[1,5,8,11])
    return np.stack([f[sel].reshape(-1) for f in (a,perp,lp,lm,pp)],axis=1)

def costs(data,n=96,grams=False):
    ang=np.arange(1,n+1)*np.pi/(n+1)
    t=np.cos(ang)[None,:]
    weight=2*np.sin(ang)**2/(n+1)
    a,r,lp,lm,pp=data.T[:,:,None]
    c=r*np.sin(ang)
    tilt=np.sinh(c)/c
    p=weight*tilt*np.exp((a+BETA)*t-lp)
    q=weight*tilt*np.exp((a-BETA)*t-lm)
    assert max(abs(p.sum(1)-1).max(),abs(q.sum(1)-1).max())<8e-14
    # The actual bit has posterior expit(2 E + 2 beta theta), consistent with
    # the Z(h+) / Z(h-) factor in its probability before revealing x.
    mix=pp*p+(1-pp)*q
    exact=(pp*p*np.log(p/mix)+(1-pp)*q*np.log(q/mix)).sum(1)
    if not grams:
        return exact
    degs=(1,2,4,8)
    cc=np.cos(ang[:,None]*np.arange(degs[-1]+1))
    h=0.36
    z=h*np.arange(-75,76)
    u=expit(z)
    ret=[]
    for P in (p,q):
        av=(P-mix)@cc
        gp=(P@np.einsum("ij,ik->ijk",cc,cc).reshape(n,-1)).reshape(len(data),len(cc[0]),-1)
        gq=(mix@np.einsum("ij,ik->ijk",cc,cc).reshape(n,-1)).reshape(gp.shape)
        out=[]
        for D in degs:
            size=D+1
            xs=[]
            for j in range(0,len(data),48):
                b=av[j:j+48,:size]
                left=gp[j:j+48,:size,:size]
                right=gq[j:j+48,:size,:size]
                m=right[:,None,:,:]+u[None,:,None,None]*(left-right)[:,None,:,:]
                dotproduct=(b[:,None,:]*np.linalg.solve(m,np.broadcast_to(b[:,None,:,None],m.shape[:-1]+(1,)))[...,0]).sum(-1)
                xs.append(h*(dotproduct@(u*(1-u)**2)))
            out.append(np.concatenate(xs))
        ret.append(np.stack(out,axis=1))
    est=pp*ret[0]+(1-pp)*ret[1]
    assert np.min(np.diff(est,axis=1))>-2e-12 and np.max(est-exact[:,None])<2e-11
    return np.column_stack([exact,est])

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
            rows.append(read(u/norm))
    assert seen.hexdigest()==EXPECTED
    data=np.vstack(rows)
    print("aggregate SHA256",seen.hexdigest())
    print("ordinary SU2 12^3 x 6, beta=2.299188; saved 8 chains x 2 fields, points",len(data))
    print("Shared x-time face equality checked at every site, total",int(16*np.prod(SHAPE)))
    vals=costs(data,96,True)
    other=costs(data,192)
    assert abs(other-vals[:,0]).max()<2e-14
    flipped=data[:,[0,1,3,2,4]].copy()
    flipped[:,0]*=-1
    flipped[:,4]=1-flipped[:,4]
    assert abs(costs(flipped)-vals[:,0]).max()<2e-14
    per=vals.reshape(8,2,-1,5).mean((1,2))
    print("conditional information in nats, mean and one SE by original chain")
    for row,z in zip(["96/192 reference","degree 1","degree 2","degree 4","degree 8"],per.T):
        print(row,"%.12g %.12g, aggregate fraction %.8f"%(z.mean(),z.std(ddof=1)/np.sqrt(8),z.mean()/per[:,0].mean()))
    print("The additional data are a single temporal centre bit given the full remaining field.")
    print("Neither the three-ring cost nor a bound on a pressure exponent is observed here.")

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
