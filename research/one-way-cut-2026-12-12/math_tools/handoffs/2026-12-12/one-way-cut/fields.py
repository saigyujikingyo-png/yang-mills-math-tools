#!/usr/bin/env python3
"""Diagnostics for Poisson labels and SU(2) spherical tree labels on existing Wilson rows."""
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


def sphere(J):
    q=J+1
    m=(J+2)//2
    t,a=np.polynomial.legendre.leggauss(m)
    t=(1+t)/2
    rr,r,s,shift=np.indices((m,q,q,2)).reshape(4,-1)
    v=2*np.pi*(r+.5*shift)/q
    w=2*np.pi*(s+.5*shift)/q
    grid=np.stack((np.sqrt(t[rr])*np.cos(v),np.sqrt(t[rr])*np.sin(v),
                   np.sqrt(1-t[rr])*np.cos(w),np.sqrt(1-t[rr])*np.sin(w)),axis=1)
    wt=a[rr]/(4*q*q)
    assert abs(wt.sum()-1)<1.e-13
    return grid,wt


def poly(J,full=False):
    n=np.arange(1,J+2)
    r=ive(n,BETA)/ive(1,BETA)
    a=n*np.sqrt(r) if not full else n*r
    # Convert U to T. U_j=2(T_j+T_{j-2}+...) except at the T_0 term.
    p=np.array([2*a[j::2].sum() for j in range(len(a))])
    p[0]/=2
    def value(x):
        return np.polynomial.chebyshev.chebval(x,p)
    return value,a@n


def unit(rng,n):
    v=rng.standard_normal((n,4))
    return v/np.linalg.norm(v,axis=1,keepdims=True)


def sample(rng,x,y,F,cap,g=None):
    # Parallel rejection in small batches. First accepted value per edge is used.
    n=len(x)
    if g is not None:
        w=g[1].cumsum()
        w[-1]=1.
    ind=np.arange(n)
    total=0
    vals=np.zeros((n,4))
    ids=np.zeros(n,dtype=int)
    while len(ind):
        batch=min(192,max(8,32768//len(ind)))
        take=len(ind)*batch
        total+=take
        if g is None:z=unit(rng,take)
        else:
            i=np.searchsorted(w,rng.random(take))
            z=g[0][i]
        z=z.reshape(len(ind),batch,4)
        lhs=F(np.einsum("ni,nbi->nb",x[ind],z))
        rhs=F(np.einsum("ni,nbi->nb",y[ind],z))
        p=lhs*rhs/(cap*cap)
        assert p.min()>0 and p.max()<=1+1e-13
        good=(rng.random(p.shape)<p)
        row=np.where(good.any(1))[0]
        col=np.argmax(good[row],axis=1)
        vals[ind[row]]=z[row,col]
        if g is not None:ids[ind[row]]=i.reshape(len(ind),batch)[row,col]
        ind=ind[~good.any(1)]
    return vals,ids,total


def read(buf):
    u=np.frombuffer(buf,"<f4").astype(float).reshape(*SHAPE,4,4)
    norm=np.linalg.norm(u,axis=-1,keepdims=True)
    assert abs(norm-1).max()<2e-6
    return np.moveaxis(u/norm,-2,0)


def forward_fields(w):
    x=np.stack([w[i] for i in (1,2,3)],axis=1)
    y=np.stack([forward(w,i,0) for i in (1,2,3)],axis=1)
    chk=np.stack([dot(w[0],forward(w,0,i)) for i in (1,2,3)],axis=1)
    assert abs(dot(x,y)-chk).max()<4e-14
    return x.reshape(6,-1,4),y.reshape(6,-1,4)


def report(getter):
    rng=np.random.default_rng(631203)
    seen=sha256()
    heads,tails,tree,rest,levels=setup(12)
    F,cap=poly(15)
    # Degree 52 is used only for floating checks on continuous tree samples.
    Fi,capi=poly(52)
    grid=sphere(15)
    assert len(grid[0])==4096
    total=nt=ni=0
    maxcount=0
    first=[]
    totals=[]
    weights=[]
    peak=0
    def rotate(h,x):
        return qmul(qmul(h[tails],x),h[heads]*CONJ)
    for c in range(8):
        for d in (16,48):
            b=getter("chain%d_draw%d.f32"%(c,d))
            seen.update(b)
            X,Y=forward_fields(read(b))
            cs=dot(X,Y)
            # 16<=j<=52 in the omitted tail, n=j+1.
            score=np.zeros_like(cs)
            a=np.zeros_like(cs)
            w=np.ones_like(cs)
            for j in range(53):
                if j>=16:score+=(j+1)*ive(j+1,BETA)*w/ive(1,BETA)
                w,a=2*cs*w-a,w
            K=np.exp(BETA*(cs-1))*BETA/(2*ive(1,BETA))
            R=np.log1p(-score[:,rest]/K[:,rest]).sum(axis=1)
            weights.extend(R)
            assert abs(R).max()<3.1e-7
            for t in range(6):
                x,y=X[t],Y[t]
                h=unit(rng,12**3)
                l,r=rotate(h,x),rotate(h,y)
                mus=BETA/2*np.stack([(1+l)*(1+r),(1-l)*(1-r)],axis=-1)
                expected=BETA*(4+cs[t])
                assert abs(mus.sum((1,2))-expected).max()<2e-13
                counts=rng.poisson(mus)
                total+=counts.size
                maxcount=max(maxcount,int(counts.max()))
                totals.append((counts.sum(),expected.sum()))
                if t not in (1,4):continue
                # These are independent tree and non-tree draws given X,U,Y.
                z,_,num=sample(rng,x[tree],y[tree],Fi,capi)
                nt+=num
                h=np.zeros_like(h)
                h[0]=unit(rng,1)[0]
                for lo,hi in levels:
                    e=tree[lo:hi]
                    h[heads[e]]=qmul(h[tails[e]],z[lo:hi])
                check=qmul(qmul(h[tails[tree]],z),h[heads[tree]]*CONJ)
                assert abs(check-np.array([1.,0,0,0])).max()<2.e-13
                l,r=rotate(h,x),rotate(h,y)
                assert abs(dot(l,r)-cs[t]).max()<2.e-13
                _,ids,num=sample(rng,l[rest],r[rest],F,cap,grid)
                ni+=num
                first.append(ids)
                # Four individual conditional normalizations in each row.
                g,v=grid
                for e in rest[[0,35,1001,-1]]:
                    p=F(np.einsum("ni,i->n",g,l[e]))*F(np.einsum("ni,i->n",g,r[e]))
                    assert p.min()>0
                    delta=abs(np.dot(v,p)-(K[t,e]-score[t,e]))
                    peak=max(peak,delta)
                    assert delta<9.e-12
    assert seen.hexdigest()==EXPECTED
    assert total==8*3*int(np.prod(SHAPE))*16
    print("raw aggregate SHA256",seen.hexdigest())
    print("SU2 12^3 x 6, beta 2.299188, 8 chains x 2 draws; no new chain")
    print("Poisson variables",total,"max count",maxcount,"rows",len(totals))
    obs,expect=np.sum(totals,axis=0)
    print("Poisson total observed %d conditional mean %.5f"%(obs,expect))
    print("all 96 rows max abs log R %.4e"%max(abs(w) for w in weights))
    ids=np.array(first,dtype="<u2")
    assert ids.shape==(32,3457)
    print("spherical row count",len(ids),"non-tree indices",ids.size,
          "labels per non-tree edge",len(grid[1]))
    print("tree / grid proposals including final batch padding",nt,ni)
    print("sample checksum",sha256(ids.tobytes()).hexdigest())
    print("128 spherical mass checks within 9e-12")
    print("Only raw sampling diagnostics. No certified empirical purity or dimension limit.")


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
