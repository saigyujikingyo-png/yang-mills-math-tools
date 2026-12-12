#!/usr/bin/env python3
"""Read-only replay of the 16 published 12^3 x 6 SU(2) configurations."""
import argparse
from hashlib import sha256
from itertools import product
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
STRENGTH = (0., 1/16, 1/4, 1/2)
OFFSETS = list(product([0,1],repeat=4))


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


def conditional(x,mu,nu):
    staple = sum((forward(x,mu,k)+backward(x,mu,k)
                  for k in range(4) if k!=mu))
    h = np.linalg.norm(staple,axis=-1)
    theta = BETA*h
    unit = staple / np.maximum(h[...,None],1e-300)
    a = np.zeros_like(h)
    c = np.full_like(h,.25)
    nz = theta>1e-6
    a[nz] = ive(2,theta[nz])/ive(1,theta[nz])
    c[nz] = a[nz]/theta[nz]
    a[~nz] = theta[~nz]/4
    out = []
    for off,fun in enumerate((forward,backward)):
        w = fun(x,mu,nu)
        u = dot(w,unit)
        m = a*u
        v = c+(1-4*c)*u*u-m*m
        assert v.min()>0
        out.append(tuple(step(z,nu,off) for z in (dot(x[mu],w),m,v)))
    return out


def direction(offset,layout):
    t,x,y,z=offset
    return 2+((t+x+((layout>>(2*y+z))&1))%2)


def geom():
    def endpoint(x,mu):
        limits = (6,12,12,12)
        return tuple((u+(mu==j))%limits[j] for j,u in enumerate(x))
    def star(edge):
        b,axis=edge
        for j in range(4):
            if axis!=j:
                yield (b,tuple(sorted([axis,j])))
                a=list(b)
                a[j]=(a[j]-1)%(6 if j==0 else 12)
                yield (tuple(a),tuple(sorted([axis,j])))
    for w in range(16):
        seen=set()
        for gx,gy,gz in product((0,6), repeat=3):
            for o in OFFSETS:
                mu=direction(o,w)
                nu=5-mu
                p=tuple(a+b for a,b in zip((0,gx,gy,gz),o))
                edge=(endpoint(p,nu) if o[nu] else p,mu)
                faces=set(star(edge))
                assert (p,(2,3)) in faces
                assert len(faces)==6 and not faces.intersection(seen)
                seen.update(faces)
        assert len(seen)==8*16*6
    return 16*8*16*6


def fields(u):
    x=[u[...,j,:] for j in range(4)]
    h={k:conditional(x,k,5-k) for k in (2,3)}
    p=h[2][0][0]
    for vals in h.values():
        for f,_,_ in vals:
            np.testing.assert_allclose(f,p,rtol=0,atol=2e-14)
    direct=p
    for axis in range(4):
        direct=(direct-step(direct,axis))/2
    base=sum((-1)**sum(o)*roll(p,o)/16 for o in OFFSETS)
    np.testing.assert_allclose(direct,base,rtol=0,atol=2e-14)
    table={}
    for o in OFFSETS:
        for k in [2,3]:
            f,m,v=h[k][o[5-k]]
            table[o,k]=((-1)**sum(o)*roll(m,o)/16,roll(v,o)/256)
    ms=[]; vs=[]
    for w in range(16):
        rows=[table[o,direction(o,w)] for o in OFFSETS]
        ms.append(sum(t[0] for t in rows))
        vs.append(sum(t[1] for t in rows))
    return tuple(z.reshape(1,-1) if z.ndim==4 else z.reshape(16,-1)
                 for z in (base,np.stack(ms),np.stack(vs)))


def audit(u,fs):
    # A second independent implementation: matrices in the defining representation.
    def mat(q):
        a,b,c,d=np.moveaxis(q,-1,0)
        return np.stack((np.stack((a+1j*b,c+1j*d),-1),
                         np.stack((-c+1j*d,a-1j*b),-1)),-2)
    tr=lambda z:(z[...,0,0]+z[...,1,1]).real/2
    adj=lambda z:z.swapaxes(-2,-1).conj()
    U=mat(u)
    for mu in (2,3):
        a=U[...,mu,:,:]
        force=sum(U[...,k,:,:] @ step(a,k) @ adj(step(U[...,k,:,:],mu))
                  +step(adj(U[...,k,:,:]) @ a @ step(U[...,k,:,:],mu),k,-1)
                  for k in range(4) if k!=mu)
        x=[u[...,j,:] for j in range(4)]
        pred=mat(sum(forward(x,mu,k)+backward(x,mu,k)
                     for k in range(4) if k!=mu))
        np.testing.assert_allclose(force,pred,rtol=0,atol=6e-15)
    y,z=U[...,2,:,:],U[...,3,:,:]
    p=tr(y @ step(z,2) @ adj(step(y,3)) @ adj(z))
    v=sum((-1)**sum(off)*roll(p,off)/16 for off in OFFSETS)
    np.testing.assert_allclose(v.reshape(1,-1),fs[0],rtol=0,atol=1e-14)
    rng=np.random.default_rng(20261212)
    g=rng.standard_normal((*SHAPE,4))
    g/=np.linalg.norm(g,axis=-1,keepdims=True)
    gu=np.stack([qmul(qmul(g,u[...,k,:]),step(g,k)*CONJ)
                 for k in range(4)],axis=-2)
    for a,b in zip(fs,fields(gu)):
        np.testing.assert_allclose(a,b,rtol=0,atol=1e-14)
    print("defining matrices, six staples and local gauge rotation agree on first field")


def stats(fields):
    # For each current symbol average its two signs with the true likelihood.
    base,ms,vs=fields
    assert ms.shape==vs.shape==(16,6*12**3)
    assert np.max(ms**2+vs)<=1
    raw=np.mean(base**2)
    rb=np.mean(ms**2+vs)
    result=[raw,rb]
    for r in STRENGTH:
        single=mean=alpha=0.
        for k in [-np.sqrt(r),np.sqrt(r)]:
            p=(1+k*base)/2
            z=ms+k*vs/(1+k*ms)
            zbar=z.mean(axis=0)
            single+=np.mean(p*z*z)
            mean+=np.mean(p*zbar*zbar)
            alpha+=np.mean(p*(1.5*zbar-.5*base)**2)
        # The following uses the exact conditional identity, before sampling.
        integrated=np.mean(ms**2+r*vs**2/(1-r*ms**2))
        result.extend([single,integrated,mean,alpha])
    return np.array(result)


def empirical(rows):
    # Eight positions, 6 temporal origins x 8 spatial half-turn origins, each
    # archived field. This is a finite table, not an invariant Wilson chain.
    shifts=list(product([0,1],repeat=3))
    x=np.concatenate(rows)
    u=np.stack([x[:,[shifts.index(tuple(a^b for a,b in zip(z,h)))
                     for z in shifts]] for h in shifts]).reshape(-1,8)
    assert np.max(abs(u.mean(axis=0)))<1e-13
    print("empirical table",u.shape, "second %.10g"%np.mean(u**2))
    for r in STRENGTH:
        rate=np.sqrt(r)
        total=q=chi=0.
        for bits in product([-1.,1.],repeat=8):
            weighted=np.prod((1+rate*u*np.array(bits))/2,axis=1)
            prob=weighted.mean()
            weights=weighted/weighted.sum()
            m=weights @ u
            c=(u.T * weights) @ u - np.outer(m,m)
            q+=prob*m@m/8
            chi+=prob*np.sum(c*c)/8
            total+=prob
        assert abs(total-1)<1e-12
        print("empirical r",r, "Q %.10g chi %.10g"%(q,chi))


def report(getter):
    print("verified all",geom(),"incident plaquettes over 16 alternatives")
    raw=[]
    h=sha256()
    for c in range(8):
        for d in [16,48]:
            b=getter("chain%d_draw%d.f32"%(c,d))
            assert len(b)==6*12**3*4*4*4
            raw.append(b); h.update(b)
    assert h.hexdigest()==EXPECTED, h.hexdigest()
    print("aggregate SHA256",h.hexdigest())
    results=[]; small=[]
    for b in raw:
        u=np.frombuffer(b,"<f4").astype(float).reshape(*SHAPE,4,4)
        cn=np.linalg.norm(u,axis=-1,keepdims=True)
        assert np.max(abs(cn-1))<2e-6
        u/=cn
        fs=fields(u)
        if not results:
            audit(u,fs)
        results.append(stats(fs))
        small.append(fs[0].reshape(*SHAPE)[:,::6,::6,::6].reshape(6,8))
    x=np.stack(results).reshape(8,2,-1).mean(axis=1)
    m=x.mean(axis=0)
    se=x.std(axis=0,ddof=1)/np.sqrt(8.)
    show=lambda j:"%.10g +/- %.4g"%(m[j],se[j])
    print("raw variance",show(0),"RB variance",show(1))
    for i,r in enumerate(STRENGTH):
        n=2+4*i
        print("r",r,"single",show(n),"integrated",show(n+1),
              "mean16",show(n+2),"signed",show(n+3))
    empirical(small)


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
