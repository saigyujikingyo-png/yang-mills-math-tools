"""Finite consistency checks for SV. No physical samples."""
from collections import Counter
from math import ceil, log2
import numpy as np

rng = np.random.default_rng(16420261217)
counts = Counter()


def check(name, b):
    if not np.all(b):
        raise AssertionError(name)
    counts[name] += 1


def eq(name, a, b, tol=3.e-10):
    check(name, np.allclose(a, b, rtol=tol, atol=tol))


def estimates():
    for n in (3, 7, 23, 64):
        for _ in range(16):
            a = rng.normal(size=(n, n))
            h = a.T @ a
            b = rng.normal(size=n)
            w = rng.random(n)
            x = b * w
            eq("SV7", x@h@x, (h@b)@(b*w*w)
               - .5*np.sum(h*(w[:, None]-w)**2*np.outer(b, b)))
            for hazard in (rng.random(n), rng.random(n)/n):
                y = np.array([np.prod(np.delete(1-hazard, i)) for i in range(n)])
                check("SV6", hazard@(y*y) <= 1+1.e-12)
    for n in (3, 13, 35, 80):
        for _ in range(12):
            o = np.linalg.qr(rng.normal(size=(n,n)))[0]
            z = rng.normal(size=n)
            y = np.exp(-rng.uniform(0, 60, n))
            m = int(rng.integers(5, 145))
            t = np.power(16., np.arange(m+1.))
            b = (np.exp(-np.outer(t, y))*z)@o.T
            norm = (b*b).sum(1)
            for r in (1, 3, m//2, m-1):
                d = ((b[:-r]-b[r:])**2).sum(1)
                check("SV12", d <= norm[:-r]-norm[r:]+1.e-11)
                check("sum", d.sum() <= r*norm[0]+1.e-11)
            check("SV13", np.max(b*b, axis=0).sum()
                  <= (1+ceil(log2(m+1)))**2*norm[0]+1.e-12)
            # The squared distance of the scalar data does not use the number of boxes.
            for s in t[::7]:
                check("SV10", ((-np.expm1(-s*y)*z)**2).sum() <= s*((y*z)@z)+1.e-12)
    for n in (9, 15, 32):
        for _ in range(40):
            # Construct noncommuting G,R and count eigenvalues of both compressions.
            x = rng.normal(size=(n, n))
            y = rng.normal(size=(n, n))
            g = x.T@x/n
            r = y.T@y/n
            l, v = np.linalg.eigh(g)
            eta, high, k = .22, 2.3, 1.1
            a = v[:, (l >= eta)&(l <= high)]
            j = np.count_nonzero(np.linalg.eigvalsh(a.T@(r-k*g)@a) <= 1.e-11)
            m = np.count_nonzero(np.linalg.eigvalsh(r) > k*eta)
            check("SV20", j >= a.shape[1]-m)


def conj(a):
    return a*np.array([1.,-1.,-1.,-1.])


def mul(a,b):
    s,u = a[..., :1],a[..., 1:]
    t,v = b[..., :1],b[..., 1:]
    return np.concatenate((s*t-(u*v).sum(-1,keepdims=True),
                           s*v+t*u+np.cross(u,v)), axis=-1)


def ad(a,b):
    z = np.concatenate((np.zeros_like(b[..., :1]),b), axis=-1)
    return mul(mul(a,z),conj(a))[..., 1:]


def ex(b):
    r = np.linalg.norm(b, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r),np.sinc(r/np.pi)*b), axis=-1)


def prod(seq):
    r = seq[0]
    for v in seq[1:]:
        r = mul(r,v)
    return r


def shift(b,i):
    return np.roll(b,-1,axis=i)


def lattice():
    n = 4
    shape = (4,)+(n,)*4+(3,)
    for noise in (.0003, .067, 1.4):
        u = ex(noise*rng.normal(size=shape))
        b = rng.normal(size=shape)
        def d(i,v):
            return ad(u[i],shift(v,i))-v
        def ds(i,v):
            return np.roll(ad(conj(u[i]),v),1,axis=i)-v
        def n2(v):
            return (v*v).sum()
        p = sum(n2(d(i,b[j])) for i in range(4) for j in range(4))
        q = n2(sum(ds(i,b[i]) for i in range(4)))
        k = sum((b[i]*(d(i,ds(j,b[j]))-ds(j,d(i,b[j])))).sum()
                for i in range(4) for j in range(4) if i != j)
        for i in range(4):
            for j in range(i+1,4):
                f = d(i,b[j])-d(j,b[i])
                q += n2(f)
                def plaquette(v):
                    return (v[i],shift(v[j],i),conj(shift(v[i],j)),conj(v[j]))
                w = plaquette(u)
                a = prod(w)
                vel = (b[i],shift(b[j],i),-ad(w[2],shift(b[i],j)),-ad(w[3],b[j]))
                z = [vel[0]]+[ad(prod(w[:l]),vel[l]) for l in range(1,4)]
                cross = sum(2*np.cross(z[l],z[h]) for h in range(4) for l in range(h))
                c = sum(z)
                d2 = (a[...,0]*(c*c).sum(-1)+(cross*a[...,1:]).sum(-1))
                err = np.abs(d2-(f*f).sum(-1))
                rhs = 40*np.sqrt(1-a[...,0])*sum((v*v).sum(-1) for v in vel)
                check("SV16", err <= rhs + 1.e-11)
                def at(t):
                    return -prod(plaquette(mul(ex(t*b),u)))[...,0]
                h = .0005
                num = (-at(2*h)+16*at(h)-30*at(0)+16*at(-h)-at(-2*h))/(12*h*h)
                eq("WF21",num,d2,4.e-8)
        eq("SV17", q, p+k)
        gauge = ex(rng.normal(size=shape[1:]))
        ua = np.array([mul(mul(gauge,u[i]),conj(shift(gauge,i))) for i in range(4)])
        ba = ad(gauge,b)
        eq("Gauss", p, sum(n2(ad(ua[i],shift(ba[j],i))-ba[j])
                           for i in range(4) for j in range(4)))


if __name__ == "__main__":
    estimates()
    lattice()
    print("SV", dict(sorted(counts.items())))
