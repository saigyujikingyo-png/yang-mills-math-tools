"""Reproduce the two-short-arc algebra and leaf interpolation in seed6-explore.md."""
from fractions import Fraction as F
from math import comb, exp, sqrt
import numpy as np


def stencil(q, m):
    a = [F(1)] * (m + 1)  # Series of (1-v)^(-1).
    for _ in range(q):
        a = [sum((a[i-j]/j for j in range(1, i+1)), F(0)) for i in range(m+1)]
    assert a[q] == 1 and min(a[q:]) > 0
    c = [F(0)]*(m+2)
    for i, v in enumerate(a):
        for k in range(i+1):
            c[k+1] += v*comb(i, k)*(-1)**k
    moments = [sum(x*j**i for j, x in enumerate(c)) for i in range(m+1)]
    assert all((i == q) == (x != 0) for i, x in enumerate(moments))
    return c, moments


def exact():
    cases = 0
    for q in range(1, 9):
        n = 2*q+1
        for m in (q+1, 2*q+2, 3*q+2):
            _, a = stencil(q, m)
            _, b = stencil(q+1, m)
            assert all((1+(-1)**(i+j))*a[i]*b[j] == 0
                       for i in range(m+1) for j in range(m+1))
            cases += 1
        for i in range(q+1):
            for j in range(q+2):
                h = n-i-j
                if h <= 0:
                    continue
                sigma = (min(F(i), F(n,2)) + min(F(j), F(n,2))) / n
                assert F(h)/(1-sigma) >= F(2*n,3)
    print("exact mixed stencils", cases, "largest q", q)


def hs(x):
    return np.linalg.norm(x, "fro")


def adj(x):
    return x.conj().T


def mixed(rng):
    p, r, s, eta = 36., .04, .21, .06
    energies = np.array([-.25, -.051, .006, .046, .26, 1.3, 2.1])
    n = len(energies)
    t = lambda a: np.diag(np.exp(-a*energies))
    z = t(p).trace()
    g = np.diag((abs(energies) <= eta).astype(float))
    q = np.diag((energies >= -4*eta).astype(float))
    words = []
    for j in range(4):
        u = rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        words.append((u+adj(u))/6)
    h = lambda u: p/2 - u - r
    w = lambda x,y,u: g@t(h(u)/2)@x@t(u-r)@y@t(h(u)/2)@g/sqrt(z)
    def mat(u,v,arr):
        rr = sum(x@t((h(u)+h(v))/2)@g@x for x in arr)/len(arr)/sqrt(z)
        return t((u-r)/2)@rr@t((v-r)/2)
    maxerr, maxhyp = 0., 0.
    for i,j in ((1,1),(1,3),(2,5),(6,1),(4,4)):
        u,v = i*s,j*s
        total = 0j
        for x in words:
            for y in words:
                a,b = w(x,y,u), w(x,y,v)
                cross = np.trace(adj(b)@a)
                assert abs(cross) <= hs(a)*hs(b)+1e-12
                total += cross
        total /= len(words)**2
        val = hs(mat(u,v,words))**2
        maxerr = max(maxerr, abs(total-val)/max(abs(total), abs(val), 1.e-30))
    rt = q@mat(s,s,words)@q
    d0 = np.maximum(0,1-np.exp(-s*energies))
    # Per-outer-state decomposition of B.
    parts = []
    for ii in np.flatnonzero(np.diag(g)):
        vi = q@t((s-r)/2)
        pieces = [vi@x[:,ii] for x in words]
        b0 = sum(np.outer(v,v.conj()) for v in pieces)
        parts.append((energies[ii], b0*exp(-h(s)*energies[ii])/sqrt(z)/len(words)))
    assert np.allclose(sum(b for e,b in parts),rt)
    for a in (0., 1., 2.5, 3., 4.):
        for b in (0., .5, 1., 2., 4.):
            za = np.sum(abs(rt)**2*np.outer(d0**a,d0**a))
            zb = np.sum(abs(rt)**2*np.outer(d0**b,d0**b))
            for m in (1,2,3):
                bu = sum(e**m*c for e,c in parts)
                v = np.sum(abs(bu)**2*np.outer(d0**a,d0**b))
                bound = eta**(2*m)*sqrt(za*zb)
                assert v <= bound*(1+1e-11)
                maxhyp = max(maxhyp,v/bound)
    step = .004
    for d in (1,2,4,6):
        y = np.sinh(step*(energies[:,None]-energies[None,:]))/step
        dw = [(1j*y)**d * x for x in words]
        assert all(np.allclose(x, adj(x)) for x in dw)
        target = q@mat(2*s,2*s,dw)@q
        direct = np.zeros_like(target)
        upper = np.zeros_like(target)
        for e,b in parts:
            diag = np.diag((np.sinh(step*(energies-e))/step)**d)
            direct += exp(s*e)*t(s/2)@diag@b@diag@t(s/2)
            for j in range(d+1):
                c = (comb(d,j)*np.cosh(step*e)**(d-j)*(-np.sinh(step*e)/step)**j)
                matj = np.diag((np.sinh(step*energies)/step)**(d-j)*np.cosh(step*energies)**j)
                upper += (d+1)*exp(s*e)*c*c*t(s/2)@matj@b@matj@t(s/2)
        assert np.allclose(target,direct,rtol=3e-11,atol=3e-14)
        assert np.linalg.eigvalsh(upper-direct).min() >= -1e-11*max(1.,hs(direct))
    # Diagonal K is log convex for the completely positive map.
    values = [hs(mat(i*s, i*s, words))**2 for i in range(1, 14)]
    assert all(b*b <= a*c*(1+1e-12) for a,b,c in zip(values,values[1:],values[2:]))
    return maxerr, maxhyp


def leaf(rng):
    p, a, b = 55., 4, 12
    width, lam = .63, rng.uniform(.27,.73)
    e = np.sort(rng.uniform(.0,1.5,size=9))
    op = lambda s: np.diag(np.exp(-s*e))
    z = op(p).trace()
    w = rng.normal(size=(9,9))+1j*rng.normal(size=(9,9))
    def ux(i):
        s = p/i-width
        x = op(lam*s)@w@op((1-lam)*s)
        return (np.linalg.svd(x,compute_uv=False)**i).sum()**(1/i)/z**(1/i)
    theta = (1/a-1/b)/(.5-1/b)
    ratio = ux(a)/(ux(2)**theta*ux(b)**(1-theta))
    assert ratio <= 1+1e-12
    def refl(g):
        return np.trace(op(g)@w@op(p-2*width-g)@adj(w)).real/z
    gap = 2*lam*(p/2-width)
    assert np.isclose(ux(2)**2,refl(gap))
    assert refl(gap) <= max(refl(1),refl(p-2*width-1))*(1+1e-12)
    return ratio


if __name__ == "__main__":
    exact()
    rng = np.random.default_rng(20261206)
    tests = [mixed(rng) for _ in range(48)]
    print("48 two-arm trials, maximum relative trace error and weighted ratio",
          max(v[0] for v in tests), max(v[1] for v in tests))
    print("128 leaf tests, max interpolation quotient", max(leaf(rng) for _ in range(128)))
