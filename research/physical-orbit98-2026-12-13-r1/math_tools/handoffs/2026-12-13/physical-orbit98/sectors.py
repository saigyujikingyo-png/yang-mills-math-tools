"""Local charge clocks, purity of partial double cuts and gauge compression.
This file uses integers for the signs and small SVDs only as diagnostics.
"""
from itertools import product
from math import prod
from fractions import Fraction as F

import numpy as np


def bessel_polynomial():
    for nu0 in (0, 1):
        for n in range(nu0+1, nu0+100):
            def log_coeff(n):
                u = [F(1)]
                for j in range(1, 4):
                    u.append(-u[-1]*F(4*n*n-(2*j-1)**2, 8*j))
                _, a, b, c = u
                return np.array([a, b-a*a/2, c-a*b+a**3/3], dtype=object)
            c = n*n-nu0*nu0
            x, y, z = (log_coeff(nu0)-log_coeff(n))/c
            assert (x, y, z) == (F(1,2), F(1,4), F(13-4*nu0*nu0-2*c,48))
    return 198


def fusion():
    # Exponential series of 3 + 3-bar for SU(3); all coefficients are
    # nonnegative integers. No torus quadrature is used in this calculation.
    directions = [(1,0), (-1,1), (0,-1), (0,1), (1,-1), (-1,0)]
    zero = (0,0)
    labels = [zero,(1,0),(1,1),(4,0),(0,6),(3,5),(9,1),(9,9)]
    rows = {i: [] for i in labels}
    nmax = 266
    mult = {zero:1}
    for n in range(nmax+1):
        assert sum(m*(a+1)*(b+1)*(a+b+2)//2 for (a,b),m in mult.items()) == 6**n
        for i in labels:
            rows[i].append(mult.get(i, 0))
        if n == nmax:
            break
        new = {}
        for (a,b),m in mult.items():
            for u,v in directions:
                if a+u>=0 and b+v>=0:
                    x = (a+u,b+v)
                    new[x] = new.get(x,0) + m
        mult = new
    trends = []
    for t in (3, 12, 32, 64, 96):
        w = [F(1)]
        for n in range(1, nmax+2):
            w.append(w[-1]*F(t,6*n))
        # sum_{n>N} n*t^n/n!, hence a bound for either omitted sum.
        rem = (nmax+1)*w[-1]*6**(nmax+1)/(1-F(t,nmax+1))
        def vals(i):
            z = sum(p*m for p,m in zip(w,rows[i]))
            s = sum(n*p*m for n,(p,m) in enumerate(zip(w,rows[i])))
            return z,s
        z,s = vals(zero)
        assert rem * 10**30 < z
        for i in labels[1:]:
            a,b = i
            mu = 2*(a*a+b*b+a*b+3*a+3*b)
            dim = (a+1)*(b+1)*(a+b+2)//2
            y,r = vals(i)
            assert r/(y+rem) > (s+rem)/z
            if i == (1,0):
                # t*(t^2 d(log c)/dt / Casimir - 1/2) -> 2 b_D
                bm = (t*(r/(y+rem)-(s+rem)/z)/mu - F(1,2))*t/2
                bp = (t*((r+rem)/y-s/(z+rem))/mu - F(1,2))*t/2
                assert int(bm*10**6) == int(bp*10**6)
                trends.append([t,int(bm*10**6)])
            # Sample the original torus integrand directly below.
            if t in (12,32,96) and i in ((1,0),(1,1),(4,0)):
                est = torus(t,a,b)
                assert abs(est-float(y/z/dim)) < 2e-10
    return dict(derivatives=35, torus_checks=9, micro_second=trends)


def torus(t,a,b):
    theta = np.arange(140)*2*np.pi/140
    x,y = np.meshgrid(theta, theta)
    h = np.stack([np.exp(1j*x),np.exp(1j*y),np.exp(-1j*(x+y))], axis=-1)
    def alt(m,n):
        return np.linalg.det(np.stack([h**(m+n+2),h**(n+1),np.ones_like(h)],axis=-1))
    ref = alt(0,0)
    w = np.exp(t*(np.mean(h.real,axis=-1)-1))
    dim = (a+1)*(b+1)*(a+b+2)//2
    return np.sum((w*ref.conj()*alt(a,b)).real)/np.sum(w*abs(ref)**2)/dim


def purity(A, dims, S):
    matrix = A.reshape(dims).transpose(tuple(S)+tuple(i for i in range(len(dims)) if i not in S))
    matrix = matrix.reshape(prod(dims[i] for i in S), -1)
    if matrix.shape[0] > matrix.shape[1]:
        matrix = matrix.T
    R = matrix @ matrix.T
    return sum(x*x for x in R.ravel())


def costs(A,half):
    L = len(half)
    d = half*2
    den = sum(x*x for x in A.ravel())**2
    Z = np.array([[purity(A,d,tuple(range(i))+tuple(range(L,L+j))) for j in range(L+1)]
                  for i in range(L+1)],dtype=object)
    assert Z[0,0] == den == Z[-1,-1]
    assert (Z[::-1,::-1]==Z).all()
    assert (Z==Z.T).all()
    B = np.array(Z,dtype=float)/float(den)
    assert min(np.linalg.eigvalsh(B)) > -1e-10
    # Exact cross ratios, signs, complement projection and normalization.
    rows = [[], [], []]
    acc = F(1)
    for i,j in product(range(1,L+1),repeat=2):
        q = F(Z[i,j]*Z[i-1,j-1], Z[i-1,j]*Z[i,j-1])
        rows[(q>1)-(q<1)].append(q)
        if i == j:
            assert q>=1
        acc *= q
    p = F(Z[0,-1],den)
    assert acc*p*p == 1
    return dict(purity_micro=int(p*10**6), plus=len(rows[1]),minus=len(rows[-1]),
                zero=len(rows[0])), Z


def qmul(x,y):
    i,j = x%4,y%4
    return x^y^(4 if i and j and (i==j or (i,j) in ((2,1),(3,2),(1,3))) else 0)


def inv(x):
    return x if x%4==0 else x^4


def q8(e,m):
    # One spatial vertex, two oriented loops. Magnetic half action
    # m^{P([x,y])} and electric action e^{P(x)} with common scalars dropped.
    link = list(product(range(8),repeat=2))
    def p(x):
        return (1 if x==0 else -1 if x==4 else 0)
    def conjugate(g,y):
        return qmul(g,qmul(y,inv(g)))
    def mag(x):
        return m**(1+p(qmul(qmul(*x),inv(qmul(x[1],x[0])))))
    def elt(x,y):
        return mag(x)*mag(y)*sum(e**(2+sum(p(qmul(inv(u),conjugate(g,v))) for u,v in zip(x,y))) for g in range(8))
    T = np.array([[elt(x,y) for y in link] for x in link],dtype=object)
    return T


def swap():
    obs=[]
    for e in (2,4):
        for m in (1,2,4):
            a = q8(e,m)
            t = a@a
            o,Z = costs(t,(8,8))
            obs.append([e,m,o])
    a = np.diag([5,2,2,1]).astype(object)*1000+np.ones((4,4),dtype=object)
    o,Z = costs(a,(2,2))
    assert o['minus'] == 2
    # Pure vacuum test, no loss even for highly entangled factors.
    b = np.array([5,2,2,1],dtype=object)
    r,C = costs(np.outer(b,b),(2,2))
    assert r['zero']==4
    return dict(q8=obs, strict_positive=o,rank_one=r)


def run():
    return dict(fusion=fusion(),swap=swap(),series=bessel_polynomial())


if __name__=='__main__':
    print(run())
