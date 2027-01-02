"""Exact U-statistic tests and an independent Gaussian vector identity control."""
from fractions import Fraction as F
from itertools import product
from math import comb, ceil, prod, isqrt
import numpy as np


def inner():
    vectors = [(4, 0), (-4, 0), (0, 3), (0, -2)]
    dot = lambda x, y: sum(a*b for a, b in zip(x, y))
    for p in [[F(1,4)]*4, [F(x,10) for x in (1,3,4,2)], [F(1),F(0),F(0),F(0)]]:
        d = [dot(p,z) for z in zip(*vectors)]
        S = [[dot(p,[x[i]*x[j] for x in vectors])-d[i]*d[j] for i in range(2)] for j in range(2)]
        for k in range(2,6):
            mean = var = F(0)
            for ids in product(range(4),repeat=k):
                z = [vectors[i] for i in ids]
                t = list(map(sum,zip(*z)))
                H = F(dot(t,t)-sum(dot(x,x) for x in z),k*(k-1))
                prob = prod(p[i] for i in ids)
                assert -16 <= H <= 16
                mean += prob*H
                var += prob*(H-dot(d,d))**2
            assert mean == dot(d,d)
            assert var == 4*dot(d,[dot(row,d) for row in S])/k+2*sum(dot(row,row) for row in S)/(k*(k-1))
            assert var <= (16+F(64,k))*mean+F(512,k*(k-1))


def scalar(beta):
    # Unequal marginals. At every s the right record stays at full strength.
    p = np.array([[9.,3.,1.],[4.,7.,5.],[2.,1.,13.]])
    p /= p.sum()
    x = np.array([-1.6,.3,1.9])
    y = np.array([-1.9,-.8,1.1])
    nodes,w = np.polynomial.hermite_e.hermegauss(96)
    w /= w.sum()
    W = np.outer(w,w)
    def lik(s,z):
        return np.exp(np.sqrt(s)*np.outer(nodes,z)-s*z*z/2)
    b = lik(beta,y)
    a = lik(beta,x)
    law = a@p@b.T
    info = np.sum(W*law*np.log(law/np.outer(a@p.sum(1),b@p.sum(0))))
    def shift(s):
        c = lik(s,x)
        joint = c@p@b.T
        left = (c*x)@p.sum(1)/(c@p.sum(1))
        both = (c*x)@p@b.T/joint
        return np.sum(W*joint*(both-left[:,None])**2)
    z,q = np.polynomial.legendre.leggauss(24)
    val = sum(wi*shift((zi+1)*beta/2) for zi,wi in zip(z,q))*beta/2
    assert abs(val-2*info)<2e-8, (val,2*info)


def budget():
    r = 35
    prob = F(sum(comb(r,i)*3**(r-i) for i in range(r//2+1,r+1)),4**r)
    assert prob < F(1,1000)
    M = 3*16**3*F("2.299188")
    k = 1+isqrt(ceil(M)-1)+1
    assert (k-2)**2 < M <= (k-1)**2
    u,delta = F(".13")/M,F(".01")/M
    v = lambda x: (16+F(64,k))*x+F(512,k*(k-1))
    n = ceil(3*v(u)/delta**2)
    for x in [u, u*2, u*10, F(1), F(16)]:
        assert v(x)/(v(x)+n*(x-u+delta)**2) <= F(1,4)
    print(f"ON: 12 exact inner laws/k, 4 one-sided integrals. j=8 beta=2.299188 a=.13 margin=.01 k={k} batches={r} histories/batch={n} false-pass<={float(prob):.9f} (ideal draws only).")


if __name__ == "__main__":
    inner()
    for beta in (.05,.38,.8,1.25):
        scalar(beta)
    budget()
