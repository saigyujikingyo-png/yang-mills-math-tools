"""Finite identity checks for TiltRank347. No file writes or external data."""
from fractions import Fraction as F
from math import comb, factorial, gcd, pi, exp, cosh
from itertools import product


def addcol(i, a, j, b):
    return tuple(i*x+j*y for x,y in zip(a,b))


def periods():
    count = 0
    for p in range(2, 34):
        for b in range(1, p):
            if gcd(b, p) > 1:
                continue
            a = pow(b, -1, p)
            x, t = F(37, 41), F(113, 7)
            psi = F(1, 11), F(3, 17)
            v = (t, 0, 0, 0)
            u = (b*t/p, x, *psi)
            j = (1-a*b)//p
            assert j*p+a*b == 1
            assert addcol(j, v, a, u) == (t/p, a*x, *(a*s for s in psi))
            assert addcol(-b, v, p, u) == (0, p*x, *(p*s for s in psi))
            for c in range(p):
                g = gcd(p, c)
                d = p//g
                h = pow(c//g, -1, d) if d > 1 else 0
                z = (1-h*(c//g))//d
                assert d*z+h*(c//g) == 1
                y = (t/p, c*x, *(c*s for s in psi))
                w = (0, p*x, *(p*s for s in psi))
                assert addcol(d, y, -c//g, w) == (d*t/p, 0, 0, 0)
                assert addcol(h, y, z, w) == (h*t/p, g*x, *(g*s for s in psi))
                count += 1
    return count


def nodes():
    count, chars = 0, 0
    for m in (128, 256, 511, 1024, 2049):
        for q in range(1, m//32+1):
            for n in (2, 3, 5, 7, 11, 17):
                if 8*n*q > m:
                    continue
                step = m//(4*n*q)
                p0 = (m+2*q-1)//(2*q)*q
                ps = [p0+i*step*q for i in range(n)]
                assert all(m <= 2*p <= 2*m and p % q == 0 and p > q for p in ps)
                for p in ps:
                    for j in range(q):
                        d = (F(1,p)+F(j,q)).denominator
                        assert 2 <= d <= p
                        chars += 1
                us = sorted(F(m,p) for p in ps)
                alphas = []
                for i, u in enumerate(us):
                    a = F(1)
                    for h, w in enumerate(us):
                        if h == i:
                            continue
                        assert abs(u-w) >= F(abs(h-i), 8*n)
                        a *= w/(w-u)
                    alphas.append(a)
                for k in range(n):
                    assert sum(a*u**k for a, u in zip(alphas,us)) == int(k==0)
                assert sum(map(abs,alphas)) <= F((32*n)**(n-1),factorial(n-1))
                assert (4*pi*exp(1)/128)**n <= 0.25
                count += 1
    return count, chars


def angular():
    # H(u)=[-p+v*u^2, b*u; b*u, -q+w*u^2]
    # A lower test for the symmetrized trace, also at collisions.
    groups = 0
    for p,q,v,w,b,t,u in product((0, 0.01, 0.1), (0, 0.02, 0.3),
                                   (-1, 0, 0.6), (-0.7, 0.1), (0, 0.2, 1),
                                   (1, 2, 4, 8, 16), (0.001, 0.03, 0.1)):
        c = (-(p+q)+(v+w)*u*u)/2
        r = (((q-p+(v-w)*u*u)/2)**2+(b*u)**2)**0.5
        lhs = 2*exp(t*c)*cosh(t*r)
        rhs = exp(-t*u*u)*(exp(-p*t)+exp(-q*t))
        assert lhs >= rhs-1e-12
        groups += 1
    return groups


def determinant():
    tests = 0
    for i in range(2,31):
        roots = [F(j,i) for j in range(1,i+2)]
        for a in range(1,12):
            ps = sum((r*r*(1-r)**2)**a for r in roots)
            got = sum((-1)**b*comb(2*a,b)
                      *(sum(r**(2*a+b) for r in roots)-10**100) for b in range(2*a+1))
            assert ps == got
            tests += 1
    return tests


if __name__ == "__main__":
    print("integer period identities",periods())
    print("interpolation grids and characters",*nodes())
    print("Hermitian inequalities (float)",angular())
    print("platform cancellations",determinant())
