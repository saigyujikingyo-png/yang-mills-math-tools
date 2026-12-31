"""Exact finite checks for Quant. No floating point or original Wilson data."""
from fractions import Fraction as F
from itertools import product
from math import prod

def mul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x*y
    return r

def at(p, x):
    a = F(0)
    for i in reversed(p):
        a = a*x+i
    return a

def interpolation(xs, f):
    # Newton table in exact rational arithmetic.
    n = len(xs)
    d = [f(x) for x in xs]
    p, b = [F(0)] * n, [F(1)]
    for i in range(n):
        for j, v in enumerate(b):
            p[j] += d[0]*v
        b = mul(b, [-xs[i], F(1)])
        d = [(d[k+1]-d[k])/(xs[k+i+1]-xs[k]) for k in range(n-i-1)]
    return p

def sieve():
    total = duplicates = 0
    for k, p, a in product(range(1, 6), (2, 5, 13, 31, 59), (4, 8, 12, 16)):
        for r in (0, 1, 3, 4):
            x = [1-F(j, (k+3)*p) for j in range(k)]
            y = [1-F(j, (k+3)*p)+F(r, 100*p*p) for j in range(k)] + [x[-1]]
            nodes = sorted(set(x+y))
            # Model positive charge e^{-s delta} w where s*L = a, w=(3*z-1)^2.
            gain = lambda z: 1/(z**(a//2)*(3*z-1))
            weight = lambda z: z**a*(3*z-1)**2
            b = interpolation(nodes, gain)
            b2 = mul(b,b)
            assert len(b2) <= 4*k+1
            for z in x+y:
                assert at(b2,z)*weight(z)==1
            for row in (x,y):
                got = sum(v*sum(z**j*weight(z) for z in row) for j,v in enumerate(b2))
                assert got == len(row)
            for z in [F(1,5),F(2,3),F(9,10),F(1,1)]:
                assert at(b2,z) >= 0
            duplicates += int(len(nodes)<len(x)+len(y))
            total += 1
    return total, duplicates

def levels():
    n = 0
    for k in range(1, 5):
        for js in product(range(k+2),repeat=k):
            # Empty ring with endpoint convention [alpha,R alpha).
            a = [F(4)**(-i) for i in js]
            free = [F(4)**(-i) for i in range(1,k+2)
                    if not any(F(4)**(-i) <= v < F(4)**(1-i) for v in a)]
            assert free and all(v<free[0] or v>=4*free[0] for v in a)
            n += 1
    return n

def same_area():
    n = m = 0
    for u,v,j in product(range(1,13),range(2,17),range(2,19)):
        # Exact rectangular unimodular change.
        E = (F(u),F(v,j))
        K = (F(0),F(v))
        x = tuple(j*a-b for a,b in zip(E,K))
        assert x == (u*j,0) and E[1]*x[0] == u*v and E[0]*j==x[0]
        n += 1
    for a,q,N in product(range(8,32), (13,32,61,127),range(2,10)):
        u = F(a,16)
        p0 = -(-q//u)
        z = [u*(p0+j)/q for j in range(N)]
        coeff = [prod((1-y)/(x-y) for y in z if y!=x) for x in z]
        assert all(sum(w*x**i for w,x in zip(coeff,z))==1 for i in range(N))
        assert abs(1-sum(w*x**N for w,x in zip(coeff,z))) == abs(prod(1-x for x in z))
        m += 1
    return n,m

if __name__ == '__main__':
    print('squared interpolation, with collisions',sieve())
    print('empty levels',levels())
    print('area changes, fractional length tests',same_area())
