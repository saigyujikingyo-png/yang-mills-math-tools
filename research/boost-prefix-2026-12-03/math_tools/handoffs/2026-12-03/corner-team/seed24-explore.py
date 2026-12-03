#!/usr/bin/env python3
"""Exact finite-circle checks and a product-chain counterexample. No file output."""
from fractions import Fraction as Q
from itertools import product
from math import exp, log, pi, sqrt
from decimal import Decimal as D, localcontext


def matmul(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def transpose(a):
    return list(map(list, zip(*a)))


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def pw(a, n):
    out = [[Q(i == j) for i in range(len(a))] for j in range(len(a))]
    for _ in range(n):
        out = matmul(out, a)
    return out


def normsq(a):
    return sum(x*x for row in a for x in row)


def diff(a, b):
    return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]


def examples():
    # One directed two-slice observable strictly inside both half-circles.
    n = 6
    count = 0
    for q in [Q(1,5), Q(1,2), Q(5,6)]:
        T = [[(1+q)/2, (1-q)/2],[(1-q)/2,(1+q)/2]]
        K = pw(T,n)
        Z = trace(pw(T,2*n))
        for old in [[[1,3],[-2,0]], [[2,-1],[3,4]], [[1,1],[1,1]]]:
            insert = [[old[i][j]*T[i][j] for j in range(2)] for i in range(2)]
            # B=[0,6], the source at 1,2 and d=3. C=[0,6+h].
            A = matmul(matmul(T,insert),T)
            V = matmul(A,pw(T,n-3))
            M = matmul(transpose(A),A)
            four = trace(matmul(pw(T,2*n-12),matmul(M,M)))/Z
            HB = normsq(V)/Z
            for h in [1,2]:
                # Compute every conditional mean under the actual length-twelve path law.
                accum = {}
                for x in product(range(2),repeat=2*n):
                    w = Q(1)
                    for i in range(2*n):
                        w *= T[x[i-1]][x[i]]
                    key = x[0], x[n+h]
                    a,b = accum.get(key,(0,0))
                    accum[key] = a+w, b+w*old[x[1]][x[2]]
                HC = sum(b*b/a for a,b in accum.values())/Z
                assert 0 <= HC <= HB
                for scale in [Q(1), Q(5,4), Q(3,4)]:
                    def mul(s, a):
                        return [[x*s for x in r] for r in a]
                    J = mul(scale,pw(T,n+h))
                    L = mul(1/scale,pw(T,n-h))
                    V1 = matmul(V,mul(scale,pw(T,h)))
                    cap = 0
                    wc = 0
                    keep = 0
                    for i,j in product(range(2),repeat=2):
                        w = max(0,1-L[i][j]/J[i][j])
                        keep += V1[i][j]**2 * L[i][j]/J[i][j]/Z
                        cap += V[i][j]**2*w/Z
                        wc += K[i][j]**2*w*w/Z
                    assert keep == HC
                    var = normsq(diff(V1,V))/Z
                    e4 = ((scale-1)**4 + q**(2*n)*(scale*q**h-1)**4)/Z
                    assert var**2 <= four*e4
                    assert max(0,HB-HC-cap)**2 <= 4*HB*var
                    d2 = max(normsq(diff(J,K)),normsq(diff(L,K)))/Z
                    assert wc <= 9*d2
                    count += 1
    return count


def bad_family(p):
    # q is the odd eigenvalue for one physical time unit. No path sampling.
    with localcontext() as ctx:
        ctx.prec = 65
        q = 1-D(1)/p**3
        n = p//2
        def s(t):
            return (1+q**t)/2
        def d(t):
            return (1-q**t)/2
        z = 1+q**p
        hb = ((1+q**(p-2))/z)**p
        hc = (2*(d(n)**2 * s(n-1)/s(n+1) + s(n)**2*d(n-1)/d(n+1))/z)**p
        fourth = ((1+q**(p-4))/z)**p
        chi = p * (((1+q**n)*(1+q**(p+n))/z**2).ln())
        blind = (2*d(n)**2/z)**p
        mass = (2*s(n-1)**2/z)**p
        assert 0 < blind < D(1)/p and 1-D(1)/p < mass <= hb
        assert 0 < chi < 1/D(p)**2 and 1 <= fourth < 2
        assert abs(float(hc)-exp(-4)) < 1/p
        return float(chi), float(hb), float(hc), float(hb-hc), float(mass)



def compact_circle(p, cells=4096):
    # Diagnostic midpoint quadrature. For the quotient, cancel the nearest image.
    def k(t, r):
        r = (r+1) % 2 - 1
        return p/sqrt(2*pi*t) * sum(exp(-p*p*(r+2*j)**2/(2*t))
                                     for j in range(-3,4))
    n = p//2
    def ratio(r):
        weights = [exp(-p*p*((r+2*j)**2-r*r)/(2*(n+1))) for j in range(-3,4)]
        return sqrt((n+1)/(n-1))*sum(w*exp(-p*p*(r+2*j)**2/(n*n-1))
                         for j,w in zip(range(-3,4),weights))/sum(weights)
    mesh = [-1+(2*i+1)/cells for i in range(cells)]
    hc = 2*sum(k(n+1,r-1)**2*ratio(r) for r in mesh)/(cells*k(p,0))
    chi = log(k(n,0)*k(3*n,0)/k(p,0)**2)
    assert abs(hc-exp(-4)) < 1/sqrt(p)
    return chi, hc

if __name__ == '__main__':
    print('rational checks:', examples())
    print('P, curvature, H_B, H_C, extra, weighted mass on opposite pairs')
    for p in [16,32,64,128,256,1024,4096]:
        print(p, *('%.10g' % z for z in bad_family(p)))
    print('limit extra %.12g' % (1-exp(-4)))
    for p in [16,64,256,1024,4096]:
        print('compact circle P=%d, curvature and H_C' % p, *compact_circle(p))
