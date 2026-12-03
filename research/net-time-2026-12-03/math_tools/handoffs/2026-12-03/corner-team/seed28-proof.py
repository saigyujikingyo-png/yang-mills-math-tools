#!/usr/bin/env python3
"""Exact checks for seed28-proof.md. Python standard library, no files written."""
from fractions import Fraction as Q
from math import comb
from itertools import product


def mul(p, q):
    r = [0]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i+j] += x*y
    return r


def plus(p, q):
    r = [0]*max(len(p), len(q))
    for i, x in enumerate(p):
        r[i] += x
    for i, x in enumerate(q):
        r[i] += x
    return r


def compose(p, q):
    r = []
    for c in reversed(p):
        r = plus([c], mul(r, q) if r else [])
    return r


def cutoff(n):
    f = mul([(-1)**j*comb(n,j) for j in range(n+1)],
            [comb(n-1+j,j) for j in range(n)])
    assert plus(f, compose(f,[1,-1])) == [1]+[0]*(2*n-1)
    assert sum(comb(n-1+j,j) for j in range(n)) == comb(2*n-1,n) < 4**n
    u = [Q((-1)**j*comb(8,j),256) for j in range(9)]
    return compose(f, u)


def autocorr(d, m):
    # Laurent coefficients of (5-2*(w+w^-1))^d. Differentiate once,
    # clear the linear Laurent factor, then descend from the leading term.
    nxt, cur = 0, (-2)**d
    out = [0]*(m+1)
    for j in range(d, 0, -1):
        if j <= m:
            out[j] = cur
        prev, rem = divmod(2*(j+d+1)*nxt-5*j*cur, 2*(d-j+1))
        assert not rem
        nxt, cur = cur, prev
    out[0] = cur
    return out


def ratio(d, f):
    c = autocorr(d, len(f)-1)
    t = max(x.denominator for x in f)
    u = [int(t*x) for x in f]
    assert all(Q(y,t) == x for x,y in zip(f,u))
    a = sum(x*y*c[abs(i-j)] for i,x in enumerate(u) for j,y in enumerate(u))
    return Q(a, c[0]*t*t)


def filters():
    assert 2*Q(17,64)**2 < Q(1,4)
    assert Q(2048,2*4096) == Q(1,4)
    for i in range(1,21):
        d = i+7
        q = [(-1)**(d-j)*comb(d,j)*2**j for j in range(d+1)]
        assert autocorr(d,7) == [sum(a*b for a,b in zip(q,q[j:])) for j in range(8)]
    for n in range(1,9):
        f = cutoff(n)
        assert len(f)-1 == 8*(2*n-1)
        if n <= 2:
            d = 8192*n
            r = ratio(d,f)
            assert 0 < r < Q(2,4**n)
            # Repeated root 1/2. It checks the filter, not a Wilson eigenvector.
            bound = [None, Q("0.004387"), Q("0.0001296")][n]
            assert r < bound
            print(f"filter n={n}, d={d}, exact coefficient cost < {bound}")
    checks = 0
    for j,i in product(range(41),repeat=2):
        a,r = Q(j,40),Q(i,40)  # a = cos(theta/2), r is a root.
        y, yh = 4*(1-a*a), 2*(1-a)
        assert yh <= y/2
        v, vh = (1+r)**2-r*y, (1+r)**2-r*yh
        assert 0 <= v <= vh*(1-r*y/8)
        checks += 1
    print("filter identities 1..8, half-angle inequalities",checks)


def solve(a, b):
    n = len(a)
    u = [row[:] + [t] for row,t in zip(a,b)]
    for j in range(n):
        pivot = u[j][j]
        assert pivot > 0
        u[j] = [v/pivot for v in u[j]]
        for i in range(n):
            if i != j:
                c = u[i][j]
                u[i] = [x-c*y for x,y in zip(u[i],u[j])]
    return [row[-1] for row in u]


def trace_and_norms(x, w, d):
    # Squared monic norms and compressed trace in the polynomial basis.
    m = [sum(z*t**j for z,t in zip(w,x)) for j in range(2*d+2)]
    diag, norms = [], []
    for j in range(d+1):
        mat = [[m[i+k] for k in range(j)] for i in range(j)]
        q = solve(mat,[-m[i+j] for i in range(j)])+[Q(1)]
        f = [sum(c*t**i for i,c in enumerate(q)) for t in x]
        norm = sum(z*y*y for z,y in zip(w,f))
        assert norm > 0
        norms.append(norm)
        diag.append(sum(z*y*y*t for z,y,t in zip(w,f,x))/norm)
    return sum(diag), norms


def jacobi():
    s = [Q(i,8) for i in range(1,8)]
    z = [Q(2+i,3+i) for i in range(len(s))]
    count = 0
    for a,b,D,d in product([1,2,3],[1,2,4],[0,2],[2,4,6]):
        x = [t**a for t in s]
        t = s[-1]
        l = t**b
        def geom(v,n):
            return sum(v**(n-1-j)*t**j for j in range(n))
        eta = [wi*v**(2*D)*geom(v,b)/geom(v,a) for v,wi in zip(s,z)]
        assert all((v**a-t**a)*geom(v,b)==(v**b-l)*geom(v,a) for v in s)
        full,h = trace_and_norms(x,eta,d)
        n = d-int(a>1)
        tilted = [v*r**(2*int(a>1)) for v,r in zip(eta,x)]
        sub,_ = trace_and_norms(x,tilted,n)
        ref,h = trace_and_norms(x,z,n)
        assert full >= sub >= ref
        assert ref**(2*n)*h[0] >= (2*n)**(2*n)*h[n]
        if d+1 == len(x):
            assert full == sum(x)
            # Exactly k atoms, the slowest Ritz vector vanishes at all but t.
            q = [Q(1)]
            for root in x[:-1]:
                q = mul(q,[-root,1])
            assert sum(Q(abs(c)) for c in q) == abs(sum(c*(-1)**i for i,c in enumerate(q)))
            for j in range(d+1):
                assert sum(w*v**(2*D)*(v**b-l)*r**j*sum(c*r**i for i,c in enumerate(q))
                           for v,w,r in zip(s,z,x)) == 0
        count += 1
    print("tilted Jacobi trace, product bound and Ritz tests",count)


def wall():
    total = 0
    for i in range(21):
        s = Q(i,40)
        for j,m in product([1,2,3,4,7,32,422],repeat=2):
            assert Q(1,2) <= (1-s**m)**2/(1-s) <= 2
            assert abs(s**m-Q(1,2)**m) <= Q(1,2)-s
            u,v = 1-s**m,1-s**j
            der = u*v/(1-s)**2-(m*s**(m-1)*v+j*s**(j-1)*u)/(1-s)
            assert u*v/(1-s) <= 2 and abs(der) <= 8
            total += 1
    # Positive resolvent truncation and its telescoping majorant.
    for lam in [Q(1,100),Q(1,7),Q(1),Q(20)]:
        z = 1/(1+lam)
        partial = sum(z**(n+1)/Q(n+1) for n in range(50))
        assert 0 < partial < z/(1-z)
    print("wall powers and cross derivatives",total)


if __name__ == "__main__":
    filters()
    jacobi()
    wall()
    print("seed28-proof OK")

