"""Deterministic finite checks for Double.md. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, gcd
from pathlib import Path
import re


def mv(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def det3(matrix):
    (a, b, c), (d, e, f), (g, h, i) = matrix
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)


def bases(c):
    # Matrices act on column coefficients. Use non-integral Y, s and angle.
    for q in range(2, 42):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            j = next(i for i in range(1, q) if (p*i) % q == 1)
            for k in (-2, 0, 1):
                j0 = j+k*q
                m = (1-p*j0)//q
                assert m*q+p*j0 == 1
                for a, b in product(range(1, 4), range(1, 4)):
                    Y, s, theta = Q(137*q+a, 11), Q(6+b, 8), Q(173*a-b, 1009)
                    old = ((Y, p*Y/q), (0, s))
                    new = ((Y/q, 0), (j0*s, q*s))
                    assert mv(old, (m, j0)) == mv(new, (1, 0))
                    assert mv(old, (-p, q)) == mv(new, (0, 1))
                    assert mv(new, (q*theta, -j0*theta)) == (Y*theta, 0)
                    omega = Q(91*a+b, 101)
                    mixed = ((Y/q,0,0),(j0*s,q*s,0),(0,0,1))
                    assert mv(mixed, (q*theta, -j0*theta, omega)) == (Y*theta, 0, omega)
                    assert Y/q * (q*s) == Y*s
                    c["single_basis"] += 1
    change = ((0,-1,-1), (1,2,0), (-1,0,3))
    assert det3(change) == 1 and mv(change, (6,-3,2)) == (1,0,0)
    for n, d in product(range(1, 50), range(1, 28)):
        Y, angle = Q(1523+n, 37), Q(15*n-2*d, d)
        old = ((Y,Y/2,Y/3), (0,1,0), (0,0,1))
        new = ((Y/6,0,0), (1,2,0), (-1,0,3))
        assert det3(old) == det3(new) == Y
        assert tuple(mv(old, v) for v in zip(*change)) == tuple(zip(*new))
        assert mv(new, (6*angle, -3*angle, 2*angle)) == (Y*angle, 0, 0)
        c["double_basis"] += 1


def pressure(c):
    for i,j,k in product(range(11), repeat=3):
        cold, d, delta = Q(i,7), Q(j,9), Q(k,11)
        b = cold+d
        a = b+delta
        p = (b+delta/4)/9 + 8*(cold+d/4)/9
        assert p == cold+d/3+delta/36
        assert a-p == 35*delta/36+2*d/3
        assert a-p >= 2*(delta+d)/3 and p >= a/36
        # Largest a_* under the condition a >= a_*/2.
        assert (2*a)/16/6 <= p
        c["pressure"] += 1


def g(t):
    return t+1/t-2


def difference(f,k):
    return f(k+1)+f(k-1)-2*f(k)


def moments(c):
    h = 10**500
    for i, j, k in product(range(1, 7), range(1, 6), range(-6, 7)):
        rho = Q(i+4, 4)
        # The two nontrivial t values each have equal weights at signs +/-.
        # A signed terminal mass can be negative. The zero atom cancels h.
        rows = [(Q(1), h, 1), (rho, i, 1), (rho, j+6, -1)]
        for t, a in [(Q(3, 5), i+1), (Q(7, 8), j), (Q(1), i+j)]:
            rows += [(t,a,1), (t,a,-1)]

        def read(w, signed=False):
            return sum(a*t**w*(chi if signed else 1) for t,a,chi in rows)-h

        def H(w):
            return read(w, True)

        mu = sum((1-chi)*a*t**k for t,a,chi in rows)
        sigma = sum(g(t)*a*t**k for t,a,chi in rows)
        gm = sum(g(t)*(1-chi)*a*t**k for t,a,chi in rows)
        A = i-j-6
        assert A < 0 < rho-1
        assert 0 <= gm <= 2*sigma and 0 <= mu
        assert read(k)-H(k) == mu and difference(read,k) == sigma
        assert difference(H,k) == sigma-gm == A*g(rho)*rho**k
        assert H(k) == A*rho**k and read(k) >= abs(H(k))
        c["second_difference"] += 1
    # Recover signed masses by Lagrange interpolation in both moment directions.
    for size in range(2, 9):
        for sign in (-1, 1):
            ts = [Q(3+l, 5)**sign for l in range(size)]
            weights = [(-1)**l*Q(2*l+5, size+1) for l in range(size)]
            m = [sum(a*t**j for t,a in zip(ts, weights)) for j in range(size)]
            for i, t in enumerate(ts):
                lagrange = [Q(1)]
                for j, u in enumerate(ts):
                    if i != j:
                        lagrange = mul(lagrange, [-u/(t-u), 1/(t-u)])
                assert sum(a*b for a,b in zip(m, lagrange)) == weights[i]
                c["signed_moments"] += 1


def characters(c):
    # Evaluate in a cyclic group ring. At a primitive q-th root, the sum
    # annihilated by x^d - 1 for d != 0 (mod q) is zero, also for composite q.
    for q in range(2, 42):
        for d in range(-q, q+1):
            coeffs = Counter((d*p) % q for p in range(q))
            if d % q == 0:
                assert coeffs == {0:q}
            else:
                assert all(coeffs[j] == coeffs[(j-d)%q] for j in range(q))
            c["characters"] += 1
        for p in range(1, q):
            g0 = gcd(p, q)
            for j in range(q):
                assert Q((p*j)%q, q) == Q(((p//g0)*j)%(q//g0), q//g0)
                c["reduced"] += 1


def mul(a,b):
    v = [Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j] += x*y
    return v


def power(p,n):
    a = [Q(1)]
    for _ in range(n):
        a = mul(a,p)
    return a


def complement(p):
    return [1-p[0]]+[-a for a in p[1:]]


def value(p,x):
    y = Q(0)
    for a in reversed(p):
        y = x*y+a
    return y


def norm(p,r):
    return value(list(map(abs,p)),r)


def filters(c):
    h = 10**500
    for B in (2, 3, 4, 7):
        for N in (1, 2, 3, 7, 12):
            base = [1-Q(1,B**2),Q(2,B**2),-Q(1,B**2)]
            P = power(base,N)
            assert sum(P) == 1 and norm(P,Q(1)) <= (1+Q(2,B**2))**N
            for r in (Q(1,4),Q(1,5),Q(1,16),Q(1,256)):
                assert norm(P,r) <= (1-(1-2*r-r*r)/B**2)**N < 1
                c["half_norm"] += 1
            for j in range(5*B+1):
                assert 0 <= value(P,Q(j,5)) <= 1
                c["half_range"] += 1
            # Exact weighted time shift for (16), with formal z and exp(xi).
            rows = [(h,Q(1),1),(7,Q(2,3),1),(11,Q(5,4),-1),(3,Q(B),-1)]
            shifted = sum(p*(sum(chi*w*z**i for w,z,chi in rows)-h)
                          for i,p in enumerate(P))
            direct = sum(chi*w*value(P,z) for w,z,chi in rows)-h
            split = sum(w*(1-value(P,z)+(1-chi)*value(P,z)) for w,z,chi in rows)
            assert shifted == direct and split >= 0
            assert split+direct == sum(w for w,_,_ in rows)-h
            c["heat_shift"] += 1

    for B in (2,3,4):
        U = complement(mul([Q(1),Q(-2),Q(1)],power([Q(1),-Q(1,B)],2*B)))
        V = complement(U)
        assert U[0] == 0 and sum(U) == 1
        for N in range(1, 7):
            terms = [mul(power(U,j),power(V,N-j)) for j in range(N+1)]
            P = [Q(0)]*len(terms[0])
            for m in range(N,0,-1):
                P = [p+comb(N,m)*b for p,b in zip(P,terms[m])]
                assert sum(P) == 1 and len(P)-1 == (2+2*B)*N
                for r in (Q(1,512),Q(1,4096)):
                    assert norm(U,r) <= 7*r
                    assert norm(P,r) <= (1+3*norm(U,r))**N/2**m
                    c["binomial_norm"] += 1
                for i in range(1+4*B):
                    z = Q(i,4)
                    u,p = value(U,z), value(P,z)
                    assert min(z,Q(1,2)) <= u <= 1 and 0 <= p <= 1
                    assert 1-p <= N*(1-u)*2**m*(1-u/2)**(N-1)
                    c["binomial_tail"] += 1
    # 21/128 < log(2)/4 by the midpoint lower sum for 1/x on [1,2].
    assert Q(21,128) < Q(1,6)


def links(c):
    base = Path(__file__).resolve().parent
    body = (base/"Double.md").read_text(encoding="utf-8")
    for ref in re.findall(r"\]\(([^)]+)\)", body):
        assert "://" not in ref and (base/ref.split("#",1)[0]).is_file()
        c["links"] += 1
    assert body.count(r"\[") == body.count(r"\]")
    assert body.count(r"\(") == body.count(r"\)")


def main():
    counts = Counter()
    for check in (bases, pressure, moments, characters, filters, links):
        check(counts)
    print("PASS", dict(counts), "total", sum(counts.values()))


if __name__ == "__main__":
    main()
