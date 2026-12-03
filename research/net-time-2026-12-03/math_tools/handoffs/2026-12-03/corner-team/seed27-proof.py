#!/usr/bin/env python3
"""Exact checks for seed27-proof.md. Standard library only. Writes no files."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb


def det(a, b, c):
    return (a[0] * (b[1]*c[2] - b[2]*c[1])
            - a[1] * (b[0]*c[2] - b[2]*c[0])
            + a[2] * (b[0]*c[1] - b[1]*c[0]))


def constants():
    # Lower barriers, R=12+y. Every coefficient of the difference is positive.
    assert 26**2 - 12**2 * 4 == 100
    assert (100, 2400-780, 100*144-780*12-3375) == (100, 1620, 1665)
    assert Q(1, 26) + Q(5, 36)*(Q(7, 48)-Q(1, 52))*Q(14, 48) > Q(25, 576)
    # exp(x) through fifth order, bounding the two nonlinear terms by tangents.
    x = Q(5, 2)
    f = Q(15, 4)-9*x/4+x*x/6+x**3/24+x**4/120
    df = -Q(9, 4)+x/3+x**2/8+x**3/30
    assert (f, df, f-3*df*df/2) == (Q(55, 384), -Q(11, 96), Q(253, 2048))
    assert Q(17, 6)**2 > 8
    assert 1+Q(16, 11)*(Q(17, 6)-1) == Q(11, 3) < Q(85, 44)**2
    # Upper approximant to sqrt(2) only enters denominators.
    rt = Q(141422, 100000)
    assert rt**2 > 2
    for b, a, rho_expected, h_floor, m, gain_floor, gain_short in [
        (Q(5, 24), Q(2), Q(2485, 5555231), Q("1.28918e-25"),
         44, Q("3.798e-27"), Q("1.7249e-27")),
        (Q(1, 6), Q(113, 44), Q(349, 1389080), Q("5.98249e-28"),
         48, Q("1.0689e-29"), Q("2.67e-30")),
    ]:
        gamma = (b-Q(3, 44))**2
        rho = (b*b-Q(15, 44**2))/(Q(319, 4)-b*b)
        assert rho == rho_expected
        h = gamma**2*(1+rho)**2*rho**6/(6*a*a)
        x2 = h/(rt*3*a*a)
        assert h > h_floor
        def test_gain(m, gain):
            delta = Q(1, 2**(m+1))
            # Equivalent to sqrt(x2)>delta+sqrt(2*gain), no floating point.
            gap = x2-delta**2-2*gain
            assert gap > 0 and gap**2 > 8*delta**2*gain
        test_gain(421, gain_floor)
        test_gain(m, gain_short)
        print(f"b={b}  a={a}  gamma={gamma}  rho={rho}  "
              f"beta^2 H floor > {float(h_floor):.7g}  "
              f"gain(421) > {float(gain_floor):.7g}  "
              f"gain({m}) > {float(gain_short):.7g}")


def free_covariance(q, nmax):
    # Positive Fourier coefficients of [1 - q(cos t+cos x)/2]^{-1}.
    a, b = q.numerator, 4*q.denominator
    scale = b**nmax
    weights = [a**n * b**(nmax-n) for n in range(nmax+1)]
    @lru_cache(None)
    def c(t, x):
        return Q(sum(weights[n]*comb(n, (n+t+x)//2)*comb(n, (n+t-x)//2)
                     for n in range(t+x, nmax+1, 2)), scale)
    return c


def free_moments(q, nmax):
    c = free_covariance(q,nmax)
    C = {(t,x): c(t,x) for t in range(1,5) for x in range(6)}
    return [[C[t,x]-C[t,x+2] for x in range(4)] for t in range(1,5)]


def added_dets(B):
    a, b = [B[i][0] for i in range(3)], [B[i+1][0] for i in range(3)]
    return [det(a, b, [B[i][j] for i in range(3)]) for j in range(1,4)]


def gaussian_obstruction():
    order = 520
    tail = 4*Q(3,4)**(order+1)
    # |v| <= 4 and |g_j| <= 2, the old two rows are divided by 2.
    # Norms here are L^2 norms. Truncated and true entries have modulus < 9.
    error = 2*tail + 8*Q(1,2**422)
    assert tail < Q("3.23e-65") and error < Q("1e-63")
    error_det = 18*9**2*error
    assert error_det*10**25 < Q("1e-34")
    tables = [free_moments(q,order) for q in [Q(1,64), Q(1,32), Q(1,4), Q(3,4)]]
    # Every convex combination has its raw leading 2 by 2 Gram > 1e-16 I.
    # The perturbation from wall correction and truncation has norm <= 2*error.
    floor = Q("1e-16")
    for B in tables:
        a,b,c = (row[0] for row in B[:3])
        assert a > floor and (a-floor)*(c-floor) > b*b
    assert 2*error < floor/2
    vec = []
    for i, j, ell, power in [(3,4,12,12), (1,2,18,25), (1,2,2,20), (2,4,14,15)]:
        B = [[(u*2**ell+v)/(2**ell+1) for u,v in zip(l,r)]
             for l,r in zip(tables[i-1],tables[j-1])]
        V = [w*10**power for w in added_dets(B)]
        assert max(map(abs,V)) < 6
        vec.append(V)
        print(f"({i},{j},{ell}) x 1e{power}:", *(f"{float(x):+.11g}" for x in V))
    minors = [(-1)**i*det(*[vec[j] for j in range(4) if j!=i]) for i in range(4)]
    assert max(minors) + 18*7**2*Q("1e-34") < -Q("0.0034")
    for j in range(3):
        assert sum(d*v[j] for d,v in zip(minors,vec)) == 0
    print("signed cofactors:", *(f"{float(x):+.11g}" for x in minors))
    print("entry error < 1e-63, scaled determinant error < 1e-34, "
          "all four true signed cofactors < -0.0034")


def algebra():
    # Check signs and squares at rational radii and absolute cosines.
    nsector = nwall = nreverse = 0
    for j in range(1,21):
        r = Q(j,20)
        for i in range(21):
            c = Q(i,20)  # |cos(theta)|
            if (1-r)**2 < 2*r*(1-c):
                continue
            re = 1-r*r*(2*c*c-1)
            im2 = 4*r**4*c*c*(1-c*c)
            assert im2 <= (1-r*r)**2 <= re**2
            assert re**2 + im2 + 1-r**4 == 2*re
            nsector += 1
    for i in range(101):
        s = Q(i,200)
        for m in [1,2,3,5,16,44,421]:
            assert 1 <= (1-s**(m+1))**2/(1-s) <= 2
            nwall += 1
    # Check the reflected blocks against sums over literal geometric points.
    # This compares identities, with no claim of exact reflection positivity
    # for a Taylor truncation. The infinite-volume proof uses the true kernel.
    C = free_covariance(Q(3,4), 120)
    def paired(f, g):
        return sum(a*b*C(abs(t+v),abs(x+u))
                   for t,x,a in f for u,v,b in g)
    def theta(f):
        return [(-x,-t,a) for t,x,a in f]
    def r(i):
        return [(i,0,1),(i,2,-1)]
    def d(i,T):
        return theta([(i,-T,1)])
    for k in range(1,6):
        for taps in combinations(range(7), k):
            T = taps[-1]
            for i in taps:
                for j in taps:
                    two_h = 2*C(i,j)-C(i+2,j)-C(i,j+2)
                    lam = C(i,j)-C(i+2,j+2)
                    assert paired(r(i),r(j)) == two_h-lam
                    assert paired(d(i,T),d(j,T)) == C(T-i,T-j)
                    assert paired(r(i),d(j,T)) == C(abs(i-j),T)-C(abs(i-j),T+2)
            nreverse += 1
    # Jensen for the exact discrete positive-transfer law at several lags.
    nodes = [Q(1,8), Q(1,4), Q(1,2), Q(3,4), Q(1)]
    for weights in ([1,1,1,1,1], [90,20,1,3,0], [3,2,1,5,12]):
        masses = [(1-s)*w for s,w in zip(nodes,weights)]
        total = sum(masses)
        rbar = sum(w*s for w,s in zip(masses,nodes))/total
        for T in range(11):
            observed = sum(w*(1+s)*s**T for s,w in zip(nodes,masses))
            assert observed >= total*(1+rbar)*rbar**T
    print(f"checked sector={nsector}, wall={nwall}, "
          f"reflected tables={nreverse}, Jensen=33")


if __name__ == "__main__":
    constants()
    algebra()
    gaussian_obstruction()
