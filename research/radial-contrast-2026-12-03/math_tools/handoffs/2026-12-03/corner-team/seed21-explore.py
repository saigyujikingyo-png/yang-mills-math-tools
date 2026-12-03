"""Rational checks for seed21-explore.md. Standard library, no file writes."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, prod

N = 24
n = N - 1
EPS = F("5e-8")
C = F("2e-7")
ETA = F("9e-8")
PI = F(22, 7)
Q = 10**70


def down(x):
    return F(x * Q // 1, Q)


def up(x):
    return -down(-x)


@lru_cache(None)
def series(x, j=-1):
    """Enclose exp(x) or 2 I_(j+1)(x)/x. All values used here are positive."""
    assert x >= 0
    def ratio(i):
        if j == -1:
            return x / i
        return x*x / (4*i*(i+j+1))
    term = F(1) if j == -1 else (x / 2)**j / factorial(j+1)
    total = term
    for i in range(1, 76):
        term *= ratio(i)
        total += term
    r = ratio(76)
    assert 0 <= r < 1
    return down(total), up(total + term*r/(1-r))


def Z(x):
    return series(x, 0)


@lru_cache(None)
def lam(j, x):
    lo, hi = series(x, j)
    zl, zh = Z(x)
    return down(lo/zh), up(hi/zl)


def hyper(x):
    el, eu = series(x)
    return ((el + 1/eu)/2, (eu + 1/el)/2,
            (el - 1/el)/2, (eu - 1/eu)/2)


def contour():
    s = F("12.552")
    c0, t0, c1 = F("1.082"), F("1.028"), F("2.151")
    a, y, A = F(".4"), F("1.4"), F("7.54")
    assert hyper(a)[1] < c0 and hyper(a)[3] < t0*a
    assert hyper(y)[1] < c1
    assert s*(c0-1) < F("2.6")*a
    assert series(N*a)[0] > 10000
    for t, cz in [(a, c0), (y, c1)]:
        assert series(N*t - s*(cz-1))[0] > 5000
    assert s*c1 > 8*PI
    assert series(N*y-s*c1)[0] > 730
    main = (1-F(1,10000))/N - c0*(t0*A)**2/(N-F("2.6"))**3 - c1/5000
    lower = 4*main/PI - c1/(2*730)
    assert lower > F(1, N)
    print("signed angular coefficient >", format(float(lower), ".9g"), "> 1/24")


def leakage():
    b = F("2.511")
    assert N**2 * series(3*b, n)[1] < EPS
    rows = 0
    for i in range(150, 250):
        t = F(i, 50)
        x = b * (t + F(1,50))
        d2 = b*b*(t*t-9 if t*t <= 13 else (t*t-5)**2/16)
        sc = sum(d2**k / factorial(2*k+1) for k in range(24))
        u = N*series(x, n)[1]
        assert N*u < EPS*sc or (u*x)**2 < d2*(EPS*sc)**2
        rows += 1
    print("leakage < 5e-8, small-field interval plus", rows, "rational cells")


def harmonics():
    # Orthogonality of degrees in the two bypasses.
    for m in range(1, n+1):
        def weight(j):
            return F(comb(m,j)*comb(m+1,j), 4**m*(j+1))
        for j in range(m+1):
            direct = sum(F(factorial(m), factorial(k)*factorial(k+1)
                           *factorial(j-k)*factorial(m-j-k))
                         for k in range(min(j,m-j)+1))
            assert weight(j) == direct/4**m
        assert sum(map(weight, range(m+1))) == F(2*factorial(2*m+1),
                                                   4**m*factorial(m)*factorial(m+2))
    # Expand ((1-t)/2)^12 using t U_k=(U_(k+1)+U_(k-1))/2.
    p = N//2
    coeff = [F(1)]
    for _ in range(p):
        new = [F(0)] * (len(coeff)+1)
        for j, v in enumerate(coeff):
            new[j] += v/2
            new[j+1] -= v/4
            if j:
                new[j-1] -= v/4
        coeff = new
    assert coeff == [F((-1)**j*(j+1)*factorial(2*p+2),
                       4**p*(p+1)*factorial(p-j)*factorial(p+j+2))
                     for j in range(p+1)]
    print("homogeneous weights checked through degree", n, "and moment degree", p)
    return coeff


def geometry():
    # Spatial links are (site, direction). A plaquette is (base, i, j), i < j.
    for size in (4, 5, 9):
        def shift(x, i, k=1):
            return tuple((v+k*(i == j)) % size for j, v in enumerate(x))
        zero = (0, 0, 0)
        outer = [(shift(zero, i), 2) for i in (0, 1)]
        links = [(zero, 2)] + outer + [(shift(zero, 2, k), i)
                                       for i in (0, 1) for k in (0, 1)]
        def touching(edge):
            x, i = edge
            return {(shift(x, j, k), min(i, j), max(i, j))
                    for j in range(3) if j != i for k in (-1, 0)}
        assert not touching(outer[0]) & touching(outer[1])
        seen, counts = set(), []
        for edge in links:
            faces = touching(edge)
            counts.append(1+len(faces-seen))  # One temporal plaquette per edge.
            seen |= faces
        assert len(seen) == 20 and counts == [5,4,4,4,4,3,3]
    print("seven-link incidence counts verified on three tori")


def row(beta, coeff):
    b = F(beta)
    s = 5*b
    assert s < F("12.552") and 3*b < F("7.54")
    M = 16
    # Double one-link average, with remaining coefficients bounded at t=1.
    T = series(b)[1]/Z(b)[0]
    for j in range(M+1):
        T -= (j+1)**2 * lam(j,b)[0] * (1-lam(j,s)[1]**2)
    T = up(T)
    T1 = up(Z(6*b)[1]/(Z(b)[0]*Z(s)[0]))
    ch, _, _, sh = hyper(s)
    x = down(4*(s*ch-sh)/(PI*s**3*Z(s)[1]))
    def c(j):
        return 2*(F(1,1-4*j*j)-F(1,1-4*(j+2)**2))
    r = c(0)*(1-lam(M+1,s)[1]**2)
    for j in range(1, M+1):
        r += (j+1)*c(j)*lam(j,s)[1]**2
    r = down(r/PI)
    assert x > 0 and r > 0
    c1 = down(2*lam(1,b)[0]**4 * (2*x*r)**2 / T**7)
    assert c1 > C
    moment = sum((j+1)*v*lam(j,s)[int(v < 0)]**2 for j,v in enumerate(coeff))
    mu = down(moment/(N*Z(3*b)[1]))
    assert mu > F("2e-9")
    J = series(27*b)[1]*Z(5*b)[1]*Z(4*b)[1]**4*Z(3*b)[1]**2
    def cost(k):
        total = F(0)
        for j in range(n+1):
            w = F(comb(n,j)*comb(n+1,j), 4**n*(j+1))
            ell = lam(n,b)[0]*lam(j,b)[0]**3*lam(n-j,b)[0]**3
            assert ell > 0
            total += w/ell**k
        return total
    B1, B2 = cost(1), cost(2)
    inv = T**7*T1**7*J*B2 / mu**2
    assert ((1-EPS)*C-2*EPS)**2 > ETA**2*(1+C**2)
    variance = ETA**2/inv
    reflected = (C-EPS)**2 * mu**2 / (T**7*B1)
    est = 2/C**2 + 6*(inv+1/C**2)/(C-EPS)**2
    assert variance > F("1e-250") and reflected > F("1e-111")
    assert 1/est > F("2e-250")
    printed = {"2.299188": ("4.01e-7", "7.40e-9", "6.39e-250", "1.67e-111"),
               "2.510363": ("2.09e-7", "2.14e-9", "1.53e-249", "1.45e-109")}
    assert all(value > F(threshold) for value, threshold in
               zip((c1, mu, variance, reflected), printed[beta]))
    print(beta, "T, T1, E|q.e|, E r, C1, mu =",
          *(format(float(v), ".8g") for v in (T,T1,x,r,c1,mu)))
    print("  J, B1, B2 ~", *(format(float(v), ".8g") for v in (J,B1,B2)))
    print("  certified expressions for variance, reflection, two-column projection ~",
          *(format(float(v), ".8g") for v in (variance,reflected,1/est)))


def negative_control():
    # A biased past on two spins. Dropping 1/p_- creates a constant response.
    a, c = F(1,2), F(3,4)
    for y in (-1,1):
        for corrected in (False,True):
            val = sum((1+a*x*y)*(1+c*x)*(x/a)/(1+c*x if corrected else 1)
                      for x in (-1,1))/2
            assert val == (y if corrected else y+c/a)
    print("two-spin control: omitting 1/p_- adds a spurious constant 3/2")


if __name__ == "__main__":
    geometry()
    contour()
    leakage()
    coeffs = harmonics()
    for coupling in ("2.299188", "2.510363"):
        row(coupling, coeffs)
    negative_control()
