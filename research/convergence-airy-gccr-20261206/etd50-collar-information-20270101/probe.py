"""P1-P4. No production sampler. Prefixes are drawn from the long circle."""
from fractions import Fraction as Q
from math import exp, log, sqrt, factorial, comb, pi, isfinite
from itertools import product


def rational(x):
    if type(x) not in (int, Q, str):
        raise ValueError("rational inputs required")
    return Q(x)


def steps(V, beta):
    beta = rational(beta)
    if type(V) is not int or V <= 0 or beta <= 0:
        raise ValueError("positive volume and coupling required")
    return 12 * V * (-(-beta.numerator // beta.denominator))


def cost(V, beta, low, high):
    """Simultaneous interval on population B, including all systematic errors."""
    n = steps(V, beta)
    l, h = rational(low), rational(high)
    if not 0 <= l <= h <= 1:
        raise ValueError("B must be in [0,1]")
    return n*l, 74*n*h


def degree(n, tol):
    """Smallest d>=3 with 3 n sqrt(R_d) <= tol. Bound applies to NB."""
    tol = rational(tol)
    if type(n) is not int or n < 1 or tol <= 0:
        raise ValueError("positive n and tolerance required")
    d = 3
    while 9*n*n * Q(4**(d+1), factorial(d+1)) * Q(d+2, d-2) > tol**2:
        d += 1
    return d, comb(d+4, 4)


def score(labels):
    a = tuple(labels)
    d = len(a)
    if d < 2 or any(type(x) != int or x not in (-1, 1) for x in a):
        raise ValueError("need at least two independent signs")
    return Q(sum(a)**2-d, d*(d-1))


def log_accept(z, c):
    z, c = tuple(z), tuple(c)
    if len(z) != 4 or len(c) != 4 or not all(isfinite(x) for x in z+c):
        raise ValueError("expected two finite 4-vectors")
    if sum(x*x for x in c) > 4:
        raise ValueError("center outside radius two")
    return min(0., (max(sqrt(sum(x*x for x in z))-2, 0)**2
                    - sum((x-y)**2 for x, y in zip(z, c)))/2)


def probe(z, draw_center, rng, d=2):
    """draw_center(sign) independently samples the conditional center at h,i."""
    if type(d) is not int or d < 2:
        raise ValueError("need at least two labels")
    z = tuple(z)
    labels = []
    while len(labels) < d:
        sign = rng.choice((-1, 1))
        a = log_accept(z, draw_center(sign))
        if rng.random() < exp(a):
            labels.append(sign)
    return score(labels)


def tests():
    for d in (2, 3, 6):
        for prob in (Q(0), Q(1, 2), Q(3, 7), Q(1)):
            r = 2*prob-1
            x = y = Q(0)
            for a in product((-1, 1), repeat=d):
                p = prob**a.count(1)*(1-prob)**a.count(-1)
                x += p*score(a)
                y += p*(score(a)-r*r)**2
            assert x == r*r
            assert y == 4*r*r*(1-r*r)/d+2*(1-r*r)**2/(d*(d-1))
    print("P3 exact conditional label moments: 12 cases PASS")
    # Collinear four-dimensional mixtures. Other coordinates cancel.
    for a,b in ((0,1),(.51,.49),(.5,.9),(.02,.97)):
        T = K = second = 0.
        for i in range(-14000,14001):
            z = i/1000
            v = exp(-(z+2)**2/2)
            w = exp(-(z-2)**2/2)
            p,q = ((c*v+(1-c)*w)/sqrt(2*pi) for c in (a,b))
            A = 2*(p*log(p/q)-p+q)/(p+q)
            T += (p-q)**2/(p+q)/2000
            K += (p+q)*A/2000
            second += (p+q)*A**2/2000
            if i % 500 == 0:
                f,g = (exp(log_accept((z,0,0,0),(c,0,0,0))) for c in (-2,2))
                assert abs(f/(f+g)-v/(v+w)) < 1.e-11
        assert T <= K <= 74*T and second <= 1892*T
        print("P2 float mixture T, KL, E[A^2]", *(round(x,9) for x in (T,K,second)))
    n = steps(32**3, "23/10")
    assert cost(32**3, "23/10", 0, Q(1,n)) == (0,74)
    print("P4 example N, d, terms at NB truncation 1/100:",n,*degree(n,"1/100"))
    for fn in (lambda: cost(1,2,0.1,1), lambda: score((0,1)), lambda: steps(0,1),
               lambda: log_accept((1,0,0,0),(2,1,0,0)), lambda: degree(1,0)):
        try:
            fn()
        except ValueError:
            continue
        raise AssertionError("input accepted")


if __name__ == "__main__":
    tests()
