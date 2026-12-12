"""Rational enclosure of the cubic Green constant. Uses standard library only."""
from fractions import Fraction as F
from math import comb
from decimal import Decimal, localcontext


def multiply(*factors):
    out = [F(1)]
    for factor in factors:
        p = [F(0)] * (len(out) + len(factor) - 1)
        for i, a in enumerate(out):
            for j, b in enumerate(factor):
                p[i+j] += a*b
        out = p
    return out


def add(*vectors):
    p = [F(0)] * max(map(len, vectors))
    for v in vectors:
        for i, a in enumerate(v):
            p[i] += a
    return p


def scale(p, a):
    return [x*a for x in p]


def power(a, k):
    return multiply(*([[a, 1]] * k))


def alpha_pair(s):
    # argument n+s
    return (multiply([2*s-1, 2], [10*s*s - 10*s + 3, 20*s-10, 10]),
            scale(power(s, 3), 18))


def beta_pair(s):
    return (multiply([2*s-1, 2], [2*s-3, 2], [s-1, 1]),
            scale(power(s, 3), 36))


def alpha(n):
    return F((2*n-1)*(10*n*n-10*n+3), 18*n**3)


def beta(n):
    return F((2*n-1)*(2*n-3)*(n-1), 36*n**3)


def fit(k):
    # A common positive denominator for all terms.
    an, ad = alpha_pair(2)
    bn, bd = beta_pair(3)
    y0, y1, y2 = (power(s, k) for s in range(3))
    d = multiply(ad, bd, y0, y1, y2)
    error = scale(d, -1)
    coefficients = []
    for j in range(k+2):
        t0, t1, t2 = (power(s, k+1-j) for s in range(3))
        p = add(multiply(ad, bd, t0, y1, y2),
                multiply(ad, bn, y0, y1, t2),
                scale(multiply(an, bd, y0, t1, y2), -1))
        i = len(d) - 1 - j
        assert not any(p[i+1:])
        assert p[i]
        c = -error[i]/p[i]
        error = add(error, scale(p, c))
        assert not any(error[i:])
        coefficients.append(c)
    assert coefficients[0] == F(9, 4)
    assert all(z >= 0 for z in d) and d[-1] == 648
    return coefficients, error, d


def solve(k=16, n=512):
    assert n >= 10 and k >= 0
    c, e, d = fit(k)

    def g(x):
        return sum(a*F(x)**(1-j) for j, a in enumerate(c))

    epsilon = sum(abs(w)*n**i for i, w in enumerate(e))/(d[-1]*n**(len(d)-1))
    assert 0 <= epsilon < 1
    for j in range(n, n+20):
        r = g(j)-1-alpha(j+2)*g(j+1)+beta(j+3)*g(j+2)
        assert abs(r) <= epsilon
        assert r == (sum(w*j**i for i, w in enumerate(e))/
                     sum(w*j**i for i, w in enumerate(d)))
    p = [F(1), F(1, 6)]
    for j in range(2, n+2):
        p.append(alpha(j)*p[-1]-beta(j)*p[-2])
        if j <= 48:
            a = sum(comb(j, k)**2*comb(2*k, k) for k in range(j+1))
            assert p[j] == F(comb(2*j, j)*a, 36**j)
    partial = sum(p[:n])
    approximation = p[n]*(1-beta(n+2)*g(n+1)) + p[n+1]*g(n)
    assert approximation > 0
    lo = (partial+approximation/(1+epsilon))/6
    hi = (partial+approximation/(1-epsilon))/6
    assert lo <= hi
    return lo, hi, epsilon


def decimals(x, digits):
    with localcontext() as ctx:
        ctx.prec = digits
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def main():
    lo, hi, epsilon = solve()
    lo2, hi2, _ = solve(8, 167)
    assert max(lo, lo2) <= min(hi, hi2)
    assert F(25273, 100000) < lo <= hi < F(25274, 100000)
    lower = F(25273100985866300302600202661357012999250, 10**41)
    upper = F(25273100985866300302600202661357012999262, 10**41)
    assert lower < lo <= hi < upper
    assert hi-lo < F(11, 10**41)
    print("G3 endpoints, rounded", decimals(lo, 50), decimals(hi, 50))
    print("width, rounded", decimals(hi-lo, 6), "relative tail", decimals(epsilon, 6))
    print("SU2 exponent", decimals(3*lo, 40), decimals(3*hi, 40))


if __name__ == "__main__":
    main()
