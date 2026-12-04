"""Certified longitudinal-orbit rows and two finite four-dimensional Maxwell checks."""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial


SCALE = 2**154


@dataclass(frozen=True)
class Box:
    """Closed interval with integer endpoints in units of 2^-154."""
    lo: int
    hi: int

    def __add__(self, other):
        return Box(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Box(min(products)//SCALE, -((-max(products))//SCALE))


def box(number):
    value = F(number) * SCALE
    return Box(value.numerator//value.denominator, -((-value.numerator)//value.denominator))


ZERO, ONE = box(0), box(1)


@lru_cache(None)
def log_unit(q):
    assert 1 <= q <= 2
    t = box((q-1)/(q+1))
    square, term, total = t*t, t, ZERO
    for j in range(50):
        total = total + term*box(F(2, 2*j+1))
        term = term*square
    tail = F(2, 101) * F(1, 3)**101 / (1-F(1, 9))
    return total + Box(0, box(tail).hi)


@lru_cache(None)
def logarithm(q):
    q = F(q)
    if q < 1:
        assert q > 0
        return -logarithm(1/q)
    k = 0
    while q > 2:
        q /= 2
        k += 1
    return log_unit(q) + box(k)*log_unit(F(2))


def euler_constant():
    n = 512
    upper = box(sum(F(1, j) for j in range(1, n+1)) - F(1, 2*n) + F(1, 12*n*n)) - logarithm(n)
    # U_n above decreases to gamma; U_n-1/(120n^4) increases to gamma.
    # In x=1/n the derivatives of their n-to-(n+1) differences are
    # x^4/(6(1+x)^3) and -x^6(x^2+5x+5)/(30(1+x)^5), respectively.
    return Box((upper-box(F(1, 120*n**4))).lo, upper.hi)


GAMMA = euler_constant()
SIMPLE = (1, -1)
WEAK = (1, -45, 300, -256)
POINT = (1,)
ORDER = 26


def kernel_rows(time, sites, distance, step):
    """Squared Euclidean separations in units of h^2 and their signed weights."""
    weights = Counter()
    for i, a in enumerate(time, 1):
        for j, b in enumerate(time, 1):
            for k, c in enumerate(sites):
                for l, d in enumerate(sites):
                    n = (i+j+step)**2 + (distance*(k-l))**2
                    weights[n] += a*b*c*d
    return weights


def difference(time, sites, distance, q):
    weights = kernel_rows(time, sites, distance, 1)
    for n, value in kernel_rows(time, sites, distance, 0).items():
        weights[n] -= q*value
    return weights


def expansion(weights):
    """Sum b_n K0(x sqrt(n)) = P(u) + (-u log u) Q(u) + error, u=x^2/4."""
    assert sum(weights.values()) == 0 and 1 <= min(weights) and max(weights) <= 120
    poly, log_poly = [], []
    harmonic = F(0)
    for k in range(ORDER+1):
        if k:
            harmonic += F(1, k)
        coeffs = {n: F(b*n**k, factorial(k)**2) for n, b in weights.items()}
        moment = box(sum(coeffs.values()))
        log_moment = sum((box(c/2)*logarithm(n) for n, c in coeffs.items()), ZERO)
        poly.append((box(harmonic)-GAMMA)*moment - log_moment)
        if k:
            log_poly.append(box(F(1, 2))*moment)
    # u<=1/10. For k>=27, both u^k and -u^k log(u) increase on this range.
    # At u=1/10 the sum of constant/log absolute coefficients is < k+6.
    # Each remaining bound is at most half its predecessor.
    k = ORDER+1
    tail = F(2*(k+6)*12**k, factorial(k)**2)*sum(abs(b) for b in weights.values())
    return poly, log_poly, box(tail).hi


def evaluate_poly(coefficients, u):
    value = ZERO
    for c in reversed(coefficients):
        value = value*u + c
    return value


@lru_cache(None)
def u_log_u(u):
    return -box(u)*logarithm(u) if u else ZERO


def evaluate(series, a, b):
    lo, hi = a*a/4, b*b/4
    assert 0 <= lo <= hi <= F(1, 10)
    u = Box(box(lo).lo, box(hi).hi)
    v = Box(u_log_u(lo).lo, u_log_u(hi).hi)
    p, q, tail = series
    return evaluate_poly(p, u) + v*evaluate_poly(q, u) + Box(-tail, tail)


def negative_on(series, lo, hi, maxdepth=35):
    p, q, tail = series
    dp = [box(k)*p[k] for k in range(1, len(p))]
    dq = [box(k)*q[k] for k in range(1, len(q))]
    pending = [(F(lo), F(hi), 0)]
    count = 0
    while pending:
        a, b, depth = pending.pop()
        if evaluate(series, a, b).hi < 0:
            count += 1
            continue
        if a > 0:
            left, right = a*a/4, b*b/4
            center = (left+right)/2
            u = Box(box(left).lo, box(right).hi)
            v = Box(u_log_u(left).lo, u_log_u(right).hi)
            dv = -Box(logarithm(left).lo, logarithm(right).hi) - ONE
            derivative = evaluate_poly(dp, u) + v*evaluate_poly(dq, u) + dv*evaluate_poly(q, u)
            value = evaluate_poly(p, box(center)) + u_log_u(center)*evaluate_poly(q, box(center))
            if (value + (u-box(center))*derivative + Box(-tail, tail)).hi < 0:
                count += 1
                continue
        assert depth < maxdepth, (a, b)
        mid = (a+b)/2
        pending.extend([(a, mid, depth+1), (mid, b, depth+1)])
    return count


def ratio_at(time, sites, distance, x, lo, hi):
    for q, direction in ((F(lo), 1), (F(hi), -1)):
        value = evaluate(expansion(difference(time, sites, distance, q)), F(x), F(x))
        assert value.lo > 0 if direction == 1 else value.hi < 0, (time, sites, x, q)


def orbit_checks():
    cutoff = F(3, 5)
    # Beyond .6, R(x) <= exp(-x) < .56.
    assert 1+cutoff+cutoff**2/2+cutoff**3/6 > F(25, 14)
    for time, sites, d, upper in [
        (SIMPLE, POINT, 0, F(".555")), (WEAK, POINT, 0, F(".785"))
    ]:
        # For .555, the four-term exponential lower bound already exceeds 1/.555.
        assert 1+cutoff+cutoff**2/2+cutoff**3/6 > 1/upper
        panels = negative_on(expansion(difference(time, sites, d, upper)), 0, cutoff)
        print(f"Universal R < {float(upper):g}, {panels} certified intervals")
    ratio_at(SIMPLE, POINT, 0, 0, ".5479440", ".5479442")
    ratio_at(WEAK, POINT, 0, 0, ".7804860", ".7804861")
    ratio_at(WEAK, POINT, 0, ".04", ".7843106", ".7843108")
    ratio_at(WEAK, POINT, 0, ".04062", ".78431202", ".78431204")
    negative_on(expansion(difference(WEAK, POINT, 0, F(".78431204"))), 0, F(".3"))
    ratio_at(WEAK, (1, 1), 6, 0, ".8421688", ".8421689")
    ratio_at(SIMPLE, (3, 4, 4, 3), F(9, 4), 0, ".7524366", ".7524368")
    for time, sites, d, left, right in [
        (WEAK, POINT, 0, ".15437", ".15438"),
        (WEAK, (1, 1), 6, ".22790", ".22791"),
        (SIMPLE, (3, 4, 4, 3), F(9, 4), ".11429", ".11430"),
    ]:
        row = expansion(difference(time, sites, d, F(3, 4)))
        assert evaluate(row, F(left), F(left)).lo > 0
        # exp(-x) < 3/4 past .3.
        assert 1+F(3, 10)+F(3, 10)**2/2 > F(4, 3)
        panels = negative_on(row, right, F(3, 10))
        print(f"Rightmost 3/4 crossing in ({left}, {right}), {panels} intervals above")
    p, q, tail = expansion(difference(WEAK, POINT, 0, F(3, 4)))
    minus_p = [-coefficient for coefficient in p]
    minus_p[0] = minus_p[0] + box(9)
    negative_on((minus_p, [-coefficient for coefficient in q], tail), ".12", ".13")


def maxwell():
    """A finite axial stencil, with every entry evaluated at its actual separation."""
    n, alpha, scale = 38, 10, F(13, 5)
    grid = 4*n
    # L_n^(alpha)(scale*grid*(1-z)), normalized to 1 at z=1.
    laguerre = [F(comb(n+alpha, n-j), factorial(j)*comb(n+alpha, n)) *
                (-scale*grid)**j for j in range(n+1)]
    coefficients = [(-1)**i*sum(laguerre[j]*comb(j, i) for j in range(i, n+1))
                    for i in range(n+1)]
    assert sum(coefficients) == 1
    times = Counter()
    for i, a in enumerate(WEAK, 1):
        for j, b in enumerate(WEAK, 1):
            times[i+j] += a*b
    def moment(sites, step):
        return sum(c*e*w*F(grid**8, ((k+step)*grid+i+j)**8)
                   for i, c in enumerate(sites) for j, e in enumerate(sites)
                   for k, w in times.items())
    a, b = moment(coefficients, 0), moment(coefficients, 1)
    assert F(".7547875") < b/a < F(".7547876")
    assert F("4.4649e-13") < b-F(".7547")*a < F("4.4650e-13")
    assert F(".2502701") < moment([1], 1)/moment([1], 0) < F(".2502702")
    # Worst error in each bare pair compatible with the verified positive margin.
    norm = sum(abs(c) for c in coefficients) * sum(abs(w) for w in WEAK)
    error = (b-F(3, 4)*a)/(F(7, 4)*norm**2)
    assert F("3.4712e-126") < error < F("3.4714e-126")
    low = F(11, 101**8)-F(10, 100**8)
    assert F("1.5831e-17") < low < F("1.5832e-17")
    assert F(3, 4)*602**2*F("5.39e-11")**2 < 50*low
    print(f"Maxwell point {float(moment([1], 1)/moment([1], 0)):.10f}, "
          f"39 axial preparations {float(b/a):.10f}, per-pair tolerance {float(error):.5e}")


def trace_transfer():
    # On the azimuthal circle <cos^2(2phi)> = 1/2. On the sphere cos(theta)
    # is uniform on [-1,1]; p1^2-p2^2 contributes (1-u^2) cos(2phi).
    azimuth = F(1, 2)
    sphere = azimuth * (1 - 2*F(1, 3) + F(1, 5))
    assert sphere == F(4, 15)
    assert 4*9*sphere/9 == F(16, 15)
    lower, upper, cutoff = F(".12"), F(".13"), F(".10")
    weight = azimuth*((lower/cutoff)**2-1)**2/9
    assert weight == F(121, 11250)
    assert 9*10000*(upper**2-lower**2)*weight/2 == F("1.21")
    assert F(".15831") < 11*F(100, 101)**8-10 < F(".15832")


if __name__ == "__main__":
    orbit_checks()
    trace_transfer()
    maxwell()
