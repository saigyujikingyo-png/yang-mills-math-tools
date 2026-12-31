"""Finite checks for Entropy.md. Run with python3 -IB check.py."""
from collections import Counter
from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import ceil, cos, e, fsum, log, pi, sin
from random import Random


counts = Counter()


def verify(group, condition):
    if not condition:
        raise ArithmeticError((group, counts))
    counts[group] += 1


def log_interval(x):
    """atanh series for x >= 1, including a geometric bound on its tail."""
    t = (x - 1) / (x + 1)
    verify("log_argument", 0 <= t < F(1, 2))
    low = sum(2 * t**j / j for j in range(1, 64, 2))
    return low, low + 2 * t**65 / (65 * (1 - t*t))


def verify_degree_three():
    def polynomial(r):
        return r**3 - 6*r*r + 3*r + 6

    low, high = F(3, 2), F(8, 5)
    for _ in range(48):
        mid = (low + high)/2
        if polynomial(mid) > 0:
            low = mid
        else:
            high = mid
        verify("root_bracket", polynomial(low) > 0 > polynomial(high))
    # A4 = log(8 (1+r^2)) - (1+3r^2+r^3/3)/(1+r^2).
    lower2, upper2 = log_interval(F(2))
    lower = 4*lower2 + log_interval((1+low**2)/2)[0]
    upper = 4*upper2 + log_interval((1+high**2)/2)[1]
    lower -= (1+3*high**2+high**3/3)/(1+low**2)
    upper -= (1+3*low**2+low**3/3)/(1+high**2)
    verify("A4", F("0.52693303") < lower < upper < F("0.52693304"))
    verify("E5", 2*(F(1, 2)+F(2, 81)+F(3, 4)+F(4, 9)) < 4)
    return (float(lower)+float(upper))/2


# Exact rational complex arithmetic for (E6), including collisions of roots.
def add(*zs):
    return sum(a for a, _ in zs), sum(b for _, b in zs)


def mul(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def conjugate(z):
    return z[0], -z[1]


def power(z, n):
    return (F(1), F(0)) if not n else mul(z, power(z, n-1))


def formula(roots):
    poly = [(F(1), F(0))]
    for x, y in roots:
        shifted = [mul((-x, -y), v) for v in poly]
        poly = [add(v, w) for v, w in zip(poly+[(0, 0)], [(0, 0)]+shifted)]
    z = sum(x*x+y*y for x, y in poly)
    real_sum = F(0)
    for j in range(1, len(poly)):
        c = add(*(mul(v, conjugate(w)) for v, w in zip(poly[j:], poly)))
        p = add(*(power(r, j) for r in roots))
        real_sum += mul(conjugate(c), p)[0]/j
    return z, -2*real_sum/z


def verify_exact_roots():
    points = [((1-t*t)/(1+t*t), 2*t/(1+t*t))
              for t in (F(j, 7) for j in range(-11, 12))]
    points.append((F(-1), F(0)))
    for u in points:
        verify("N2", formula([u]) == (2, 1))
        d = u[0]**2 + F(1, 2)
        verify("N3", formula([u, conjugate(u)]) == (4*d, 3-1/d))
    for u, v in product(points, repeat=2):
        roots = [u, v, conjugate(mul(u, v))]
        s = add(*roots)
        t = mul(s, conjugate(s))[0]
        cubic = power(s, 3)[0]
        verify("N4", formula(roots) ==
               (2*(1+t), (1+3*t+cubic/3)/(1+t)) and cubic**2 <= t**3)


def phase(x):
    return exp(2j*pi*x)


def eta(x):
    return -x*log(x) if x > 0 else 0.0


def verify_quadrature():
    rng = Random(481)
    for d in range(1, 8):
        for mode in range(3):
            angles = ([0.125]*d if mode == 0 else
                      [k/d for k in range(d)] if mode == 1 else
                      [rng.random() for _ in range(d)])
            roots = [phase(a) for a in angles]
            poly = [1]
            for r in roots:
                poly = [a-r*b for a, b in zip(poly+[0], [0]+poly)]
            z = fsum(abs(v)**2 for v in poly)
            value = -log(z)
            for j in range(1, d+1):
                c = sum(v*w.conjugate() for v, w in zip(poly[j:], poly))
                value -= 2*(c.conjugate()*sum(u**j for u in roots)).real/(z*j)
            n = 8192
            samples = []
            for k in range(n):
                u = phase((k+0.5)/n)
                p = 1.0
                for r in roots:
                    p *= abs(1-r*u)**2
                samples.append(p/z)
            verify("E6_samples", abs(value+fsum(map(eta, samples))/n) < 2e-8)


def check_fold(y, n, band, lower):
    q = int(n*y/band)
    length = q/y
    cells = ceil(length)
    tau = (pi/2)**2
    weights = [0.75-1e-12, 0.25, 1e-12]
    deficit = tv = 0
    for kind, weight in enumerate(weights):
        if kind == 0:
            # An exact nonnegative degree-one polynomial, split across copies.
            p = [(1+0.97*cos(2*pi*(k+0.4)/q))/q for k in range(q)]
            atoms = [(k-q, a/4) for k, a in enumerate(p)]
            atoms += [(k+2*q, 3*a/4) for k, a in enumerate(p)]
        elif kind == 1:
            atoms = [(-q-4, 0.25), (-2, 0.25), (q+1, 0.5)]
        else:
            atoms = [(2*q+1, 1.0)]
        p = [0.0]*q
        for k, a in atoms:
            p[k % q] += a
        coeff = []
        for j in range(n):
            # A sampled taper with zero at the edge; only grid values are used.
            cut = min(1., max(0., 4*(float(band)-j/length)))
            coeff.append(cut*sum(a*phase(j*k/q) for k, a in atoms)/length)
        def evaluate(series, u):
            return series[0].real+2*fsum((c*phase(-j*u)).real
                                         for j, c in enumerate(series[1:], 1))

        for k in range(q):
            got = evaluate(coeff, k/q)/y
            direct = fsum(a*(1+2*fsum(
                min(1., max(0., 4*(float(band)-j/length))) *
                cos(2*pi*j*(t-k)/q) for j in range(1, n)))/q
                          for t, a in atoms)
            verify("fold", abs(got-direct) < 1e-12)

        # Enclose the negative part on each interval by linear interpolation.
        second = 2*fsum((2*pi*j)**2*abs(c) for j, c in enumerate(coeff))
        pieces = 32
        costs = []
        for cell in range(cells):
            minimum = min(evaluate(coeff, (cell+r/pieces)/cells)
                          for r in range(pieces+1))
            costs.append(max(0., -minimum+second/(8*(pieces*cells)**2)))
        repaired = []
        extra = tau*fsum(costs)
        for j, c in enumerate(coeff):
            window = tau*max(0., 1-j/length)/length
            shift = sum(a*phase(j*(b+0.5)/cells) for b, a in enumerate(costs))
            repaired.append((c+window*shift)/(1+extra))
        verify("mass", abs(repaired[0]*length-1) < 2e-12)
        sub = 12
        values = [evaluate(repaired, (i+0.5)/(q*sub)) for i in range(q*sub)]
        verify("positive", min(values) >= -2e-12)
        distance = fsum(abs(a-y*p[i//sub]) for i, a in enumerate(values))/(2*y*sub)
        h = fsum(map(eta, values))/(y*sub)
        hp = fsum(map(eta, p))
        loss = distance*log(e*y*length/distance) if distance else 0.
        verify("entropy_split", hp-log(y)+loss >= h-1e-12)
        verify("circle_lower", h >= lower+log(length/n)-1e-10)
        initial = fsum(eta(a) for _, a in atoms)
        verify("coarsen", hp <= initial+1e-12)
        deficit += weight*max(0., log(y)+lower+log(length/n)-initial)
        tv += weight*distance
    verify("weighted", deficit <= tv*log(e*y*length/tv)+1e-12)


def verify_window():
    # Integrate W_R on half-integer translates of the unit cell.
    for r in (2, 4, 8, 12):
        steps = 256
        def kernel(t):
            z = pi*t*r/2
            return 0.75*r*(sin(z)/z if z else 1)**4
        def window(t):
            return fsum(kernel(t-0.5+(i+0.5)/steps)
                        for i in range(steps))/steps
        for k in range(16):
            samples = [window(j+k/16) for j in range(-48, 49)]
            verify("partition", abs(1-fsum(samples)) < 2e-7)
        width = 64
        entropy = fsum(eta(window((i+0.5)/width))
                       for i in range(-8*width, 8*width))/width
        verify("window_entropy", 0 < entropy < 4/r)


if __name__ == "__main__":
    a4 = verify_degree_three()
    verify_exact_roots()
    verify_quadrature()
    minima = {2: log(4)-1, 3: log(12)-2, 4: a4, 7: 0.}
    for y, n, band in product((8, 13, 24), minima, (F(11, 10), F(4, 3), F(2))):
        check_fold(y, n, band, minima[n])
    verify_window()
    print("A4 =", format(a4, ".12f"))
    for key, count in counts.items():
        print(key, count)
    print("total", sum(counts.values()))
