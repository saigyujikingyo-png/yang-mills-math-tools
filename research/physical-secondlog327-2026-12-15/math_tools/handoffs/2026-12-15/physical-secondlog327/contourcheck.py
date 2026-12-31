"""Offline finite checks for Contour.md, Pressure.md and Row.md. Standard library only."""
import cmath
from fractions import Fraction as F
from itertools import combinations
import math
from random import Random
from pathlib import Path

rng = Random(473)


def geometry():
    count = 0
    tau, length = F(37, 43), F(221, 7)
    for q in range(2, 64):
        for p in range(1, q):
            if math.gcd(p, q) != 1:
                continue
            r = pow(p, -1, q)
            m = (1 - r * p) // q
            for n in (0, 1, 4):
                a = (tau, F(p, q)*length, F(n, q))
                b = (F(0), length, F(0))
                c = tuple(q*x-p*y for x, y in zip(a, b))
                d = tuple(r*x+m*y for x, y in zip(a, b))
                assert q*m+r*p == 1
                assert c == (q*tau, 0, n)
                assert d == (r*tau, length/q, F(r*n, q))
                assert c[0]*d[1]-c[1]*d[0] == tau*length
                count += 1
    return count


def residue():
    count = 0
    for p in (2, 3, 5, 7):
        for m in range(2, 9):
            for j in range(2, 15):
                q, r = p*m, p*j
                period = math.lcm(q, r)
                table = [(F(1, 3)+F(a, 7), rng.randrange(1, 9)) for a in range(4)]
                for t in (1, 2, 3):
                    unit = sum(x**t * n for x, n in table)
                    # A constant grid plus arbitrary nodes at multiples of period.
                    extra = F(13, 17)**t
                    f0 = unit * period + extra
                    u = (f0-extra)/q
                    v = (f0-extra)/r
                    assert m*u == j*v and u == v * F(r, q)
                    assert u == unit * len(range(1, period, q))
                    count += 1
    for _ in range(512):
        step = rng.randrange(1, 50)
        n = rng.randrange(3, 50)
        seq = [1+step*(2*n+j) for j in range(n)]
        a = math.lcm(*seq)
        assert a * math.factorial(n-1) % math.prod(seq) == 0
        assert a >= 2**n
        count += 1
    return count


def poly_mul(a, b):
    z = [F(0)]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            z[i+j] += u*v
    return z


def interpolate(points, values):
    # Lagrange interpolation independently of the divided-difference bound.
    out = [F(0)]*len(points)
    for i, x in enumerate(points):
        part = [values[i]]
        for j, y in enumerate(points):
            if i != j:
                part = poly_mul(part, [-y/(x-y), F(1)/(x-y)])
        out = [a+b for a, b in zip(out, part)]
    return out


def moments():
    count = 0
    for n in range(2, 8):
        for _ in range(22):
            x = [F(rng.randrange(1, 22), 23) for _ in range(n)]
            y = x + [F(rng.randrange(1, 22), 23)]
            for nodes in (x, y):
                power = [sum(v**(2*j) for v in nodes) for j in range(n+2)]
                e = [F(1)]
                for j in range(1, n+2):
                    e.append(sum((-1)**(i+1)*power[i]*e[j-i] for i in range(1, j+1))/j)
                    assert e[-1] == sum(math.prod(z)**2 for z in combinations(nodes, j))
                    count += 1
    for t in (2, 5, 10, 15):
        for l in (6, 12, 20):
            nodes = [F(0), F(2), F(7), F(7), F(7)+F(1, 10**t), F(11), F(15)]
            distinct = sorted(set(nodes))
            for j in (0, 1, 2):
                if j == 0:
                    p = interpolate(distinct, [z**(-l//2) if z > 6 else F(0) for z in distinct])
                    p = poly_mul(p, p)
                else:
                    p = interpolate(distinct, [z**(j-l) if z > 6 else F(0) for z in distinct])
                total = sum(a*sum(z**(l+i) for z in nodes) for i, a in enumerate(p))
                assert total == sum(z**j for z in nodes if z > 6)
                count += 1
    return count


def green():
    count = 0
    for k in range(1, 130):
        v = k/8
        def primitive(u):
            return (u*math.log(u*u+v*v)-2*u+2*v*math.atan(u/v))/2
        exact = primitive(3)-primitive(2)-primitive(1)+primitive(0)
        assert exact >= F(1, 5)/(1+v*v)
        numeric = sum(math.log(abs((1+1j*v+t)/(1+1j*v-t)))
                      for t in (1+(j+.5)/600 for j in range(600)))/600
        assert abs(exact-numeric) < 1e-6
        count += 1
    # Fourier inversion of exp(2y)1_{[-1,R]} convolved with a Gaussian.
    for sigma in (.14, .24, .41):
        for bound in (1.0, 2.5, 3.0):
            for x in (0., .7, 1., 2., 3., 4.):
                def kernel(v):
                    z = 2-1j*v
                    return (cmath.exp(z*bound)-cmath.exp(-z))/z * cmath.exp(
                        1j*v*x-(v*sigma)**2/2)
                dv = .05
                total = sum(kernel(j*dv) for j in range(-1800, 1801))*dv/(2*math.pi)
                cdf = lambda y: math.erfc(-(y-x-2*sigma**2)/(sigma*math.sqrt(2)))/2
                expected = math.exp(2*sigma*sigma)*(cdf(bound)-cdf(-1))
                assert abs(math.exp(-2*x)*total-expected) < 1e-10
                count += 1
    for n in range(2, 22):
        for a in range(1, n+1):
            for b in range(n+1):
                ratio = 1-F(1, 9*n)
                assert abs(a-ratio*b) >= F(1, 10*n)
                count += 1
    return count


def pressure():
    count = 0
    for j in (1, 2, 3, 5, 10, 100, 1000):
        def bound(c, d):
            return -math.log(j*(math.exp(-c)+math.exp(-d)-math.exp(-c-d)))/(c*d)
        t = 2*math.log(2*j)
        assert bound(t, t) >= 1/(4*math.log(2*j))
        for c in (.01, .1, .5, 1., 1.5, 3., 6., 12.):
            for d in (.03, .15, .5, 1., 2., 5., 15.):
                g = math.sqrt(c*d)
                assert bound(c, d) <= bound(g, g) + 1e-11
                if j == 1:
                    assert bound(c, d) <= 1+1e-12
                count += 1
    for j in (1, 2):
        for c in (.01, .1, 1., 2., 5., 10.):
            for d in (.01, .05, .1, .2, .4, .8, 1., 2., 5., 10.):
                z = c*math.exp(-d/j)
                scalar = math.exp(z) if j == 1 else 2*math.cosh(z)
                trunc = j*sum(c**(k*j)*math.exp(-k*d)/math.factorial(k*j)
                              for k in range(100//j))
                assert abs(scalar-trunc) <= 2e-13*scalar
                assert j <= scalar <= j*(1+math.expm1(c)*math.exp(-d))+1e-10
                count += 1
    for _ in range(1000):
        start = rng.randrange(50, 500)
        eps = F(rng.randrange(1, 15), 100)
        k = F(rng.randrange(1, 3), 2) - eps
        y = F(start)
        length = F(1)
        for _ in range(9):
            d = rng.randrange(1, 17)
            length *= 1+d/y
            y += k*d
        # Concavity of log(1+kd/L) actually gives (P2) with no step loss.
        assert math.log(y/start) + 1e-13 >= float(k)*math.log(length)
        count += 1
    return count


def doubling():
    count = 0
    for n in range(1, 60):
        H = F(n+2, n+1)
        for k in range(23):
            z = H
            noise = F(1, 10**n)
            for _ in range(n):
                err = F(rng.randrange(-11, 12), 11)*noise
                z = (z+err)/2
                assert z <= H+1
            assert abs(z-H/2**n) <= noise*(1-F(1, 2**n))
            count += 1
    for i in range(101, 181):
        target = F(i, 100)
        for j in range(1, 41):
            x = F(1) + F(j, 10)
            if x <= target**2:
                assert x >= (x/target)**2
            else:
                crossover = F(1) + (target**2-1)*F(j, 40)
                assert target*x/crossover >= x/target
            count += 1
    return count


def endpoint():
    # A finite differentiability analogue of the compact frequency profile.
    count = 0
    for n in (100, 121, 144, 156, 169):
        m = int(n**1.5)
        def shape(k):
            r = math.pi*k/(12*n)
            return (math.sin(r)/r if r else 1.)**12
        traces = [0.]*(2*m+1)
        for j in range(n+1):
            d = 3*n-(2*j-n)
            b = math.comb(n, j)/2**n
            for k in range(m+1):
                cnt = math.floor(math.exp(d)*b*shape(k)/n)
                traces[m+k] += cnt*math.exp(-d)
        traces[:m] = traces[m+1:][::-1]
        assert abs(traces[m]*n - 1) < 1e-12
        for s in (1., 1.25, 2., 3., 6., 10.):
            value = sum(w*math.cos(2*math.pi*(k-m)*s/n) for k, w in enumerate(traces))
            assert abs(value) < 3e-5, (n, s, value)
            count += 1
    return count


if __name__ == '__main__':
    for f in (geometry, residue, moments, green, pressure, doubling, endpoint):
        print(f.__name__, f())
    for path in sorted(Path(__file__).parent.glob('*.md')):
        s = path.read_text()
        assert s.count(r'\(') == s.count(r'\)') and s.count(r'\[') == s.count(r'\]')
    print("OK")
