#!/usr/bin/env python3
"""第 134 轮的只读复算。有限样本不承担极限和原历史假设。"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import product
from math import comb, cos, exp, factorial, fsum, gcd, hypot, log, log1p, pi, sqrt, tanh
from pathlib import Path
import re

COUNT = 0
ERR = 0.0


def require(test):
    global COUNT
    assert test
    COUNT += 1


def near(a, b, tol=2e-11):
    global ERR
    error = abs(float(a - b)) / max(1.0, abs(float(a)), abs(float(b)))
    ERR = max(ERR, error)
    assert error < tol, (a, b, error)
    require(True)


def references():
    doc = Path(__file__).with_name("README.md")
    content = doc.read_text(encoding="utf-8")
    require(sorted(map(int, re.findall(r"\\tag\{DL([0-9]+)\}", content))) == list(range(1, 32)))
    for name in re.findall(r"\]\(([^)]+)\)", content):
        require((doc.parent / name).is_file())


def seams():
    for d in range(1, 32):
        for a in range(d):
            if gcd(a, d) != 1:
                continue
            for n in (3, 7, 51):
                q = d*n + (-pow(a, -1, d)) % d if d > 1 else n
                b = (a*q + 1)//d
                require(b*d - a*q == 1)
                require(Q(b, q) == Q(a, d) + Q(1, q*d))
                require(gcd(b, q) == 1)
                # The given time and space columns become a time seam d/q
                # and a space period qt. The spectator components are ratios.
                t, length = Q(5, 7), Q(23, 4)
                T = (t, Q(b, q)*length, Q(5, q), Q(-7, q))
                X = (0, length, 0, 0)
                newspace = tuple(q*x - b*y for x, y in zip(T, X))
                newtime = tuple(d*x - a*y for x, y in zip(T, X))
                require(newspace == (q*t, 0, 5, -7))
                require(newtime == (d*t, length/q, Q(5*d, q), Q(-7*d, q)))
                require(d*t == newspace[0]*Q(d, q))
    for q in (31, 82, 211):
        for l in range(-16, 17):
            x = Q(79, 31)
            t = x/(q+l)
            y = x*(1-Q(l, q))
            h = -y*l/(q*q-l*l)
            u, v = t+h, h-t
            require(u == x*(q-l)/(q*(q+l)))
            require(v == -x/q)
            require(y - (q+l)*u == 0 and y - (q+l)*v == 2*x)
    for k in range(33):
        diff = sum((-1)**(16+l)*comb(32, 16+l)*l**k for l in range(-16, 17))
        require(diff == (0 if k < 32 else factorial(32)))


def arithmetic():
    # One primitive row h, mass a>0. Check each independent scaled copy J.
    for j in range(1, 81):
        ds = [d for d in range(1, j+1) if j % d == 0]
        for m in range(-32, 33):
            lhs = Q(0)
            for d in ds:
                c = round(fsum(cos(2*pi*a*m/d) for a in range(d) if gcd(a, d) == 1))
                lhs += Q(c, d**4*(j//d)**4)
            require(lhs == (Q(1, j**3) if m % j == 0 else Q(0)))
    for ratio in (Q(1, 2), Q(1, 3), Q(7, 8)):
        for length, tau in product((4, 120, 325), (Q(1, 2), Q(1, 1024))):
            r = (length - tau)/(ratio*length - tau)
            require(r*ratio - 1 == (1 - ratio)*tau/(ratio*length - tau))
            for b in (Q(-1, 8), Q(0), Q(3, 5), Q(12)):
                q, base = Q(1, 9), Q(4, 17)
                a = r*(ratio*b + q*ratio*length + base) - (q*length + base)
                require(a - b == (r*ratio - 1)*(b + q*length) + (r-1)*base)


def simpson(f, a, b, half=4096):
    h = (b - a)/(2*half)
    return h/3*(f(a) + f(b) + fsum((2 if i % 2 == 0 else 4)*f(a+h*i)
                                  for i in range(1, 2*half)))


def heat(mass, p, t):
    energy = hypot(mass, p)
    return 2*(energy+1/t)*exp(-t*energy)


def fourier():
    for d, t, p, mass in product((1, 2, 5), (0.8, 1.62), (-1.3, 0, 0.7), (0., 1.1)):
        near(heat(mass, p/d, d*t)/d**3, heat(d*mass, p, t)/d**4)
        for s in (0., 0.5, 2.2):
            radius = hypot(t, s)
            direct = simpson(lambda z: 2*cos(d*s*z)*heat(mass, z, d*t), 0, 60/d)
            radial = t*t/radius**2*simpson(lambda z: 2*heat(mass, z, d*radius), 0, 60/d)
            near(direct, radial, 2e-9)
    # The zero-mass transform is explicit. Periodize by integrating to
    # several whole wavelengths; this check includes the Fourier 2 pi.
    for d in (1, 2, 4):
        t = 1.25
        for p in (0.5, 1.5, 3.0):
            f = lambda s: cos(p*s)*8*t*t/((t*t+s*s)**2*d**4)
            rhs = simpson(f, 0, 256*pi, 32768)/pi
            near(rhs, heat(0, p, t)/d**4, 4e-11)


def interpolate():
    # Exact 31st-degree evaluation at non-grid centers.
    for center in (Q(-1, 3), Q(7, 12), Q(91, 100)):
        nodes = list(range(-15, 17))
        weights = []
        for j in nodes:
            weight = Q(1)
            for k in nodes:
                if j != k:
                    weight *= (center-k)/(j-k)
            weights.append(weight)
        for k in range(32):
            require(sum(w*j**k for w, j in zip(weights, nodes)) == center**k)
    for L in (2**12, 2**16, 2**24):
        for u in (2, 4, 8):
            delta = 1/(L*u**0.25)
            if u > L**(4/9)/4:
                continue
            for alpha in (sqrt(2)-1, sqrt(3)-1):
                def distance(t):
                    return abs(t-round(t))
                in_arc = any(distance(alpha*d) <= 400*u/L for d in range(1, int(u**1.25)+1))
                if in_arc:
                    continue
                last = None
                for k in range(1, 33):
                    point = alpha + 8*k*delta
                    approx = Q(point).limit_denominator(L//u)
                    require(approx.denominator > u**1.25)
                    require(abs(float(approx)-point) <= delta)
                    if last is not None:
                        require(float(approx - last) >= 6*delta)
                    last = approx


def transport():
    # Discrete check of both signs, including negative unshifted energies.
    for u, v, t in product((-0.1, 0, 0.1, 1.3), (-0.08, 0, 0.4, 2.4), (1, 2, 4)):
        g = lambda x: exp(-t*x)*(1-exp(-x))**2
        diff = fsum((-1)**j*comb(2, j)*(exp(-(t+j)*u)-exp(-(t+j)*v))/(t+j)
                    for j in range(3))
        near(simpson(g, u, v, 1024), diff, 3e-11)
        require(diff*(v-u) >= -1e-15)
    # An atom in mass squared includes both the threshold and a continuous part.
    for mass, t, s in product((0.75, 1., 2.3), (1., 1.75), (0.25, 0.5, 0.75)):
        def weighted(x):
            return exp(-t*x)*(1-exp(-x))**2*2*x
        area = simpson(weighted, mass, 60) - s*s*simpson(weighted, mass/s, 60)
        rhs = fsum((-1)**j*comb(2, j)*(heat(mass, 0, t+j)-s*heat(mass, 0, (t+j)/s))/(t+j)
                    for j in range(3))
        near(area, rhs, 7e-10)
        require(rhs > 0)
    with localcontext() as ctx:
        ctx.prec = 76
        errors = []
        for L in (8, 16, 32, 64, 128, 256):
            n = L**6
            # A common volume sector, and a separate linear contribution.
            # These are algebraic heat tables only.
            def sample(x):
                v = D(x)/L**3
                return ((n//2, v), (n//2, -v), (x, D(1)))
            def inverse(x, r, normalized):
                def trace(j):
                    return sum(c*(-j*a).exp() for c, a in sample(x))
                z = trace(1) if normalized else D(1)
                return (trace(r)/z**r)**2 / (trace(2*r)/z**(2*r))
            def read(norm):
                return (inverse(L, 1, norm) - inverse(L//2, 2, norm))/L
            ref = 2*(-D(1)).exp()-2*(-D(2)).exp()+(-D(4)).exp()/2
            require(abs(read(False)-read(True)) < D("1e-55"))
            require(ref > 0)
            errors.append(abs(read(True)-ref))
            def phi(x):
                return (-x).exp()-(-2*x).exp()+(-3*x).exp()/3
            # A reversed pair per unit of second moment has no rank cost.
            a, b = D(1)/L**2+D(1)/L**4, D(1)/L**2
            cost = n*(phi(b)-phi(a))/L
            require(0 <= cost < D(2)/L**3)
        require(all(x > y > 0 for x, y in zip(errors, errors[1:])))
        require(errors[-1] < D("1e-6"))
        print(f"DL28 inverse purity at L=256, absolute error {errors[-1]:.3E}")


def projected():
    # For a point mass, the "2,-1" linearization can be evaluated
    # on either side of the threshold without numerical cancellation.
    for mass, p, s in product((0.2, 0.6, 2.), (0, 0.4, 1.2), (0.5, 0.75)):
        a, b = hypot(mass, p), hypot(mass, p/s)/s
        def difference(t):
            return heat(mass, p, t)-s*heat(mass, p/s, t/s)
        left = 2*difference(1)-difference(2)
        integrand = lambda u: 4*u*(exp(-u)-exp(-2*u))
        right = simpson(integrand, a, 52) - s*s*simpson(integrand, b, 52)
        require(left > 0)
        near(left, right, 1e-10)
    # DL30 for one periodized massless center. The grid can be coarser,
    # comparable to, or finer than a resolved peak. Include the phase of
    # the rational center even when it is strictly between grid nodes.
    for d, a in ((1, 0), (3, 1), (7, 3)):
        for L, D0 in ((30, 4), (30, 29), (30, 30), (30, 89)):
            t = 1.21
            def sample(n):
                s = L*(n/D0-a/d)
                return 8*t*t/((t*t+s*s)**2*d**4)
            left = L/(2*pi*D0)*fsum(sample(n) for n in range(-20000, 20001))
            right = fsum(cos(2*pi*k*D0*a/d)*heat(0, 2*pi*k*D0/L, t)/d**4
                         for k in range(-160, 161))
            near(left, right, 5e-11)
    # Same congruence projection in both boxes gives termwise
    # positivity. The terms of bounded physical momentum survive.
    for L, D0 in ((10, 1), (10, 10), (50, 7), (50, 77)):
        def one(k):
            p = 2*pi*k*D0/L
            f = lambda t: heat(1.25, p, t)-heat(1.25, 2*p, 2*t)/2
            return 2*f(1)-f(2)
        terms = [one(k) for k in range(-200, 201)]
        require(min(terms) >= 0)
        require(fsum(terms) >= one(0))
    # Shifted grids, both when a reduced center is a node and when
    # it is strictly between nodes. Check the character projection.
    for d, m in product((3, 9, 32, 127), range(-260, 261)):
        near(fsum(cos(2*pi*j*m/d) for j in range(d))/d, int(m % d == 0))
    for d, L, u in product((64, 137), (101, 499, 2017), (1, 2)):
        for shift in (Q(0), Q(1, 11)):
            for j in range(1, 6):
                for a in range(j):
                    radius = Q(u, L*j)
                    hits = sum(abs(alpha-round(alpha)) <= radius
                               for k in range(d)
                               for alpha in (Q(k, d)+shift-Q(a, j),))
                    require(abs(hits-2*radius*d) <= 1)


def controls():
    v1 = 1/tanh(pi/32)
    v3 = 1/tanh(3*pi/32)
    k = 2*sqrt(v1*v3)/(v1+v3)
    require(0 < k**6 < k**2 < 1)
    def theta(s):
        return (1 + 2*fsum(exp(-pi*j*j*max(s, 1/s)) for j in range(1, 9)))/sqrt(min(s, 1))
    def oscillators(t, sizes):
        return -6*fsum(log1p(-exp(-2*pi*t*sqrt(sum((j/a)**2 for a, j in zip(sizes, vec)))))
                       for vec in product(range(-7, 8), repeat=len(sizes)) if any(vec))
    g = 1.13
    for Y, Z, square in ((96, 1, True), (1, 2, False), (1, 1, False)):
        samples = []
        x = 96
        for rho in (1, 2, 3):
            flux = 3*fsum(log(theta(rho*g**k*a*a/(Y*Z))) for k in (-2, 2) for a in (x, Y, Z))
            box = oscillators(rho*x, (x, Y, Z)) + flux
            if square:
                limit = 3*log(x/(rho*Z)) + oscillators(rho, (1, 1))
            else:
                limit = oscillators(rho, (1,)) + 3*fsum(
                    log(theta(rho*g**k*z)) for k in (-2, 2) for z in (Y/Z, Z/Y))
            near(box, limit)
            samples.append(box)
        require(samples[0]+samples[2]-2*samples[1] > 0)
    for gap in (0.2, 1., 4.):
        z = [1+3*exp(-gap*t) for t in (1, 2, 3)]
        require(z[0]*z[2] > z[1]**2)
    for beta in (0.1, 0.22, 0.4):
        # The ferromagnetic one-bond determinant stays positive with fields.
        for field in (-4*beta, 0, 2*beta, 4*beta):
            diag = exp(beta+field)*exp(beta-field)
            off = exp(-beta+field)*exp(-beta-field)
            require(diag > off)
            near(diag - off, exp(2*beta)-exp(-2*beta))


if __name__ == "__main__":
    references()
    seams()
    arithmetic()
    fourier()
    interpolate()
    transport()
    projected()
    controls()
    print(f"physical-dilation134 passed {COUNT} checks, maximum scaled error {ERR:.3e}")

