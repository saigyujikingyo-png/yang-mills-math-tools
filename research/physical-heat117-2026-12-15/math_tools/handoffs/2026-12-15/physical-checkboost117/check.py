"""Local regression checks for CB1--CB55.  Python standard library only."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import cmath
import math
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent
counts = Counter()
errors = {}


def check(label, condition, *data):
    if not condition:
        raise AssertionError((label, *data))
    counts[label] += 1


def close(label, actual, expected, tol=1e-11):
    error = abs(actual - expected) / max(1.0, abs(expected))
    check(label, error < tol, actual, expected, error)
    errors[label] = max(error, errors.get(label, 0.0))


def page():
    text = (HERE / "README.md").read_text(encoding="utf-8")
    numbers = [int(i) for i in re.findall(r"\\tag\{CB(\d+)\}", text)]
    check("page", numbers == list(range(1, 56)), numbers)
    for ref in re.findall(r"\]\(([^\s)]+\.md)\)", text):
        check("page", (HERE / ref).is_file(), ref)
    for start, end in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        check("page", text.count(start) == text.count(end), start)
    check("page", "；" not in text)


def finite_differences():
    # The polynomial part includes a non-integral subtraction and a quadratic.
    roots = (Q(1, 4), Q(9, 10), Q(9, 10), Q(1, 2), Q(127, 128))

    @lru_cache(None)
    def value(t):
        return Q(5, 3) * t**2 - 13 * t - Q(17, 7) + sum(x**t for x in roots)

    for k in range(1, 12):
        coeffs = [Q(1)]
        for n in range(1, 10):
            lhs = sum((-1)**j * math.comb(4*n, j) * value(k*n+j)
                      for j in range(4*n+1))
            transformed = tuple(x**k * (1-x)**4 for x in roots)
            expected = sum(v**n for v in transformed)
            check("CB8-10", lhs == expected, k, n)
            coeffs.append(-sum(coeffs[n-j] * sum(v**j for v in transformed)
                               for j in range(1, n+1)) / n)
        product = [Q(1)]
        for v in transformed:
            product = [a - v*b for a, b in zip(product+[Q(0)], [Q(0)]+product)]
        check("CB8-10", coeffs == product + [Q(0)]*(len(coeffs)-len(product)))
    for x in roots:
        f1 = x*(1-x)**4
        f2 = x*f1
        check("CB11", f2/f1 == x)
    # A non-real input with modulus > 1 violates some large-k disk condition.
    for radius in (1.01, 1.02, 1.1, 1.5):
        for theta in range(20):
            x = cmath.rect(radius, theta*math.pi/10)
            k = math.ceil((math.log(32)-4*math.log(abs(1-x))) / math.log(radius))
            check("CB11", abs(x**max(1, k)*(1-x)**4) > 16)


def geometry():
    for a in range(-10, 11):
        for b in range(-10, 11):
            d = math.gcd(a, b)
            v, w = (b//d, -a//d) if d else (1, 0)
            check("CB12 basis", a*v+b*w == 0 and math.gcd(v, w) == 1)
    # Singular values of the shear and the two area multipliers in CB13.
    for n in range(-50, 51):
        u = n / 100
        s = (math.hypot(2, u) + abs(u)) / 2
        check("CB12-14", 1 <= s <= 2)
        close("CB12-14", s**2 + s**-2, 2 + u**2)
        close("CB12-14", (2*s)*(2/s), 4)
        for v in (Q(1, 32), Q(3, 7), Q(4, 5)):
            check("CB12-14", 4*(v/4) == (4*v)/4 == v)
    # Remove the slanted spatial column by the exact inverse at each residue.
    for d in range(2, 31):
        for a in range(1, d):
            if math.gcd(a, d) != 1:
                continue
            b = pow(a, -1, d)
            ell = (1-a*b)//d
            for j in (-2, 0, 1):
                for c in (Q(-2, 3), Q(0), Q(2, 7)):
                    theta = Q(a, d)*(c+j)
                    check("CB17 shifts", d*theta-a*c == a*j)
                    check("CB17 shifts", b*theta+ell*c == (c+a*b*j)/d)
                    check("CB17 shifts", Q(a*b, d)+ell == Q(1, d))
    for d in range(1, 26):
        for a in range(d):
            if math.gcd(a, d) != 1:
                continue
            b = 0 if d == 1 else pow(a, -1, d)
            ell = (1-a*b)//d
            for lam in (-0.97, -0.5, 0, 0.8, 0.995):
                t, length = 7.5, 71.0
                z = a/d + 1j*lam*t/length
                v = (d*t, length*(d*z-a))
                w = (b*t, length*(b*z+ell))
                r = d*t*math.sqrt(1-lam**2)
                U = t*length/r
                angle = (v[0]*w[0]+v[1]*w[1])/r**2
                close("ZE23", v[0]*w[1]-v[1]*w[0], t*length)
                close("ZE23", angle, b/d+1j*lam*U/r)
                for momentum in (-7, -1, 0, 0.5, 31):
                    mass = 1.75
                    E = math.hypot(momentum, mass)
                    check("CB18-19", U*(E-abs(lam*momentum)) >=
                          mass*length/d*(1-1e-13))
    for power in range(2, 26):
        delta = 2**(-power-3)
        denmax = math.ceil(delta**-0.5)
        for den in (1, max(1, denmax//2), denmax):
            for u in (delta/3, math.sqrt(delta)/den, math.sqrt(delta)/(2*den)):
                v = delta/2
                if u > 1/8:
                    continue
                barrier = 2/math.pi*math.atan(v/u)-v
                check("ZE25", barrier/den >= 0.05*math.sqrt(delta))


def simpson(f, lo, hi, n=4096):
    if n % 2:
        raise ValueError("Simpson integration needs an even panel count")
    h = (hi-lo)/n
    values = ((2 + 2*(i % 2))*f(lo+i*h) for i in range(1, n))
    return (f(lo)+f(hi)+math.fsum(values))*h/3


def bessel_series(v):
    # Sum v^j / (j!(j+1)!) without importing special-function libraries.
    term, terms = 1.0, [1.0]
    for j in range(1, 160):
        term *= v/(j*(j+1))
        terms.append(term)
        if abs(term) < 1e-18:
            return math.fsum(terms)
    raise ArithmeticError("Bessel series did not converge")


def transform():
    for t in (0.6, 1.4, 2.1):
        for E in (1.0, 1.7, 2.5):
            for p in (0.1, 0.25, 0.45):
                for z in (p*p, -p*p):
                    def integrand(u):
                        return (math.exp(-E*u) *
                                bessel_series(z*(u*u-t*t)/4))

                    value = math.exp(-E*t) + z*t/2 * simpson(
                        integrand, t, t+52/(E-abs(p)), n=16384)
                    close("CB24-25", value, math.exp(-t*math.sqrt(E*E-z)),
                          tol=2e-11)
    # The convolution cancellation (V_z V_-z = I) is also exact formally.
    for j in range(32):
        coefficient = sum(Q((-1)**k, math.factorial(j-k)*math.factorial(k))
                          for k in range(j+1))
        check("CB24-25 formal", coefficient == int(j == 0))
        odd_product = math.prod(range(1, 2*j, 2))
        check("CB24-25 formal", odd_product*2**j*math.factorial(j)
              == math.factorial(2*j))
    for p in (0.0, 0.18, 0.41):
        for a in (0.8, 1.2, 2.5, 4.0):
            for t in (0.75, 1.25, 2.1):
                lo = math.sqrt(a)
                E0 = math.hypot(lo, p)
                upper = lo + 44/t
                shifted = simpson(lambda v: math.exp(-t*math.hypot(v, p))
                                  * v/math.hypot(v, p), lo, upper, n=16384)
                close("CB26", shifted, math.exp(-t*E0)/t, tol=2e-11)
    for num in range(0, 1001):
        ratio = num/1000
        atom = 2*math.hypot(1, ratio/2)-math.hypot(1, ratio)
        bulk = 2/math.hypot(1, ratio/2)-1/math.hypot(1, ratio)
        check("CB27", 0.5 <= atom <= 3 and 0.5 <= bulk <= 3)


@lru_cache(None)
def divisors(n):
    return tuple(d for d in range(1, n+1) if n % d == 0)


@lru_cache(None)
def mobius(n):
    return 1 if n == 1 else -sum(mobius(d) for d in divisors(n) if d != n)


@lru_cache(None)
def ramanujan(d, m):
    return sum(j*mobius(d//j) for j in divisors(d) if m % j == 0)


def winding():
    for d in range(1, 40):
        for m in range(-4, 24):
            raw = sum(cmath.exp(-2j*math.pi*((a*m) % d)/d)
                      for a in range(d) if math.gcd(a, d) == 1)
            close("CB1 Ramanujan", raw, ramanujan(d, m), 1e-13)
            for exponent in (2, 4):
                # q coefficients cost d^-2, measure coefficients cost d^-4.
                right = sum(Q(mobius(d//j), j**(exponent-1)*(d//j)**exponent)
                            for j in divisors(d) if m % j == 0)
                check("CB1/29", right == Q(ramanujan(d, m), d**exponent))

    @lru_cache(None)
    def primitive(h1, h2, eta):
        return (h1*h1+3*h2*h2+5*eta) % 13

    @lru_cache(None)
    def N(m, h1, h2, eta):
        return sum(Q(primitive(h1//d, h2//d, eta//d), d)
                   for d in divisors(math.gcd(m, h1, h2, eta)))

    def base(h1, h2):
        return math.hypot(2, math.hypot(h1/2, h2/3))

    for h1 in range(-3, 5):
        for h2 in range(4):
            for k in range(1, 31):
                for eta in range(1, 9):
                    recovered = sum(mobius(k//d)*N(d, k*h1, k*h2, k*eta)
                                    for d in divisors(k))
                    check("CB2-3", recovered == Q(primitive(h1, h2, eta), k))
                # The examples use b_{m,h} = b_h for every residue class.
                close("CB1 threshold",
                      min(d*base(k*h1//d, k*h2//d) for d in divisors(k)),
                      base(k*h1, k*h2))
    for k in range(2, 100):
        for m in range(12):
            if math.gcd(m, k) == 1:
                check("CB2 primitive", N(m, k, 0, 2*k) == primitive(k, 0, 2*k))
    for n in range(1, 12):
        for prime in (2, 3, 5, 7, 11, 13):
            check("CB4", (Q(n, prime).denominator > 1) == (n % prime != 0))
    check("reverse", Q(1+1, 2).denominator == 1 and Q(1, 2).denominator == 2)
    check("reverse", min(5, 2*3) > 2*2 and Q(1, 2).denominator == 2)
    check("reverse", not 2*1 < 2)


def real_seams():
    # The second, real-angle proof recovers the factors d^-2 from averaging.
    # Coefficients in increasing powers of x for Phi_1 through Phi_9.
    cyclotomics = (None, (-1, 1), (1, 1), (1, 1, 1), (1, 0, 1),
                   (1, 1, 1, 1, 1), (1, -1, 1), (1,)*7, (1, 0, 0, 0, 1),
                   (1, 0, 0, 1, 0, 0, 1))
    @lru_cache(None)
    def N(m, x, y, eta):
        total = Q(0)
        for d in divisors(math.gcd(m, x, y, eta)):
            weight = ((x//d)**2+3*(y//d)**2+5*(eta//d)) % 9
            weight *= math.lcm(*range(1, 1+12//(eta//d)))
            total += Q(weight, d)
        return total

    for g in range(1, 13):
        for eta in range(1, 13):
            samples = [N(m, 2*g, -3*g, eta) for m in range(g)]
            check("real seam weights", all(a.denominator == 1 for a in samples))
            for d in range(1, 10):
                if math.gcd(g, eta) % d == 0:
                    mean = sum(N(m, 2*g//d, -3*g//d, eta//d)
                               for m in range(g//d))/(g//d)
                    target = mean/d**2
                else:
                    target = Q(0)
                period = math.lcm(d, g)
                for a in range(d):
                    if math.gcd(a, d) != 1:
                        continue
                    poly = [Q(0)]*d
                    for m in range(period):
                        poly[(m*a) % d] += samples[m % g]
                    value = sum(cmath.exp(2j*math.pi*j/d)*v
                                for j, v in enumerate(poly))/period
                    scale = max(1, max(samples))
                    close("real seam Fourier", value/scale, float(target/scale), 1e-13)
                    poly[0] -= period*target
                    phi = cyclotomics[d]
                    for offset in range(d-len(phi), -1, -1):
                        lead = poly[offset+len(phi)-1]
                        for j, c in enumerate(phi):
                            poly[offset+j] -= c*lead
                    check("real seam exact", not any(poly))
    # Nonnegative filter in the auxiliary proof, including the tail exponent.
    for a in (Q(1, 4), Q(2, 5), Q(4, 5)):
        for j in range(1, 5):
            width = min(a, 1-a)/j
            for k in (1, 4, 7):
                inside = (1-width*width/8)**k
                outside = (1-width*width/2)**k
                check("real gap filter", 0 < outside < inside < 1)


def light_cone():
    # In CB33 the shear cost approaches s with a loss of order 1/s.
    for L in (64, 125, 1000, 4096, 32768):
        for m in range(1+round(L**(1/3))):
            s = math.sqrt(L/(1+m))
            p = 2*math.pi*m/L
            for H in (0.4, 1, 3, 11):
                for shear in (0, 0.25, 1.5, 5.0):
                    C = 1+shear**2
                    tr = s+C/s
                    factor = (tr+math.sqrt(tr**2-4))/2
                    check("CB33", s*(1-1e-14) <= factor <= s+C/s)
                    for off in (0.0, 0.125, 1.0):
                        D = off/L**2
                        w = p*p+D
                        defect = w/(math.sqrt(H*H+w)+H)
                        new_defect = 2*H/s*factor*defect+(factor*defect)**2-p*p
                        upper = C*w/s**2 + (1+C)**2/(4*H**2)*s**2*w*w
                        check("CB34", new_defect <= D+upper+1e-14)
                        bound = (C*41+(1+C)**2/(4*H**2)*41**2)*(1+m)**3/L**3
                        check("CB32", upper <= bound*(1+1e-13))


def energy(r, z):
    return math.sqrt(r*r/2+math.hypot(r*r/2, z))


def model():
    # Set 2*pi*C*YZ = 1. The continuous count is the interval length.
    for L in (3, 7, 21, 100):
        for m in (0, 1, 3, 4, 9, 12, -8):
            for k in (0, 1, 4, 9, 12):
                q2 = (2*math.pi*m/L)**2+(k/2)**2
                for mass in (1.1, 2.6, 4.9, 8.4):
                    radius = math.sqrt(q2+mass**2)
                    count, continuous, groups = 0, 0.0, 0
                    for j in range(1, math.floor(mass)+1):
                        if m % j or k % j:
                            continue
                        groups += 1
                        r = math.sqrt(q2+j*j)
                        x = L*radius*math.sqrt(mass*mass-j*j)/j**4
                        n = math.floor(x)
                        check("CB35", energy(r, n*j**4/L) <= radius and
                              energy(r, (n+1)*j**4/L) > radius)
                        count += 2*n+1
                        continuous += 2*x
                    check("CB36", abs(count-continuous) <= groups+1e-9)
    # Rational samples of the identity. E and |Q|^2 can be prescribed,
    # treating the flux variable in CB35 as a continuous variable here.
    for E in range(2, 18):
        for m in range(E):
            for d in range(1, 7):
                cosine = Q(d*d-9, d*d+9)
                sine = Q(6*d, d*d+9)
                for rest in (1, E-m):
                    u = E**2-m**2
                    D = u-rest**2
                    w = E*(E-m*cosine)
                    t11 = Q(-E*(m*m+D), E*E+D)
                    t22 = Q(-E*D, E*E+D)
                    left = (E**2+D)**2*((E-m*cosine)**2 -
                                         (t11*cosine+m)**2-(t22*sine)**2)
                    right = ((u+Q(D*D, E*E))*w*w+2*D*(u-D)*w+D**2*u)
                    check("CB37", left == right and right >= 0)
    # A finite T1 check in a tilted plane. q is the signed normal momentum.
    for X in (1.0, 3.0):
        for y in (0.7, 1.4, 4.0):
            for y2 in (0.9, 2.5, 7.0):
                for x, x2 in ((-1.0, 1.0), (2.0, -0.6), (0, 0)):
                    dist = math.acosh(1+((x-x2)**2+(y-y2)**2)/(2*y*y2))
                    for m, k in ((0, 1), (1, -2), (2, 2), (3, 0)):
                        p = 2*math.pi*m/X
                        q = (2*math.pi*k-p*x)/y
                        q2 = (2*math.pi*k-p*x2)/y2
                        for j in divisors(math.gcd(m, k)):
                            for n in (0, 1, 5):
                                E = energy(math.sqrt(p*p+q*q+j*j), j**4*n/(X*y))
                                E2 = energy(math.sqrt(p*p+q2*q2+j*j), j**4*n/(X*y2))
                                for sign in (-1, 1):
                                    ratio = (E2+sign*q2)/(E+sign*q)
                                    check("CB37 finite", abs(math.log(ratio)) <= dist+1e-10)


def gaussian_fourier(r, t, xi):
    # CB39. Both integration variables use a logarithmic mesh.
    step = 1/8
    mesh = [math.exp(i*step) for i in range(-96, 97)]
    def inner(s):
        outer = math.sqrt(s)*math.exp(-t*t/(4*s)-s*r*r/2)
        if outer == 0:
            return 0.0
        return outer*math.fsum(math.exp(-(s*s+xi*xi)/(4*u) - u*r**4/4)/u
                              for u in mesh)
    return (t*step*step/(4*math.sqrt(math.pi)))*math.fsum(inner(s) for s in mesh)


def aliasing():
    for r in (1.0, 2.0):
        for t in (1.2, 2.0):
            for xi in (0.0, 0.4, 1.2, 2.5):
                # Integrate the Fourier transform directly with x=v^2.
                def f(v):
                    return 4*v*math.exp(-t*energy(r, v*v))*math.cos(xi*v*v)

                direct = simpson(f, 0.0, 44/t, n=32768)
                gaussian = gaussian_fourier(r, t, xi)
                close("CB39", gaussian, direct, 1e-10)
                check("CB39 positive", gaussian > 0)
    for n in (1, 2, 3, 5, 10, 100, 1000):
        # L=n^3, r=n, A_n=1/n, t=2.
        A = 1/n
        xi = 2*math.pi*A
        for s in (1/n, 2/n):
            for u in (1/n**3, 2/n**3):
                cost = 1/s+s*n*n/2+(s*s+xi*xi)/(4*u)+u*n**4/4
                check("CB40 scales", cost < 15*n)
        if n <= 5:
            # Direct integer sum, integral and one strictly positive alias.
            t = 2.0
            ns = math.ceil(A*(48/t)**2)
            discrete = (math.exp(-t*n)+2*math.fsum(
                math.exp(-t*energy(n, k/A)) for k in range(1, ns+1)))
            integral = A*gaussian_fourier(n, t, 0.0)
            single = A*gaussian_fourier(n, t, xi)
            check("CB40", discrete-integral > single > 0, n, discrete, integral, single)
    for h in (1, 2, 7, 23, 70):
        for tau in (0.1, 1.0, 20.0):
            # Positivity of the real parts in the contour of CB38.
            for x in (0, 1, 4, 12, 20):
                z = x + 1j*h*h/4
                w = cmath.sqrt(h*h/2+cmath.sqrt(h**4/4+z*z))
                check("CB38", tau*w.real >= tau*(h+math.sqrt(x))/3)


def two_angles():
    # A nonnegative trigonometric polynomial produces a positive Toeplitz matrix.
    for n in range(2, 13):
        coeff = [((2*j+n) % 7) - 3 for j in range(n)]
        weights = [((j*j+3) % 5) - 1 for j in range(n)]
        def corr(d):
            return sum(a*coeff[j+d] for j, a in enumerate(coeff)
                       if 0 <= j+d < n)
        gram = sum(a*b*corr(j-k) for j, a in enumerate(weights)
                   for k, b in enumerate(weights))
        conv = [sum(a*coeff[i-j] for j, a in enumerate(weights)
                    if 0 <= i-j < n) for i in range(2*n-1)]
        check("CB41", gram == sum(v*v for v in conv))
    # A full two-angle grid minus proper denominators, then primitive inversion.
    @lru_cache(None)
    def c2(d, x, y):
        return sum(q*q*mobius(d//q) for q in divisors(d) if x % q == y % q == 0)

    for d in range(1, 19):
        for x in range(-2, 11):
            for y in (0, 1, 3, 5, -6, 2*x):
                raw = sum(cmath.exp(-2j*math.pi*((a*x+b*y) % d)/d)
                          for a in range(d) for b in range(d)
                          if math.gcd(a, b, d) == 1)
                close("CB48 Fourier", raw, c2(d, x, y), 2e-12)
                primitive = sum(Q(mobius(q)*c2(d//q, x//q, y//q),
                                  q**4*(d//q)**6)
                                for q in divisors(d) if x % q == y % q == 0)
                check("CB42", primitive == Q(mobius(d), d**6))
                for m in (0, 1, 6, d):
                    row = sum(Q(ramanujan(q, m)*c2(d//q, x//q, y//q),
                                q**4*(d//q)**6)
                              for q in divisors(d) if x % q == y % q == 0)
                    exact = Q(sum(l**3*mobius(d//l) for l in divisors(d)
                                  if x % l == y % l == m % l == 0), d**6)
                    check("CB43", row == exact)
    # Slope arithmetic in the reduction to a center of lower order.
    for p in range(2, 12):
        for a in range(1, p):
            if math.gcd(p, a) != 1:
                continue
            for b in range(1, 14):
                d = math.lcm(p, b)
                q0 = (-pow(a, -1, p)) % p
                q = q0 + 15*d
                delta = Q(q0, b) % 1
                k = (a*q+1)//p
                check("CB45", k*p-a*q == 1 and Q(p, b).denominator == d//p)
                for ell in (-2, 0, 3):
                    check("CB45", Q(q//b+ell, q)-Q(1, b) == (ell-delta)/q)
                s, t = Q(9, 4), Q(4, 9)
                r2 = s*s+t*t+1
                check("CB45 scale", (t/(p*s))**2 * Q(p*p, d*d)
                      * (p*s)**2 / (p*p*r2) == t*t/(d*d*r2))
    # Nested shortest vectors, measured in units 1/(n*den).
    den = 19
    def res(k):
        return min(k % den, -k % den)
    for n in (64, 128, 256):
        for a in range(den):
            r2, q = min(((q*den)**2+(n*res(q*a))**2, q)
                        for q in range(1, n+1))
            for b in range(den):
                v2, j = min((j*j*r2+(n*res(j*q*b))**2, j)
                            for j in range(1, 1+n*den//math.isqrt(r2)))
                check("CB46", r2 <= v2 and r2 <= 2*n*den**2
                      and v2*v2 <= 4*r2*(n*den)**2)
                K = (math.isqrt(v2-1)+den)//den
                check("CB47", j*q <= K and n*res(q*a) <= K*den
                      and n*res(q*j*b) <= K*den)
    # Integrated kernel for a unit atom, including the longitudinal Jacobian.
    def J(t, p, mass2):
        upper = 64/t
        def kern(w):
            E = math.sqrt(w*w+p*p+mass2)
            return (E+1/t)*math.exp(-t*E)
        return 4*simpson(kern, 0, upper, n=4096)
    for t in (0.5, 1, 2):
        for p in (0.0, 0.9, 2.1):
            for a in (0.4, 1.0, 2.5):
                other = 4*t*simpson(lambda w: w*w*math.exp(-t*math.sqrt(w*w+p*p+a)),
                                    0, 64/t, n=4096)
                close("CB48 cumulative", J(t, p, a), other)
                for d in (1, 2, 5):
                    close("CB48 scale", J(d*t, p/d, a), J(t, p, a*d*d)/d**2)


def finite_length_and_density():
    # The two curvature estimates meet at X=t^{-2}/sqrt(Lambda).
    for k in range(2, 17):
        s = 2.0**(-3*k)
        for i in range(2*k+1):
            a = s*2**i
            cap = s*s*a**-8+a**-2*(1+abs(math.log(a)))
            cut = s**-2/math.sqrt(cap)
            integral = cut*cap+s**-4/cut
            close("CB50", integral, 2*s**-2*math.sqrt(cap))
            check("CB50 slope", a*cap <= 2*s**-2*math.sqrt(cap))
        # Dyadic volume bound for the second shortest column.
        shells = [2**j * s for j in range(3*k+1)]
        upper = sum(r**-4*min(1, r**3/s) for r in shells)
        check("CB49", upper <= 2*s**-2)
    for j in range(1, 100):
        z = Q(j, 100)
        # x=1 and p^2=(1/z)^2-1, or a=1 and p^2=1-z^2 for CB52.
        check("CB51", z*(1-z) <= Q(1, 4)
              and (z*(1-z) == Q(1, 4)) == (j == 50))
        check("CB51 slope", z**3*(1/z**2-1)/(1+z) == z*(1-z))
        check("CB52", (1-z)/z >= (1-z*z)/2)
    # Lebesgue mass in a gives threshold pushforward 4E^2 dE.
    for p in (0, 2, 5):
        for i in range(1, 9):
            lo, hi = Q(p)+Q(i, 8), Q(p)+Q(i+1, 8)
            amin, amax = lo**2-p*p, hi**2-p*p
            threshold = Q(4, 3)*(hi*(p*p+amax)-lo*(p*p+amin))
            check("CB53", threshold == Q(4, 3)*(hi**3-lo**3))


def tower():
    for j in (1, 2, 4, 7, 28):
        for x in range(401):
            raw = math.fsum(math.sqrt(x-(l*j)**2)
                            for l in range(1, 1+math.isqrt(x)//j))
            error = math.pi*x/(4*j) - raw
            check("CB54", -1e-12 <= error <= math.sqrt(x)+1e-12)
    # M=1, A=2*pi*I, 2*pi*C*V=1.  Each integer count uses an exact square root.
    for R in (8, 16, 24, 64, 128, 256):
        for k in (0, 1, 2, R//2, R-1, R, R+1):
            x = max(0, R*R-k*k)
            js = divisors(k) if k else range(1, R+1)
            total = windows = 0
            for j in js:
                for l in range(1, 1+math.isqrt(x)//j):
                    total += 2*(math.isqrt(R*R*(x-(l*j)**2))//j**4)+1
                    windows += 1
            target = math.pi*R*x/2 * math.fsum(j**-5 for j in js)
            bound = 2*R*math.sqrt(x)*math.fsum(j**-4 for j in js)
            check("CB55", abs(total-target) <= windows+bound+1e-9)
            if k == 0:
                tail = math.pi*R*x/(8*R**4)
                check("CB55 tail", tail <= 1/R)
            C = (2*math.pi)**-4
            close("CB55 normalization", target/((2*math.pi)**6*R**3),
                  C/(8*math.pi)*(x/R**2)*math.fsum(j**-5 for j in js))


def main():
    page()
    finite_differences()
    geometry()
    transform()
    winding()
    real_seams()
    light_cone()
    model()
    aliasing()
    two_angles()
    finite_length_and_density()
    tower()
    for name, count in counts.items():
        print(f"{name:20} {count:6d}" +
              (f"  max scaled error {errors[name]:.3g}" if name in errors else ""))
    print(f"Total {sum(counts.values()):,} checks, max scaled error "
          f"{max(errors.values()):.3g}.")


if __name__ == "__main__":
    main()
