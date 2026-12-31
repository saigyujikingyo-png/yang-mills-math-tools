"""Exact finite checks for M1–6 and the G7–18, G24–27 audit."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, lcm, prod
from random import Random

checks = Counter()


def require(name, value):
    if not value:
        raise ArithmeticError(name, checks[name])
    checks[name] += 1


def pressure(*lengths):
    # One- and two-axis terms, with exact saturation in every P3 difference.
    p = [F(1, 1) / t**2 for t in lengths]
    return sum(p) + sum(a*b for i, a in enumerate(p) for b in p[i+1:])


for i in range(1, 11):
    r = F(1, 2**i)
    x = r / 2
    q = pressure(r, r)
    q1 = pressure(x, r)
    a0 = pressure(1, 1, 1)
    require("G7–8", r**4*pressure(r, r, r) <= 6 and
            a0 <= (1-r**6)*q + r**6*pressure(r, r, r) <= q + 6*r**2)
    for d in (4, 6, 10, 15, 36):
        R = 16*d
        a = x*R*r*pressure(x, R, r)
        require("G10 fixed", pressure(R, r) <= q1/3 and
                F(d*d, R*R)*pressure(x, 1, r) <= q1/16)
        for j in range(2, d+1):
            require("G9–10 projected", pressure(j*x, r) <= 7*q1/16 and
                    x*R*r*pressure(j*x, F(R, j), r) <= a/2)
            require("G13 exponent", x*R*r*pressure(j*x, R, r) <= a/2 and
                    F(1, 3)+F(2, 3*j*j) <= F(1, 2))

for b in range(2, 78):
    for c in range(1, b):
        if gcd(c, b) != 1:
            continue
        A = pow(c, -1, b)
        z = (1-A*c)//b
        require("G27 determinant", b*z + A*c == 1)
        u, x, h, j = F(11, 7), F(3, 8), F(2, 13), F(-4, 17)
        source = ((b*u, 0), (c*u, x))
        # Rows are long, heat and both spectator directions.
        rows = [(source[0][0], source[1][0]), (0, x), (0, h), (0, j)]
        out = [(z*r+A*s, -c*r+b*s) for r, s in rows]
        require("G27 seam", out == [(u, 0), (A*x, b*x), (A*h, b*h), (A*j, b*j)]
                and all(b*l == A*r for l, r in out[1:]))


def divide_monic(a, b):
    q = [0]*(len(a)-len(b)+1)
    for high in range(len(q)-1, -1, -1):
        coeff = a[high+len(b)-1]
        q[high] = coeff
        for i, v in enumerate(b):
            a[high+i] -= coeff*v
    return q, a[:len(b)-1]


@lru_cache(None)
def cyclotomic(n):
    f = [-1] + [0]*(n-1) + [1]
    for d in range(1, n):
        if n % d == 0:
            f, rem = divide_monic(f, cyclotomic(d))
            if any(rem):
                raise ArithmeticError("cyclotomic division")
    return tuple(f)


def vanishes(poly):
    _, rem = divide_monic(poly[:], cyclotomic(len(poly)))
    return not any(rem)


for d in (4, 6, 8, 10, 12):
    n, width = 16*d, 3
    weights = [(n - min(h, n-h))**2 for h in range(n)]
    for b in range(d):
        # Both sides of G16 multiplied by n*width on the cyclic grid.
        difference = [0]*n
        for a in range(d):
            for t in range(-width+1, width):
                j = a*n//d+t
                for h, ph in enumerate(weights):
                    difference[(j*h-b*a*n//d) % n] += ph*(width-abs(t))
        for h in range(b, n, d):
            for r in range(width):
                for s in range(width):
                    difference[(r-s)*h % n] -= d*weights[h]
        require("G16 cyclic Fourier", vanishes(difference))

for q in range(1, 31):
    d = 2*q
    for residue in range(q):
        lift = residue or q
        for k in (0, lift, lift-d, lift+1, lift+2*d):
            mass = -997 if k == 0 else 3 + abs(k)
            poly = [0]*d
            for j in range(d):
                poly[(k-lift)*j % d] += mass
            poly[0] -= d*mass*int((k-lift) % d == 0)
            require("G27 signed plateau", vanishes(poly) and 0 < lift < d)
    for mult in (32, 64, 127, 160, 257):
        P = mult*d + (d//2-1)
        N = P//(16*d)
        step = d*(P//(4*N*d))
        lo = ((P + 2*d-1)//(2*d))*d
        nodes = []
        for i in range(N):
            p = lo+i*step
            require("G17 denominator", P <= 2*p <= 2*P and p > d and p % d == 0)
            for j in range(d):
                f = F(1, p) + F(j, d)
                require("G17 shifted node", 1 < f.denominator <= P and p % f.denominator == 0)
            nodes.append(F(P, p))
        require("G17 gap", all(nodes[i]-nodes[i+1] >= F(1, 8*N) for i in range(N-1)))
        weights = [prod(y/(y-x) for y in nodes if y != x) for x in nodes]
        require("G17 interpolation norm", sum(map(abs, weights)) <= 128**N)
        for a in range(N):
            require("G17 interpolation identity",
                    sum(w*t**a for w, t in zip(weights, nodes)) == int(a == 0))

neg_seen = False
for q in range(2, 45):
    limit = 3*q*q
    common = lcm(*(i for i in range(1, limit+1) if gcd(i, q) == 1))
    D = common*pow(common, -1, q)
    for b in range(q):
        g = gcd(b, q)
        u = next(j for j in range(1, q+1) if gcd(j, q) == 1 and g*j % q == b)
        H = g*u*D
        require("M4 fixed nonzero lift", 0 < H and H % q == b)
        for h in range(g*u-limit, limit+1, q*q):
            if h == 0:
                continue
            z = h//g
            p = H//h
            neg_seen |= p < 0
            require("M4 multiplier", gcd(z, q) == 1 and p*h == H and
                    p % q == 1 and 1 <= abs(p) <= q*D)
            for b0 in range(q):
                k = b0 + q*((1-b0)*pow(q, -1, abs(z)) % abs(z))
                require("M4 residue and primitive option",
                        p*k % q == b0 and gcd(k, h) == gcd(b0, b, q))
require("M4 negative source", neg_seen)
require("audit weaker lift fails", gcd(8//gcd(2, 6), 6) > 1 and 8 % 6 == 2)

# Cubes remove the only real powers in the M6 application.
clipped = set()
for n in (2, 3, 6, 10, 14, 25):
    for d in (2, 3, 5):
        for j in (5, 10, 16, 24, 42, 73):
            R = 2**j + 1
            y = 1
            while d**3*y <= R:
                eta3 = max(F(d**3*y, R), F(1, 2**(3*(n-1))))
                clipped.add(eta3 == F(1, 2**(3*(n-1))))
                Fy3 = min(F(R**4, y), 2**(3*n)*R**3)
                require("M6 short time",
                        eta3 <= 1 and y/eta3 <= F(R, d**3) and eta3*Fy3 <= (d*R)**3)
                for ratio in (F(1), F(6, 5), F(3, 2), F(5, 3), F(2)):
                    t = y*ratio
                    Ft3 = min(R**4/t, 2**(3*n)*R**3)
                    require("M1 dyadic proxy",
                            R**3 <= Ft3 <= Fy3 and (2*t-1)/(2*y-1) <= 3)
                y *= 2
require("M6 both cutoffs", clipped == {False, True})

rng = Random(367)
for _ in range(100):
    # Different target histograms, common labels chosen only by counts.
    counts = [rng.randrange(4, 20) for _ in range(39)]
    losses = [[rng.randrange(4) for _ in counts] for j in range(5)]
    kept = [max(0, c-sum(row[k] for row in losses)) for k, c in enumerate(counts)]
    require("M1 deletion", sum(kept) >= sum(counts)-sum(map(sum, losses)))
    hist = Counter()
    for k, r in enumerate(kept):
        for i in range(r):
            hist[tuple(rng.randrange(3) for _ in range(3))] += 1
    require("M1 joint boxes", max(hist.values(), default=0)*3**3 >= sum(kept))


# M7–15. Fixed auxiliary shapes and both representations of the oblique torus.
for i in range(1, 8):
    z = F(1, 2**i)
    x = z/2
    for Y in (256, 1000, 65536):
        a = x*Y*z*pressure(x, Y, z)
        for part in (F(1), F(1, 2), F(3, 4), F(1, 4), F(3, 8)):
            y = Y*part
            ay = x*y*z*pressure(x, y, z)
            require("M8 small transverse periods", (part == 1 or ay <= 7*a/8)
                    and pressure(y, z) <= pressure(x, z)/3)
            for b in (F(1), F(3, 2), F(2)):
                require("M8 L7 exponents", b*x*y*z*pressure(b*x, y, z)
                        <= ay*(b/3 + 2/(3*b)) <= ay)

for R in (F(37), F(9947, 11), F(1931, 16)):
    for x in (F(2, 9), F(3, 5), F(7, 8), F(1, 4)):
        for j in range(81):
            q = -(-R//x)
            b = R/q
            h = F(j, 1000)/R
            s, U0, S = b-h, b-2*h, R-q*h
            V = 2*S
            require("M10 first basis", (s+h, h-s) == (b, -U0) and
                    (R-q*b, R+q*U0) == (0, V) and b*V == 2*R*s)
            require("M10 second basis", ((U0+U0)/2, (U0-U0)/2) == (U0, 0) and
                    (-V/2+q*U0, V/2) == (-q*h, S) and U0*V == 2*U0*S)

# v represents exp(Y*lambda/8). Include lambda=0 and both signs.
for i in range(1, 221):
    v = F(i, 73)
    fy = v**4*(v**2-1)**2
    fh = v**2*(v-1)**2
    require("M12 positive differences", fy == v**8-2*v**6+v**4 >= 0
            and fh == v**4-2*v**3+v**2 >= 0)
    require("M13 small-root identity", fy == v**2*(1+v)**2*fh)
    if v >= 1:
        require("M13 large-root derivative", 8*v**8-12*v**6+4*v**4
                == 4*v**4*(v**2-1)*(2*v**2-1) >= 0)
    for ambient in (0, 7, 10**250):
        require("M12 common platform", (ambient+v**8)-2*(ambient+v**6)+(ambient+v**4) == fy)
        require("M12 common platform shorter", (ambient+v**4)-2*(ambient+v**3)+(ambient+v**2) == fh)

for alpha in (F(1), F(1, 17), F(1, 1000)):
    for sigma in (F(1, 15), F(2), F(1, 3000)):
        for kappa in (F(1, 40), F(1), F(3, 1000)):
            eps = min(alpha, sigma, kappa)/21
            require("M14 tail slack", 3*eps < min(alpha/2, kappa, sigma/2))
            require("M14 count slack", F(2,3)*8*(8+2)-3*eps > 10 and 10-alpha/2 > 8)

for name, count in checks.items():
    print(f"{name}  {count}")
print("PASS", sum(checks.values()))
