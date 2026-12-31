"""Finite checks for Allzero362. Standard library only, no file writes."""
from cmath import exp
from collections import Counter
from fractions import Fraction as F
from math import gcd, pi, prod
from random import Random

rng = Random(362)
counts = Counter()


def check(name, ok):
    if not ok:
        raise AssertionError((name, counts[name]))
    counts[name] += 1


def multiply(A, B):
    return tuple(tuple(sum(a * b for a, b in zip(row, col))
                       for col in zip(*B)) for row in A)


def transpose(A):
    return tuple(zip(*A))


def inverse(A):
    (a, b), (c, d) = A
    r = F(1, a * d - b * c)
    return ((d * r, -b * r), (-c * r, a * r))


def D(a, b):
    return ((a, 0), (0, b))


def H(a):
    return ((1, a), (a, 1))


P = ((1, 1), (-1, 1))
for num in range(-13, 14):
    a = F(num, 15)
    check("G2 diagonal rows", multiply(inverse(P), multiply(D(1+a, 1-a), P)) == H(a))
A = D(F(8, 3), F(16, 15))
for B in (H(F(1, 2)), D(F(1, 2), 1), H(F(-1, 4))):
    A = multiply(A, B)
check("G4 shear", A == ((1, 1), (0, 1)))
generators = (A, transpose(A), inverse(A), transpose(inverse(A)))
for _ in range(180):
    M = D(1, 1)
    for _ in range(15):
        M = multiply(rng.choice(generators), M)
    ell = ((rng.randint(-29, 29), rng.randint(-29, 29)),)
    coeff = ((F(rng.randint(-13, 13), 17),), (F(rng.randint(-13, 13), 23),))
    new = multiply(ell, inverse(M))
    check("G5 pairing", multiply(new, multiply(M, coeff)) == multiply(ell, coeff))
    check("G5 gcd", all(j.denominator == 1 for j in new[0]) and gcd(*map(int, new[0])) == gcd(*ell[0]))

for m in range(2, 32):
    r = F(1, 2 ** (m % 8 + 1))
    q, q3 = F(m, 2), 5 / r**4
    rhs = q3
    for _ in range(3):
        rhs = (1-r*r)*q + r*r*rhs
    check("G8 pressure", rhs == (1-r**6)*q + r**6*q3 and rhs <= q + 5*r*r)
    for b in range(2, 42):
        check("G9 short", F(1,4)+F(3,4*b*b) <= F(7,16))
        check("G13 long", F(1,3)+F(2,3*b*b) <= F(1,2))

for q in range(2, 23):
    for a in range(1, q):
        if gcd(a, q) > 1:
            continue
        h = pow(a, -1, q)
        ell = (a*h-1)//q
        # All spectator components retained in both columns.
        B = ((q, a), (0, 1), (0, F(2,7)), (0, F(-3,11)))
        C = ((-ell, -a), (h, q))
        check("G12 integer columns", multiply(B, C) ==
              ((1, 0), (h, q), (h*F(2,7), q*F(2,7)), (-h*F(3,11), -q*F(3,11))))
        check("G12 determinant", -ell*q+a*h == 1)

for d in (4, 6, 8, 10, 14, 22):
    # Finite circular triangular autocorrelation, no quadrature.
    length, width = 16*d, 3
    kernel = [F(max(0, width-min(j, length-j)), width) for j in range(length)]
    def root(j):
        return exp(2j*pi*(j % length)/length)
    hat = [abs(sum(root(j*k) for j in range(width)))**2/(length*width)
           for k in range(length)]
    check("G16 kernel", abs(sum(hat)-1) < 1e-12)
    p = [F((length - min(k, length-k)), length)**2 for k in range(length)]
    values = [sum(p[k]*root(j*k) for k in range(length)) for j in range(length)]
    for b in range(d):
        lhs = 0j
        for a in range(d):
            for r in range(-width+1, width):
                j = (a*length//d+r) % length
                lhs += values[j]*kernel[r]*root(-b*a*length//d)/length
        rhs = d*sum(hat[k]*p[k] for k in range(b, length, d))
        check("G16 finite projection", abs(lhs-rhs) < 1e-10)
    for b in range(d//2):
        lift = b or d//2
        check("G27 constant removed", 0 < lift < d and lift % (d//2) == b and
              abs(sum(root(-lift*j*length//d) for j in range(d))) < 1e-11)
        for pnode in range(3*d, 10*d, d):
            for j in range(d):
                t = F(1, pnode) + F(j, d)
                check("G17 nontrivial nodes", t.denominator > 1 and pnode % t.denominator == 0)

for N in range(2, 19):
    nodes = [F(2*N, N+i) for i in range(N)]
    weights = [prod(t/(t-s) for t in nodes if t != s) for s in nodes]
    for j in range(N):
        check("G17 Lagrange", sum(w*s**j for w, s in zip(weights,nodes)) == int(j == 0))
    check("G17 norm", sum(map(abs, weights)) <= 64**N)

for _ in range(600):
    x, y = F(rng.randint(-40,40),50), F(rng.randint(-30,30),50)
    check("G20 energy identity", 2*(1-x) - (1-x*x-y*y) == (1-x)**2 + y*y >= 0)

for d in range(4, 10):
    for t in range(1, 91):
        s, E = F(d, t), t**4
        check("G23 exponent", s*E + 1/s**3 == (d+F(1,d**3))*t**3)
        c, eta = F(1, d), F(1, t)
        check("G25 Legendre", c*c/(2*eta) - eta*(c/(2*eta))**2 == c*c/(4*eta))

for name, count in counts.items():
    print(f"{name}  {count}")
print(f"PASS  {sum(counts.values())}")
