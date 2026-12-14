"""Exact finite checks for C1-C25. Python standard library only, no writes."""

from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import re


def arithmetic_grid():
    checked = misses = 0
    for d in list(range(2, 256)) + [factorial(n) for n in range(6, 19)]:
        n = d * (d * d - 1)
        q = 1 + d * d * (d - 1)
        assert q * q - 1 == n * d * (d * d - 2 * d + 2)
        assert F(1, 2) < F(q, n) < 1
        for den in range(1, 24):
            if d % den:
                continue
            multiplier = F(q * q - 1, n * den)
            assert multiplier.denominator == 1
            assert multiplier <= F(2 * q, den)
            misses += (F(q * q - 1, (n + 1) * den).denominator != 1)
            checked += 1
    assert misses > 0
    return checked, misses


def shifted_geometry():
    cases = wrong = nodes = 0
    for q in range(3, 34):
        for length in [F(3, 2), F(11), F(q, 2)]:
            for c in [F(0), F(2, 5), F(8, 11)]:
                triples = []
                for j in [-1, 0, 1]:
                    t = length / (q + j)
                    x = length * (1 - F(j, q))
                    h = -F(j, q*q - j*j) * x
                    u, v = t+h, h-t
                    assert x - (q + j)*u == 0
                    assert x - (q + j)*v == 2 * length
                    assert v == -length/q and c - (q+j)*F(0) == c
                    assert t*x == u*length
                    assert t*length/x <= 2 * length/q
                    triples.append((q*t/length, x/length, q*u/length))
                    nodes += 1
                for a,b,e in zip(*triples):
                    assert abs(a + e - 2*b) <= F(5, q*q)
        for t in [F(1), F(4, 5), F(7, 3)]:
            for s in [F(0), t, 3*t, -t/2]:
                x = q*(t+s)
                u, v = t+s, s-t
                X = x - q*v
                assert x == q*u and X == 2*q*t
                assert u * X == 2 * t * x
                assert (X/x) ** 2 == 4*t*t/(u*u)
                assert (x/X) ** 2 / (u*u) == 1 / (4*t*t)
                assert 2*(t*t+s*s) == u*u+v*v
                if v == 0:
                    assert x == X and 4*t*t/(u*u) == 1
                for c in [F(1, 7), F(0), F(-1, 5)]:
                    for beta in [F(1, 2*q), F(5, 11), F(3, 4)]:
                        r = F(1, 5)
                        alpha = q*beta
                        left = [c, c+r*alpha, c+r*alpha]
                        shift = [r, 2*r, r]
                        right = [l - q*w*beta for l,w in zip(left, shift)]
                        assert right == [c-r*alpha, c-r*alpha, c]
                        assert right[0] == right[1] and left[1] == left[2]
                        wrong += (right[0] - c).denominator != 1
                        cases += 1
    assert 0 < wrong <= cases
    return nodes, cases, wrong


def local_estimates():
    kappa = F(5, 2)
    assert 2 / F(4, 5) == kappa
    assert 4*kappa - 2*kappa - 6 == -1
    for p in range(4):
        assert sum((-1)**j * comb(4,j) * (j+1)**p for j in range(5)) == 0
    for n in range(1, 512):
        val = F(n, 513)
        assert sum((-1)**j * comb(4,j) * val**(j+1)
                   for j in range(5)) == val*(1-val)**4
    for j in range(1, 2049):
        a = 2*((j-1)//2)
        m = 4*j + 4
        theta = F(j-a, m-a)
        assert 0 < theta < 1
        assert (1-theta)*a + theta*m == j
        assert m*theta <= F(8, 3) < 4
    # At imaginary displacement, (t' / t)^2 - rho^2 >= (1-rho^2)/2.
    for n in range(1, 512):
        rho = F(n, 512)
        a = 1-rho*rho
        assert (1-a/4)**2 - rho*rho == a/2 + a*a/16
    return 2048, 511


def angular():
    count = 0
    for n in range(1, 50):
        for m in range(-n+1, n*3):
            z = F(m, n)
            w = (z-1)/(z+1)
            assert z*z/(1+z*z)**2 == F(1, 4) - w*w/(1+w*w)**2
            count += 1
    # P(z) / (1+z^2): parity and reciprocal have the same sign.
    solutions = {1: [], -1: []}
    for eps in solutions:
        for a in range(-2, 3):
            for b in range(-2, 3):
                for c in range(-2, 3):
                    if ((a,-b,c) == (eps*a,eps*b,eps*c)
                            and (c,b,a) == (eps*a,eps*b,eps*c)):
                        solutions[eps].append((a,b,c))
    assert solutions[1] == [(a,0,a) for a in range(-2,3)]
    assert solutions[-1] == [(0,0,0)]
    return count, len(solutions[1]), len(solutions[-1])


def density():
    moments = []
    # The polar angular area is 4*pi, so all pi factors cancel.
    for k in range(0, 121):
        radial = F(5,4)*(F(3, 2*k+3)-F(1,2*k+5))
        one = radial/(2*k+1)
        assert one == F(5,16)*(F(5,2*k+1)-F(6,2*k+3)+F(1,2*k+5))
        assert one == F(comb(k+3,3), comb(2*k+5,5))
        moments.append(one)
    assert moments[0] == 1 and moments[1] == F(4,21)
    assert moments[2]/3 == F(5,189)
    # D41 with constant d(omega_3)/da = 1/(768*pi).
    assert F(8,3)*F(2,5)/768 == F(1,720)
    assert 2*F(1,768) == F(1,120)*F(5,16)
    return len(moments), *moments[:3], moments[2]/3


def references():
    base = Path(__file__).resolve().parent
    tags, links = [], 0
    for path in ["README.md", "LATTICE.md", "JET.md", "AUDIT.md"]:
        body = (base / path).read_text(encoding="utf-8")
        tags += [int(v) for v in re.findall(r"\\tag\{C(\d+)\}", body)]
        for dest in re.findall(r"\]\(([^)]+)\)", body):
            assert (base / dest.split("#")[0]).is_file(), dest
            links += 1
    assert tags == list(range(1,26)), tags
    return len(tags), links


if __name__ == "__main__":
    print("grid / perturbed misses", *arithmetic_grid())
    print("nodes / three comparisons / omitted shear failures", *shifted_geometry())
    print("interpolation orders / energy shifts", *local_estimates())
    print("angular identities / even / odd", *angular())
    print("moments / first three / mixed fourth", *density())
    print("formulae / references", *references())
