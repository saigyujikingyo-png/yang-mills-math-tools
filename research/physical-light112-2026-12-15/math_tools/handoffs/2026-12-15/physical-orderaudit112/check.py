"""Independent finite checks for the ordered-root audit. Python standard library only."""

from fractions import Fraction as Q
from itertools import product
from math import cos, exp, gcd, isclose, pi, sqrt
from pathlib import Path
import re


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(n):
    if n == 1:
        return 1
    return -sum(mobius(d) for d in divisors(n) if d < n)


def verify_divisors():
    # Group c_d(m)/d^4 by d = jk.  Include m=0 and negative m.
    count = 0
    for d in range(1, 51):
        for m in range(-21, 22):
            cs = sum(cos(2*pi*m*a/d) for a in range(d) if gcd(d, a) == 1)
            ci = sum(j*mobius(d//j) for j in divisors(d) if m % j == 0)
            assert isclose(cs, ci, abs_tol=8e-12)
            assert Q(ci, d**4) == sum(Q(mobius(d//j), j**3*(d//j)**4)
                                        for j in divisors(d) if m % j == 0)
            count += 1
    assert sum(Q(1, j**3) for j in divisors(2)) == Q(9, 8)
    assert sum(Q(1, j**3) for j in divisors(6)) == Q(7, 6)
    # Arithmetic mean over m mod 2 of the unit-frequency phases.
    assert Q(1, 2)*(1+Q(1, 2**4)) == Q(17, 32)
    assert Q(1, 2)*(1-Q(1, 2**4)) == Q(15, 32)
    return count


def verify_order():
    count = 0
    for P, S, z, Z, b, B in product(range(1, 5), (2, 9), range(1, 5),
                                    range(2, 7), range(5), range(8)):
        # b = W(z)-P, B = W(Z)-P. Both K52 inequalities.
        if Z < z or not (b <= B and B*z*z <= b*Z*Z):
            continue
        u = Q(P, S)
        v = Q(S*b, 2*z*z)
        V = Q(S*B, 2*Z*Z)
        a = Q((P+b)**2 - P**2, z*z)
        A = Q((P+B)**2 - P**2, Z*Z)
        assert a == 4*u*v+4*Q(z, S)**2*v*v
        assert A == 4*u*V+4*Q(Z, S)**2*V*V
        assert V <= v <= a/(4*u)
        assert A <= a+Q(Z, S)**2*a*a/(4*u*u)
        count += 1
    # D(z) = z saturates the upper bound in K52 but a(z) increases.
    assert ((1+2**2)**2-1)/2**2 > (1+1**2)**2-1
    # A single threshold atom, positive p, test both cutoff and quantile.
    for p, r, c, k in product((1, 2, 4), (1, 2), (0, 1, 5), range(1, 17)):
        A = max(c, Q(k*k-p*p, r*r))
        assert p*p + r*r*A == max(p*p + r*r*c, k*k)
        R = sqrt((p/r)**2+c)
        T = sqrt((p/r)**2+float(A))
        assert isclose(r*(R+(T-R)), sqrt(p*p+r*r*A))
    return count


def verify_modular():
    count = 0
    for d in range(1, 26):
        for a in range(d):
            if gcd(a, d) != 1:
                continue
            b = -pow(a, -1, d) if d > 1 else 0
            e = (-1-a*b)//d
            assert -a*b-e*d == 1
            for y, s in product((Q(1, 9), Q(1, 211)), (Q(-3), Q(0), Q(5, 3))):
                alpha = Q(a, d)+y*s
                norm2 = (d*alpha-a)**2+(d*y)**2
                # Im ((b*tau+e)/(d*tau-a)), using real coordinates.
                Y = (b*y*(d*alpha-a)-d*y*(b*alpha+e))/norm2
                assert Y == 1/(d*d*y*(1+s*s))
                assert y*y*Y*Y == 1/(d**4*(1+s*s)**2)
                count += 1
    for u in (Q(0), Q(1, 2), Q(5, 4), Q(3)):
        y = 1/(1+u*u)
        alpha = u*y
        assert alpha*alpha+y*y == y
        assert -alpha/(alpha*alpha+y*y) == -u
    # Coefficient from the positive affine part in (67).
    for r in (Q(3, 2), Q(2), Q(10)):
        L = r*r
        assert (1-r**-4)*L*(L-r)/L**2 == (1-L**-2)*(1-1/r)
    return count


def verify_transforms():
    # s = tan(q) puts the Fourier kernel on a bounded interval.
    from math import tan
    n = 120000
    for b in (0, 0.5, 2, 5):
        integral = 0.0
        for j in range(n):
            q = pi*(j+0.5)/(2*n)
            integral += cos(b*tan(q))*cos(q)**2
        integral *= pi/n
        value = pi/2*(1+b)*exp(-b)
        assert isclose(integral, value, abs_tol=2e-7)
        assert isclose(8*value, 4*pi*(1+b)*exp(-b))
    # O8 and O10 after division by 4*pi*gamma.  Shift the threshold
    # slightly to the right: weak convergence alone cannot fix N([0,p]).
    for p, t, k in product((0, 1, 3), (0.25, 1, 2), (1, 3, 5)):
        assert isclose((1+t*p)*exp(-t*p)/t, p*exp(-t*p)+exp(-t*p)/t)
        v = max(p, k)
        assert v*v-p*p == max(0, k*k-p*p)
    p = Q(2)
    for n in (3, 31, 307):
        shifted = [p+Q(1, n)]*(2*n)
        assert sum(t <= p for t in shifted) == 0
        assert sum(t <= p+Q(1, n) for t in shifted) == 2*n
    return 4


def verify_text():
    here = Path(__file__).resolve().parent
    raw = (here / "README.md").read_text(encoding="utf-8")
    assert re.findall(r"\\tag\{O(\d+)\}", raw) == [str(j) for j in range(1, 11)]
    links = re.findall(r"\]\(([^)]+\.md)\)", raw)
    assert links and all((here / path).is_file() for path in links)
    for a, b in ((r"\[", r"\]"), (r"\(", r"\)")):
        assert raw.count(a) == raw.count(b)
    return len(links)


if __name__ == "__main__":
    print("Ramanujan coefficients", verify_divisors())
    print("K52 comparisons", verify_order())
    print("modular changes of basis", verify_modular())
    print("Fourier integrals", verify_transforms())
    print("relative links", verify_text(), "O1-O10 once each")
