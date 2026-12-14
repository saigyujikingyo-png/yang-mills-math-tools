"""Finite identities behind (J1)–(J7). Python standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, gcd, lcm
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


def mobius(n):
    value, d = 1, 2
    while d*d <= n:
        if not n % d:
            n //= d
            if not n % d:
                return 0
            value = -value
        d += 1
    return value if n == 1 else -value


def divisors(n):
    return [i for i in range(1, n+1) if n % i == 0]


def lattice():
    count = shared = omitted = impossible = 0
    for D in range(2, 23):
        for u, v, w in product(range(D), repeat=3):
            if not u or gcd(u, v, w, D) != 1:
                continue
            a, p = F(u, D).as_integer_ratio()
            beta = F(v, D), F(w, D)
            E = lcm(*(h.denominator for h in beta))
            h = lcm(*((p*g).denominator for g in beta))
            assert p*h == D and h < D
            q0 = (-pow(a, -1, p)) % p
            q = q0 + D*(101 + (u+v*w) % 23)
            k = (a*q+1)//p
            assert p*k-a*q == 1
            common = gcd(E, p) > 1
            shared += common
            # Old method asks for E | q together with a*q = -1 modulo p.
            no_solution = all((a*E*j+1) % p for j in range(p))
            assert no_solution == common
            impossible += no_solution
            count += 1
            b = v % 3 - 1, w % 5 - 2
            new = []
            for g, z in zip(beta, b):
                delta = (q0*g) % 1
                B = int(q*g) + z
                # In particular fractions of q beta cannot be discarded.
                assert F(B, q) == g + (z-delta)/q
                assert F(p*B, q) == p*g + p*(z-delta)/q
                assert q*F(B,q)-B == 0
                new.append(delta)
            if any(new):
                omitted += 1
            assert F(k,q)-F(a,p) == F(1,p*q)
            x, y, z = F(11,7), F(14,9), F(5,6)
            t = F(1+(w+v)%17,9)
            xi = F(2+(u*w)%11,13)
            T = q*p*xi
            s = x*xi
            transverse2 = sum((side*(j-delta)*p*xi)**2
                               for side, j, delta in zip((y,z), b, new))
            time = T*x/q
            length = q*t/T
            shift = T*length*p/q
            radius2 = s*s+t*t+transverse2
            new2 = time*time+shift*shift+p*p*transverse2
            assert time == p*s and shift == p*t and new2 == p*p*radius2
            assert (length/x)**2*time**2/(new2*h*h) == t*t/(D*D*radius2)
    assert 0 < shared == impossible <= omitted < count
    return count, shared, omitted


def phase_sum():
    # A residue histogram gives the full cyclotomic identity at once.
    count = sites = 0
    for d in range(1, 16):
        angles = [a for a in product(range(d), repeat=3) if gcd(*a, d) == 1]
        assert len(angles) == sum(mobius(d//l)*l**3 for l in divisors(d))
        for m in ((0,0,0),(0,0,1),(1,2,-3),(2,-6,0),(3,3,9),(4,0,4),
                  (6,18,12),(12,24,36),(d,d,0),(d-1,0,1),(30,0,-30)):
            observed = Counter(sum(x*y for x,y in zip(a,m))%d for a in angles)
            expected = Counter()
            fourier = 0
            for l in divisors(d):
                g = gcd(*m,l)
                r = l//g
                for j in range(r):
                    expected[j*d//r] += mobius(d//l) * (l**3//r)
                if r == 1:
                    fourier += l**3 * mobius(d//l)
            assert all(observed[j] == expected[j] for j in range(d))
            assert abs(fourier) <= len(angles)
            sites += len(angles)
            count += 1
    return count, sites


def mass():
    # Keep the pushed location d^2*a instead of replacing it by a mass.
    tests = tail = 0
    for n in range(64):
        for cut in (1,2,5,12,30,48,128):
            one = Counter()
            two = Counter()
            for d in range(1,cut+1):
                c = sum(l**3*mobius(d//l) for l in divisors(d) if n%l == 0)
                one[d*d] = F(c,d**6)
                assert abs(c) <= d**3
            for l in range(1,cut+1):
                if n % l == 0:
                    for k in range(1,1+cut//l):
                        two[(l*k)**2] += F(mobius(k),l**3*k**6)
            assert one == two
            assert sum(abs(a)/b for b,a in one.items()) <= F(5,4)
            for b in (1,4,25,100):
                for r in range(7):
                    # Homogeneous mass and an atom on a moving threshold.
                    counts = [sum(2*b*c for k,c in one.items()
                                  if k+r*r < b*b + closed)
                              for closed in (False,True)]
                    if counts[0] != counts[1]:
                        tail += 1
            tests += 1
    assert tail > 0
    return tests,tail


def constants():
    # Normalize the mass for an averaged coefficient equal to one.
    # Joint measure density times pi, at speed squared v^2.
    c0, c2 = F(6,768), F(-2,768)
    e5 = 4*(c0/3 + c2/5)
    assert e5 == 1/F(factorial(5))
    assert 8*c0/e5 == F(15,2)
    # Independent calibration by the homogeneous Epstein sum.
    assert F(3,24)/(2*e5) == F(15,2)
    assert c0*factorial(2) == F(1,64)
    # Normalize speed law and test axial and mixed moments.
    assert 4*F(5,16)*(1-F(1,5)) == 1
    assert 4*F(5,16)*F(1,15)*(F(3,7)-F(1,9)) == F(5,189)
    # Pole interpolation degree/exponent.
    exponents = []
    for j in range(1,2049):
        a = 2*((j-1)//2)
        m = 4*j+4
        exponent = F(m*(j-a), 2*(m-a))
        assert exponent <= F(4,3)
        exponents.append(exponent)
    return e5, 8*c0/e5,max(exponents)


def documentation():
    body = (HERE/'JOINT.md').read_text()
    assert re.findall(r'\\tag\{(J[0-9]+)\}', body) == ['J'+str(i) for i in range(1,8)]
    files = sorted(HERE.glob('*.md'))
    refs = 0
    for note in files:
        for path in re.findall(r'\]\(([^()\s]+\.md)\)',note.read_text()):
            if '://' not in path:
                assert (HERE/path).is_file(), path
                refs += 1
    return len(files),refs


def main():
    print('J1 exact bases, shared factors, nonintegral offsets', *lattice())
    print('J2 residue histograms, terms', *phase_sum())
    print('J3-J5 common divisors, unequal atomic endpoints', *mass())
    print('J6-J7 energy density, relative coefficient, angular bound', *constants())
    print('markdown files, local links', *documentation())
    print('Finite tests passed. No physical input tested.')


if __name__ == '__main__':
    main()
