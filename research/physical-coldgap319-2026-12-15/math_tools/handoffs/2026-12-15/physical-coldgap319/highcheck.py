"""Exact finite checks for Spectrum433. Standard library only, no model fitting."""
from fractions import Fraction as F
from math import comb, factorial, gcd


def shape_checks():
    """A3, including both orientations, and the half-period identity in (16)."""
    count = 0
    for q in range(2, 22):
        for p in range(1, q):
            if gcd(p, q) > 1:
                continue
            l = next(i for i in range(q) if p*i % q == 1)
            j = (1-p*l)//q
            for sign in (-1, 1):
                for b in (F(1, 3), F(7, 3), F(15, 2)):
                    x, u = F(7, 6), 8*q
                    angle = F(p, q) + sign*b/(q*u)
                    a = (q*x, sign*(q*angle*u-p*u))
                    c = (sign*l*x, l*u*angle + j*u)
                    d = (a[0]/2, (a[1]+F(u, q))/2)
                    assert a == (q*x, b)
                    assert a[0]*c[1]-a[1]*c[0] == x*u
                    assert d[1] > b and a[0]*d[1]-a[1]*d[0] == x*u/2
                    for i in (0, 1):
                        assert q*(c[i]-2*d[i]) == (sign*l-q)*a[i]
                    if q == 2:
                        # At the exact rational angle E=(x,u/2), F=(0,u).
                        ex, ey = x, F(u, 2)
                        ax, ay = 2*ex, 2*ey-u
                        assert (ax, ay) == (2*x, 0)
                        assert ex/ax == F(1, 2) and ax*ey-ay*ex == x*u
                    count += 1
    return count


def elementary_checks():
    """Newton identities for formal monic coefficients c_j(x) in x Z[x]."""
    checked = 0
    for r in range(1, 7):
        c = {j: {i: (-1)**(i*j+j)*(i+j) for i in range(1, j+1)}
             for j in range(1, r+1)}
        sums = {}
        for k in range(1, 6*r+1):
            p = {}
            if k <= r:
                p.update({a: -k*z for a, z in c[k].items()})
            for j in range(1, min(k-1, r)+1):
                for a, z in c[j].items():
                    for b, y in sums[k-j].items():
                        p[a+b] = p.get(a+b, 0)-z*y
            sums[k] = {a: z for a, z in p.items() if z}
            assert all((k+r-1)//r <= a <= k for a in sums[k])
            checked += 1
        # Compare power sums and exact Newton products with a repeated root at 1.
        roots = [1+(j//2)**2 for j in range(r)]
        elementary = [1]
        expected = 1
        for j in range(1, r+1):
            expected *= roots[j-1]
            e = sum((-1)**(k+1)*elementary[j-k]*sum(z**k for z in roots)
                    for k in range(1, j+1))
            assert e % j == 0
            elementary.append(e//j)
        assert elementary[r] == expected
        for j in range(1, r+1):
            for d in range(j+1):
                moment = sum((-1)**(j-k)*comb(j, k)*k**d for k in range(j+1))
                assert moment == (factorial(j) if d == j else 0)
                checked += 1
    return checked


def rectangle_checks():
    """A4 positive second differences, even with a large subtracted constant."""
    checked = 0
    for zmax in range(2, 9):
        for shift in range(1, zmax+1):
            for small in (F(1, 3), F(1), F(6, 5)):
                z = [F(zmax), small, F(zmax, 2), F(1), F(1)]
                trace = [sum(y**j for y in z) for j in range(5)]
                assert (trace[4]-2*trace[3]+trace[2]
                        <= zmax*(trace[3]-2*trace[2]+trace[1]))
                for h in (0, 2, 3, 5, int(trace[3]), 10**7):
                    _, h1, h2, h3, h4 = [abs(v-h)/shift**j
                                         for j, v in enumerate(trace)]
                    assert h4 <= (F(zmax, shift)*(h3+2*h2/shift+h1/shift**2)
                                  + 2*h3/shift+h2/shift**2)
                    checked += 1
    return checked


def interpolation_checks():
    """Farey spacings in physical coordinates. Check the factorial norm bound."""
    intervals = 0
    for y in (96, 192, 384):
        cap = 4*y//5
        nodes = sorted({F(y*p, q) for q in range(1, cap+1)
                        for p in range(q+1) if gcd(p, q) == 1})
        for left, right in zip(nodes, nodes[1:]):
            q = (left/y).denominator
            r = (right/y).denominator
            assert q+r > cap and (right-left)*q*r == y
            assert (right-left)*cap**2 >= y
            if min(q, r) <= 8:
                small = min(q, r)
                assert right-left <= F(y, small*(cap-small))
            intervals += 1
    for n in range(2, 41):
        # Distances to target <= 5H, pairwise spacings >= H/(2n).
        norm = sum(F((10*n)**(n-1), factorial(i)*factorial(n-1-i))
                   for i in range(n))
        assert norm == F((20*n)**(n-1), factorial(n-1)) <= 120**n
        assert n**n <= 3**n*factorial(n)
    return intervals



def filter_checks():
    """Finite binomial expansions and the shift of the thermal exponent."""
    count = 0
    for n in (12, 31, 64, 96):
        for b0 in (F(1, 16), F(1, 32), F(1, 64)):
            r = b0/256
            coeffs = [0]*(n+1)
            majorant = F(0)
            for j in range(n+1):
                if 2*j < b0*n:
                    continue
                majorant += comb(n, j)*r**j*(1+r)**(n-j)
                for k in range(j, n+1):
                    coeffs[k] += (-1)**(k-j)*comb(n, j)*comb(n-j, k-j)
            assert sum(abs(c)*r**k for k, c in enumerate(coeffs)) <= majorant
            # Markov multiplier (5/2)^j, with log(5/2)>3/4.
            assert majorant**2 <= (1+F(7, 2)*r)**(2*n)/F(5, 2)**int(b0*n)
            for weight in (F(1), F(1, 16), F(1, 256), r):
                v = r/weight
                direct = sum(comb(n, j)*v**j*(1-v)**(n-j)
                             for j in range(n+1) if 2*j >= b0*n)
                expanded = sum(c*r**k*weight**(2*n-k)
                               for k, c in enumerate(coeffs))
                assert 0 <= direct <= 1 and expanded == weight**(2*n)*direct
                count += 1
    return count


if __name__ == "__main__":
    print("unimodular and half-step checks", shape_checks())
    print("Newton and finite-difference checks", elementary_checks())
    print("weighted rectangular recurrences", rectangle_checks())
    print("consecutive Farey intervals", interpolation_checks())
    print("Lagrange bounds through order 40")
    print("binomial thermal shifts", filter_checks())
