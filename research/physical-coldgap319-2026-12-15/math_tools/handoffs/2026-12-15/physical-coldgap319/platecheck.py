"""Offline finite checks for F1–8, G1, Z3–5.  No files or network needed."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, exp, factorial, prod, sin


def elementary_from_powers(powers):
    coeffs = [Q(1)]
    for r in range(1, len(powers) + 1):
        coeffs.append(sum((-1) ** (j - 1) * powers[j - 1] * coeffs[r-j]
                          for j in range(1, r + 1)) / r)
    return coeffs[1:]


def newton():
    count = 0
    for d in range(1, 6):
        for p in combinations_with_replacement([Q(j, 4) for j in range(1, 5)], d):
            direct = [sum(prod(term) for term in combinations(p, r))
                      for r in range(1, d + 2)]
            for n in (1, 2, 4, 7):
                powers = [sum(x ** (n*j) for x in p) for j in range(1, d + 2)]
                for r, e in enumerate(elementary_from_powers(powers), 1):
                    assert e == sum(prod(term) ** n for term in combinations(p, r))
                    assert 0 <= e <= direct[r-1] ** n
                    assert (e == 0) == (r > d)
                    count += 1
    return count


def continuous_spectrum():
    # A continuous spectrum may give H(t,x)=exp(t/x). At b=1 with
    # exp(t/4)=z, E_2(t,2b) > E_2(t,b)^2 for all tested z close to 1.
    count = 0
    for j in range(100, 301):
        z = Q(j + 1, j)
        assert (z**4-z)/2 > ((z**8-z**2)/2)**2
        count += 1
    return count


def vandermonde():
    count = 0
    for r in range(1, 7):
        for nodes in combinations(range(-4, 5), r):
            # Difference weights annihilate orders 0,...,r-2, not r-1.
            w = [Q(1, prod(a-b for b in nodes if a != b)) for a in nodes]
            for j in range(r):
                assert sum(u * a**j for u, a in zip(w, nodes)) == int(j == r-1)
                count += 1
    return count


def finite_spectra():
    count = 0
    h = Q(2**320) + Q(1, 8)
    # Scalar identity with an integer platform and a fixed 1/8 reference offset.
    for t, x, p in product(range(1, 5), range(2, 7), range(1, 7)):
        for energies in ((0,), (0, 0, 1), (0, 1, 2, 2)):
            def partition(v, y):
                return int(h) + sum(Q(2) ** int((64-j)*v*y) for j in energies)

            z = partition(t, x)
            assert z == partition(Q(t, p), p*x)
            normalized = (z-h) / Q(2) ** (64*t*x)
            assert normalized == sum(Q(2) ** (-j*t*x) for j in energies) - Q(1, 8*2**(64*t*x))
            count += 1
    return count


def tilt():
    count = 0
    for d, v, y in product(range(1, 9), range(1, 19), range(1, 27)):
        theta = Q(v, 18) ** 2
        x = Q(18, v)
        w = d * theta
        exponent = lambda s: (s - 1)*w - d + Q(d)/s
        assert exponent(x) == -d*(1-Q(v, 18))**2
        assert exponent(1+Q(y, 5)) >= exponent(x)
        count += 1
    return count


def frequencies():
    count = 0
    # The cosine inequality used after the positive convolution in Z3.
    for j in range(-40, 41):
        c = Q(j, 40)
        prev, cur = Q(1), c
        for n in range(1, 33):
            assert 0 <= 1-cur <= n*n*(1-c)
            prev, cur = cur, 2*c*cur-prev
            count += 1
    # Six convolutions of the uniform law on [-1,1] and two derivatives.
    for r in range(3):
        for degree in range(8):
            moment = Q(0)
            for k in range(6):
                l, u = -6+2*k, -4+2*k
                for j in range(k+1):
                    a = -6+2*j
                    for b in range(6-r):
                        c = Q((-1)**j * comb(6, j) * comb(5-r, b)
                              * (-a)**(5-r-b), 64*factorial(5-r))
                        power = degree + b + 1
                        moment += c * Q(u**power-l**power, power)
            poly = [Q(int(i == 0)) for i in range(8)]
            for _ in range(6):
                poly = [sum(poly[d-i]/factorial(i+1) for i in range(0, d+1, 2))
                        for d in range(8)]
            expected = Q(0) if degree < r else (-1)**r * factorial(degree) * poly[degree-r]
            assert moment == expected
            count += 1
    return count


def real_tests():
    count = 0
    # Floating point consistency checks, not a proof of Z4 or convergence.
    for xi, j in product((0, 0.5, 1, 2), range(-2000, 2001)):
        y = j/100
        kernel = (sin(y/8)/(y/8))**6 if y else 1
        target = exp(-xi*y) if abs(y) <= 1 else 0
        assert (1-xi*y-20*y*y)*kernel <= target <= (1-xi*y+20*y*y)*kernel
        count += 1
    return count


if __name__ == "__main__":
    assert __debug__
    for run in (newton, continuous_spectrum, vandermonde, finite_spectra,
                tilt, frequencies, real_tests):
        print(run.__name__, run(), "passed")
