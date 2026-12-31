"""Finite exact checks for Turn.md and Energy.md. Python standard library."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, log, ceil
from random import Random

rng = Random(425)


def shifts():
    count = 0
    for n, k, a in product(range(6, 28), range(1, 5), range(1, 9)):
        x = 1 - F(k, n)
        # At displacement one, the other column minus n times the first.
        assert (0 - n * x, n - n) == (-n * x, 0)
        # Fixed physical heat time x and displacement b. The other column
        # is t times (C-A), with C=(b,x), A=(x,b).
        b = F(a, 30)
        y = n * (x + b)
        t = x * y / (x * x - b * b)
        assert t * (1 - b / x) == n
        assert (t * (b - x) + n * x, t * (x - b) + n * b) == (0, y)
        assert x * y == t * (x * x - b * b)
        assert y / x * (b / x) ** 2 / (1 - (b / x) ** 2) == t - y / x
        count += 1
    return count


def resolvent():
    count = 0
    for i, j, h in product(range(-7, 10), range(1, 10), (1, 7, 211)):
        z = F(i, 11)
        r = F(j, 6)
        zeta = z**3 / (z - 1)
        f = r**2 * (1 - r)
        c = (F(1), z, z**2 - zeta)
        assert sum(c) == 1 / (1 - z)
        assert sum(c[l] * r**l for l in range(3)) * (1 - z * r) == 1 - zeta * f
        if 1 - zeta * f and 1 - z * r:
            for s in range(5, 8):
                assert sum(c[l] * (r ** (s + l) / (1 - zeta * f) - h)
                           for l in range(3)) == r**s / (1 - z * r) - h / (1 - z)
                count += 1
        for power in range(9):
            lhs = sum((-1) ** l * comb(power, l) * (h + r ** (5 + 2 * power + l))
                      for l in range(power + 1))
            assert lhs - (h if power == 0 else 0) == r**5 * f**power
            count += 1
    return count


def second():
    count = 0
    for n, v, a, l, c in product(range(5, 24), range(3), range(4),
                                  range(-2, 3), range(-3, 4)):
        # Hessian of g=log F in (b,w) from M15.
        gbb = -v + 2 * n * c - n * n * a
        gbw = c - n * a + l
        assert -gbb - 2 * n * l + n * n * a + 2 * n * gbw == v
        count += 1
    return count


def collision():
    # At a repeated root the centered polynomial has form
    # z^d+b^2 sum_j q_j z^(d-j). Use Newton to compute the exact second
    # jet of sum exp(n z_i). Compare to the O(b^2) resolvent trace.
    count = 0
    for d in range(1, 8):
        for _ in range(10):
            q = [F(0)] + [F(rng.randint(-9, 9), rng.randint(1, 6)) for _ in range(d)]
            for n in (1, 3, 7, 19):
                jets = [F(0)]
                # Modulo b^4 all products q_j b^2 p_(s-j) vanish.
                for j in range(1, 2 * d + 3):
                    jets.append(-j * q[j] if j <= d else F(0))
                lhs = sum(n**j * jets[j] / factorial(j) for j in range(1, len(jets)))
                # Coefficient of z^-1 in e^(nz) d_z [sum q_j z^-j].
                rhs = -sum(q[j] * n**j / factorial(j - 1) for j in range(1, d + 1))
                assert lhs == rhs
                for lam in [F(1, 3), F(1, 11)]:
                    # Substitution z -> (z+lam)/(1-b^2)-lam yields
                    # d*n*lam plus the same jet.
                    assert 2 * (lhs + d * n * lam) == 2 * rhs + 2 * n * d * lam
                    count += 1
    return count


def newton(roots, length):
    # Recover det(I-zA) from integer power sums, including extra zero roots.
    moments = [sum(x**j for x in roots) for j in range(1, length + 1)]
    coeff = [F(1)]
    for j in range(1, length + 1):
        coeff.append(-sum(coeff[j-i] * moments[i-1] for i in range(1, j+1)) / j)
    direct = [F(1)]
    for root in roots:
        direct = [a - root * b for a, b in zip(direct + [F(0)], [F(0)] + direct)]
    assert coeff[:len(direct)] == direct and not any(coeff[len(direct):])
    return coeff


def fractional():
    count = 0
    for d, q, j in product(range(1, 6), range(1, 9), range(1, 7)):
        roots = [F(rng.randint(1, 5), rng.randint(1, 7)) for _ in range(d)] + [F(0)]
        # 1 versus (q+1)/q on a common mesh.
        a = newton([x**q for x in roots], d + 3)
        b = newton([x**(q + 1) for x in roots], d + 3)
        ma, mb = (-1)**d * a[d], (-1)**d * b[d]
        assert ma**(q + 1) == mb**q
        assert sum((x**q)**((q + 1)*j) for x in roots) == sum(
            (x**(q + 1))**(q*j) for x in roots)
        count += 1
    return count


def weighted():
    # Coefficients of the homogeneous expansion for one conditional pair.
    count = 0
    for s, w, u, t, d in product(range(-2, 3), range(-2, 3), range(-4, 5),
                                   range(1, 7), range(1, 4)):
        x = F(2 * u + 1, 3)
        psi = s * w - d * x*x
        assert t*t * psi == s * (w * t*t) - d * (x*t)**2
        # A linear resonance of speed v must pay gamma >= v^2/(4C).
        v, C = x, F(d)
        y, gamma = -v / (2*C), v*v / (4*C)
        assert -gamma - v*y == C*y*y
        probe = F(w, t)
        assert C*probe**2 + v*probe + gamma == C*(probe-y)**2
        count += 1
    return count


def cutoff():
    # Numerical size check only. Test finitely many j near the crossover.
    count = 0
    for ell, logh in product(range(1, 8), (100, 300, 1000, 10**4, 10**6)):
        B = logh / log(2 + logh)
        j0 = ceil(1000 * ell * (ell + 1) * B)
        for j in range(j0, j0 + 20):
            exponent = j*log(2) + (1+ell)*logh - j*log(j+2)/(4*ell)
            # The crossover scale depends on ell and the fixed radius.
            assert exponent <= j*log(2) - (1+ell)*logh
            count += 1
    return count


if __name__ == '__main__':
    for routine in (shifts, resolvent, second, collision, fractional, weighted, cutoff):
        print(routine.__name__, routine())
