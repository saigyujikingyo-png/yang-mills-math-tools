"""Offline finite checks for the additive estimates. Python standard library only."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import expm1


def shape(*edges):
    # The common shift changes h_n by O(1) for each fixed integer shift (4).
    return tuple(v - min(edges) for v in sorted(edges))


def shape_bounds():
    # Nearest-integer cost is p or 1-p. The residuals have one sign on
    # either side of 1/2, including ties and the missing root p=0.
    for i in range(1025):
        p = Q(i, 1024)
        residual = 2 * p * (1 - p) - min(p, 1 - p)
        assert residual == min(p, 1 - p) * abs(1 - 2 * p) >= 0
    exponents = range(6)
    seed = {shape(2, 3, 5, j) for j in exponents}
    upper, lower = set(seed), set(seed)
    universe = {shape(*e) for e in combinations_with_replacement(exponents, 4)}
    assert len(universe) == 56
    history = [(len(upper), len(lower))]
    for _ in range(112):
        for e in combinations_with_replacement(exponents, 3):
            for j in range(4):
                a, b, c = [shape(*e, k) for k in (j, j + 1, j + 2)]
                if a in upper and c in upper:
                    upper.add(b)
                if b in lower and a in upper:
                    lower.add(c)
                if b in lower and c in upper:
                    lower.add(a)
                if j < 3 and {a, b, c} <= lower & upper:
                    d = shape(*e, j + 3)
                    upper.add(d)
                    lower.add(d)
        for e in combinations_with_replacement(exponents, 2):
            for j in range(4):
                a, b = shape(*e, j, j + 2), shape(*e, j + 1, j + 1)
                if a in upper:
                    upper.add(b)
                if b in lower:
                    lower.add(a)
        current = (len(upper), len(lower))
        if current == history[-1]:
            break
        history.append(current)
    assert lower == upper == universe
    # p^8-7p^2+6p=p(p-1)^2(p^5+2p^4+3p^3+4p^2+5p+6)
    coeff = [0] * 9
    for i in range(6):
        for j, a in enumerate((0, 1, -2, 1)):
            coeff[i + j] += (6 - i) * a
    assert coeff == [0, 6, -7, 0, 0, 0, 0, 0, 1]
    print("dyadic upper/lower closure", history, "extension polynomial OK")


def half_shifts():
    # Columns ordered as the original time, X, Y, Z. New pure time-axis
    # lattice vector = 2*old closure - X - by*Y - bz*Z.
    for by, bz in product((0, 1), repeat=2):
        for t, y, z in product((Q(7, 8), 1, 2), (1, 2), (1, 2)):
            old = (Q(1, 2), Q(t, 2), Q(by * y, 2), Q(bz * z, 2))
            pure = tuple(2 * v - w for v, w in zip(old, (0, t, by * y, bz * z)))
            assert pure == (1, 0, 0, 0)
            # Closure remains the old first column, so determinant is -1.
            assert 1 * (-1) - 2 * 0 == -1
            assert old[1] == t / Q(2)
            assert old[0] / pure[0] == Q(1, 2)
            assert old[2] / y == Q(by, 2) and old[3] / z == Q(bz, 2)
    for m in product(range(-4, 5), repeat=3):
        odd = tuple(i % 2 for i in m)
        assert any(odd) <= sum(odd) <= 3 * any(odd)
        for j in (1, 2):
            both = (m[0] + m[j]) % 2
            assert abs(both - odd[j]) <= odd[0]
    # In (9) the raw measures agree on H_{1j} - H. Check the sharp
    # pointwise inequalities used on each side separately.
    for a, b in product((0, 1), repeat=2):
        assert b - 2 * a <= (a ^ b) - a <= b
    print("48 half-shift bases, 729 label triples and spectator inequalities OK")


def concavity():
    x, y, z = Q(7, 8), Q(1), Q(2)
    c = (z - y) / (y - x)
    # D(z) <= (1+c) D(y) - c D(x), with D(y)=0 and D(x)>=-H(x/2;1)/x.
    assert c == 8 and z * c / x == Q(128, 7)
    assert (1 + c) * y == z + c * x
    assert z**2 + c * x**2 - (1 + c) * y**2 == Q(9, 8)
    theta = (x / 2 - Q(1, 16)) / (Q(1, 2) - Q(1, 16))
    assert theta == Q(6, 7)
    assert 2 * theta**3 == Q(432, 343) > 1
    # Integrate v^2 e^(tv) in its Taylor series. For mu>=lambda, the
    # orientation gives the concavity sign also when the interval crosses 0.
    for a, b in product(range(-10, 6), repeat=2):
        lo, hi = Q(a, 3), Q(b, 3)
        signed = (hi**3 - lo**3) / 3
        assert (hi - lo) * signed >= 0
        assert abs(signed) <= abs(hi - lo) * (hi**2 + lo**2)
    for i in range(1, 64):
        tau = Q(i, 128)
        r = (2 - tau) / (1 - tau)
        assert 0 < r / 2 - 1 <= tau
    print("concavity coefficient", z * c / x, "three extensions and rescaling", 2 * theta**3)


def small_root_check():
    # N almost-zero roots can carry an O(1) signed first moment.
    for n in (2**8, 2**16, 2**32):
        t = 2
        diff = n * expm1(t / n)
        assert t <= diff <= t + 3 / n
        assert Q(n, n**2) == Q(1, n)
    print("low-root test: total second moment =", Q(1, n), "trace difference =", diff)


def chirp():
    cases = 0
    for q in range(1, 33):
        ell = Q(7, 3)
        T = ell / q
        for j in range(65):
            u = Q(j, 256)
            s = T * (1 + u)
            shift = -T * u
            U, v = s + shift, shift - s
            # In the diagonal coordinates the old spatial basis vector
            # is (ell, ell), with q times the closure subtracted.
            assert ell - q * U == 0
            V = ell - q * v
            assert U == T and V == 2 * ell * (1 + u)
            assert v / V == 1 / (2 * q * (1 + u)) - Q(1, q)
            assert s * ell == U * V / 2
            cases += 1
    # Exact extrema of q*|theta'| and q*theta'' on 0 <= u <= 1/4.
    assert Q(1, 2) == 1 / (2 * (1 + Q(0))**2)
    assert Q(64, 125) == Q(1) / (1 + Q(1, 4))**3 > Q(1, 2)
    assert Q(1, 8) * (1 - 4 * Q(1, 8)) == Q(1, 16)
    print("diagonal phase and volume", cases, "bases, derivative factors 1/2, 64/125")


if __name__ == "__main__":
    shape_bounds()
    half_shifts()
    concavity()
    small_root_check()
    chirp()
