"""Exact verification of the two-variable modular test. Standard library only."""

from fractions import Fraction as F
from math import comb, factorial, gcd


# P(s,t) = A(s) + t B(s). Coefficients in ascending order.
A = (
    55011664588, 13780525621846, -5250162985980, 2013035910545,
    -1146326774945, 327665034466, -66648366015, 9193152210,
    -757007790, 34641970, -801845, 7210,
)
B = (
    -15942503851560, 3298927251015, -1649528835075, 1045863153225,
    -290827948950, 56289833985, -7065352140, 499402860, -17760600, 246675,
)
T = F(529, 64)


def xy_coefficients():
    """Expand P(x+z,x*z) directly, retaining exact integer coefficients."""
    coeff = {}
    for shift, row in enumerate((A, B)):
        for degree, c in enumerate(row):
            for i in range(degree + 1):
                key = (i + shift, degree - i + shift)
                coeff[key] = coeff.get(key, 0) + c * comb(degree, i)
    return coeff


def laguerre_row(n):
    """n! L_n^(1)(x) from the change y -> 1/y with weight 2."""
    return tuple((-1)**j * comb(n + 1, j + 1) * (factorial(n) // factorial(j))
                 for j in range(n + 1))


def check_modular_identity():
    coeff = xy_coefficients()
    transformed = {}
    for (i, j), c in coeff.items():
        for a, u in enumerate(laguerre_row(i)):
            for b, v in enumerate(laguerre_row(j)):
                # The two coordinates interchange after inversion and reflection.
                key = (b, a)
                transformed[key] = transformed.get(key, 0) + c * u * v
    keys = coeff.keys() | transformed.keys()
    assert len(keys) == 78
    assert all(coeff.get((i, j), 0) == coeff.get((j, i), 0) for i, j in keys)
    assert all(coeff.get(k, 0) + transformed.get(k, 0) == 0 for k in keys)
    assert A[0] > 0 and 4*T == F(23, 4)**2
    print("modular transform: 78 exact coefficient identities, P(0,0) =", A[0])


def add(a, b, scale=1):
    out = list(a) + [0] * max(0, len(b) - len(a))
    for i, c in enumerate(b):
        out[i] += scale * c
    return tuple(out)


def shift(poly, a):
    return tuple(sum(c * comb(i, k) * a**(i-k)
                     for i, c in enumerate(poly) if i >= k)
                 for k in range(len(poly)))


def certify_interval(poly, a, b):
    """All coefficients of (1+z)^d p((a+b*z)/(1+z)) are positive."""
    assert a < b
    d = len(poly) - 1
    row = shift(poly, a)
    values = tuple(sum(row[i] * (b-a)**i * comb(d-i, k-i) for i in range(k+1))
                   for k in range(d+1))
    assert min(values) > 0, (a, b, min(values))


def certify_range(poly, a, b, width=F(1, 4)):
    a, b = F(a), F(b)
    pieces = 0
    while a < b:
        right = min(a + width, b)
        certify_interval(poly, a, right)
        a = right
        pieces += 1
    return pieces


def check_signs():
    top = add(A, (0, 0) + B, F(1, 4))
    threshold = add(A, B, T)
    exp_lower = tuple(F(1, factorial(i)) for i in range(25))
    n = 0
    for poly in (A, top):
        n += certify_range(poly, 0, 2)
        n += certify_range(add(poly, exp_lower, 12*A[0]), 2, 40)
    for poly in (B, threshold):
        n += certify_range(poly, F(23, 4), 40)
    for poly in (A, B):
        assert min(shift(poly, F(40))) > 0
    print("signs: %d compact rational intervals and two half-lines" % n)
    # Negative checks. The test has to be negative somewhere, and its sign
    # is not certified by checking only the equal-coordinate ray.
    def value(s, t):
        return sum(c * s**i for i, c in enumerate(add(A, B, t)))
    assert value(3, F(9, 4)) < 0
    assert value(7, 0) < 0 < value(7, F(49, 4))
    assert value(5, 6) < 0
    assert F(1, 24) - F(40*3, 2*20**3) > F(1, 32)
    print("counterchecks and cutoff margin passed, uv <", T)


def check_integer_transforms():
    """Right S and T permute the triangular representatives modulo left SL2."""
    total = 0
    for n in range(1, 65):
        divisors = [a for a in range(1, n+1) if n % a == 0]
        sigma = sum(a**3 for a in divisors)
        assert n**3 * sum(F(1, a**3) for a in divisors) == sigma
        reps = {(a, j, n//a) for a in divisors for j in range(n//a)}
        assert {(a, (j+a) % d, d) for a, j, d in reps} == reps
        inversions = set()
        for a, j, d in reps:
            assert n * F(a, d)**2 == F(a**3, d)
            g = gcd(j, d)
            # Reduce [[j,-a],[d,0]] with first row (u,w).
            u = pow(j//g, -1, d//g) if d != g else 0
            w = (g-u*j)//d
            assert u*j + w*d == g
            assert u*(j//g) + w*(d//g) == 1
            inversions.add((g, (-u*a) % (n//g), n//g))
        assert inversions == reps
        total += len(reps)
    print("integer transforms: S and T permute %d representatives for n = 1..64" % total)


if __name__ == "__main__":
    check_modular_identity()
    check_signs()
    check_integer_transforms()
