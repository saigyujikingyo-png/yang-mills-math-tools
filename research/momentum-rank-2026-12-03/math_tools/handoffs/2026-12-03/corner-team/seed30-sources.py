"""Round 30. Rational certificates for the three-height example and bounds."""
from fractions import Fraction as F
from math import ceil, comb, factorial, floor, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


SCALE = 10**45


def down(x):
    return F(floor(x*SCALE), SCALE)


def up(x):
    return F(ceil(x*SCALE), SCALE)


def exp_minus(z):
    """Taylor bracket at z/64, then six outward-rounded squarings."""
    x = z/64
    assert 0 <= x <= 1
    term = partial = F(1)
    for j in range(1, 41):
        term *= -x/j
        partial += term
    lo, hi = down(partial-term), up(partial)  # odd 39 and even 40
    assert 0 < lo <= hi
    for _ in range(6):
        lo, hi = down(lo*lo), up(hi*hi)
    return lo, hi


def transverse(m, t):
    a, b = exp_minus(m*t)
    u = t*t+4
    k = isqrt(u*SCALE*SCALE)
    c = exp_minus(m*F(k+1, SCALE))[0]
    d = exp_minus(m*F(k, SCALE))[1]
    lo, hi = a/(t*t)-d/u, b/(t*t)-c/u
    center = down((lo+hi)/2)
    assert 0 < lo <= hi
    return center, max(abs(center-lo), abs(hi-center))


def inverse(a):
    n = len(a)
    aug = [row[:] + [F(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        pivot = aug[i][i]
        assert pivot
        aug[i] = [x/pivot for x in aug[i]]
        for j, row in enumerate(aug):
            if i != j:
                aug[j] = [x-row[i]*y for x, y in zip(row, aug[i])]
    assert all(row[j] == (i == j) for i, row in enumerate(aug) for j in range(n))
    return [row[n:] for row in aug]


def matching():
    heights = (1, 2, 4)
    times = sorted({i+j+h for i in heights for j in heights for h in (0, 1)})
    assert times == list(range(2, 10))
    masses = [F(j, 100) for j in (10, 15, 27, 47, 76, 117, 175, 271, 600)]
    a = [[F(1)]*len(masses)]
    v = [F(1)]
    err = F(0)
    for t in times:
        values, widths = zip(*(transverse(m, t) for m in masses))
        a.append(list(values))
        err = max(err, sum(widths))
        v.append(F(1, t*t)-F(1, t*t+4))
    inv = inverse(a)
    norm = max(sum(map(abs, row)) for row in inv)
    x = [sum(i*j for i, j in zip(row, v)) for row in inv]
    assert all(sum(i*j for i, j in zip(row, x)) == y for row, y in zip(a, v))
    delta = err*norm
    assert err < F(1, 10**41) and norm < 227_000_000 and delta < 1
    radius = delta*max(map(abs, x))/(1-delta)
    assert radius < F(1, 10**30)
    assert all((-1)**i * c > radius for i, c in enumerate(x))
    z = sum(x[::2])
    lo, hi = 1/(z+5*radius), 1/(z-5*radius)
    assert F(55030797150, 10**12) < lo <= hi < F(55030797151, 10**12)
    print("eight times, inverse norm and coefficient radius below", 227_000_000, "1e-30")
    print("signed coefficients (display only)", *(f"{float(c):.10f}" for c in x))
    print("zero mass atom in (0.055030797150, 0.055030797151)")


def bounds():
    for k in range(1, 257):
        # Coefficients of L_k^(1) give the two inverse power sums.
        first = F(comb(k+1, 2), k+1)
        second = first**2-F(comb(k+1, 3), k+1)
        assert first == F(k, 2) and second == F(k*(k+2), 12)
        assert first/second == F(6, k+2)
    # pi < 22/7 and pi > 3 follow from Machin's formula.
    def atan_bounds(q):
        s = sum((-1)**j*F(1, (2*j+1)*q**(2*j+1)) for j in range(8))
        return s, s+F(1, 17*q**17)
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    assert 3 < 16*a-4*d < 16*b-4*c < F(22, 7)
    e_hi = sum(F(1, factorial(j)) for j in range(10))+F(11, 10*factorial(10))
    # R=4, L=2, M_* = 1/10. B=pi, mu_* <= 1/30.
    N = 74
    scale = 1+F(2, 30)
    exponent = 14*F(22, 7)+1+F(1, 10)
    decay_bound = e_hi**floor(exponent)/(1-(exponent-floor(exponent)))
    assert 24*scale*decay_bound < 2**(N-3)
    k = 256
    assert F(117*N*N*k, 3) < 55_000_000
    assert F(3, k+2-2) == F(3, 256)
    assert 3/(F(k+2-2)-F(1, 5)) == F(15, 1279)
    assert 16*k*F(17, 4) == 17_408 < k*(k+4)/F(22, 7)
    print("Laguerre checks", k, "N", N, "zero shell Gamma <=", 17_408)
    print("all-shell shifted Gamma <", 55_000_000, "for k=256, M <= 0.1")


if __name__ == "__main__":
    matching()
    bounds()
