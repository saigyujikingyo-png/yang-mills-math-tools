"""R109 rational enclosures. No imports from the R108 script."""
from fractions import Fraction as R
from math import isqrt


class Enclosure:
    def __init__(self, low, high=None):
        self.a = R(low)
        self.b = R(high) if high is not None else self.a
        assert self.a <= self.b

    def __add__(self, other):
        other = bounds(other)
        return Enclosure(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Enclosure(-self.b, -self.a)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = bounds(other)
        corners = [x * y for x in (self.a, self.b) for y in (other.a, other.b)]
        return Enclosure(min(corners), max(corners))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.a * self.b > 0
        return Enclosure(1 / self.b, 1 / self.a)

    def __truediv__(self, other):
        return self * bounds(other).reciprocal()

    def __rtruediv__(self, other):
        return self.reciprocal() * other


def bounds(x):
    return x if isinstance(x, Enclosure) else Enclosure(x)


def root(x):
    x = bounds(x)
    scale = 1 << 96
    floor = lambda y: isqrt(y.numerator * scale**2 // y.denominator)
    return Enclosure(R(floor(x.a), scale), R(floor(x.b) + 1, scale))


s = root((2 - root(2)) / 4)
c = root((2 + root(2)) / 4)
d = 1 - c
eps = R(1, 200)
z = lambda r: eps + 1 / (r - eps)


def tangent(r):
    """Value and both partials of G + G^2/9 at (r,1/r)."""
    a, b = root(16 - r**2), root(16 - 1 / r**2)
    g = (17 - a * b) / 12
    u = (1 / r + r * b / a) / 12
    v = (r + a / (b * r)) / 12
    return g + g * g / 9, u * (1 + 2 * g / 9), v * (1 + 2 * g / 9)


def report(name, lower, floor):
    val = bounds(lower).a
    assert val > R(floor), (name, float(val), floor)
    print(f"{name:19s} {float(val):.9f} > {floor}")


def small():
    r = R('.31')
    report("first segment", R('11.169') - r - R('.681') * r**2, '10.793')
    assert 2 < 1 / R('.43') < z(r) < R(10, 3)
    assert (4 - z(r)) * (2 + z(r)) / 24 - R(1, 24) > R('.1')


def large():
    x, y = R('.43'), 1 + eps
    h, u, v = tangent(x)
    t = R(15, 14)
    assert 0 < u.a and 0 < v.a and t * (u * y + v).b < 1
    # Reconstruct the weighted four-step completions instead of rounding prices.
    w = R(12, 11)
    price = R(0)
    for rate, first, p, q in (
            ('.35', '1', '1.98', '2.08'), ('.35', '.5', '1.4', '2.07'),
            ('.29', '1', '2.05', '2.15'), ('.29', '.5', '1.46', '2.11')):
        rate, first, p, q = map(R, (rate, first, p, q))
        det = first * w**3 / rate
        assert p * q > w**2 and det > 0
        r = (det + w**2 * p) / (p * q - w**2)
        price += (first + 3 * w - (p + q + r +
                   (first**2 * (q * r - w**2) + w**2 * (p * q - w**2)) / det) / 2)
    for r in [x, y]:
        Y = z(r)
        low = (10 - r - Y + 4 * price - R('.35') * (r + r**2 / 4)
               - R('.29') * (Y + Y**2 / 4) + t * (h + u * (r - x) + v * (Y - 1 / x)))
        report(f"large {float(r):.3f}", low, '10.774')


def parallel():
    x, y = R('.31'), R('.43')
    nu = R('.27')
    k = s * (R(4, 3) - 1 / (6 * c * s) - nu)
    assert k.a > R(20, 192)
    h = k / (8 * k + 1)
    f = 5 * k / (192 * k - 20)
    assert (2 * s / 3 - h * s * s - f * (4 * s * s + 16 * d * s) - nu * s).a > 0
    assert (1 + s * x - (x + 1 / x) * (1 + y) / 12).a > 0
    assert 2 * x > R(1, 4) + y**4 / 12
    for r in [x, y]:
        p = (6 - r + 64 * d - (2 * s / 3 + s * s / (R(3, 2) - 3 * s)) * r**2
             + h * s * s * (20 - r**2 / 2)
             - f * (96 * d * d + (2 * s * s - 8 * d * s) * r**2) + R('.1')
             + nu * (4 - 1 / r - 16 * d - s * r + (r + 1 / r)**2 / 24)
             - nu * (z(x) - 1 / x))
        report(f"parallel {float(r):.2f}", p, '10.772')


def perpendicular():
    m, ell = R(12, 35), R(9, 35)
    h0 = R(1, 6) + (ell - m) / 2
    f0 = m / 8 - ell / (8 * (1 + 4 * ell))
    for index, row in enumerate(((310, 360, 397, 188, 520, 343),
                                 (360, 430, 388, 295, 418, 390)), 1):
        x, y, al, a, j, p = (R(n, 1000) for n in row)
        g, u, v = tangent(p)
        b = 1 / (2 * m) - 3 * s + 2 * c - 4 * al
        beta = m / (m / 6 + 5 / (12 * a))
        nu = 1 + m - m / (4 * al * s) - j
        k = j * s
        h = k * h0 / (k + h0)
        f = k * f0 / (k - 4 * f0)
        assert al < c.a / 2 and a < b.a and nu.a > 0 and k.a > 4 * f0
        assert u.a > 0 and 0 < v.a < v.b < 1
        DL = (1 - m) * s - h * s * s - f * (4 * s * s + 16 * d * s)
        Dr = ((1 + m) * s / 2 + 3 * m * s * s / 2 * (1 / (b - a) + 1 / b)
              + h * s * s / 2 + f * (2 * s * s - 8 * d * s))
        assert Dr.a > 0 and DL.a > 0 and (DL + nu * (u - s)).a > 0
        assert (1 + s * x - u * y - v).a > 0
        assert (beta + nu * (v - 1)).a > 0
        for r in [x, y]:
            low = (6 + 48 * (1 + m) * d + 24 * h * s * s - 96 * f * d * d
                   - r - Dr * r**2
                   + nu * (4 - z(r) - 16 * d - s * r + g + u * (r - p) + v * (z(r) - 1 / p)))
            report(f"vertical{index} {float(r):.2f}", low, '10.772')


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    small()
    large()
    parallel()
    perpendicular()
    assert eps / (1 + eps) > R(1, 202)
    print("certified threshold", eps, "and gap", R(1, 202))
