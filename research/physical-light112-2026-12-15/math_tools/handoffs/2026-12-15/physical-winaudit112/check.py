"""Finite algebra checks for WA1–WA15. Uses the standard library and writes nothing."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
import re


@dataclass(frozen=True)
class C:
    re: Q
    im: Q = Q(0)

    @staticmethod
    def of(z):
        return z if isinstance(z, C) else C(Q(z))

    def __add__(self, z):
        z = C.of(z)
        return C(self.re + z.re, self.im + z.im)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.re, -self.im)

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return C.of(z) - self

    def __mul__(self, z):
        z = C.of(z)
        return C(self.re * z.re - self.im * z.im,
                 self.re * z.im + self.im * z.re)

    __rmul__ = __mul__

    def inv(self):
        n = self.re**2 + self.im**2
        return C(self.re / n, -self.im / n)

    def __truediv__(self, z):
        return self * C.of(z).inv()

    def __rtruediv__(self, z):
        return C.of(z) * self.inv()


I = C(Q(0), Q(1))
ZERO = C(Q(0))


def geometry():
    cases = 0
    swapped = 0
    ys = [(Q(0), Q(1))]
    for a, b, c in [(3, 4, 5), (5, 12, 13), (7, 24, 25), (9, 40, 41)]:
        for u, v in [(a, b), (b, a)]:
            for sign in (-1, 1):
                ys.append((Q(sign * u, v), Q(c, v)))
    for (y, L), S, J, q, s in product(
        ys, (Q(49), Q(256)), (Q(4), Q(25)), (Q(1, 7), Q(1, 16), Q(2, 9)),
        (Q(5, 4), Q(13, 7), Q(4)),
    ):
        X, a = S * q, J * q**2
        w, ray = C(1, -y), C(1, y) / L
        assert L**2 == 1 + y**2 and w * ray == C(L)
        t, rho = q * L * s, q**2 * L * (s**2 - 1)
        assert t**2 == L * (rho + q**2 * L)
        assert t**2 / L - a * L / J == rho
        r = 2 * q**2 + rho * ray
        tau = r / (2 * q)
        z = s * ray
        gamma, ell = (z + 1 / z) / 2, (z - 1 / z) / 2
        assert tau == t * gamma and t * ell == tau - q * w
        assert w * (r - q**2 * w) == C(t**2)
        assert tau.re - abs((tau - q * w).re) == q
        W = S / (2 * t) * (a * w / J + t**2 / w)
        eta = S / (2 * t) * (-a * w / J + t**2 / w)
        assert W == X * gamma and eta == X * ell and W * t == tau * X
        assert W.re > abs(eta.re)
        assert W.re == S / (2 * t) * (a / J + t**2 / L**2)
        if q**2 * S == 1:
            assert X**2 == S and t**2 == L * (rho + L / S)
        # All of these derivatives hold t, rather than rho, fixed.
        wy = I * S / (2 * t) * (-a / J + t**2 / (w * w))
        wa = S * w / (2 * t * J)
        c = I * (a / w - J * t**2 / (w * w * w))
        assert wy + c * wa == ZERO
        for E, P in [(Q(3), Q(-3)), (Q(3), Q(3)), (Q(5), Q(0)),
                     (Q(9, 2), Q(5, 3)), (Q(9, 2), Q(-5, 3))]:
            dp, dm = E + P, E - P
            original = -tau * E + (tau - q * w) * P
            assert original == -q * w * P - r * (E - P) / (2 * q)
            readout = -W * E + eta * P
            assert readout == -S / (2 * t) * (a * w * dp / J + t**2 * dm / w)
            assert readout.im == S * a * y * dp / (2 * t * J) - S * t * y * dm / (2 * L**2)
            assert (S * t * dm / (w * w * w)).im == -S * t * dm * y * (y**2 - 3) / L**6
            if E == -P:
                assert -wa * dp == ZERO
                assert -wa * dm != ZERO
                swapped += 1
            cases += 1
    return cases, swapped


def shell_counts():
    checked = 0
    for n, r, j, k in product(range(2, 8), range(1, 5), (1, 2, 4), (1, 2, 4)):
        S, J = Q(n**9), Q(n**8)
        # Choose a square R in the dyadic range to make all square roots rational.
        t = Q(max(1, n**4 // r))
        R = t**2
        M, delta, Z = R * t / S, J / (S * t), R**2 / S
        assert Z == t * M and delta == J * M / R**2
        assert M * delta == J * R / S**2 <= 1 and t * delta == J / S < 1
        assert R / S**2 * (Z + Z**2 / t) == R**3 / S**3 + R**4 * t / S**4
        assert t * R**4 / S**4 <= 1
        # Test a rational p*t in a model strip. No spectral data are generated.
        for l in (1, 2, 3, int(j * Z / 20), int(j * Z / 13)):
            if l < 1:
                continue
            for factor in (6, 7):
                p = Q(factor * l, t)
                dp, dm = k * delta / 2, 2 * p + k * delta / 2
                if dm > j * M:
                    continue
                E = p + dp
                assert E**2 - p**2 == dp * dm <= k * j
                assert l <= j * Z and M / (R * dm) <= Z / (R * l)
                z = max(1, t, t * p)
                assert p * t / z <= 1 and z <= 7 * (t + l)
                assert z / t * dp <= k * (1 + j)
                checked += 1
    assert checked > 500
    return checked


def powers():
    half = Q(1, 2)
    # At J = S^(8/9) the last dyadic sum can only be bounded by a constant.
    alpha = Q(8, 9)
    assert alpha * Q(9, 2) == 4
    assert alpha * 5 - 4 == Q(4, 9)
    assert alpha * 3 - 3 < 0 and alpha * 2 - 2 < 0
    assert Q(9, 2) - 1 == Q(7, 2)
    assert (alpha - half) * Q(2, 5) == Q(7, 45)
    assert 1 - alpha == Q(1, 9)
    assert alpha + 2 * (1 - alpha / 2) - 2 == 0
    assert 1 + 4 - 14 * half == -2
    # L24 integrated on L <= sqrt(S).
    assert 4 * half - Q(8, 3) == Q(-2, 3)
    assert 3 * half - 2 == -half
    for n in range(1, 101):
        roots = [Q(isqrt(10**12 * k), 10**6) for k in range(1, n + 1)]
        # Rational bounds for the two sums in WA14.
        assert sum(roots) <= n * (roots[-1] + Q(1, 10**6))
        assert sum(1 / (v + Q(1, 10**6)) for v in roots) <= 2 * roots[-1]
        alternating = [1, -1] * n
        assert sum(alternating) == 0 and sum(map(abs, alternating)) == 2 * n


def links():
    source = Path(__file__).with_name("README.md")
    doc = source.read_text(encoding="utf-8")
    for i in range(1, 16):
        assert doc.count(r"\tag{WA" + str(i) + "}") == 1
    links = re.findall(r"\]\(([^)]+\.md)\)", doc)
    assert len(links) >= 10
    resolved = sum((source.parent / link).is_file() for link in links)
    # A standalone copy of this audit can omit the other stages.
    if (source.parent.parent / "physical-light112" / "WINDOW.md").is_file() and (
        source.parent.parent.parent / "2026-12-14" / "physical-cusp108" / "README.md"
    ).is_file():
        assert resolved == len(links)
    return f"{resolved}/{len(links)}"


if __name__ == "__main__":
    cases, swapped = geometry()
    counts = shell_counts()
    powers()
    print(f"旋转与复指数 {cases} 组，交换正负号反查 {swapped} 组")
    print(f"反向锥边计数 {counts} 组，幂与端点通过，文档链接 {links()} 项")
