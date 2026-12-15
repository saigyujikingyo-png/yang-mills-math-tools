"""Exact algebra checks for U1–U32. Read-only, Python standard library."""

from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import re


# Laurent polynomials in r=1/q with eta^2=1-r^2. The other variables are
# independent. Reducing the eta power gives a unique normal form A + eta B.
class Poly:
    names = ("r", "eta", "tau", "T", "X", "Y")
    unit = (0,) * len(names)

    def __init__(self, coeffs):
        self.terms = {k: v for k, v in coeffs.items() if v}

    @classmethod
    def var(cls, name, power=1):
        key = list(cls.unit)
        key[cls.names.index(name)] = power
        return cls({tuple(key): F(1)})

    @classmethod
    def cast(cls, val):
        if isinstance(val, cls):
            return val
        return cls({cls.unit: F(val)})

    def __eq__(self, other):
        return self.terms == self.cast(other).terms

    def __add__(self, other):
        out = self.terms.copy()
        for k, v in self.cast(other).terms.items():
            out[k] = out.get(k, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __rsub__(self, other):
        return self.cast(other) - self

    def __mul__(self, other):
        out = {}
        for k, v in self.terms.items():
            for j, w in self.cast(other).terms.items():
                p, e, *rest = (a + b for a, b in zip(k, j))
                for n in range(e // 2 + 1):
                    key = (p + 2 * n, e % 2, *rest)
                    coeff = v * w * comb(e // 2, n) * (-1) ** n
                    out[key] = out.get(key, 0) + coeff
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, power):
        assert isinstance(power, int) and power >= 0
        out = Poly.cast(1)
        for _ in range(power):
            out = out * self
        return out


def check_saddle():
    r, e, t, T, X, Y = map(Poly.var, Poly.names)
    q = Poly.var("r", -1)
    h = e * q
    a = F(1, 2) * r**5
    # First and second derivatives of u sqrt(1+h^2 u^2)-a(u-1)^2/2 at 1.
    w1 = q + h**2 * r
    w2 = h**2 * (3 + 2 * h**2) * r**3 - a
    c = h * (2 + h**2) * r**3  # z_0'(1)
    assert q**2 - h**2 == 1
    assert q - h * e == r
    assert w1 - h * e - q == 0 and -h + e * q == 0
    assert c == e * (1 + r**2)
    assert 1 - e * c == r**4

    # Direct Hessian of w(u)-huz-sqrt(u^2-z^2) in (u,z).
    A = w2 + e**2 * q**3
    B = -h - e * q**3
    D = q**3
    assert A + 2 * B * c + D * c**2 == -a
    assert B + D * c == 0
    # Radial tangent (1,c+ah) is orthogonal to the angular tangent (eta,1)
    # for this Hessian. The angular and radial signs are opposite.
    z_r = c + a * h
    kappa = r**3 - a * h**2
    assert A * e + B * (1 + z_r * e) + D * z_r == 0
    assert q * (1 - e * z_r) == kappa
    assert kappa == r**3 * (1 - F(1, 2) * e**2)
    assert A * e**2 + 2 * B * e + D == r**5 - a * e**2
    assert A + 2 * B * z_r + D * z_r**2 == -a * (1 - F(1, 2) * e**2)

    # Check U12 from the original Hessian, including the b_T correction.
    ur, ui = X, t * h * q**3 * Y
    zr, zi = (c + t * a * h) * X, c * ui + Y
    im_s = 2 * (ui - e * zi)
    assert im_s == -2 * e * (1 - t) * Y
    quad = A * (ur**2 - ui**2) + 2 * B * (ur * zr - ui * zi)
    quad += D * (zr**2 - zi**2)
    # Multiply 2(Re(w-huz)-b_T) by T^2-r^2 to clear the denominator.
    den = T**2 - r**2
    lhs = den * quad + F(1, 4) * (q**3 * den + q) * im_s**2
    a0 = a * h**2 * q**3
    rhs = -a * den * (1 - a0 * t**2) * X**2
    rhs -= q**3 * (den * (1 - a0 * t**2) - e**2 * T**2 * (1 - t) ** 2) * Y**2
    assert lhs == rhs
    assert a0 == F(1, 2) * e**2
    assert den - e**2 * T**2 == r**2 * (T**2 - 1)
    # Positive decomposition of the Y^2 deficit for all 0 <= tau <= 1.
    gap = den * (1 - a0 * t**2) - e**2 * T**2 * (1 - t) ** 2
    assert gap == (den * (1 - a0) * t**2 + r**2 * (T**2 - 1) * (1 - t)**2
                   + 2 * den * t * (1 - t))
    print("U10–U12  exact Laurent identities, both tangent signs and all tau  OK")


def check_arcs():
    count = 0
    for H in (0, F(1, 20), F(3, 4), F(4, 3), 3, 12, 10**3, 10**9):
        H = F(H)
        # A rational majorant for W makes all choices exact.
        W = 2 * (1 + 2 * H)
        J = int(4 * (W + 2)) + 1
        V = 2 * (W + 3)
        S = J**2 * (F(9, 4) + V**2)
        T = J * (V + 4)
        C = 20 * T**2 * J * V * (W + 1)
        assert W**2 >= 4 * (1 + 4 * H**2)
        assert J > 4 * (W + 2) and V > 2 * (W + 2)
        assert T**2 > S + 5 * J**2 and C > 2 * T
        assert 4 * C > 5 * (W + 2)
        assert C**4 > 256 * T**4 * S * (W + 2)**2
        assert C**2 > 4 * T**2
        for u in map(F, ("1/2", "2/3", "1", "5/4", "3/2")):
            Q2 = 1 + H**2 * u**2
            z02, rho2 = H**2 * u**4 / Q2, u**2 / Q2
            assert u**2 - z02 == rho2 and rho2 > 0
            for d in (1, 2, J):
                for v in (F(0), F(1, 3), V):
                    for frac in (0, F(1, 2), 1):
                        z2 = frac**2 * z02
                        re = d**2 * (u**2 + v**2 - z2)
                        im2 = 4 * d**4 * v**2 * z2
                        assert 0 < re <= S
                        lower = re - im2 / (4 * (T**2 - re))
                        target = d**2 * (u**2 - z2 + v**2 / 2)
                        assert isinstance(target, F) and lower >= target > 0
                        # Direct comparison to b_T^2 after clearing its square root.
                        rhs = T**2 + re - 2 * lower
                        assert rhs > 0 and rhs**2 >= (T**2 - re)**2 + im2
                        if v == V:
                            assert target > (W + 1)**2
                        if frac == 1 and (d > 1 or v):
                            assert target > rho2
                        count += 1
    print(f"U4–U8    {count} exact arc and endpoint checks through H=10^9  OK")


def check_fixed_length():
    # Use X=p, Y=b_* as independent symbolic variables. T^2 and D_1^2
    # are then b_*^2+r^2 and b_*^2-eta^2.
    r, eta, _, _, p, b = map(Poly.var, Poly.names)
    q = Poly.var("r", -1)
    h = eta * q
    T2 = b**2 + r**2
    D2 = T2 - 1
    star = b * q
    assert D2 == b**2 - eta**2
    assert 1 + star**2 == T2 * q**2
    assert star**2 - h**2 == D2 * q**2
    assert T2 * q - star * b - r == 0
    assert b * star - h * eta - D2 * q == 0
    assert q - h * eta == r
    # Rationalization of both nonnegative losses is exact. This checks
    # their double zeros without subtracting near-equal floating point terms.
    assert T2 * (1 + p**2) - (b * p + r)**2 == (r * p - b)**2
    assert (b * p - h * eta)**2 - D2 * (p**2 - h**2) == (eta * p - b * h)**2
    assert r * star - b == 0 and eta * star - b * h == 0
    # Let c=sqrt(p^2-h^2), z_p=h D_1/c. Clear c^2 in the squared
    # formulas for stationarity and the value of the exponent.
    c2 = p**2 - h**2
    assert D2 * c2 + h**2 * D2 == D2 * p**2
    assert p**2 * h**2 * D2 == h**2 * (D2 * c2 + h**2 * D2)
    assert p**2 * D2 - h**2 * D2 == D2 * c2
    assert h**2 * D2 == eta**2 * (star**2 - h**2)
    # The real-axis boost in U15 gives the target energy after division by q.
    assert q**2 - h**2 == 1 and (q + h) * (q - h) == 1
    print("U15–U21  exact critical values, shifts and both double zeros  OK")


def check_gaussian():
    # Substitute lambda=2*pi/gamma. Then h=lambda*m/x,
    # N=gamma*x/C^2, and c_G=gamma*lambda^2/(2*C^2).
    hits = 0
    for gamma, lam, C, x in ((F(2), F(1), 32, 997),
                              (F(7, 3), F(2, 5), 123, 10**8)):
        N = gamma * x / C**2
        c = gamma * lam**2 / (2 * C**2)
        for m in range(-12, 13):
            for n in range(-12, 13):
                sigma_m = (lam * m / x)**2
                sigma_n = (lam * n / x)**2
                assert N * (sigma_n - sigma_m) / 2 == c * (n*n - m*m) / x
                assert N * sigma_m**2 == gamma * lam**4 * m**4 / (C**2 * x**3)
                hits += 1
    print(f"U22–U27  {hits} exact squared-momentum and Gaussian scalings  OK")


def check_semicircle():
    # After subtracting the reflected exponential, the integrand is
    # sinh(b sqrt(a^2-v^2))*cos(k v). Check its mixed coefficients after
    # dividing by pi*a^(2n+2j+2) using half-integer beta integrals.
    hits = 0
    for n in range(24):
        for j in range(24):
            moment = F(factorial(2*n) * factorial(2*j + 2),
                       4**(n+j+1) * factorial(n) * factorial(j+1) * factorial(n+j+1))
            direct = (-1)**n * moment / (factorial(2*n) * factorial(2*j+1))
            series = F((-1)**n * comb(n+j, n),
                       2 * 4**(n+j) * factorial(n+j) * factorial(n+j+1))
            assert direct == series
            hits += 1
    print(f"B31/U31  {hits} exact mixed coefficients of the semicircle kernel  OK")


def check_growing_window():
    hits = 0
    for q in map(F, (1, "5/4", "5/3", 2, "17/3", 11, 10**4, 10**15)):
        h2 = q**2 - 1
        T, r = 4 * q, 1 / q
        C = 8 * T
        x = 4 * T**2 * q
        R = x / C**2
        assert R == x / (1024*q**2)
        assert R * T / (x / T) == F(1, 64)
        assert x / (2*T) == 32 * R * T
        assert 4 + h2 <= 4 * q**2  # sqrt(4+h^2)-q >= 1/q
        # Window width <= T*q/4 implies p >= T*q/2,
        # sqrt(p^2-h^2) >= T*q/4 and Lambda'' <= 64/(T^2*q).
        assert T**2 * q**2 - 1 >= (3 * T * q / 4)**2
        assert (T*q/2)**2 - h2 >= (T*q/4)**2
        assert T * h2 / (T*q/4)**3 <= 64 / (T**2*q)
        assert (1 + (8*T*q)**2)**3 <= (9*T*q)**6
        for s in (r, 1, T/2, T):
            U, lam2 = x/s, 1 - s**2 / T**2
            assert (U-1)**2 - lam2 * U**2 == x**2 / T**2 - 2*x/s + 1
            assert (U-1)**2 - lam2 * U**2 >= x**2 / (2*T**2)
            for d in map(F, (1, 2, int(T)-1)):
                a2 = T**2 / d**2 - 1
                for p in (T*q/2, T*q, 8*T*q, 16*T*q):
                    z2 = a2 * (d**2 * p**2 - h2)
                    assert z2 == (T**2 - d**2) * (p**2 - h2 / d**2) > 0
                    if p >= 8*T*q:
                        assert p/(2*T*q**2) - 1/q >= p/(4*T*q**2)
                        assert p/(2*T) - q >= p/(4*T)
                    hits += 1
        # Squared identity for X*Q/(x*q) in the large-q case of U29.
        for Q in map(F, (2, 3, "11/4")):
            if q > Q:
                assert 1 <= (1 - 1/q**2)/(1 - 1/Q**2) <= 4
    print(f"U28–U32  {hits} exact growing-window checks through q=10^15  OK")


def check_sources():
    base = Path(__file__).resolve().parent
    doc = (base / "README.md").read_text(encoding="utf-8")
    tags = [int(n) for n in re.findall(r"\\tag\{U(\d+)\}", doc)]
    assert tags == list(range(1, 33))
    links = re.findall(r"\]\(([^)]+\.md)\)", doc)
    for link in links:
        assert (base / link).is_file(), link
    print(f"sources  {len(tags)} consecutive tags, {len(links)} local links  OK")


def check_old_range():
    # Enclose exp(1/3) using the first omitted term and a geometric ratio.
    x = F(1, 3)
    lo = sum(x**k / factorial(k) for k in range(8))
    hi = lo + x**8 / factorial(8) / (1 - x / 9)
    tanh_lo = (lo - 1) / (lo + 1)
    cosh_hi, sinh_hi = (hi + 1 / lo) / 2, (hi - 1 / hi) / 2
    cap = F(7, 50)
    assert tanh_lo > cap * cosh_hi
    assert 1 - F(1, 6)**2 - 2 * F(1, 6) * x > 0  # derivative sign
    assert 1 - F(1, 6)**2 - 2 * cap * sinh_hi > F(4, 5)
    # B(h) >= -1/u_* via log(u) >= 1-1/u and u_*q <= 1.
    q2_cap = 1 + 2 * F(1, 20)**2
    assert q2_cap < F(101, 100)
    assert F(1, 20) * q2_cap * F(3, 2)**2 < cap
    assert sum(F(41, 100)**j / factorial(j) for j in range(4)) > F(3, 2)
    print("B26–B27  exact endpoint, curvature and main-arc margins  OK")


def negative_controls():
    q, e = F(5, 3), F(4, 5)
    a = 1 / (2 * q**5)
    good = q**-5 - a * e**2
    bad = q**-5 - e**2
    assert good > 0 > bad
    # T=1 is at the boundary of the strict Y^2 bound at tau=0.
    assert e**2 / (1 - q**-2) == 1
    print(f"reversed angular curvature at h=4/3  chosen a gives {good}, a=1 gives {bad}")
    # For h=4/3, D_1=3/5 and b_*=1, the critical momentum is exactly q.
    # A wrong sign in the contour shift makes the derivative nonzero.
    h, d, b = F(4, 3), F(3, 5), F(1)
    assert b**2 == d**2 + e**2
    assert q * e / b - h == 0 and -q * e / b - h == -2 * h
    assert q * b - h * e - d**2 * q == 0
    print(f"wrong shift in U20  phase derivative divided by i is {-2*h}, expected 0")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all assertions are enabled.")
    check_saddle()
    check_arcs()
    check_fixed_length()
    check_gaussian()
    check_semicircle()
    check_growing_window()
    check_old_range()
    negative_controls()
    check_sources()
