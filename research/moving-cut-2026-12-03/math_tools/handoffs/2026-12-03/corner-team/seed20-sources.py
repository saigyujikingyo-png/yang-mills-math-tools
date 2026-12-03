"""Arithmetic checks for the quantitative spectral-window lemma. No I/O besides stdout."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, cos, fsum, pi, sqrt


def phi(s):
    return 8 * (sqrt(1 + s / 4) - 1)


def det(mat):
    a = [row[:] for row in mat]
    ans = F(1)
    for j in range(len(a)):
        pivot = next((k for k in range(j, len(a)) if a[k][j]), None)
        if pivot is None:
            return F(0)
        if j != pivot:
            a[j], a[pivot] = a[pivot], a[j]
            ans = -ans
        ans *= a[j][j]
        for k in range(j + 1, len(a)):
            r = a[k][j] / a[j][j]
            for t in range(j + 1, len(a)):
                a[k][t] -= r * a[j][t]
    return ans


def checks():
    # b=2, c=4. Phi(4)>3 and Phi(7)>4, so S_*>8 and rho=1/2.
    s_star = 4 + phi(4 + phi(4))
    assert 8 ** 2 * (1 + F(4, 4)) > 11 ** 2
    assert 8 ** 2 * (1 + F(7, 4)) > 12 ** 2
    b, c, rho = F(2), F(4), F(1, 2)
    q, delta = (b + c) / 2, min(F(1), (c - b) / 2)
    r = delta / 16
    k1 = int((q + 4) / r)
    assert k1 == 112 and k1 * r == q + 4
    a = F(1, 12 * (2 ** k1))
    r2 = min(rho / 4, a / 192)
    k2 = int(1 / r2)
    assert k2 * r2 == 1 and k2 == 2304 * 2 ** 112
    assert rho ** 2 / 24 == F(1, 96)
    m = 1 + 2 * (q + 6) / delta
    C0 = 112 * (2 * q + 8) * m
    C = 14 * max(2 * C0 * (1 + 12 / a) ** 3, (b + 2) * (1 + 48 / rho ** 2) ** 3)
    assert C.denominator == 1
    print(f"S_star={s_star:.12f} K1={k1} K2={k2} kappa=2^(-K2)/96")
    print(f"C_2_4={C}")

    # The seed test includes the transfer endpoints lambda=0,1, even at j=0.
    nseed = 0
    for t in [F(1, 8), F(1, 4), F(2, 3)]:
        for j, k in product(range(6), range(65)):
            x = F(k, 64)
            seed = 2 * ((1 + t) * x ** (j + 1) - t * x ** j - x ** (j + 2)) / (1 - t)
            weight = 1 / x - x if t <= x < 1 else F(0)
            assert seed <= weight
            nseed += 1

    # Normalized cosine kernels. Positive Fourier coefficients have support [-N,N].
    for n in range(41):
        z = comb(2 * n, n)
        coeffs = [F(comb(2 * n, j), z) for j in range(2 * n + 1)]
        assert max(coeffs) == coeffs[n] == 1
        assert sum(coeffs) == F(4 ** n, z) <= 2 * n + 1
        if n:
            assert sum((-1) ** j * c for j, c in enumerate(coeffs)) == 0

    # Test the alternant lower bound for all listed time tables and sampled spectra.
    nalt = 0
    for d in range(1, 5):
        for times in combinations(range(7), d):
            for points in combinations([F(i, 7) for i in range(1, 7)], d):
                V = [[x ** j for j in times] for x in points]
                plain = [[x ** j for j in range(d)] for x in points]
                lower = points[0] ** (sum(times) - d * (d - 1) // 2) * det(plain)
                assert det(V) >= lower > 0
                nalt += 1
    print(f"seed_cases={nseed} kernel_degrees=0..40 alternants={nalt}")

    # A contour sanity check in the s-plane. The two endpoints are a zero-time
    # delta and an analytic constant. The middle atom s=9/4 is removed before integration.
    atoms = [(F(1, 2), F(1, 5)), (F(1, 4), F(1, 5)), (F(1, 8), F(1, 5))]
    assert [(1 - x) ** 2 / x for x, _ in atoms] == [F(1, 2), F(9, 4), F(49, 8)]
    def f(u):
        return 0.2 + sum(float(w * (1 / x - x)) / (u + float((1 - x) ** 2 / x))
                         for x, w in atoms if not b < (1 - x) ** 2 / x < c)
    # A circular contour with left end -3 and right end 1.
    n = 128
    zv = [complex(cos(2*pi*j/n), cos(pi/2-2*pi*j/n)) for j in range(n)]
    vals = [2*z*f(-1+2*z) for z in zv]
    residue = complex(fsum(v.real for v in vals), fsum(v.imag for v in vals)) / n
    assert abs(residue - 0.3) < 2e-14
    print(f"weighted_residue={residue.real:.12g} error={abs(residue-0.3):.3g}")

    # The translation-invariant two-dimensional kernel r^(|t|+|x|) has axial
    # positive one-step moments but fails the diagonal positive moment test.
    # D(n,k)=r^(2 max(n,abs(k))). At k-frequency pi its n=1 coefficient
    # summed over k is -r^2 (1-r^2)/(1+r^2), strictly negative.
    r0 = F(1, 2)
    diag = -r0 ** 2 * (1 - r0 ** 2) / (1 + r0 ** 2)
    assert diag == F(-3, 20)
    print(f"axial_flat_diagonal_one_step_at_pi={diag}")
    # Take the product in all four axes. These examples obey each single-axis
    # lower cone. Only the second also satisfies the three-momentum lower cone.
    for r0 in (F(1, 8), F(1, 16)):
        s = (1 - r0) ** 2 / r0
        diag = -r0 ** 2 * (1 - r0 ** 2) / (1 + r0 ** 2)
        assert s > 4 and (s > s_star) == (r0 == F(1, 16)) and diag < 0
        print(f"flat_transfer={r0} s={s} diagonal_at_pi={diag}")


if __name__ == "__main__":
    checks()
