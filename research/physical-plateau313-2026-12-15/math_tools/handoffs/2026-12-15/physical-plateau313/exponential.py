"""Exact algebra for E6, E8, the deleted block and the three-point obstruction."""

from fractions import Fraction as Q
from pathlib import Path
from random import Random
import re


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def c_form(x, y, j):
    # C(z) = diag(2,1) - (z/2) [[1,1],[1,0]]
    if j == 0:
        return 2 * x[0] * y[0] + x[1] * y[1]
    if j == 1:
        return -(x[0] * (y[0] + y[1]) + x[1] * y[0]) * Q(1, 2)
    return Q(0)


def check_jets():
    rng = Random(384)
    identities = tails = deleted = 0
    basis = [(Q(1), Q(0)), (Q(0), Q(1))]
    zero = (Q(0), Q(0))
    assert c_form(basis[0], basis[1], 1) != 0
    for h in range(-16, 17):
        z = Q(h, 16)
        assert 2 - z / 2 - z*z / 4 > 0
    # The local inverse really can fail at the target.
    assert 2 - Q(2, 2) - Q(4, 4) == 0

    for n in range(3, 9):
        for d in [Q(1, 128), Q(1, 256)]:
            # G has Schur complement L(z) and Y(z)=(f,U(z)f).
            # The off-diagonal entries are -C(z)U(z), the P block
            # is L(z)+U(z)^t C(z) U(z). U is a 2x2 polynomial.
            u = [None] + [tuple(tuple(rng.randrange(-2, 3) * d**j for _ in range(2))
                                for _ in range(2)) for j in range(1, n+1)]

            def apply_u(j, f):
                if not 1 <= j <= n:
                    return zero
                return tuple(dot(row, f) for row in u[j])

            def l_form(f, h, j):
                if j > 2*n:
                    return Q(0)
                return d**(2*n+1) * ((-1)**j) * (f[0]+f[1]) * (h[0]+h[1])

            def g_form(x, y, j):
                # Coefficient of z^j in <x,G(z)y>.
                xp, xr = x
                yp, yr = y
                ans = l_form(xp, yp, j) + c_form(xr, yr, j)
                for p in [0, 1]:
                    ans -= c_form(xr, apply_u(j-p, yp), p)
                    ans -= c_form(apply_u(j-p, xp), yr, p)
                    if xp != zero and yp != zero:
                        for a in range(1, j-p):
                            ans += c_form(apply_u(a, xp), apply_u(j-p-a, yp), p)
                return ans

            for f in [*basis, (Q(3, 5), Q(4, 5)), (Q(-4, 5), Q(3, 5))]:
                coeff = [(f, zero)] + [(zero, apply_u(j, f)) for j in range(1, n+1)]
                for k in range(1, n+1):
                    left = g_form(coeff[k], coeff[k], 0)
                    right = sum(g_form(coeff[i], coeff[j], 2*k-i-j)
                                for i in range(k) for j in range(k))
                    assert left == right - l_form(f, f, 2*k)
                    assert dot(coeff[k][1], coeff[k][1]) <= Q(1, 8)**(2*k)
                    identities += 1
                for k in range(1, n):
                    for j in range(k+1):
                        for x in [(w, zero) for w in basis] + [(zero, w) for w in basis]:
                            assert sum(g_form(x, coeff[i], j-i)
                                       for i in range(j+1)) == l_form(x[0], f, j)
                            tails += 1
                # One omitted direction couples to z*(4 f0 - 3 f1).
                # The uncompressed norm estimate would fail on e0.
                assert (4*f[0]-3*f[1] == 0) == (f == (Q(3, 5), Q(4, 5)))
                deleted += 1
    return identities, tails, deleted


def check_constants():
    cases = 0
    for c in [1, 2, 3, 8]:
        for b in [Q(1, 8), Q(1, 31), Q(1, 400)]:
            alpha = Q(1, 8)
            d = b * alpha**2 / (8*c*c)
            ratio = c*d / alpha
            assert ratio <= Q(1, 2)
            assert (ratio/(1-ratio))**2 / d <= b/2
            for k in range(1, 32):
                upper = sum((3*alpha)**i * (3*c*d)**(k+1-i) / (1-3*c*d)
                            for i in range(k+1)) / d
                assert upper <= 12*c*(3*alpha)**k
                cases += 1
    return cases


def check_three_points():
    for t in range(16, 100):
        d = Q(1, t)

        def operator(v):
            return 1 - (v+d)*(v+2*d)*(v+3*d)

        assert all(operator(-j*d) == 1 for j in [1, 2, 3])
        assert 0 < operator(0) == 1 - 6*d**3 < 1
        assert t * (1-operator(0)) == Q(6, t*t)
        assert 1 + (Q(1, 4)+3*d)**3 < 2
    return 84


def check_links():
    count = 0
    for file in Path(__file__).parent.glob('*.md'):
        for path in re.findall(r'\]\(([^)\s]+)\)', file.read_text(encoding='utf-8')):
            if path.startswith(("https://", "http://")):
                continue
            assert (file.parent / path).is_file(), path
            count += 1
    return count


if __name__ == '__main__':
    assert __debug__
    print('E6, truncated residual coefficients, removed direction', check_jets())
    print('E7 and E8 geometric bounds', check_constants())
    print('three-point obstructions', check_three_points())
    print('local links', check_links())
