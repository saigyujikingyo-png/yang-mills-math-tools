"""Exact finite algebra checks for the once-only correction audit. No file I/O."""

from collections import defaultdict
from fractions import Fraction
from math import factorial, prod


# Integer polynomials on the four ambient coordinates of the unit quaternions.
# Exponents are packed into five-bit slots. Maximum degree below is 17.
UNIT = tuple(1 << (5 * j) for j in range(4))


class Polynomial(dict):
    def __init__(self, terms):
        super().__init__((k, v) for k, v in terms.items() if v)

    def __add__(self, other):
        out = defaultdict(int, self)
        for k, v in other.items():
            out[k] += v
        return Polynomial(out)

    def __neg__(self):
        return Polynomial({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, int):
            return Polynomial({k: v * other for k, v in self.items()})
        out = defaultdict(int)
        for k, v in self.items():
            for l, w in other.items():
                out[k+l] += v*w
        return Polynomial(out)

    __rmul__ = __mul__


ZERO = Polynomial({})
ONE = Polynomial({0: 1})
x = [Polynomial({e: 1}) for e in UNIT]


def alternating(i, j, k):
    if len({i, j, k}) < 3:
        return 0
    return 1 if (j-i) % 3 == 1 else -1


def left(i, f):
    """d/dt f(exp(t E_i) q) at zero, E_i a unit imaginary quaternion."""
    j, k = (i+1) % 3, (i+2) % 3
    terms = ((0, i+1, -1), (i+1, 0, 1), (j+1, k+1, -1), (k+1, j+1, 1))
    out = defaultdict(int)
    for monomial, value in f.items():
        for row, col, sign in terms:
            power = (monomial // UNIT[row]) & 31
            if power:
                out[monomial - UNIT[row] + UNIT[col]] += sign * power * value
    return Polynomial(out)


def haar(f):
    """Even spherical moments on S^3 with probability Haar measure."""
    out = defaultdict(int)
    for monomial, value in f.items():
        powers = [(monomial // e) & 31 for e in UNIT]
        if any(a % 2 for a in powers):
            continue
        out[sum(powers)] += value * prod(prod(range(1, a, 2)) for a in powers)
    return sum(Fraction(v, prod(range(4, 4+d, 2))) for d, v in out.items())


def divergence_moments():
    # A positive nonconstant weight. b=rho*v cancels the log derivative's
    # denominator. Keeping rho*B polynomial tests both Hessian and bracket.
    indices = range(3)
    rho = 2*ONE + x[0]
    dr = [left(i, rho) for i in indices]
    v = [ONE+x[0], 2*x[1]+x[3], x[0]-x[2]]
    b = [rho*w for w in v]
    A = [[left(i, w) for w in b] for i in indices]
    X = -sum((dr[j]*v[j]+A[j][j] for j in indices), ZERO)
    B, bracket = [], []
    for i in indices:
        H = sum(((dr[i]*dr[j]-rho*left(i, dr[j]))*v[j] for j in indices), ZERO)
        C = 2*rho*sum((alternating(i, j, k)*A[k][j]
                       for j in indices for k in indices), ZERO)
        B.append(H+C)
        bracket.append(C)
        rho_delta_row = -sum((dr[j]*A[i][j]+rho*left(j, A[i][j])
                              for j in indices), ZERO)
        assert rho*left(i, X) == B[i]+rho_delta_row
    assert any(bracket)
    assert haar(rho) == 2
    assert haar(rho*X) == 0
    Xpowers = [ONE]
    for _ in range(8):
        Xpowers.append(Xpowers[-1]*X)
    terms, flips, vl = [], [], b
    for l in range(7):
        contraction = sum((A[i][j]*left(j, vl[i])
                           for i in indices for j in indices), ZERO)
        terms.append(sum((vl[i]*B[i] for i in indices), ZERO) + rho*contraction)
        flips.append(2*sum((vl[i]*bracket[i] for i in indices), ZERO))
        if l < 6:
            vl = [sum((vl[i]*A[i][j] for i in indices), ZERO) for j in indices]
    wrong_sign = []
    for p in (2, 4, 8):
        lhs = haar(rho*Xpowers[p])
        rhs, flip = Fraction(), Fraction()
        for l in range(p-1):
            factor = factorial(p-1)//factorial(p-2-l)
            rhs += factor*haar(Xpowers[p-2-l]*terms[l])
            flip += factor*haar(Xpowers[p-2-l]*flips[l])
        assert lhs == rhs and lhs > 0
        wrong_sign.append(flip)
        print(f'p={p} exact moment {lhs/2}, recurrence residual 0, '
              f'reversed bracket residual {flip/2}')
    assert any(wrong_sign)


def transport_identities():
    # One fibre with noncommuting SO(3) signed permutation transports.
    # Only the identities are tested, without stochastic assumptions.
    X = [(1, -3, 2), (3, 2, -1), (-2, 1, 3)]
    Y = [(2, -1, 3), (-1, 2, -3), (1, 3, -2)]

    def inverse(s):
        ans = [0]*3
        for i, h in enumerate(s):
            ans[abs(h)-1] = (i+1)*(1 if h > 0 else -1)
        return tuple(ans)

    def transport(s, u):
        return tuple(u[abs(h)-1]*(1 if h > 0 else -1) for h in s)

    def outer(u, v):
        return tuple(a*b for a in u for b in v)

    def shift(i, field, adjoint=False):
        s, t = X[i], Y[i]
        if adjoint:
            s, t = inverse(s), inverse(t)
        return tuple(field[3*(abs(a)-1)+abs(b)-1]*(1 if a*b > 0 else -1)
                     for a in s for b in t)

    def sub(u, v):
        return tuple(a-b for a, b in zip(u, v))

    def d(i, w, adjoint=False):
        return sub(w, shift(i, w, adjoint))

    def D(w):
        return d(2, w, True)

    def heat(w):
        # Equals 12 M.
        out = tuple(12*a for a in w)
        for i in range(3):
            out = sub(out, d(i, d(i, w), True))
        return out

    def power(m, w):
        for _ in range(m):
            w = heat(w)
        return w

    def commutator(w):
        out = (0,)*9
        for i in range(3):
            left_part = sub(d(i, D(w)), D(d(i, w)))
            right_part = sub(d(i, D(d(i, w)), True), D(d(i, d(i, w), True)))
            out = sub(sub(out, d(i, left_part, True)), right_part)
        return out

    f, g = (3, -1, 2), (-3, 4, 1)
    sf = transport(X[2], f)
    dg = sub(g, transport(Y[2], g))
    P1 = outer(sub(f, sf), dg)
    P2 = outer(f, sub(dg, transport(inverse(Y[2]), dg)))
    Z = outer(sf, dg)
    assert P1 == sub(P2, D(Z)) and P1 != P2
    assert any(commutator(Z))
    assert commutator(Z) == sub(heat(D(Z)), D(heat(Z)))
    for a, n in ((1, 1), (8, 3), (17, 11)):
        residual = sub(power(a, D(Z)), power(a-n, D(power(n, Z))))
        for h in range(n):
            residual = sub(residual, power(a-1-h, commutator(power(h, Z))))
        assert not any(residual)
    print('noncommuting transports, (D) and (I) exact, omitted terms nonzero')


def exponents():
    # Powers of epsilon in the short commutation and large heat steps.
    n, s = Fraction(3, 5), Fraction(8, 7)
    assert 3*n/2 < 1
    assert s/2 + 3*n/4 == Fraction(143, 140) > 1
    assert 1 + s/2 - n/4 > 1
    # Powers of beta in the last two correction costs.
    assert Fraction(6, 7)-Fraction(1, 3) == Fraction(11, 21) > Fraction(1, 2)
    assert Fraction(3, 7)+Fraction(1, 2)-Fraction(1, 3) == Fraction(25, 42)
    print('rate checks passed, first commutation exponent in epsilon 143/140')


if __name__ == '__main__':
    divergence_moments()
    transport_identities()
    exponents()
