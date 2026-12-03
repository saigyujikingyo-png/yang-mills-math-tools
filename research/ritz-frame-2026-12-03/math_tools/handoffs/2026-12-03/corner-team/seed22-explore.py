"""Exact finite checks for seed22-explore.md. Standard library, no file writes."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod
import json


class Poly:
    """Rational polynomials in two longitudinal coordinates on S^3 x S^3."""
    def __init__(self, p=0):
        self.p = p if isinstance(p, dict) else {(0, 0): F(p)}

    def __add__(self, rhs):
        rhs = rhs if isinstance(rhs, Poly) else Poly(rhs)
        a = self.p.copy()
        for k, v in rhs.p.items():
            a[k] = a.get(k, 0) + v
        return Poly({k: v for k, v in a.items() if v})

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.p.items()})

    def __sub__(self, rhs):
        return self + (-rhs)

    def __rsub__(self, rhs):
        return -self + rhs

    def __mul__(self, rhs):
        rhs = rhs if isinstance(rhs, Poly) else Poly(rhs)
        a = {}
        for (i, j), v in self.p.items():
            for (k, l), w in rhs.p.items():
                key = (i + k, j + l)
                a[key] = a.get(key, 0) + v * w
        return Poly({k: v for k, v in a.items() if v})

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        return prod([self] * n, start=Poly(1))

    def diff(self, i):
        return Poly({(k - (i == 0), l - (i == 1)): v * (k, l)[i]
                     for (k, l), v in self.p.items() if (k, l)[i]})

    def haar(self):
        def moment(i):
            j = i // 2
            return F(0) if i % 2 else F(comb(2*j, j), (j + 1) * 4**j)
        return sum(v * moment(i) * moment(j) for (i, j), v in self.p.items())


def tilted_coefficients():
    """Check unnormalised tilted identities as Taylor series through degree 64."""
    def h(i):
        return F(0) if i % 2 else F(comb(i, i//2), (i//2+1)*4**(i//2))

    def coeff(n, m, i):
        return h(n-m+i)/factorial(n-m) if n >= m else F(0)

    for n in range(65):
        # U=s*z and Q=s^2*(1-z^2) in exp(s*z) times normalised Haar.
        u = coeff(n, 1, 1)
        q = coeff(n, 2, 0) - coeff(n, 2, 2)
        uq = coeff(n, 3, 1) - coeff(n, 3, 3)
        q2 = coeff(n, 4, 0) - 2*coeff(n, 4, 2) + coeff(n, 4, 4)
        assert q == 3*u and q2 == 5*uq
        assert q2 - 6*uq == -q2/5
    assert 3**2 * 15 < 4*(16-9)**2
    assert F(32*5*6, 9)**4 * 27**7 * 13 < 65000**4
    return 64


def bochner():
    x, y = Poly({(1, 0): F(1)}), Poly({(0, 1): F(1)})
    z = [x, y]
    c = [1 - s*s for s in z]
    results = []
    # q=L^4 makes each weighted square polynomial, including mixed Hessians.
    for a, b, k, r in [(F(1, 4), F(-1, 5), F(1, 8), F(0)),
                        (F(1, 5), F(1, 6), F(-1, 4), F(1, 9)),
                        (F(0), F(0), F(1, 3), F(-1, 4))]:
        assert abs(a) + abs(b) + abs(k) + abs(r) < 1
        L = 1 + a*x + b*y + k*x*y + r*y*y
        v = [L.diff(i) for i in range(2)]
        gamma = sum(c[i]*v[i]**2 for i in range(2))
        lap = sum(c[i]*v[i].diff(i) - 3*z[i]*v[i] for i in range(2))
        V = L*lap + 3*gamma  # J=4V/L^2
        H = Poly()
        for i in range(2):
            A = L*v[i].diff(i) - v[i]**2
            B = z[i]*v[i]*L
            H += 16*(A**2*c[i]**2 - 2*A*B*c[i] + 3*B**2)
        cross = 32*(L*v[0].diff(1) - v[0]*v[1])**2*c[0]*c[1]
        lhs = (H + cross + 32*L**2*gamma).haar()
        rhs = (16*V**2 - 32*V*gamma).haar()
        assert (4*V*L**2).haar() == 0
        assert lhs == rhs > 0 and cross.haar() > 0
        assert (16*V**2).haar() != lhs  # omitting the signed term fails
        results.append([str(lhs), str(cross.haar())])
    return results


def posterior():
    """A positive finite two-arm mixture, with analytic dependence on two inputs."""
    spins = list(product((-1, 1), repeat=2))
    theta = (F(1, 3), F(1, 2))

    def mass(y):
        return 1 + F(2, 3)*y[0]*y[1]

    def f(y):
        return 2*y[0] + y[1] + 5*y[0]*y[1]

    def K(x, y):
        return prod(1 + theta[i]*x[i]*y[i] for i in range(2))

    def grad(x, y, i):
        return theta[i] * y[i] * (1 + theta[1-i]*x[1-i]*y[1-i])

    def second(x, y, i, j):
        return theta[i]*theta[j]*y[i]*y[j] if i != j else F(0)

    count = 0
    for x in spins:
        Z = sum(mass(y)*K(x, y) for y in spins)
        pm = {y: mass(y)*K(x, y)/Z for y in spins}
        assert sum(pm.values()) == 1
        mu = sum(pm[y]*f(y) for y in spins)
        var = sum(pm[y]*(f(y)-mu)**2 for y in spins)
        S = {(y, i): grad(x, y, i)/K(x, y) for i in range(2) for y in spins}
        bar = [sum(pm[y]*S[y, i] for y in spins) for i in range(2)]
        T = {(i, j): sum(pm[y]*(S[y, i]-bar[i])*(S[y, j]-bar[j])
                         for y in spins) for i, j in product(range(2), repeat=2)}
        assert T[0, 1] and T[0, 0]*T[1, 1] > T[0, 1]**2
        derivative = []
        for i in range(2):
            den_i = sum(mass(y)*grad(x, y, i) for y in spins)
            num_i = sum(mass(y)*grad(x, y, i)*f(y) for y in spins)
            direct = (num_i - mu*den_i)/Z
            assert direct == sum(pm[y]*(f(y)-mu)*(S[y, i]-bar[i]) for y in spins)
            derivative.append(direct)
        assert sum(g*g for g in derivative)**2 <= var**2 * sum(t*t for t in T.values())
        for Y in spins:
            # q_Y(x) is proportional to K(x,Y) times the other arm's partition.
            def w(z):
                return mass(z)*K(x, Y)*K(x, z)
            norm = sum(w(z) for z in spins)
            assert all(w(z)/norm == pm[z] for z in spins)
            for i, j in product(range(2), repeat=2):
                mixed = sum(mass(z)*(second(x, Y, i, j)*K(x, z)
                           + grad(x, Y, i)*grad(x, z, j)
                           + grad(x, Y, j)*grad(x, z, i)
                           + K(x, Y)*second(x, z, i, j)) for z in spins)/norm
                hessian = mixed - (S[Y, i]+bar[i])*(S[Y, j]+bar[j])
                local = 0 if i != j else -S[Y, i]**2 - sum(pm[z]*S[z, i]**2 for z in spins)
                assert hessian == T[i, j]+local
                count += 1
    return count


def windows():
    # On each linear segment the endpoint values determine the whole multiplier.
    def L(p, a):
        return max(F(0), 1 - abs(p)/a)
    for j in range(2, 26):
        t = F(1, 2**j)
        a = 2*t
        for p in (0, a/2, a, 3*a/2, 2*a, 3*a):
            assert 2*L(p, 2*a) - L(p, a) == min(1, max(0, 2-p/a))
    # Squared factors from (5) and upper dyadic shell.
    assert (F(4, 3)**2)*F(32, 9) == F(16, 9)**2*2
    assert F(16, 9)**2*2*2 == F(32, 9)**2
    assert F(17, 20)**4 > F(1, 2) and F(3, 5)**4 > F(1, 8)
    assert (25 - F(20, 3) - 5)**2 > 4*F(20, 3)*5
    # Layer-cake Holder on rational staircases with integer fourth-root counts.
    for n in range(1, 25):
        widths = [F(1, 2**i*(i+1)) for i in range(n)]
        assert sum(w*(n-i)**3 for i, w in enumerate(widths))**4 <= (
            sum(widths)*sum(w*(n-i)**4 for i, w in enumerate(widths))**3)
    return 24


def moments():
    result = {}
    for n in (0, 1, 2, 3, 16, 64, 1024, 65536):
        # Uniform transfer spectrum. Compute the same numerator in two bases.
        c = [F(1, 2*n+j+1) for j in range(5)]
        rho = c[1]/c[0]
        R = [c[j+2]-2*rho*c[j+1]+rho**2*c[j] for j in range(3)]
        d = R[0]-R[1]
        m2 = R[0]-2*R[1]+R[2]
        def B(k, j):
            return F(factorial(j), prod(k+i for i in range(1, j+2)))
        for j, val in ((0, R[0]), (1, d), (2, m2)):
            assert val == B(2*n+2, j)-2*rho*B(2*n+1, j)+rho**2*B(2*n, j)
        assert 0 < d/R[0] <= m2/d <= 1
        result[str(n)] = str(m2/d)
    return result


def binary_control():
    states = list(product((-1, 1), repeat=2))
    for m in (2, 3, 7, 64, 1024):
        lam = 1 - F(1, m)
        joint = {(x, y): prod(1 + lam*x[i]*y[i] for i in (0, 1))/16
                 for x in states for y in states}
        assert sum(joint.values()) == 1
        def u(x):
            return x[0]*x[1]
        d = sum(w*(u(x)**2 - u(x)*u(y)) for (x, y), w in joint.items())
        for first in (-1, 1):
            assert sum(w*u(x) for (x, y), w in joint.items() if x[0] == first) == 0
        loss = 0
        for y in states:
            for x2 in (-1, 1):
                rows = [(x, joint[x, y]) for x in states if x[1] == x2]
                pred = sum(w*u(x) for x, w in rows) / sum(w for x, w in rows)
                loss += sum(w*(u(x) - pred)**2 for x, w in rows)
        assert loss == d == 1-lam**2
    return 5


if __name__ == "__main__":
    print(json.dumps({"tilted_taylor_degree": tilted_coefficients(),
                      "bochner_lhs_and_mixed": bochner(),
                      "two_arm_hessians": posterior(), "window_rows": windows(),
                      "five_moment_eta": moments(), "binary_controls": binary_control()},
                     sort_keys=True, indent=2))

