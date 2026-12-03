"""Independent rational checks for seed23-explore.md. No input or file writes."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod
import json


N = 7


class P:
    """Q[t,x,y]/(t^(N+1)), with x,y axial coordinates of two unit 3-spheres."""
    def __init__(self, a=0):
        self.d = a if isinstance(a, dict) else {(0, 0, 0): F(a)}

    def __add__(self, b):
        r = self.d.copy()
        for key, v in (b if isinstance(b, P) else P(b)).d.items():
            r[key] = r.get(key, 0) + v
        return P({k: v for k, v in r.items() if v})

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.d.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        r = {}
        b = b if isinstance(b, P) else P(b)
        for (i, j, k), v in self.d.items():
            for (l, m, n), w in b.d.items():
                if i + l <= N:
                    key = (i+l, j+m, k+n)
                    r[key] = r.get(key, 0) + v*w
        return P({k: v for k, v in r.items() if v})

    __rmul__ = __mul__

    def diff(self, axis):
        return P({(i, j-(axis == 0), k-(axis == 1)): v*(j, k)[axis]
                  for (i, j, k), v in self.d.items() if (j, k)[axis]})

    def haar(self):
        def moment(k):
            return F(0) if k % 2 else F(comb(k, k//2), (1+k//2)*4**(k//2))
        out = [F(0)]*(N+1)
        for (i, j, k), v in self.d.items():
            out[i] += v*moment(j)*moment(k)
        return out


T, X, Y = (P({key: F(1)}) for key in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
Q = (1-X*X, 1-Y*Y)


def series(a, coefficients):
    assert all(k[0] for k in a.d)
    value = P()
    for c in reversed(coefficients):
        value = c + a*value
    return value


def exp(a):
    return series(a, [F(1, factorial(i)) for i in range(N+1)])


def dot(a, b, w=(1, 1)):
    return sum(w[i]*Q[i]*a.diff(i)*b.diff(i) for i in range(2))


def arms():
    # Conditional axial weights proportional to exp(t*(u*x+v*y)).
    # Joint central weight is exp(mag)*Z^2, so the arms are iid given X,Y.
    states = list(product((-1, 1), repeat=2))
    mass = {(u, v): F(3+u+u*v, 12) for u, v in states}
    assert sum(mass.values()) == 1
    f = {(u, v): 2*u-3*v+u*v for u, v in states}
    electric = {(u, v): T*(u*X+v*Y) for u, v in states}
    mag = T*(X*Y + 2*X - Y)
    law = {s: mass[s]*exp(electric[s]) for s in states}
    Z = sum(law.values())
    num = sum(f[s]*law[s] for s in states)
    g = num*series(1-Z, [1]*(N+1))
    assert not (g*Z-num).d
    w = (2, -1)
    lhs = (exp(mag)*Z*Z*dot(g, g, w)).haar()
    rhs = P()
    checks = 0
    mixed = False
    for a in states:
        for b in states:
            if a >= b:
                continue
            pot = mag+electric[a]+electric[b]
            dens = exp(pot)
            ax, ay = w[0]*(a[0]-b[0])*T, w[1]*(a[1]-b[1])*T
            h1, h2 = ax*X, ay*Y
            h = h1+h2
            lh = -3*h+dot(pot, h)
            # Hess V has diagonal -x_i V_i and mixed derivative V_xy.
            diag = -sum(z*pot.diff(i)*Q[i]*h.diff(i)*h.diff(i)
                        for i, z in enumerate((X, Y)))
            cross = 2*pot.diff(0).diff(1)*Q[0]*Q[1]*ax*ay
            check = 3*(h1*h1+h2*h2)+2*dot(h, h)-diag-cross
            assert not any((dens*lh).haar())
            assert not any((dens*(lh*lh-check)).haar())
            mixed |= any((dens*cross).haar())
            rhs -= mass[a]*mass[b]*(f[a]-f[b])*dens*lh*(g-F(f[a]+f[b], 2))
            checks += 1
    assert mixed and lhs == rhs.haar() and any(lhs)
    return {"degree": N, "pairs": checks, "weighted_energy": list(map(str, lhs))}


def spectral():
    # Uniform measure on [0,1], with the original rho kept when moving back.
    rows = []
    for n in (2, 3, 8, 31, 1024, 65536):
        m = n//2
        C = lambda j: F(1, j+1)
        rho = C(2*n+1)/C(2*n)
        def row(q, j):
            k = 2*q+j
            return C(k+2)-2*rho*C(k+1)+rho**2*C(k)
        def direct(q, j):
            def beta(k):
                return F(factorial(j), prod(k+l for l in range(1, j+2)))
            return beta(2*q+2)-2*rho*beta(2*q+1)+rho**2*beta(2*q)
        for q in (n-m, n):
            for j in range(4):
                assert direct(q, j) == sum((-1)**l*comb(j, l)*row(q, l)
                                           for l in range(j+1))
        d = direct(n, 1)
        eta, theta2, R = direct(n, 2)/d, direct(n, 3)/d, direct(n-m, 1)/d
        assert eta**2 <= theta2 <= eta <= 1
        assert 1 <= R <= 1/d
        # Elementary buffer estimate from sup s^2 (1-s)^(2m).
        assert theta2 <= R*F(1, m+1)**2*F(m, m+1)**(2*m)
        rows.append([n, str(eta), str(theta2), str(R)])
    for n in (4, 17, 1024, 65536):
        e = F(1, n)
        d = e+e**2
        assert e**2/d == (e**2+e**2)/(2*d)
        assert (e**3+e**2)/d == e
    return rows


def constants():
    assert F(6, 5)**2*(1-F(1, 4)-F(1, 64)) > 1
    assert F(28, 9)**2*F(4, 3)**3 < 25
    assert F(5, 3)*F(6, 5) == 2
    assert F(71, 100)**2 > F(1, 2)
    assert F(1, 1)/(1-F(71, 100)/2) < F(3, 2)**2
    assert F(4, 1)/(1-F(71, 100)) < 4**2
    assert F(2, 3)*(1-F(71, 100)/2) > F(1, 3)
    assert 4*2**2*5 == 80 and 4*6**2*5 == 720
    # Integrate a trapezoid squared, in units of a on the positive side.
    assert 1+2*(1-F(2, 2)+F(1, 3)) == F(5, 3)
    return True

def cutwidth():
    # Generate the at most four plaquettes incident on each positive edge.
    def shift(x, axis, d):
        return tuple(v+d*(i == axis) for i, v in enumerate(x))
    def faces(Fset):
        out = {}
        for x, i in Fset:
            for j in range(3):
                if i != j:
                    for y in (x, shift(x, j, -1)):
                        key = (y, min(i, j), max(i, j))
                        out.setdefault(key, set()).add((x, i))
        return [p for p in out.values() if len(p) > 1]
    base = [(x, i) for x in product(range(4), repeat=3) for i in range(3)]
    cases = [base[:7], base[::3], base[::2], base]
    result = []
    for edges in cases:
        k = len(edges)
        L = max(l for l in range(1, k+1) if l**3 <= k)
        ps = faces(edges)
        def cell(e, offset):
            return tuple((v+o)//L for v, o in zip(e[0], offset))
        counts = [(sum(len({cell(e, r) for e in p}) > 1 for p in ps), r)
                  for r in product(range(L), repeat=3)]
        assert sum(z for z, _ in counts)*L <= len(counts)*8*k
        z, r = min(counts)
        order = {e: j for j, e in enumerate(sorted(edges, key=lambda e: (cell(e, r), e)))}
        cuts = [0]*k
        for p in ps:
            positions = [order[e] for e in p]
            for j in range(min(positions), max(positions)):
                cuts[j] += 1
        assert max(cuts) <= z+24*L**2
        assert max(cuts)**3 <= 40**3*k**2
        result.append([k, L, max(cuts)])
    return result


def chain():
    # Two-state Gibbs chain, conditional transitions 3:1, e^(2J)=3.
    n, K = 4, 9
    delta, q = F(1, 6), 1-F(1, 2*K)
    states = (-1, 1)
    def p(x, y):
        return F(1, 2) if not x else F(3 if x[-1] == y else 1, 4)
    def mu(x):
        return prod(p(x[:i], y) for i, y in enumerate(x))
    def u(x):
        return x[0]-2*x[1]*x[2]+x[0]*x[3]+3*prod(x)
    paths = list(product(states, repeat=n))
    var = sum(mu(x)*u(x)**2 for x in paths)-sum(mu(x)*u(x) for x in paths)**2
    layer = []
    for j in range(n):
        value = F()
        for x in paths:
            y = x[:j]+(-x[j],)+x[j+1:]
            value += mu(x)*mu(y)*(u(x)-u(y))**2/(2*(mu(x)+mu(y)))
        layer.append(value)
    def cond_var(i):
        total = F()
        for prefix in product(states, repeat=i):
            total += sum(mu(x)*u(x) for x in paths if x[:i] == prefix)**2/mu(prefix)
        return total
    v = [cond_var(i) for i in range(n+1)]
    assert v[-1]-v[0] == var and var <= 50*K**4*sum(layer)
    count = 0
    for i in range(n):
        coupling = {(a+(x,), a+(y,), False): mu(a)*p(a, x)*p(a, y)
                    for a in product(states, repeat=i) for x, y in product(states, repeat=2)}
        for _ in range(i+1, n):
            new = {}
            for (x, y, met), w in coupling.items():
                for a, b in product(states, repeat=2):
                    key = (x+(a,), y+(b,), True)
                    if a == b:
                        new[key] = new.get(key, 0)+w*(p(x, a) if met else delta/2)
                    if not met:
                        key = (x+(a,), y+(b,), False)
                        new[key] = new.get(key, 0)+w*(p(x, a)-delta/2)*(p(y, b)-delta/2)/(1-delta)
            coupling = new
        assert sum(coupling.values()) == 1
        for a in paths:
            assert sum(w for (x, y, _), w in coupling.items() if x == a) == mu(a)
            assert sum(w for (x, y, _), w in coupling.items() if y == a) == mu(a)
        assert 2*(v[i+1]-v[i]) <= sum(w*(u(x)-u(y))**2 for (x, y, _), w in coupling.items())
        for j in range(i, n):
            value = sum(w*(u(y[:j]+x[j:])-u(y[:j+1]+x[j+1:]))**2
                        for (x, y, _), w in coupling.items())
            assert value <= 4*K**2*q**max(j-i-1, 0)*layer[j]
            count += 1
    return {"pairs": count, "variance": str(var), "layers": list(map(str, layer))}


if __name__ == "__main__":
    print(json.dumps({"arms": arms(), "constants": constants(), "moments": spectral(),
                      "cuts": cutwidth(), "chain": chain()}, indent=2))

