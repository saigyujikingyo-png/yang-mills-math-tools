"""BRC finite checks. The synthetic probability laws are not Wilson samples."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, prod
import os
from pathlib import Path
import re
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def lean():
    path = Path(__file__).resolve().with_name("Audit.lean")
    run = subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean",
                          "-j2", "-DwarningAsError=true", str(path)],
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    run.check_returncode()
    names = re.findall(r"^theorem (\w+)", path.read_text(), re.MULTILINE)
    seen = re.findall(r"'Brace263\.(\w+)' depends on axioms: \[([^\]]*)\]", run.stdout)
    seen.extend((n, "") for n in re.findall(
        r"'Brace263\.(\w+)' does not depend on any axioms", run.stdout))
    assert sorted(names) == sorted(n for n, _ in seen) and len(names) == len(set(names))
    assert names and all(not axs or set(axs.split(", ")) <=
                         {"propext", "Classical.choice", "Quot.sound"} for _, axs in seen)
    print("BRC Lean", len(names))


def same(a, b, tol=5.e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def sq(a):
    return np.sum(a*a, axis=-1)


def unit(a):
    return a/np.sqrt(sq(a))[..., None]


def inv(a):
    return a * np.array([1., -1., -1., -1.])


def dot(a, b):
    return np.sum(a*b, axis=-1)


def mul(a, b, *more):
    w, x, y, z = np.moveaxis(a, -1, 0)
    r, s, t, u = np.moveaxis(b, -1, 0)
    v = np.stack((w*r-x*s-y*t-z*u, w*s+x*r+y*u-z*t,
                  w*t-x*u+y*r+z*s, w*u+x*t-y*s+z*r), axis=-1)
    for q in more:
        v = mul(v, q)
    return v


def proj(a, b):
    return b-a*dot(a, b)[..., None]


Q8 = np.vstack((np.eye(4), -np.eye(4)))
idq = Q8[0]


def heat_windows():
    """BRC1. Q8 left actions. Non-Haar marginals, masks, rank-varying heat windows."""
    rng = np.random.default_rng(26301)
    G = (mul(Q8[:, None], Q8[None, :]) @ Q8.T).argmax(-1)
    d = 4
    lift = np.eye(d*8)[G[None, :, :] + (8*np.arange(d))[:, None, None]]
    lift = lift.reshape(d*64, d*8)/np.sqrt(8)
    same(lift.T @ lift, np.eye(d*8))
    checks = large = 0
    for _ in range(36):
        tab = rng.exponential(size=(d*8, d*8))
        H = np.eye(d*8)+tab@tab.T/200
        ev, vec = np.linalg.eigh(H)
        Z = (ev**2).sum()
        p = np.diag(H@H).reshape(d, 8)/Z
        P = p.sum(1)
        wall = np.diag(lift @ (H@H) @ lift.T).reshape(d, 8, 8)/Z
        same(wall.sum(-1), P[:, None]*np.ones((d, 8))/8.)
        h = np.sqrt(wall) @ np.sqrt(wall).swapaxes(-1, -2)
        h *= 8/P[:, None, None]
        k = rng.exponential(size=(d, 8, 8))
        k /= np.linalg.norm(k, ord=2, axis=(1, 2))[:, None, None]
        large += np.count_nonzero(k.sum(2) > 1)
        for keep in (.25, .7, 1.):
            km = k*(rng.random(k.shape) <= keep)
            K = np.zeros((d*64, d*64))
            for j in range(d):
                K[64*j:64*(j+1), 64*j:64*(j+1)] = np.kron(km[j], np.eye(8))
            comp = vec.T @ lift.T @ K @ lift @ vec
            for i in (0, 8, 19, 30, 31):
                upper = Z/ev[i]**2 * (P[:, None, None]*km*h/8).sum()
                assert np.linalg.norm(comp[i:, i:], 2) <= upper+1.e-10
                checks += 1
    assert large
    return checks, int(large)


def variable_lengths():
    """BRC2. Check the substituted bound before numerical constants C_p."""
    count = 0
    for C0 in (1, 2, 8, 100):
        for beta in map(float, (2**20, 2**30, 2**45, 2**60, 2**90)):
            for L in (beta, beta*10, beta*beta):
                for G in (0., .1, 1., 2., 40., 1.e3, 1.e5, 1.e7):
                    for dlt in (.01, .001, 1.e-5):
                        if (1+G)**3 > dlt*beta:
                            continue
                        d = np.ceil(C0*(1+G))
                        for f in (0., .3, 1.):
                            E = dlt*f/(1+G)**2
                            B, D = beta*E, G*L
                            t = (D/d+d*(B+D*E)+d*(1+np.log(d))*(D/L+B)
                                 +d*d*(D+L*B)/beta+D/np.sqrt(beta)+np.sqrt(L*D*E))/L
                            u = (1/C0 + (2*C0+3*(2*C0)**2)*dlt
                                 +np.sqrt(dlt)+beta**(-1/6))
                            assert t <= u+1.e-9
                            count += 1
    return count


def grad_matrix(m, weights):
    op = np.stack([mul(m, v[4:])-mul(v[:4], m) for v in np.eye(8)], axis=-1)
    return np.einsum("ebr,ebt,e->rt", op, op, 1/weights)


def vector_moments():
    """BRC4-9. Three parallel Q8 edges. Test the vector identity before taking norms."""
    rng = np.random.default_rng(26302)
    ids = np.array(list(product(range(8), repeat=3)))
    Y = Q8[ids]
    basis = np.zeros((8, 7))
    basis[0, 0] = 1/np.sqrt(2)
    basis[4, 0] = -1/np.sqrt(2)
    basis[[1, 2, 3, 5, 6, 7], np.arange(1, 7)] = 1.
    imag = np.diag([0, 1, 1, 1, 0, 1, 1, 1])
    count = shifted = 0
    for _ in range(72):
        V = unit(rng.normal(size=(3, 4)))
        beta = rng.uniform(1., 9.)
        rest = np.roll(Y, 1, axis=1)
        T = 3*Y/beta-proj(Y, V+rest)
        p = np.exp(rng.uniform(-3., 3., size=len(Y))+.2*beta*dot(Y, V).sum(1))
        p /= p.sum()

        def mv(f):
            u = np.tensordot(p, f, axes=(0, 0))
            z = (f-u).reshape(len(f), -1)
            return u, (z.T*p)@z

        m, S = mv(Y)
        mw, Sw = mv(T)
        base = rng.uniform(.1, 1., size=3)
        diag = np.repeat(1/np.sqrt(base), 4)
        W = base * max(np.linalg.eigvalsh(diag[:, None]*s*diag).max() for s in (S, Sw))
        root = grad_matrix(V, np.ones(3))
        R = grad_matrix(m, W) + grad_matrix(V+mw, W)
        t = np.linalg.eigvalsh(basis.T@R@basis).min()
        alpha, nu = .45*t/np.linalg.eigvalsh(root).max(), .45*t
        assert np.linalg.eigvalsh(R-alpha*root-nu*imag).min() >= -2.e-11
        for a, b in product(Q8, repeat=2):
            def op(y):
                return mul(inv(a), y, b)

            U = op(Y)
            perm = ((U @ Q8.T).argmax(-1) @ np.array([64, 8, 1]))
            q = np.empty_like(p)
            q[perm] = p
            T1 = np.empty_like(T)
            T1[perm] = op(T)
            D = op(V)-V
            same(T1-T+D, dot(Y, D)[..., None]*Y)
            h = np.sqrt(p*q).sum()
            P2 = (sq(op(m)-m)/W).sum()
            Q2 = (sq(op(V+mw)-V-mw)/W).sum()
            e = sq(D).sum()
            v = np.r_[a, b]
            same(v@R@v, P2+Q2)
            assert h*h*P2 <= 4*(1-h*h)+2.e-10
            assert h*np.sqrt(Q2) <= 2*np.sqrt(max(0., 1-h*h))+np.sqrt(P2+e)+2.e-10
            assert h**4*(P2+Q2) <= 20+2*e+2.e-10
            assert alpha*e+nu*v@imag@v <= P2+Q2+2.e-10
            count += 1
            shifted += int(e > 1.e-10)
    return count, shifted


# Simple interval arithmetic for P11, using the z = 0 specialization.
class Intv:
    def __init__(self, a, b=None):
        self.lo = F(a)
        self.hi = self.lo if b is None else F(b)
        assert self.hi >= self.lo

    def __add__(self, other):
        v = as_interval(other)
        return Intv(self.lo+v.lo, self.hi+v.hi)

    __radd__ = __add__

    def __neg__(self):
        return Intv(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_interval(other))

    def __rsub__(self, other):
        return as_interval(other)-self

    def __mul__(self, other):
        v = as_interval(other)
        corners = [a*b for a in (self.lo, self.hi) for b in (v.lo, v.hi)]
        return Intv(min(corners), max(corners))

    __rmul__ = __mul__

    def __truediv__(self, other):
        v = as_interval(other)
        assert v.lo > 0
        return self*Intv(1/v.hi, 1/v.lo)

    def __rtruediv__(self, other):
        return as_interval(other)/self


def as_interval(a):
    return a if isinstance(a, Intv) else Intv(a)


def root(a):
    a = as_interval(a)
    n = 1 << 112

    def cut(x):
        r = isqrt(x.numerator*n*n//x.denominator)
        assert F(r*r, n*n) <= x < F((r+1)**2, n*n)
        return F(r, n)

    return Intv(cut(a.lo), cut(a.hi)+F(1, n))


def star_prices():
    """BRC14. No fit of the numerical thresholds."""
    s, c = root((2-root(2))/4), root((2+root(2))/4)
    d = 1-c
    m, l, g = map(F, ('.35', '.26', '.17'))
    h, f = g+(l-m)/2, m/8-l/(8*(1+4*l))
    b = 1/(2*m)-2*s
    k = s*(1+m-m/(2*c*s))
    H = k*h/(k+h)
    Fm = k*f/(k-4*f)
    O = 6+48*(1+m)*d+24*H*s*s-96*Fm*d*d-F(1, 100)
    DL = (1-m)*s-H*s*s-Fm*(4*s*s+16*d*s)
    Dr = ((1+m)*s/2-m*s/3+4*m*s*s/(3*b)
          + H*s*s/2+Fm*(2*s*s-8*d*s))
    assert O.lo > F('11.21') and DL.lo > F('.191') and Dr.hi < F('.326')
    assert F('11.21')-F('1.9')-F('.326')*F('1.9')**2 == F('8.13314')
    assert F('11.21')-F('2.01')-F('.326')*F('2.01')**2+F('.191')*F('1.78') > F('8.22')
    assert 11/(3*F(22, 7)**2) > F(10, 27)
    return tuple(round(float(i.lo), 10) for i in (O, DL, Dr))


# Space-time coordinates x,y,z,t. Cubes and faces are unoriented vertex sets.
def shift(v, d):
    w = list(v)
    w[abs(d)-1] += 1 if d > 0 else -1
    return tuple(w)


def prism(f, d):
    origin = min(f)
    axes = [i+1 for i in range(4) if any(q[i] > origin[i] for q in f)]
    assert len(axes) == 2 and abs(d) not in axes
    vertices = f | frozenset(shift(v, d) for v in f)
    return {frozenset(v for v in vertices if v[j] == a) for j in range(4)
            if j+1 in axes+[abs(d)] for a in {v[j] for v in vertices}}


def square(v, a, b):
    return frozenset((v, shift(v, a), shift(v, b), shift(shift(v, a), b)))


def domino_prices():
    """BRC17-18. Exhaustively count the old and new plaquettes."""
    checks = 0
    for axis in (-2, 2, -3, 3):
        a = (0, 0, 0, 0)
        region = {a, shift(a, axis)}
        core = {square(x, 4, j) for x in region for j in (-2, 2, -3, 3)
                if shift(x, j) not in region}
        assert len(core) == 6
        paths = [prism(f, d)-{f} for f in core for d in (-1, 1)]
        hit = Counter(v for row in paths for v in row)
        old = core | set(hit)
        assert len(old) == 58 and Counter(hit.values()) == {3: 4, 1: 48}
        extra = {}
        for f in old:
            base = min(f)
            ds = [e for e in (-4, -3, -2, -1, 1, 2, 3, 4)
                  if all(x[abs(e)-1] == base[abs(e)-1] for x in f)]
            extra[f] = [p-{f} for p in (prism(f, d) for d in ds) if len(p & old) == 1]
        count = Counter(h for rows in extra.values() for row in rows for h in row)
        assert old.isdisjoint(count) and len(count)+len(old) == 320
        assert all(max(abs(s) for s in v) <= 5 for f in old|set(count) for v in f)
        weights = {f: F(1)+sum(F(1, sum(count[h] for h in row)) for row in rows)
                   for f, rows in extra.items()}
        assert all(weights[f] == 1 for f in core)
        stats = Counter()
        for row in paths:
            w = tuple(sorted(weights[h]/hit[h] for h in row))
            stats[w] += 1
            m = 1/sum(1/x for x in w)
            t = [m/x for x in w]
            assert sum(t) == 1 and m > F('.1558')
            quadratic = m*(1-sum(x**3 for x in t))/6
            assert quadratic > F('.023')
            s, energy = 0, 0
            for n, v in zip(t, w):
                e = s+n
                energy += v*(e*(1-e)-s*(1-s))**2/2
                s = e
            assert energy == quadratic
            checks += 1
        w4 = (F(1, 3), F(9, 8), F(9, 8), F(8, 7))
        assert stats == {w4+(F(55, 42),): 8, w4+(F(61, 42),): 4}
    q = F(999, 1000)
    assert 6*q+12*(F('.1558')*q+F('.023')*q*q) > F('8.137')
    assert 7*q*(1+F(2, 11)) > F('8.26')
    return checks


def neighbors(v):
    return {shift(v, j) for j in (-1, 1, -2, 2)}


def clusters():
    """Rooted finite sets, and all dual 4/6 cycles from one vertex."""
    current = {frozenset({(0, 0)})}
    counts = []
    for n in range(1, 6):
        counts.append(len(current))
        more = set()
        for S in current:
            outer = [(i, j) for i in S for j in neighbors(i)-S]
            if n >= 2:
                assert len(outer) >= 6 and len(outer)+2*n >= 10
            assert max(abs(x)+abs(y) for x, y in S) <= n-1
            more.update(S | frozenset([j]) for _, j in outer)
        current = more
    assert counts == [1, 2*2, 3*6, 4*19, 5*63]
    origin = (0, 0)
    seq = [(origin,)]
    cycles = Counter()
    for n in range(1, 7):
        new = []
        for path in seq:
            for v in neighbors(path[-1]):
                if v == origin and n >= 4:
                    span = tuple(max(x)-min(x) for x in zip(*path))
                    assert sorted(span) == [1, n//2-1]
                    cycles[n] += 1
                if v not in path:
                    new.append(path+(v,))
        seq = new
    assert cycles == {4: 8, 6: 24}
    return counts, dict(cycles)

def ahead(a, axis, delta=1):
    return np.roll(a, -delta, axis=axis)


def action(U, dU=None):
    value, deriv = 0., 0.
    for a, b in combinations(range(4), 2):
        paths = (U[a], ahead(U[b], a), inv(ahead(U[a], b)), inv(U[b]))
        value += mul(*paths)[..., 0].sum()
        if dU is not None:
            v = (dU[a], ahead(dU[b], a), inv(ahead(dU[a], b)), inv(dU[b]))
            for j in range(4):
                deriv += mul(*paths[:j], v[j], *paths[j+1:])[..., 0].sum()
    return value, deriv


def walls():
    """x,y,z,t coordinates. Entire periodic boxes, not drawn from the Wilson law."""
    rng = np.random.default_rng(26303)
    shape = (5, 7, 8, 6)
    totals = [0]*5
    for _ in range(12):
        U = unit(rng.normal(size=(4,)+shape+(4,)))
        dU = np.zeros_like(U)
        target = U.copy()
        difference = cost = M = A = 0.
        for t in (0, 2, 4):
            up = (t+1) % shape[3]
            sl = (3, 0, slice(None), slice(None), t)
            a = U[sl]
            g = unit(rng.normal(size=a.shape))
            b = mul(g, a)
            target[sl] = b
            A += sq(a-b).sum()
            for j in (1, 2):
                w = (j, 0, slice(None), slice(None), up)
                V = U[j, 0, :, :, t]
                B0 = mul(inv(a), V, ahead(a, j-1))
                B1 = mul(inv(b), V, ahead(b, j-1))
                D = B1-B0
                same(mul(a, B1, inv(ahead(a, j-1))), mul(inv(g), V, ahead(g, j-1)))
                assert not np.any(dU[w])
                dU[w] = proj(U[w], D)
                M += sq(dU[w]).sum()
                difference += dot(U[w], D).sum()
                cost += sq(D).sum()
                totals[0] += D.size//4
            for j in (-1, 1):
                w = (3, j, slice(None), slice(None), t)
                low, high = (U[0, 0, :, :, t], U[0, 0, :, :, up]) if j == 1 else (
                    inv(U[0, -1, :, :, t]), inv(U[0, -1, :, :, up]))
                D = mul(inv(low), b-a, high)
                same(sq(D), sq(b-a))
                assert not np.any(dU[w])
                dU[w] = proj(U[w], D)
                M += sq(dU[w]).sum()
                difference += dot(U[w], D).sum()
                cost += sq(D).sum()
                totals[1] += D.size//4
        v, s = action(U, dU)
        w, r = action(target, dU)
        same(w-v, difference, 2.e-9)
        same(r-s, M, 2.e-9)
        assert cost <= 10*A+5.e-11
        same(M, sq(dU).sum())
        same(dot(dU, U), 0)
        totals[2] += prod(shape)*6*2
        totals[3] += prod(shape)*6*2*4
        totals[4] += 1
    # Radial directions, opposite signs, and small chords.
    v, u, w = unit(rng.normal(size=(3, 4800, 4)))
    u[:100] = -v[:100]
    u[100:200] = unit(v[100:200]+1.e-5*u[100:200])
    w[200:1100] = unit(v[200:1100]-u[200:1100])
    d = u-v
    assert np.all(np.abs(dot(w, u+v))/2 <= np.sqrt(sq(proj(w, d))/sq(d))+2.e-10)
    return tuple(totals), len(w)


def sparse():
    """Positive dependent coloring tables, complete mixed moments and upper bounds."""
    rng = np.random.default_rng(26304)
    moments = powers = 0
    for n in range(1, 10):
        flags = np.array(list(product((0., 1.), repeat=n)))
        subsets = flags[1:]
        for _ in range(10):
            # Mixtures of product laws with a common influence variable.
            p = rng.uniform(.02, .25)
            probs = rng.uniform(.01, p, size=(3, n))
            raw = np.where(flags[:, None, :], probs, 1-probs).prod(-1)
            dist = raw@rng.dirichlet(np.ones(3))
            hits = ((flags @ subsets.T) == subsets.sum(1)).astype(float)
            assert np.all(dist@hits <= p**subsets.sum(1)+1.e-12)
            moments += len(subsets)
            for t in (.01, .1, .4):
                weights = rng.uniform(0., 4., n)
                exact = dist @ np.exp(t*(flags@weights))
                upper = np.exp(p*(np.exp(4*t)-1)*weights.sum()/4)
                assert exact <= upper+1.e-11
                powers += 1
    return moments, powers


def reports():
    """Finite likelihood ratios and their two coarse visible reports."""
    rng = np.random.default_rng(26305)
    checks = total = passed = 0
    for _ in range(250):
        p = np.exp(rng.uniform(-7., 7., size=(7, 4, 13)))
        q = np.exp(rng.uniform(-7., 7., size=p.shape))
        p /= p.sum()
        q /= q.sum()
        L = np.log(q/p)
        D = max(np.log((p*p/q).sum()), np.log((q*q/p).sum()))/10
        for dims in ((1, 2), (2,)):
            P = p.sum(dims, keepdims=True)
            Q = q.sum(dims, keepdims=True)
            R = Q/P
            gamma = np.sqrt(P*Q)
            chi = -np.log(np.sqrt(p*q).sum(dims, keepdims=True)/gamma)
            same((p*np.exp(.5*L)).sum(dims, keepdims=True)/P, np.sqrt(R)*np.exp(-chi))
            same((q*np.exp(-.5*L)).sum(dims, keepdims=True)/Q, np.exp(-chi)/np.sqrt(R))
            same((np.exp(-chi)*gamma).sum(), np.sqrt(p*q).sum())
            assert (np.exp(chi-10*D)*gamma).sum() <= 1+1.e-11
            b = .75*D
            good = (chi >= b) & (np.abs(np.log(R)) <= b/2)
            for X, mask, Z in ((p, L >= -b, P), (q, L <= b, Q)):
                bad = (X*mask).sum(dims, keepdims=True)/Z
                assert np.all(bad[good] <= np.exp(-b/4)+1.e-10)
                passed += int(good.sum())
            total += P.size
            checks += 1
    assert passed > 200
    return checks, total, passed


def flow():
    """Axial Haar rule on S^3 for BRC24. Jacobian and score in the same frame."""
    rng = np.random.default_rng(26306)
    n = 320
    theta = np.pi*np.arange(1, n+1)/(n+1)
    u = np.cos(theta)
    mass = (2/(n+1))*np.sin(theta)**2
    checks = jacobians = 0
    for beta, delta in product((1., 2., 5., 9.), (.2, .5, 1., 2.)):
        for _ in range(6):
            coef = beta*rng.uniform(-4., 4., 5)
            prior = np.exp(rng.uniform(-1., 1., 5))
            rows = []
            for sign in (-1., 1.):
                y = coef+beta*sign*delta/2
                raw = np.exp(np.outer(u, y))*prior
                Z = mass@raw.sum(1)
                p = mass[:, None]*raw/Z
                G = delta*(np.outer(1-u*u, y)-3*u[:, None])
                same((p*G).sum(), 0., 2.e-10)
                for t in (-.16, -.05, .02, .12):
                    a = t*delta
                    v = (u+np.tanh(a))/(1+u*np.tanh(a))
                    jac = (np.cosh(a)+u*np.sinh(a))**(-3)
                    same((mass*jac) @ (np.exp(np.outer(v, y))@prior), Z, 2.e-10)
                    assert (p*np.exp(t*G)).sum() <= np.exp(8*beta*delta**2*t*t)+1.e-10
                    jacobians += 1
                rows.append((p, G))
            (p, L), (q, H) = rows
            M = delta*delta*(1-u*u)
            same(H-L, beta*M[:, None]*np.ones((1, len(coef))))
            for t in (-.05, .02, .12):
                assert (np.sqrt(p*q)*np.exp(t*beta*M[:, None])).sum() <= (
                    np.exp(32*beta*delta**2*t*t)+1.e-10)
                checks += 1
    return jacobians, checks



def expq(x):
    angle = np.sqrt(sq(x))
    y = x*np.sinc(angle/np.pi)[..., None]
    y[..., 0] = np.cos(angle)
    return y


def same_wall(U, r, m):
    """Temporal, y, z wall links. Inverse paths for negative coordinate increments."""
    tmax, n, _, _ = U[0].shape
    o = n//2
    R = 2**m
    s = np.maximum(1-((np.arange(n)-o)/R)**2, 0.)**3
    F = np.outer(s, s)
    P = np.empty_like(U[0, 0])
    P[o, o] = idq
    for j in range(1, o+1):
        P[o+j, o] = mul(P[o+j-1, o], U[1, 0, o+j-1, o])
        P[o-j, o] = mul(P[o-j+1, o], inv(U[1, 0, o-j, o]))
    for j in range(1, o+1):
        P[:, o+j] = mul(P[:, o+j-1], U[2, 0, :, o+j-1])
        P[:, o-j] = mul(P[:, o-j+1], inv(U[2, 0, :, o-j]))
    ax = mul(U[1, 0, o, o], U[2, 0, o+1, o],
             inv(U[1, 0, o, o+1]), inv(U[2, 0, o, o]))
    ax[0] = 0
    ax = unit(ax)
    g = mul(inv(P), expq(r*F[..., None]*ax), P)
    Ptime = np.empty_like(U[0])
    Ptime[0] = P
    for t in range(1, 1+tmax//2):
        Ptime[t] = mul(Ptime[t-1], U[0, t-1])
        Ptime[-t] = mul(Ptime[-t+1], inv(U[0, -t]))
    plaquettes = mul(U[1], ahead(U[0], 1), inv(ahead(U[1], 0)), inv(U[0]))
    transported = mul(Ptime, plaquettes, inv(Ptime))
    projected = dot(transported, ax)
    t = np.arange(tmax)
    w = sum(np.maximum(1.-np.minimum(t, tmax-t)/(2**l), 0.) for l in range(m))
    dy = ahead(F, 0)-F
    S = np.sum(w[:, None, None]*dy*projected)
    return F, P, g, projected, transported, ax, S


def seam():
    rng = np.random.default_rng(26307)
    boxes = untouched = seam_rows = comparisons = 0
    for m, r, scale in product((1, 2, 3), (.005, .1), (.002, .1, 1.)):
        n = 2**(m+1)+5
        shape = (2**m+3, n, n, 4)
        U = unit(idq+scale*rng.normal(size=(3,)+shape))
        F, P, g, A, T, axis, S = same_wall(U, r, m)
        U1 = U.copy()
        U1[0, 0] = mul(g, U[0, 0])
        F1, P1, g1, B, T1, axis1, S1 = same_wall(U1, r, m)
        same(B[1:], A[1:])
        same(g1, g)
        left = ahead(F, 0)
        D = left-F
        Q = mul(P, U[1, 0], inv(ahead(P, 0)))
        moved = mul(expq(r*left[..., None]*mul(Q, axis, inv(Q))), T[0],
                    expq(-r*F[..., None]*axis))
        same(T1[0], moved)
        upper = 3*r*(np.sqrt(sq(1.*idq-Q))+np.sqrt(sq(1.*idq-T[0]))+r)
        assert np.all(np.abs(B[0]-A[0]-r*D) <= upper+1.e-11)
        assert abs(S1-S-r*m*(D*D).sum()) <= m*(np.abs(D)*upper).sum()+1.e-10
        h = unit(rng.normal(size=shape))
        Ug = np.stack([mul(h, U[ax], inv(ahead(h, ax))) for ax in range(3)])
        _, _, gg, Ag, _, _, Sg = same_wall(Ug, r, m)
        same(Sg, S)
        same(gg, mul(h[0], g, inv(h[0])))
        same(Ag, A)
        for j in (0, 1):
            V = U[j+1, 0]
            Q = mul(P, V, inv(ahead(P, j)))
            chord = np.sqrt(sq(mul(V, ahead(g, j))-mul(g, V)))
            p = np.abs(ahead(F, j)-F)*r
            assert np.all(2*p/np.pi <= chord+1.e-11)
            assert np.all(chord <= p+2*r*np.sqrt(sq(idq-Q))+1.e-11)
            comparisons += n*n
        untouched += B[1:].size
        seam_rows += n*n
        boxes += 1
    return boxes, untouched, seam_rows, comparisons


def fourier():
    """BRC36–37. Finite symbols, then exact finite-lattice Parseval normalizations."""
    rng = np.random.default_rng(26308)
    N = 1800
    p = rng.uniform(-np.pi, np.pi, (N, 4))
    a = np.exp(1j*p)-1
    D = np.zeros((N, 6, 4), dtype=complex)
    pairs = list(combinations(range(4), 2))
    for row, (j, k) in enumerate(pairs):
        D[:, row, k] = a[:, j]
        D[:, row, j] = -a[:, k]
    la = np.abs(a)**2
    P = (D @ D.transpose(0, 2, 1).conj()) / la.sum(1)[:, None, None]
    same(P@P, P)
    row = pairs.index((1, 3))
    same(P[:, row, row], (la[:, 1]+la[:, 3])/la.sum(1))
    # Closed form ∫_x. Impose a strictly positive cutoff only in this quadrature test.
    x = 2*np.pi*np.arange(4096)/4096
    d = np.abs(np.exp(1j*x)-1)**2
    b = np.geomspace(.001, 12., 80)
    same((1/(d+b[:, None])).mean(1), 1/np.sqrt(b*(b+4)))
    crossed = 0
    for m in range(1, 9):
        R = 2**m
        y = np.arange(-R, R+1)
        n = len(y)
        profile = np.maximum(1.-(y/R)**2, 0.)**3
        field = np.outer(profile, profile)
        spec = np.abs(np.fft.fft2(field, norm="ortho"))**2
        disp = np.abs(np.exp(2j*np.pi*np.arange(n)/n)-1)
        lam = disp[:, None]**2+disp[None, :]**2
        grad = (spec*disp[:, None]**2).sum()
        lap = (spec*lam**2).sum()
        half = (spec*lam**1.5).sum()
        same(grad, np.sum((ahead(field, 0)-field)**2))
        assert .01 <= grad <= 10 and lap*R**2 < 500
        assert half**2 <= lap*(2*grad)+1.e-11
        windows = np.stack([np.maximum(1.-abs(y)/2**j, 0.) for j in range(m)])
        assert windows[:, R].sum() == m and windows.sum() == R-1
        ft = np.fft.fft(windows, norm="ortho")
        cross = np.real((ft*disp)@ft.conj().T)
        for j, k in product(range(m), repeat=2):
            same((np.abs(ft[j])**2*disp**2).sum(), 2./2**j)
            assert abs(cross[j, k]) <= np.sqrt(2)*2.**(-abs(j-k)/2)+1.e-11
            crossed += 1
        assert cross.sum() <= 9*m and sq(windows.sum(0)) <= 12*R
    return N, len(b), crossed



def angles(R, ratio=1.):
    """A half-plane, with positive x,t edges and the seam at t index R+2."""
    n = R+2
    j, t = np.meshgrid(np.arange(n+1), np.arange(-n, n+1), indexing="ij")
    p = .5+np.arctan2(t-.5, j)/np.pi
    dx = np.hypot(j[:-1]+.5, t[:-1]-.5)
    dt = np.hypot(j[:, :-1], t[:, :-1])
    def factor(d):
        return np.clip(2-2*d/R, 0., 1.)*np.minimum(1., (R/(1+d))**.25/ratio)
    x = np.diff(p, axis=0)*factor(dx)
    y = np.diff(p, axis=1)*factor(dt)
    y[0, n] = 1.
    return x, y


def angular():
    """BRC40 and BRC48, with and without the seam exception."""
    counts = boxes = 0
    for m in range(1, 9):
        R = 2**m
        for ratio in (.05, .2, .6, 1., 1.1, 1.5, 2., 4., 10., 20.):
            x, t = angles(R, ratio)
            np.testing.assert_equal(t[0], np.arange(t.shape[1]) == R+2)
            assert not np.any(t[-1]) and not np.any(x[:, (0, -1)])
            curl = np.diff(t, axis=0)-np.diff(x, axis=1)
            energy = (x*x).sum()+(t*t).sum()
            assert energy <= 5*m
            assert (curl**2).sum()*R**2 <= 50*(1+ratio**8)
            boxes += 1
            counts += curl.size
    return boxes, counts


def transport():
    """BRC50–52. Recompute frames at each step, including backward time."""
    rng = np.random.default_rng(26309)
    boxes = faces = 0
    for R, sc, ratio in product((2, 5, 11), (.003, .4, 10.), (.6, 2., 5.)):
        x, t = angles(R, ratio)
        n = R+2
        U = unit(idq+sc*rng.normal(size=(*x.shape, 4)))
        V = unit(idq+sc*rng.normal(size=(*t.shape, 4)))
        axis = unit(rng.normal(size=3))
        axis = np.r_[0., axis]*rng.uniform(.01, np.pi)
        bx = x[..., None]*axis
        bt = t[..., None]*axis

        def frames(A, B):
            P = np.empty((n+1, 2*n+1, 4))
            P[0, n] = idq
            for j in range(n):
                P[j+1, n] = mul(P[j, n], A[j, n])
            for k in range(n):
                P[:, n+k+1] = mul(P[:, n+k], B[:, n+k])
                P[:, n-k-1] = mul(P[:, n-k], inv(B[:, n-k-1]))
            return P

        def move(A, B, u):
            P = frames(A, B)
            v = mul(inv(P[:-1]), expq(u*bx), P[:-1], A)
            w = mul(inv(P[:, :-1]), expq(u*bt), P[:, :-1], B)
            w[:, :n] = mul(B[:, :n], inv(P[:, 1:n+1]),
                           expq(u*bt[:, :n]), P[:, 1:n+1])
            return v, w

        def plaquette(A, B):
            return mul(A[:, :-1], B[1:], inv(A[:, 1:]), inv(B[:-1]))[..., 0]

        a, b = move(U, V, 1.)
        same(b[0, n], mul(expq(axis), V[0, n]))
        same(b[0, :n], V[0, :n])
        same(b[0, n+1:], V[0, n+1:])
        same(b[-1], V[-1])
        for step in (-1., -.5, .125, 1.):
            c, d = move(a, b, step)
            w, z = move(U, V, 1.+step)
            same(c, w)
            same(d, z)
            P = frames(a, b)
            X = mul(P[:-1], a, inv(P[1:]))
            same(X[:, n], np.broadcast_to(idq, X[:, n].shape))
            B = bx[:, :-1]-bx[:, 1:]-bt[:-1]
            C = bt[1:]
            M = np.maximum.reduce([sq(bx[:, :-1]), sq(bx[:, 1:]),
                                   sq(bt[:-1]), sq(bt[1:])])
            Q = mul(expq(step*B), X[:, :-1])
            D = mul(expq(step*C), inv(X[:, 1:]))
            f = mul(Q, D)[..., 0]
            same(f, plaquette(c, d))
            fpp = -(sq(B)+sq(C))*f+2*mul(B, Q, C, D)[..., 0]
            upper = sq(B+C)+M*(sq(idq-X[:, :-1])+np.maximum(0., 1.-plaquette(a, b)))
            assert np.all(abs(fpp) <= 1000*upper+1.e-11)
            faces += f.size
        boxes += 1
    return boxes, faces



def magnetic():
    """BRC57–59. Finite Gaussian Wick identity and time resolvent quadrature."""
    rng = np.random.default_rng(26310)
    basis = np.array([0., np.sqrt(3.), -np.sqrt(3.)])
    law = np.array([2./3., 1./6., 1./6.])
    idx = np.array(list(product(range(3), repeat=4)))
    prob = np.prod(law[idx], axis=-1)
    for _ in range(150):
        A = rng.normal(size=(4, 4))
        G = basis[idx]@A
        C = A.T@A
        wick = C[0, 1]*C[2, 3]+C[0, 2]*C[1, 3]+C[0, 3]*C[1, 2]
        same(prob@np.prod(G, axis=1), wick)
    p = 2*np.pi*np.arange(8192)/8192
    a = 2.-2*np.cos(p)
    b = np.geomspace(.001, 12., 72)
    u = np.arccosh(1+b/2)
    f = 1/(a[None, :]+b[:, None])
    for k in range(0, 60, 2):
        same((f*np.cos(k*p)).mean(1), np.exp(-k*u)/np.sqrt(b*(b+4)))
    return 150, 72*30


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Leave Python assertions enabled")
    for f in (heat_windows, variable_lengths, vector_moments, star_prices, domino_prices,
              clusters, walls, sparse, reports, flow, seam, fourier, angular, transport,
              magnetic):
        print("BRC", f.__name__, f(), flush=True)
    if "--lean" in sys.argv:
        lean()

