"""Independent finite-state checks for (67)--(94) and (102)--(105).

No diagonalization of the physical Wilson transfer is assumed.  This file
uses floating-point finite examples, including one noncommutative Q8 box.
"""
from functools import lru_cache
from itertools import product
from math import log, exp, prod
import numpy as np
from scipy.linalg import expm
from scipy.special import xlogy
from arm_check import kernel8


def entropy(p):
    return -xlogy(p, p).sum()


def mi(p):
    assert abs(p.sum()-1) < 1e-10
    return entropy(p.sum(axis=0)) + entropy(p.sum(axis=1)) - entropy(p)


def row_moment(p):
    base = p.sum(axis=1)[:, None]*p.sum(axis=0)
    return np.sum(p*np.sqrt(p/base))


def group(table, axes):
    keep = table.transpose(axes + tuple(j for j in range(table.ndim) if j not in axes))
    return keep.reshape(prod(table.shape[j] for j in axes), -1)


def triple_terms(p):
    # first index U, then C,D
    a = mi(p.sum(axis=2))
    b = mi(p.sum(axis=1))
    j = mi(p.reshape(len(p), -1))
    return a, b, j


class Circle:
    def __init__(self, T, n, tau):
        self.n, self.tau, self.s = n, tau, 2*n*tau
        self.t = T / np.linalg.eigvalsh(T)[-1]
        assert np.min(self.t) > 0 and np.linalg.eigvalsh(self.t)[0] >= -1e-13
        self.z = np.trace(self.at(self.s))
        self.pi = np.diag(self.at(self.s)) / self.z

    @lru_cache(maxsize=128)
    def at(self, x):
        return np.linalg.matrix_power(self.t, x)

    def S(self, x):
        return log(np.trace(self.at(x)))

    def P(self, x):
        return self.at(x)*self.at(self.s-x)/self.z

    def H(self, x):
        y = self.at(x) / np.sqrt(np.outer(self.pi, self.pi))
        return np.sum(self.P(x)*np.log(y))-log(self.z)

    def path(self, times):
        # Direct circular product with unobserved sites summed by powers.
        d, k = len(self.pi), len(times)
        table = np.ones([d]*k)
        for i, u in enumerate(times):
            v = times[(i+1) % k]
            r = self.at((v-u) % self.s)
            a = [1]*k
            a[i] = a[(i+1) % k] = d
            table *= (r if i != k-1 else r.T).reshape(a)
        table /= self.z
        assert abs(table.sum()-1) < 5e-11
        return table


def rare(c, k, q, maxlevel):
    tau, p = c.tau, 1+q
    J, pi = c.P(tau), c.pi
    assert np.linalg.eigvalsh(J)[0] >= -1e-12
    mx = 0.
    for rows in product([False, True], repeat=len(pi)):
        e = np.array(rows)
        if not np.any(e):
            continue
        h = np.log(J[np.ix_(e, e)].sum()) - (2/p)*log(pi[e].sum())
        mx = max(mx, h)
    d = np.zeros(len(pi))
    for l in [k, k+1]:
        v = l*tau
        pair = c.P(v)
        L = pair / np.outer(pi, pi)
        assert row_moment(pair) <= exp(.5*(c.S(v)+c.S(c.s-v)-log(c.z))) + 2e-11
        for i, row in enumerate(L):
            for j in range(maxlevel):
                e = row > exp(j)
                if pi[e].sum() >= exp(-2*maxlevel):
                    h = log(J[np.ix_(e, e)].sum()) - (2/p)*log(pi[e].sum())
                    d[i] = max(d[i], h)
    assert max(d) <= mx+1e-11
    return p*(pi@d)+2*p*log(maxlevel+1)+2+4*exp(c.S(tau)-maxlevel/2)


def broad(c, k):
    # Each actual report contains all three raw times centre-1, centre, centre+1.
    # The endpoints are sufficient.  Choose them independently in each test.
    u, v, s = k*c.tau, (k+1)*c.tau, c.s
    data = c.path([0, u-1, u+1, v-1, v+1])
    f = data.reshape(len(c.pi), len(c.pi)**2, len(c.pi)**2)
    x, y, xy = triple_terms(f)
    assert row_moment(f.sum(1)) <= exp(c.S(c.tau//2)) + 1e-11
    assert row_moment(f.sum(2)) <= exp(c.S(c.tau//2)) + 1e-11
    inside = c.path([-1, 1, u-1, u+1, v-1, v+1])
    a, b, ab = triple_terms(inside.reshape([len(c.pi)**2]*3))
    expected = (log(c.z)+c.H(u-2)+c.H(s-v-2)-c.H(s-2)-c.H(s-c.tau-2))
    assert abs(expected-ab) < 5e-11
    assert a+1e-11 >= x and b+1e-11 >= y
    # Reversing one report aligns its two boundary coordinates under reflection.
    j = data.sum(0).swapaxes(-1, -2).reshape(len(c.pi)**2, -1)
    assert abs(j-j.T).max() < 1e-10
    assert np.linalg.eigvalsh(j)[0] > -1e-11
    return (x, y, xy), (a, b, ab)


def thermal(c, rng):
    n, tau = c.n, c.tau
    m, S, S1 = 2*n, log(c.z), c.S(tau)
    H = [0] + [c.H(j*tau) for j in range(1, m)]
    delta = np.array([0] + [H[i]-H[i+1]-H[-1] for i in range(1, m-1)])
    assert np.min(delta) >= -1e-10 and np.max(np.diff(delta[1:])) <= 1e-10
    assert min(H) >= -1e-10 and S+H[1] <= S1+1e-10
    q, r = .6, .9
    p = 1+q
    assert 4*p/tau <= r*(r-q)
    sum_raw, sum_broad = q**(n-1)*S1, 2*r**(n-2)*S1
    vv = rng.uniform(.15, 1, n)
    vv[0] = 1
    vv[1::3] = 1
    vr = prod(vv)*S1
    # Width h=1. (92) and (105) with zero dropped information.
    rho, lam = .45, .38
    assert 8/tau <= lam*rho
    product_r = product_s = 1.
    for k in range(1, n):
        raw = c.path([0, k*tau, (k+1)*tau])
        a, b, ab = triple_terms(raw)
        assert abs(a-S-H[k]-H[m-k]) < 3e-11
        assert abs(ab-S-H[k]-H[m-k-1]+H[m-1]) < 3e-11
        assert abs((ab-b)-delta[k]) < 3e-11
        assert abs((ab-a)-delta[m-k-1]) < 3e-11
        D = a+b-p*ab
        assert D <= rare(c, k, q, 6)+1e-11
        sum_raw += q**(n-1-k)*D
        vr += prod(vv[k+1:])*(a+b-(1+vv[k])*ab)
        if k == 1:
            continue
        (x, y, xy), (b1, b2, bj) = broad(c, k)
        assert min(x-a, y-b) >= -1e-11
        assert xy-ab <= 2*H[k-1]/tau + 2e-11
        assert bj-ab <= 4*(delta[k-1]+H[-1])/tau+2e-11
        sum_broad += r**(n-1-k)*(x+y-p*xy)
        cost = max(0., (b1+b2)/bj-1) if bj > 1e-11 else 1.
        rk = min(1., max(rho, cost+lam*(1-cost)+8/tau))
        if k % 3 != 0:
            product_r *= rk
        # Wider anchor only, ordinary endpoints Y,Z retained.
        B = c.path([-1, 1, k*tau, (k+1)*tau]).reshape(len(c.pi)**2, len(c.pi), len(c.pi))
        l, u, j = triple_terms(B)
        assert j+2e-11 >= ab
        assert j-u <= delta[k]+(delta[k-1]-delta[k+1])/tau + 2e-11
        assert 2*j-l-u <= delta[k]+delta[m-k-1]+(2/tau)*delta[k-1]+2e-11
        tk = max(0., min(1., (2*j-l-u)/j)) if j > 1e-11 else 0.
        product_s *= 1-min(1-rho, (1-lam)*tk)
    assert S <= min(sum_raw, vr, sum_broad, product_r*S1, product_s*S1)+1e-10
    # Direct cycle entropy with all raw cuts, then the trial Markov trace.
    D = c.P(tau)/np.sqrt(np.outer(c.pi, c.pi))
    assert S + m*H[-1] <= log(np.trace(np.linalg.matrix_power(D, m))) + 1e-10


def psi(table):
    total = entropy(table)
    for i in range(table.ndim):
        p = group(table, (i, (i+1) % table.ndim)).sum(1).reshape([table.shape[i]]*2)
        total -= entropy(p) - entropy(p.sum(1))
    return total


def cycle_pair(rng):
    m, n = 4, 2
    T = rng.uniform(.03, 1.3, (2, 2))
    T = T.T @ T + np.eye(2)*.25
    T /= np.linalg.eigvalsh(T)[-1]
    H = rng.uniform(.05, 2., (2, 2, 2, 2))
    H /= H.sum((2, 3), keepdims=True)
    joint = np.ones([8]*m)
    x, minus, plus = np.asarray(list(product(range(2), repeat=3))).T
    edge = T[x[:, None], x]*H[x[:, None], x, plus[:, None], minus]
    for i in range(m):
        a = [1]*m
        a[i] = a[(i+1) % m] = 8
        joint *= (edge if i < m-1 else edge.T).reshape(a)
    joint /= np.trace(np.linalg.matrix_power(T, m))
    assert abs(joint.sum()-1) < 1e-12
    full = joint.reshape([2, 4]*m)
    A = full.sum(axis=(1, 3, 5, 7))
    C = full.sum(axis=(0, 2, 4, 6))
    assert psi(joint) >= psi(A)-1e-11
    assert psi(A) >= log(np.trace(np.linalg.matrix_power(T, m)))-1e-11
    pair = C.sum(axis=(2, 3))
    mu = pair.sum(0)
    ph = joint.sum((2, 3))
    assert psi(joint)-psi(C) <= m*(mi(ph)-mi(pair))+1e-11
    for v in (mu, rng.dirichlet([.7]*4)):
        B = pair/np.sqrt(np.outer(v, v))
        a = np.trace(np.linalg.matrix_power(B, m))
        b = np.trace(np.linalg.matrix_power(B.T@B, n))
        lhs = psi(C)+m*np.sum(mu*np.log(mu/v))
        assert lhs <= log(a)+1e-10 and a <= b+1e-9
    return np.linalg.norm(pair-pair.T)


def grams(rng):
    # A small non-reversible edge law with identical one-link marginals.
    m, n = 4, 2
    g = rng.dirichlet(np.ones(3), size=3)
    h = np.roll(g, 1, axis=0)
    v = rng.dirichlet([2., 2., 2.])
    B = (g.T @ h / 3) / np.sqrt(np.outer(v, v))
    a = np.trace(np.linalg.matrix_power(B.T@B, n))
    G, H = (g/v) @ g.T, (h/v) @ h.T
    brute = estimate = 0.
    for r in product(range(3), repeat=m):
        i, j, k, l = r
        brute += H[i, j]*G[j, k]*H[k, l]*G[l, i]
        G0 = G[np.ix_(r, r)]
        H0 = H[np.ix_(r, r)]
        estimate += np.trace(np.linalg.matrix_power(G0@H0/m**2, n))
    assert abs(a - brute/3**m) < 1e-10*max(1., a)
    assert estimate/3**m >= a-1e-10


def q8():
    c = Circle(kernel8(), 4, 1)
    n, s = c.n, c.s
    q = .37
    H = [0]+[c.H(i) for i in range(1, s)]
    prod_bound = c.S(1)
    for k in range(1, n):
        # Direct left and right mutual informations.  Integrate the joint
        # information in independent root strips to bound memory use.
        a, b = mi(c.P(k)), mi(c.P(k+1))
        j = 0.
        for i in range(0, len(c.pi), 12):
            g = np.einsum('ij,jk,ik->ijk', c.at(k)[i:i+12], c.at(1),
                          c.at(s-k-1)[i:i+12])/c.z
            pair = c.P(1)[None] * c.pi[i:i+12, None, None]
            j += np.sum(g*np.log(g/pair))
        assert abs(j-log(c.z)-H[k]-H[s-k-1]+H[-1]) < 3e-11
        prod_bound = q * prod_bound + a + b - (1+q)*j
    assert log(c.z) <= prod_bound + 2e-11
    return log(c.z), prod_bound


def test():
    rng = np.random.default_rng(561876)
    count = 0
    for d in (2, 3, 4, 5):
        for n in range(3, 8):
            for t in (.002, .03, .17):
                r = rng.uniform(0, 1, (d, d))
                r += r.T
                G = (r-np.diag(r.sum(1)))/d + np.diag(rng.uniform(-.2, .2, d))
                T = expm(t*G/64)
                thermal(Circle(T, n, 64), rng)
                count += 1
    asym = [cycle_pair(rng) for _ in range(40)]
    assert min(asym) > 1e-7
    for _ in range(30):
        grams(rng)
    print("Ribbon", count, "circles, 40 directed reporter cycles, 30 Gram cycles")
    print("Q8 176-state log Z8, trial q=.37 upper (diagnostic)", *q8())


if __name__ == "__main__":
    test()

