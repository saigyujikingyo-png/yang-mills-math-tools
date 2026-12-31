"""ST5--16 finite checks. NumPy, no sampling of a Wilson law or file writes."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

seed = 286941
rng = np.random.default_rng(seed)
one = np.array([1., 0., 0., 0.])
tol = 2e-10


def shells():
    for r in range(1, 37):
        count = Counter()
        for i, j in product(range(-r, r+1), repeat=2):
            s = max(abs(i), abs(j))
            for a, b in ((i+1, j), (i, j+1)):
                u = max(abs(a), abs(b))
                if s != u and u <= r:
                    count[min(s, u)] += 1
        assert count == Counter({j: 8*j+4 for j in range(r)})
        h = sum(F(1, j+1) for j in range(r))
        assert sum(F(c, (j+1)**2) for j, c in count.items())/h**2 <= 8/h
        assert F((2*r-1)**2, (4*r*r)**2) < F(1, 4*r*r)
    print("ST9, ST15 exact shell and cap counts", r)


def marginal_test():
    # Two lower bits, two active trits. The hidden test law is strictly
    # positive and not invariant under either shift. Only Haar is invariant.
    states = list(product(range(2), range(2), range(3), range(3)))
    p = np.array([2**(2*(u == a)+(t == b)+2*(a == b))
                  for t, u, a, b in states], dtype=float)
    p /= p.sum()
    kappa, alpha, power = .7, .1, 2
    h = kappa/2-alpha
    for mode, v in product((0, 1), range(8)):
        # Presets 0 and 1 use, respectively, a fair conditional marginal
        # and a marginal depending on the other bit.
        trials = []
        for s, (t, u, a, b) in enumerate(states):
            for coin in range(3):
                x = (coin if not mode else (t+u+v) % 3)
                y = (coin+t*u+v) % 3 if not mode else (2*t+u+v) % 3
                other = states.index((t, u, (a+x) % 3, (b+y) % 3))
                trials.append((s, other, (t, u), (a, b), (x, y)))
        bounds, entropy = [], []
        for sign in (1, -1):
            temp = []
            for j in (0, 1):
                law = np.zeros((2, 3, 3))
                for s, _, c, a, g in trials:
                    law[c[j], a[j], (sign*g[j]) % 3] += p[s]/3
                independent = (law.sum(1, keepdims=True)*law.sum(2, keepdims=True)
                               /law.sum((1, 2), keepdims=True))
                density = np.divide(law, independent, out=np.zeros_like(law),
                                    where=independent > 0)
                kl = (law[law > 0]*np.log(density[law > 0])).sum()
                if mode == 0:
                    assert_close(law, independent)
                c, a, g = np.indices(law.shape)
                energy = (1+c)*(g != 0)
                z = energy*(a >= (a+g) % 3)
                tilted = np.sqrt((independent*(np.exp(-alpha*energy)*density)**power).sum())
                moment = (independent*np.exp(kappa*z)).sum()
                assert (law*np.exp(h*z)).sum() <= 1+tilted*np.sqrt(moment)+tol
                assert kappa*(law*z).sum() <= kl+np.log(moment)+tol
                temp.append((tilted, moment, kl))
            if sign == 1:
                ref, _, info = np.array(temp).T
            else:
                x, _, y = np.array(temp).T
                assert_close(ref, x)
                assert_close(info, y)
            bounds.append(np.mean([1+u*np.sqrt(v) for u, v, _ in temp]))
            entropy.append(sum(kl+np.log(m) for _, m, kl in temp)/kappa)
        lhs = sum(np.sqrt(p[s]*p[o])/3*np.exp(h/4*sum((1+t)*(g != 0)
                  for t, g in zip(c, gs))) for s, o, c, a, gs in trials)
        assert lhs <= np.sqrt(np.prod(bounds))+tol
        for cut in (1, 2, 3, 4):
            clipped = sum(np.sqrt(p[s]*p[o])/3 for s, o, c, a, gs in trials
                          if sum((1+t)*(g != 0) for t, g in zip(c, gs)) >= cut)
            assert clipped <= sum(np.sqrt(2*x/cut) for x in entropy)+tol
    print("ST17--20 coupled finite tests", 16, "Haar pairs", 16*len(trials))


def inner(a, b):
    return np.sum(a*b, axis=-1)


def norm(a):
    return np.sqrt(inner(a, a))


def unit(a):
    return a/norm(a)[..., None]


def inv(a):
    return a*np.array([1., -1., -1., -1.])


def mul(a, b):
    v, w = a[..., 1:], b[..., 1:]
    return np.concatenate((a[..., :1]*b[..., :1]-inner(v, w)[..., None],
                           a[..., :1]*w+b[..., :1]*v+np.cross(v, w)), axis=-1)


def triple(a, b, c):
    return mul(mul(a, b), c)


def rotate(g, a):
    return triple(g, a, inv(g))


def pure(a):
    b = a.copy()
    b[..., 0] = 0
    return unit(b)


def exp(n, t):
    return np.cos(t)[..., None]*one+np.sin(t)[..., None]*n


def assert_close(a, b):
    assert np.max(np.abs(a-b)) < tol


def ahead(a, axis):
    return np.roll(a, -1, axis=axis)


def wall_gauge(q, s):
    return np.stack([triple(s, q[..., j, :], inv(ahead(s, j)))
                     for j in range(3)], axis=-2)


def faces(q):
    # ReTr/2 on (t,y), (t,z), (y,z), original positive orientations.
    ans = []
    for j, k in ((0, 1), (0, 2), (1, 2)):
        a, b = q[..., j, :], q[..., k, :]
        ans.append(inner(mul(a, ahead(b, j)), mul(b, ahead(a, k))))
    return np.array(ans)


def step(q, l, w):
    # log b / beta, omitting constants and the fixed opposite half-wall.
    across = sum(inner(mul(q[..., j, :], ahead(l, j)),
                       mul(l, w[..., j, :])) for j in range(3))
    return .5*faces(q).sum()+across.sum()


def loops(v, o):
    # Same root, two disjoint square boundaries.
    y, z = v[..., 0, :], v[..., 1, :]
    p = mul(mul(y, ahead(z, 0)), inv(mul(z, ahead(y, 1))))
    x = inv(np.roll(y, 1, axis=0))
    w = inv(np.roll(z, 1, axis=1))
    m = mul(mul(x, np.roll(w, 1, axis=0)),
            inv(mul(w, np.roll(x, 1, axis=1))))
    return p, np.array([p[o, o], m[o, o]])


def axes(v, r, o):
    p, _ = loops(v, o)
    root = pure(p[o, o])
    paths = np.broadcast_to(one, p.shape).copy()
    for a in (1, -1):
        for j in range(r):
            i = o+a*j
            d = v[i, o, 0] if a > 0 else inv(v[i-1, o, 0])
            paths[i+a, o] = mul(paths[i, o], d)
    for a in (1, -1):
        for j in range(r):
            i = o+a*j
            d = v[:, i, 1] if a > 0 else inv(v[:, i-1, 1])
            paths[:, i+a] = mul(paths[:, i], d)
    return rotate(inv(paths), root), np.max(norm(one-p[o-r:o+r, o-r:o+r]))


def shift(q, h):
    s = q.copy()
    s[0, ..., 0, :] = mul(q[0, ..., 0, :], inv(h))
    s[1, ..., 0, :] = mul(h, q[1, ..., 0, :])
    return s


def lower(q, g, o, pair, d):
    # ST7. Check the two distinct circumferences separately by telescoping.
    z = g[o, o]
    first = d*inner(z[1:], z[1:])
    comm = norm(mul(z, pair)-mul(pair, z))**2
    assert first <= comm.sum()+tol
    errors = [norm(mul(q[0, ..., j+1, :], ahead(g, j)) -
                   mul(g, q[0, ..., j+1, :]))**2 for j in range(2)]
    y, w = errors
    for idx, a in enumerate((o, o-1)):
        total = y[a, a]+w[a, a]+y[a, a+1]+w[a+1, a]
        assert comm[idx] <= 4*total+tol
    assert first <= 4*(y.sum()+w.sum())+tol


def trial(r, theta, width):
    o = r+2
    n = 2*o+1
    shape = (4, n, n)
    q, w = [unit(rng.normal(size=shape+(3, 4))) for _ in range(2)]
    l = unit(rng.normal(size=shape+(4,)))
    q[1, ..., 1:, :] = unit(one+width*rng.normal(size=(n, n, 2, 4)))
    s = unit(rng.normal(size=shape+(4,)))
    q = wall_gauge(q, s)
    _, pair = loops(q[0, ..., 1:, :], o)
    b = pair[:, 1:]
    d = 4*np.linalg.eigvalsh((b*b).sum()*np.eye(3)-b.T@b)[0]
    assert d > 0
    v = q[1, ..., 1:, :]
    axis, curvature = axes(v, r, o)
    h = np.cumsum([0]+[1/j for j in range(1, r+1)])
    dist = np.max(np.abs(np.indices((n, n))-o), axis=0)
    a = theta*(1-h[np.minimum(dist, r)]/h[-1])
    m = 0.
    for j in (0, 1):
        e = v[..., j, :]
        other = ahead(axis, j)
        err = norm(axis-rotate(e, other))
        both = (dist <= r) & (ahead(dist, j) <= r)
        assert err[both].max() <= 2*r*curvature+tol
        u = ahead(a, j)
        second = -(a*a+u*u)[..., None]*e-(2*a*u)[..., None]*triple(axis, e, other)
        bound = (a-u)**2+2*a*u*err
        assert np.max(norm(second)-bound) < tol
        m += 2*norm(second).sum()
    base = step(q, l, w)
    for t in (.5, 1.):
        delta = 0.
        for sign in (1, -1):
            g = exp(axis, sign*t*a)
            qp = shift(q, g)
            assert_close(shift(qp, inv(g)), q)
            assert_close(mul(qp[0, ..., 0, :], qp[1, ..., 0, :]),
                         mul(q[0, ..., 0, :], q[1, ..., 0, :]))
            z = np.broadcast_to(one, l.shape).copy()
            z[1] = inv(g)
            qs = wall_gauge(qp, z)
            assert_close(qs[..., 0, :], q[..., 0, :])
            assert_close(faces(qs)[2], faces(q)[2])
            cost = step(qs, l, w)
            assert_close(cost, step(qp, mul(inv(z), l), w))
            delta += cost-base
            g0 = mul(qp[0, ..., 0, :], inv(q[0, ..., 0, :]))
            lower(q, g0, o, pair, d)
            if t == 1.:
                # ST15--16, opposite tangent perturbations in the small cap.
                eps = theta/(4*r*r)
                eta = eps*rng.random((n, n))*(dist < r)
                axis0 = pure(rng.normal(size=(n, n, 4)))
                axis1 = pure(rng.normal(size=(n, n, 4)))
                for eta1 in (np.zeros_like(eta), eps*rng.random((n, n))*(dist < r)):
                    diff = 0.
                    for u in (1., -1.):
                        d0, d1 = exp(axis0, u*eta), exp(axis1, u*eta1)
                        random_g = mul(d0, g0)
                        lower(q, random_g, o, pair, d)
                        assert random_g[..., 0].min() >= np.cos(2*theta)-tol
                        assert random_g[o, o, 0] <= np.cos(theta/2)+tol
                        assert mul(d1, g)[..., 0].min() >= np.cos(2*theta)-tol
                        candidate = qp.copy()
                        candidate[0, ..., 0, :] = mul(d0, candidate[0, ..., 0, :])
                        candidate[1, ..., 0, :] = mul(d1, candidate[1, ..., 0, :])
                        diff += step(candidate, l, w)-step(qp, l, w)
                    assert abs(diff) <= 5*((eta*eta).sum()+(eta1*eta1).sum())+tol
        assert abs(delta) <= m*t*t+tol
    other = unit(rng.normal(size=shape+(4,)))
    q2 = wall_gauge(q, other)
    axis2, _ = axes(q2[1, ..., 1:, :], r, o)
    assert_close(shift(q2, exp(axis2, a)), wall_gauge(shift(q, exp(axis, a)), other))
    return 4*n*n*6


if __name__ == "__main__":
    shells()
    marginal_test()
    counts = [trial(*p) for p in product((2, 3, 5, 8), (.02, .31, .99),
                                         (1e-5, .005, .08, 1.))]
    print("seed", seed, "fields", len(counts), "single-step base faces", sum(counts))
    print("ST7 loop bounds", 12*len(counts), "gauge checks", 4*len(counts),
          "ST12 paired differences", 2*len(counts), "ST16 paired caps", 4*len(counts))
