"""Finite checks for Rate.md. Run with python3 -IB rate_check.py and NumPy.

The transfer examples check inequalities on a fixed ideal, not a construction of
a Wilson field or of the continuum projections. No files are read or written.
"""
import math

import numpy as np


class Audit:
    def __init__(self):
        self.error = 0.
        self.tests = 0

    def below(self, left, right):
        diff = np.asarray(left) - right
        if not np.isfinite(diff).all():
            raise ArithmeticError("nonfinite comparison")
        self.tests += 1
        self.error = max(self.error, float(np.max(diff)))
        if self.error > 1.e-10:
            raise AssertionError((left, right))

    def equal(self, left, right):
        self.below(abs(np.asarray(left) - right), 0.)


def heat(matrix, length):
    energy, basis = np.linalg.eigh(matrix)
    return (basis * np.exp(-length * energy)) @ basis.T


def op(matrix):
    return np.linalg.norm(matrix, ord=2)


def radius(matrix):
    return np.max(abs(np.linalg.eigvals(matrix)))


def accept(probability, target, count):
    """Probability of accepting a fixed interval about the target frequency."""
    p = np.atleast_1d(probability)
    out = np.zeros(len(p))
    for r in range(count + 1):
        if abs(r / count - target) <= 0.16:
            out += float(math.comb(count, r)) * p**r * (1. - p)**(count-r)
    return np.clip(out, 0., 1.)


def tensor_law(p, count):
    p = np.atleast_1d(p)
    j = np.arange(2**count)
    bits = (j[:, None] >> np.arange(count)) & 1
    r = bits.sum(axis=1)
    return p[:, None]**r * (1. - p[:, None])**(count-r)


def transfer(seed, check):
    rng = np.random.default_rng(seed)
    d = 4 + seed % 4
    first = rng.uniform(0.6, 1.4, d)
    first /= np.linalg.norm(first)
    # A non-uniform reversible heat semigroup in symmetric coordinates.
    edges = rng.uniform(0.14, 0.42, (d, d))
    edges = (edges + edges.T) / (2*d)
    h = (np.diag(edges.sum(axis=1)) - edges) / np.outer(first, first)
    levels, basis = np.linalg.eigh(h)
    a = rng.uniform(0.03, 0.4)
    b, g = rng.uniform(0.6, 1.8), 0.125
    S = lambda t: heat(h, t)
    check.equal(h @ first, 0.)
    assert S(g).min() > 0 and levels[1] > 0

    # Five distinct profiles. The final two test the extended-real cases.
    kind = seed % 5
    if kind in (0, 1, 2):
        mask = np.arange(d) < (d - 2 if kind == 2 else d)
        U = np.eye(d)[:, mask]
        killing = (rng.uniform(0.15, 1.1, d) if kind == 1 else np.zeros(d))
        generator = U.T @ (h + np.diag(killing)) @ U
        delta = max(float(np.linalg.eigvalsh(generator)[0]), 0.)
        M = lambda t: U @ heat(generator, t) @ U.T
        # Use actual small heat steps before comparing to the full exponential.
        check.equal(np.linalg.matrix_power(M(b/128), 128), M(b))
    elif kind == 3:
        delta = math.inf
        M = lambda t: math.exp(-t*t)*S(t)
    else:
        delta = math.inf
        M = lambda t: S(t) if t < 1. else np.zeros_like(h)

    D, s = M(b), S(b)
    u, c = op(D), first @ D @ first
    for t in (0.25, 0.75, 1., b, 2., 4., 8.):
        check.below(0., M(t))
        check.below(M(t), S(t))
        check.below(first @ M(t) @ first, op(M(t)))
        if math.isfinite(delta):
            check.equal(op(M(t)), math.exp(-t*delta))
        elif kind == 3:
            check.equal(first @ M(t) @ first, math.exp(-t*t))
        else:
            check.equal(op(M(t)), float(t < 1.))
    check.below(M(b+2*g), S(g) @ D @ S(g))
    check.below(M(b+g+0.5), D @ S(g) @ M(0.5))

    # JRT5-6. The coefficient bound in probability coordinates divides rows
    # by the strictly positive principal column.
    keep = np.exp(-levels) > 0.40
    L = (basis[:, keep]*np.exp(-levels[keep])) @ basis[:, keep].T
    eps = (1. + op(L))*op(L - S(1))
    assert eps < 1.
    bound = np.max(np.linalg.norm(L, axis=1)/first)**2
    check.below(op(S(1) @ D @ S(1)), bound*c + eps*u)
    for m in (1, 2, 5):
        check.below(op(M(b+2*m)), bound*c/(1-eps) + eps**m)
    z = -math.expm1(-b*levels[1])
    check.below(u, 1-z/(1+z)*(1-math.sqrt(max(c, 0.))))

    # JRT16. R merges unequal copies; its trace is computed on every copy.
    w = rng.dirichlet(np.ones(3))
    R = np.kron(np.outer(np.sqrt(w), np.sqrt(w)), np.eye(d))
    DX = np.kron(np.eye(3), D)
    BX = np.kron(np.eye(3), S(g))
    check.equal(R @ R, R)
    check.equal(np.trace(R @ DX @ BX), np.trace(D @ S(g)))
    for k in range(3):
        v = np.kron(np.eye(3)[k], first)
        check.equal(v @ R @ DX @ v, w[k]*c)
    assert (np.trace(R @ DX @ BX) > 0.) == (c > 0.)

    # For this fixed width the reference is iid Bernoulli(q). On the remainder
    # the iid parameter depends on the left endpoint, so K can be nonnormal.
    q = float(rng.uniform(0.16, 0.26))
    p = rng.uniform(0.69, 0.84, d)
    target, other = tensor_law(q, 3)[0], tensor_law(p, 3)
    rest = s - D
    cells = target[:, None, None]*D + other.T[:, :, None]*rest
    check.equal(cells.sum(axis=0), s)
    check.below(target[:, None, None]*D, cells)
    pair = tensor_law(q, 2)[0][:, None, None]*D + tensor_law(p, 2).T[:, :, None]*rest
    mark = np.array([-q, 1-q])
    moment = first @ np.einsum("i,ijk->jk", np.kron(mark, mark), pair) @ first
    check.equal(moment, (first*(p-q)**2) @ rest @ first)
    check.below(moment, 1-c)
    check.below(0., moment)
    # Conditional variance for two overlapping lists of distinct times.
    second = c*q*(1-q) + (first*p*(1-p)) @ rest @ first
    left, right = np.arange(6), np.arange(2, 10)
    coeff = np.zeros(10)
    coeff[left] += 1/len(left)
    coeff[right] -= 1/len(right)
    gram = moment*np.ones((10, 10)) + second*np.eye(10)
    check.equal(coeff @ gram @ coeff, second*(coeff @ coeff))
    check.below(coeff @ gram @ coeff, 8./len(left))

    word = rng.random(len(target))
    s_half = S(g/2)
    for t in (-1.7, 0.45, 1.8):
        V = np.einsum("i,ijk->jk", np.exp(t*word), cells)
        check.below(np.exp(t*(word @ target))*D, V)
        K = math.exp(-a*(b+g))*s_half @ V @ s_half
        check.equal(radius(K), math.exp(-a*(b+g))*radius(V @ S(g)))
        check.below(math.exp(-a*(b+g) + t*(word @ target))*op(M(b+g)), radius(K))
        C = math.exp(max(0., t)-a*(b+g))
        for cutoff in (levels[1]/2, levels[-1]*0.75):
            columns = basis[:, levels <= cutoff]
            P = columns @ columns.T
            for m in (1, 3):
                full = np.linalg.matrix_power(K, m)
                small = np.linalg.matrix_power(P @ K @ P, m)
                tail = 2*m*C**m*math.exp(-g*cutoff/2)
                check.below(op(full-small), tail)
                check.below(radius(K)**m, op(small) + tail)

    # A fixed finite pass event witnesses strict failure below a+delta.
    # Cancel exp(t) on both sides of the test before taking norms.
    aq, ap = accept(q, q, 512)[0], accept(p, q, 512)
    passed = aq*D + ap[:, None]*rest
    check.equal(passed, D)
    failure = kind in (1, 2, 3) or (kind == 4 and b >= 1.)
    if failure:
        t = 20.
        budget = 0.5*delta if math.isfinite(delta) else 0.1
        cutoff = max(levels[-1]+1, 80/g)
        K = s_half @ (passed + math.exp(-t)*(s-passed)) @ s_half
        assert op(K) + 2*math.exp(-g*cutoff/2) < math.exp(t*(aq-1)-budget*(b+g))
    return int(failure)


def conditional_rank(seed, check):
    """Round a signed coefficient direction, then marginalize the outer arm."""
    rng = np.random.default_rng(500 + seed)
    W, A, B, outside, rank, points = 3, 29, 13, 5, 2, 8
    right = rng.standard_normal((W, B*outside, rank))
    right = np.linalg.qr(right)[0].transpose(0, 2, 1).reshape(W, rank, B, outside)
    left = rng.standard_normal((W, A, rank))
    left /= np.linalg.norm(left)
    amp = np.linalg.norm(left, axis=2)
    angles = np.arange(points)*(2*math.pi/points)
    net = np.column_stack((np.cos(angles), np.sin(angles)))
    code = np.argmax(left @ net.T, axis=-1)
    rounded = amp[:, :, None]*net[code]
    build = lambda a: np.einsum("wai,wibc->wabc", a, right)
    y, y2 = build(left), build(rounded)
    eta = 2*math.sin(math.pi/(2*points))
    check.below(np.linalg.norm(y2-y), eta*np.linalg.norm(y))
    x = y + 0.0008*rng.standard_normal(y.shape)
    x /= np.linalg.norm(x)
    root, approx = np.linalg.norm(x, axis=3), np.linalg.norm(y2, axis=3)
    check.below(np.linalg.norm(root-approx), np.linalg.norm(x-y2))
    check.below(np.linalg.norm(root-approx), np.linalg.norm(x-y) + eta*np.linalg.norm(y))
    rows = np.einsum("ri,wibc->wrbc", net, right)
    lookup = np.linalg.norm(rows, axis=3)[np.arange(W)[:, None], code]
    check.equal(approx, amp[:, :, None]*lookup)
    check.below(np.linalg.svd(approx, compute_uv=False)[:, points:], 0.)
    q = root**2
    reissued = q.sum(axis=2, keepdims=True)*lookup**2
    check.equal(reissued.sum(axis=2), q.sum(axis=2))
    check.below(abs(reissued-q).sum(), 2*abs(approx**2-q).sum())
    score = np.log(q*q.sum(axis=(1, 2), keepdims=True) /
                   (q.sum(axis=1, keepdims=True)*q.sum(axis=2, keepdims=True)))
    for level in (0.1, 0.7, 1., 2.):
        mass = q[score > level].sum()
        high = root*(score > level)
        check.below(np.linalg.svd(high, compute_uv=False)[:, 0],
                    math.exp(-level/2)*np.sqrt(q.sum(axis=(1, 2))))
        check.below(mass, math.sqrt(mass)*np.linalg.norm(root-approx) +
                    math.exp(-level/2)*math.sqrt(points)*np.linalg.norm(approx))


def closed_row(n, check):
    # Counting coordinates. The first variable is the given window.
    w, x, y = np.ogrid[:n, :n, :n]
    true = ((w+x+y) % n == 0).astype(float)/(n*n)
    flat = np.ones_like(true)/n**3
    for axis in range(3):
        check.equal(true.sum(axis=axis), flat.sum(axis=axis))
    singular = np.linalg.svd(np.sqrt(n*true), compute_uv=False)
    check.equal(singular, 1/math.sqrt(n))
    check.equal((np.sqrt(true)*np.sqrt(flat)).sum(), 1/math.sqrt(n))


if __name__ == "__main__":
    audit = Audit()
    strict = sum(transfer(seed, audit) for seed in range(80))
    for seed in range(40):
        conditional_rank(seed, audit)
    for n in range(2, 18):
        closed_row(n, audit)
    print("80 heat tables, 640 joint cells, %d strict finite witnesses" % strict)
    print("40 conditional rank tables, 16 closed rows")
    print("%d comparisons, maximum residual %.3g" % (audit.tests, audit.error))
