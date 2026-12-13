"""Ordinary finite circles, reverse log-moment error and last-noise trials."""
import itertools
import math

import numpy as np


def score(p):
    return np.linalg.svd(np.sqrt(p), compute_uv=False)


def kl(p, q):
    return float((p * np.log(p / q)).sum())


def hs(p, k):
    return float((score(p) ** (2 * k)).sum())


def swap(p):
    return p.transpose(0, 3, 2, 1)


def read(last):
    means = np.array(last).mean(axis=0)
    other = swap(means)
    affinity = float(np.sqrt(means * other).sum())
    vote = float((means * (2 * np.sqrt(means * other) / (means + other))).sum())
    assert abs(affinity - vote) < 1e-12
    return vote


def empirical():
    # One of two latent values. Each conditional density uses independent noises.
    a = [np.outer([.85, .15], [.92, .08]), np.outer([.11, .89], [.05, .95])]
    joint = sum(a) / 2
    samples = [np.einsum("ij,kl->ijkl", x, y) for x in a for y in a]
    goal, bound = hs(joint, 2), 16 * max(x.max() for x in samples)
    prev = 0.
    for n in range(1, 7):
        val = sum(read(t) for t in itertools.product(samples, repeat=n)) / 4**n
        assert prev < val < goal and goal - val <= 2 * math.sqrt((bound - 1) / n)
        prev = val
    return n, goal, prev


def test(w, h, t, trials):
    w /= w.sum()
    pi = w.sum(axis=1)
    sq = np.sqrt(np.outer(pi, pi))
    a = w / sq
    dim = w.shape[0]
    vals = np.linalg.eigvalsh(a)
    assert 0 < vals[0] and abs(vals[-1] - 1) < 1e-12

    def z(r):
        return (vals ** r).sum()

    def ker(r):
        return np.linalg.matrix_power(a, r) / sq

    def prob(r):
        return ker(r) * pi[None, :]

    def big(r):
        return ker(r) * ker(2*t-r) * sq**2 / z(2*t)

    pxy = big(t)
    p = prob(h)
    ref = np.einsum("ij,ik->ijk", p, p)
    k = ker(t-2*h)
    ratios = np.einsum("ac,bd,xy->xabycd", k, k, 1./ker(t)**2)
    joined_ref = np.einsum("xy,xab,ycd->xabycd", pxy, ref, ref)
    h6 = ratios * joined_ref
    full = h6.reshape((dim**3,)*2)
    arm_ref = np.einsum("xy,xa,yb->xayb", pxy, p, p)
    rr = k[None, :, None, :] / ker(t)[:, None, :, None]
    assert abs((arm_ref*rr**2).sum() - z(2*t-4*h)/z(2*t)) < 1e-11
    assert abs(h6.sum() - 1) < 1e-11
    assert np.max(np.abs(h6.sum(axis=(1, 2, 4, 5)) - pxy)) < 1e-12
    assert abs(kl(full, joined_ref.reshape(full.shape))
               - 2*kl(arm_ref*rr, arm_ref)) < 1e-11

    def compress(num):
        # Each report may see its centre and both arm ends.
        c = trials.uniform(.01, 1, size=(dim**3, num))
        c[:, 0] += 4*(np.arange(dim**3) // (dim**2))
        c /= c.sum(axis=1, keepdims=True)
        return c.reshape(dim, dim, dim, num)

    report = []
    for num in [2, 3]:
        c, d = compress(num), compress(num+1)
        joint = np.einsum("xabycd,xabe,ycdf->xeyf", h6, c, d, optimize=True)
        cd = joint.sum(axis=(0, 2))
        xc, yd = joint.sum(axis=(2, 3)), joint.sum(axis=(0, 1))
        indep = np.einsum("xe,yf,ef->xeyf", xc/xc.sum(axis=0),
                          yd/yd.sum(axis=0), cd)
        delta = kl(joint, indep)
        # Weighted loss, equation R8, using genuine conditional KL.
        d_cd = (joint*np.log(joint/indep)).sum(axis=(0, 2))/cd
        assert np.all(d_cd > -1e-13)
        assert abs((cd*d_cd).sum()-delta) < 1e-12
        prod = np.outer(cd.sum(axis=1), cd.sum(axis=0))
        for mu in [.01, .125, 1., 5., 233., 65536.]:
            zeta = mu*prod/(cd+mu*prod)
            win = (cd*zeta).sum()
            tilted = cd*zeta/win
            y = .5*np.log(mu*prod/cd)
            direct = math.log(mu) - 2*math.log(2*win) + (tilted*d_cd).sum()
            saving = 2*(tilted*np.log(np.cosh(y))).sum()
            assert math.log(z(2*t)) <= direct-saving+1e-11
            assert direct <= math.log(mu)-2*math.log(2*win)+delta/win+1e-11
        sb = score(cd)
        def comparisons(a, b):
            size = max(len(a), len(b))
            return tuple(np.pad(x, (0, size-len(x))) for x in [a, b])
        sh = score(joint.reshape(dim*num, dim*(num+1)))
        v, r = comparisons(sh, sb)
        assert v @ r >= math.exp(-delta/2) - 1e-11
        bas, b2 = comparisons(score(pxy), sb)
        err = math.sqrt(delta)+math.sqrt(2*math.log(z(2*t-4*h)/z(2*t)))
        dist = np.linalg.norm(bas-b2)
        assert .5 * np.linalg.norm(bas**2-b2**2, 1) <= dist+1e-11 <= err+2e-11
        report.append((delta, sb, sh))

    count = 0
    for order in (2, 3, 5, 11):
        R = order*2*t
        S = lambda r: math.log(z(r))
        diag = np.diag(ker(R)) / z(R)
        def marginal(v):
            return ker(v)*ker(R-v)*sq**2/z(R)
        def ent(v):
            return (marginal(v)*np.log(ker(v)/np.sqrt(np.outer(diag, diag)))).sum()

        u = (t-2*h)//2
        arc = np.einsum("xy,xa,yb->xayb", marginal(t), p, p)
        cast = kl(arc*rr, arc)
        assert abs(cast - (ent(t-2*h)-ent(t))) < 1e-10
        assert S(R) - 1e-11 <= ent(u) <= S(u)+1e-11
        base = z(R) / z(2*t)**order
        assert abs(base - hs(pxy, order)) < 1e-11
        loss = math.log(base / hs(full, order))
        assert loss >= -1e-10 and loss <= 2 * order * cast+1e-10
        assert 2*order*cast <= 4*order*h*(S(u)-S(R))/(t-2*h-u) + 1e-10
        for delta, sb, sh in report:
            q = (sb ** (2*order)).sum()
            alpha = math.exp(-delta/2)
            d = (sb ** (2*order-1)) / q**(1-1/(2*order))
            small = alpha*q**(1/(2*order)) - math.sqrt(
                max(0, (1-alpha**2)*(d@d-q**(1/order))))
            assert small <= base**(1/(2*order)) + 1e-11
            assert hs(full, order)-1e-10 <= (sh**(2*order)).sum() <= q+1e-10
            count += 1
    return count


def run():
    src = np.random.default_rng(73101)
    count = 0
    for dim in [2, 3, 4]:
        for _ in range(12):
            w = src.uniform(0., .2, size=(dim, dim+1))
            w = w @ w.T + np.diag(src.uniform(.1, 4., size=dim))
            for h, t in [(1, 5), (2, 9), (3, 13)]:
                count += test(w.copy(), h, t, src)
    n, cap, last = empirical()
    assert count == 864
    print(f"band checks={count} empirical n=1..{n} final={last:.9f} target={cap:.9f}")


if __name__ == "__main__":
    run()
