"""Finite deterministic checks. No data input, network or file output."""
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

from collections import Counter
from math import exp, log
import numpy as np
from scipy.linalg import expm
from scipy.special import rel_entr, roots_chebyu

counts = Counter()


def le(x, y, name, tol=3e-10):
    a, b = np.broadcast_arrays(x, y)
    assert np.isfinite(a).all() and np.isfinite(b).all(), (name, a, b)
    assert (a <= b+tol*(1+np.abs(a)+np.abs(b))).all(), (name, a, b)
    counts[name] += a.size


def eq(x, y, name):
    le(abs(np.asarray(x)-np.asarray(y)), 0., name)


def bump(x):
    return np.exp(-1/np.where(x > 0, x, 1.))* (x > 0)


def channel(h):
    a, b = bump(h-.55), bump(.62-h)
    z = np.hypot(a, b)
    v = (a/z)**2
    assert (np.sum(v > 0, axis=1) <= 1).all()
    # The complementary branch is evaluated without subtracting near one.
    w = np.column_stack([np.prod((b/z)**2, axis=1), v])
    eq(w.sum(axis=1), 1, "FO16")
    return w


def endpoint_checks():
    worst = 0.
    for k in range(1, 49):
        r = 2.**(-k)
        lost = -(1-r)*np.log1p(-r)
        rare = -r*log(r)
        le(lost, r, "WT22 endpoint")
        worst = max(worst, rare/lost)
        for v in [.0, .1, .41, .5, .85, .999, 1.]:
            for u in [.0, .02, .05, .4, .8, 1.]:
                p, h = np.array([r, 1-r]), np.array([v, u])**8
                if not h.max():
                    continue
                ent = p @ rel_entr(h, p@h)
                variance = r*(1-r)*(v**4-u**4)**2
                le(ent, 1024*variance+256*(u-v)**8, "FO17")
                for t in (.125, .75, .99):
                    s = 1-t*h
                    le(p@rel_entr(s, p@s), 4*t*t/(1-t)*(p@rel_entr(h, p@h)),
                       "WT22 flag")
    assert worst > 32.
    # Every subinterval has length at most 0.29 inside a condition fiber.
    for m in (2, 3, 7, 13):
        t = np.linspace(.2, 1, 301)
        h = np.column_stack([t, np.tile(((1-t)/(m-1))[:, None], (1, m-1))])
        w = channel(h)
        eq(w[t >= .68, 1], 1., "FO15 locked")
        wp = .999*w+.001/(m+1)
        for j in range(m+1):
            a, b = wp[2:-1, j], wp[1:-2, j]
            logratio = np.log(a/b)
            skew = (a-b)*logratio
            le(skew, (np.sqrt(a)-np.sqrt(b))**2
               *(1+np.exp(abs(logratio)/2))**2, "FO19 ratio")
    return worst


class Ring:
    def __init__(self, n, strength):
        self.n = n
        self.sites = [1 << i for i in range(n)]
        self.x = np.arange(1 << n)
        spin = 2*((self.x[:, None] >> np.arange(n)) & 1)-1
        z = np.exp(strength*(spin*np.roll(spin, 1, axis=1)).sum(axis=1)
                   +.073*spin.sum(axis=1))
        self.p = z/z.sum()
        self.row = {}

    def mean(self, d, h):
        if d not in self.row:
            x = self.x & ~d
            self.row[d] = x, np.bincount(x, self.p)[x]
        x, p = self.row[d]
        return np.column_stack([np.bincount(x, self.p*f)[x]/p for f in h.T])

    def total(self, h):
        return float(np.sum(self.p @ h))

    def norm2(self, h):
        return self.total(h*h)

    def var(self, d, h):
        return self.norm2(h-self.mean(d, h))

    def osc(self, d, h):
        ids = np.arange(1 << self.n)
        diff = [j for j in range(1 << self.n) if j & ~d == 0]
        return max(np.linalg.norm(h-h[ids ^ j], axis=1).max() for j in diff)

    def heat(self, d, h, t=1.):
        return exp(-t)*h+(-np.expm1(-t))*self.mean(d, h)

    def kl(self, h, g):
        return self.total(rel_entr(h, g))

    def adj(self, m):
        return ((m << 1) & ((1 << self.n)-1)) | (m >> 1) | (
            (m >> (self.n-1)) & 1) | ((m & 1) << (self.n-1))

    def cost(self, d, h):
        return self.kl(h, self.mean(d, h))


def growth(law, horizon):
    # A site and a wider pair may both be eligible at the same time.
    bits = law.sites
    n = len(bits)
    clock = [(d, 1.) for d in bits] + [
        (bits[i] | bits[(i+1) % n], .5) for i in range(n)]
    seed = bits[0]
    cap = seed | law.adj(seed)
    x = law.x
    f = np.eye(2)[x & 1]
    fp = np.eye(2)[(x >> (n//2)) & 1]
    loss = law.norm2(f-fp)

    def live(m, d):
        return bool((m | law.adj(m)) & d and d & ~m)

    states = [seed]
    for m in states:
        for d, _ in clock:
            if live(m, d) and (m | d) not in states:
                states.append(m | d)
    size = len(states)
    q = np.zeros((size, size))
    for i, m in enumerate(states):
        for d, a in clock:
            if live(m, d):
                q[i, states.index(m | d)] += a
        q[i, i] = -q[i].sum()
    accept = np.array([m & ~cap == 0 for m in states])
    final = expm(horizon*q)[0]
    gamma = final @ accept
    assert gamma >= .5
    # Joint occupation and terminal state, by block exponentiation.
    joint = np.zeros_like(q)
    for i in range(size):
        mat = np.kron(np.eye(2), horizon*q)
        mat[i, i+size] = horizon
        joint[i] = expm(mat)[0, size:]
    eq(joint.sum(axis=0), horizon*final, "occupation")
    raw = joint.sum(axis=1)
    cond = joint @ accept/gamma
    eq(cond.sum(), horizon, "conditional occupation")
    assert cond.min() >= -1e-14
    cond = np.maximum(cond, 0.)
    pred = [law.mean(m, f) for m in states]
    potential = np.array([min(loss, law.var(m, f)) for m in states])
    v = sum(g*w for g, w in zip(pred, cond))/horizon
    le(law.total(abs(v-f)), 2*loss, "FO6")
    le(law.norm2(v-fp), loss, "FO6")
    energy, charge = 0., 0.
    for d, a in clock:
        inc = np.array([potential[states.index(m | d)]-potential[i]
                        if live(m, d) else 0. for i, m in enumerate(states)])
        on = np.array([live(m, d) for m in states], dtype=float)
        le(a*cond @ on, 1/gamma, "residence")
        for i, m in enumerate(states):
            if accept[i]:
                le(law.var(d, pred[i]), inc[i], "FO7")
        charge += a*raw @ inc
        energy += a*a*law.var(d, v)
        le(law.var(d, v), ((cond @ on)*(raw @ inc))/gamma/horizon**2, "FO8")
        le(law.osc(d, v), np.sqrt(2.)*(cond@on)/horizon, "FO9")
    eq(charge, final @ potential-potential[0], "flux")
    le(energy, loss/(gamma*horizon)**2, "FO8 sum")

    h = v.copy()
    for parity in (0, 1):
        before = h.copy()
        for d in bits[parity::2]:
            h = law.heat(d, h)
        for d, _ in clock:
            dplus = d | law.adj(d)
            le(law.var(d, h), law.var(dplus, before), "FO12 var")
            le(law.osc(d, h), law.osc(dplus, before), "FO12 osc")
    le(sum(law.var(d, h) for d in bits),
       128*sum(law.var(d, v) for d in bits), "FO13 discrete")
    return gamma


def ordered_path(law):
    x = law.x
    h = ((x[:, None] >> np.arange(law.n)) & 1).mean(axis=1)
    w = channel(np.column_stack([h, 1-h]))
    f = w[:, 1:2]/(law.p@w[:, 1])
    support = (f > 0).astype(float)
    seq = law.sites[::2] + [3, 24] + law.sites[1::2][::-1]
    # Compute survival by conditional projections, inserting support at every step.
    g = support.copy()
    budget = 0.
    for d in seq[::-1]:
        charge = law.cost(d, f)
        out = law.mean(d, g)
        le(law.kl(f, out), law.kl(f, g)+charge, "FO22")
        g = out*support
        budget += charge
        lp = law.total(-f*np.log(np.where(g > 0, g, 1.)))
        le(lp, budget, "FO23")
    for z in (1.e-3, 1.e-5, 1.e-8):
        wp = (1-z)*w+z/w.shape[1]
        for d in law.sites:
            b = law.mean(d, wp)
            charge = law.cost(d, wp)
            back = law.kl(b, wp)
            eq(charge+back, law.total((wp-b)*np.log(wp)), "FO20")
            le(charge, (1-z)*law.cost(d, w), "FO18")
            for t in (.1, .8, 2.):
                m = .25+wp[:, 1:2]
                g = law.heat(d, m, t)
                le(law.kl(f, g), law.kl(f, m)+t*law.var(d, np.sqrt(f)),
                   "FO22 discrete heat")


def sphere_row():
    # On S^3, one Wilson row has density exp(b*x) after rotating the staple.
    x, a = roots_chebyu(180)
    for b in (0., .2, .6, 1.7, 6., 12., 47.):
        p = a*np.exp(b*(x-1.))
        p /= p.sum()
        metric = 1-x*x
        drift = 3*x-b*metric
        for t in (-.9, -.24, .17, .71, 1.):
            u = 1+t*x
            f = u*u
            energy = p @ (metric*t*t)
            eq(energy, p @ (u*drift*t), "S3 Fisher")
            for r in (-.7, -.3, 0., .21, .89):
                g = (1+r*x)**2
                gp = 2*r*(1+r*x)
                lg = -metric*2*r*r+drift*gp
                eq(p@lg, 0., "S3 stationarity")
                derivative = p@(f*lg/g)
                eq(derivative, energy-p@(metric*(t-u*gp/g)**2), "FO22 sphere")
                le(derivative, energy, "FO22 sphere inequality")


def verify():
    worst = endpoint_checks()
    gamma = 1.
    for b in (-.23, .03, .57, 1.12):
        law = Ring(8, b)
        ordered_path(law)
        for t in (.06, .16, .24):
            gamma = min(gamma, growth(law, t))
    sphere_row()
    print("FO", dict(sorted(counts.items())))
    print(f"smallest acceptance {gamma:.9f}, endpoint ratio {worst:.8f}")
    print("PASS", sum(counts.values()), "deterministic comparisons")


if __name__ == "__main__":
    verify()
