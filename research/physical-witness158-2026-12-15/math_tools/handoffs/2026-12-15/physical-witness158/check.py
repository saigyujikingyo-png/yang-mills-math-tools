"""Finite checks of WT. Markov growth is integrated by block exponentials, not sampled."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from collections import Counter
from functools import lru_cache
from math import log, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.special import rel_entr

stats = Counter()


def le(a, b, name, tol=2e-9):
    x, y = np.broadcast_arrays(a, b)
    assert np.isfinite(x).all() and np.isfinite(y).all(), name
    assert np.all(x <= y+tol*(1+abs(x)+abs(y))), (name, a, b)
    stats[name] += x.size


def eq(a, b, name):
    le(abs(np.asarray(a)-np.asarray(b)), 0., name)


def perspective():
    # Use 1/10 and 10 throughout, hence a root-mixture constant of 10.
    t = np.r_[0., np.exp(np.arange(-350, 301, dtype=float)/3), 1.]
    g2 = (t-1)**2*(1+np.log(np.maximum(1., t)))
    phi = rel_entr(t*t, 1.)-t*t+1
    le(.1*g2, phi, "WT6 lower")
    le(phi, 10*g2, "WT6 upper")
    for i in range(1, 25):
        mask = np.zeros_like(t)
        mask[i::i+1] = i/(i+1)
        u = mask*t*t
        le(rel_entr(u, 1.)-u+1, 8*phi+2*(t*t-u), "WT4 pointwise")
    for k in (2, 6, 12, 24, 40):
        p = 2.**(-k)
        exact = 4*p*log(4)-(1+3*p)*np.log1p(3*p)
        le(exact, 3*p, "rare event")
        le(.5*p*log(1/p), (1-p)**2*p*np.log1p(1/p), "rare dual")


def boundary(mask, n):
    return sum(1 << j for j in range(n) if not (mask >> j) & 1
               and any((mask >> ((j+e) % n)) & 1 for e in (-1, 1)))


@lru_cache(None)
def occupation(n, start, cap, horizon):
    states = [start]
    for m in states:
        for i in range(n):
            if (boundary(m, n) >> i) & 1 and m | (1 << i) not in states:
                states.append(m | (1 << i))
    l = len(states)
    q = np.zeros((l, l))
    for a, m in enumerate(states):
        for i in range(n):
            if (boundary(m, n) >> i) & 1:
                q[a, states.index(m | (1 << i))] = 1
        q[a, a] = -q[a].sum()
    accept = np.array([not (m | boundary(m, n)) & ~cap for m in states])
    end = expm(horizon*q)[0]
    gamma = end @ accept
    assert gamma > .5
    rates = np.zeros((l, l))
    for j in range(l):
        mat = np.zeros((2*l, 2*l))
        mat[:l, :l] = mat[l:, l:] = q
        mat[j, j+l] = 1
        rates[j] = expm(horizon*mat)[0, l:]
    eq(rates.sum(axis=0), horizon*end, "occupation law")
    stay = (rates @ accept)/gamma
    eq(stay.sum(), horizon, "conditional occupation")
    assert stay.min() > -1e-12
    stay = np.maximum(0., stay)
    return tuple(states), stay, gamma, end, rates.sum(axis=1)


class Law:
    def __init__(self, n, b, far):
        idx = np.arange(2**n)
        self.u = idx
        self.n = n
        self.bit = [1 << i for i in range(n)]
        self.rows = {}
        spin = 2*((idx[:, None] >> np.arange(n)) & 1)-1
        self.spin = spin
        p = np.exp(b*(spin*np.roll(spin, 1, axis=1)).sum(axis=1)
                   +.073*spin.sum(axis=1)+far*spin[:, 0]*spin[:, 3])
        self.q = p/p.sum()

    def weight(self, f):
        return np.sum(self.q[:, None]*f)

    def mean(self, mask, f):
        if mask not in self.rows:
            j = self.u & ~mask
            self.rows[mask] = (j, np.bincount(j, self.q)[j])
        j, p = self.rows[mask]
        return np.stack([np.bincount(j, x*self.q)[j]/p for x in f.T], axis=1)

    def cost(self, mask, f):
        b = self.mean(mask, f)
        u = np.divide(f-b, b, out=np.zeros_like(f), where=b > 0)
        term = rel_entr(f, b)-(f-b)
        k = abs(u) < .0001
        w = u[k]
        term[k] = b[k]*w*w*(.5-w/6+w*w/12-w**3/20)
        d = self.weight(term)
        assert d >= -1.e-11
        return max(d, 0.)

    def channel(self, f, theta):
        s = f.sum(axis=1, keepdims=True)
        w = np.column_stack([f*theta, 1-theta*s])
        eq(w.sum(axis=1), 1, "stochastic row")
        for b in self.bit:
            le(self.cost(b, w[:, -1:]), 4*theta**2/(1-theta)*self.cost(b, f), "WT22 flag")
        mi = self.weight(rel_entr(w, (self.q @ w)[None, :]))
        mass = self.q @ f
        if mass.sum() > .8:
            d = sum(mass[j] * self.weight(rel_entr(f[:, j:j+1]/mass[j], 1.))
                    for j in range(f.shape[1]) if mass[j] > 0)
            le(mi, theta*d+log(2), "channel total")

    def step(self, f, r, start, cap, h):
        states, s, gamma, end, us = occupation(self.n, start, cap, h)
        reach = lambda m: boundary(m, self.n)
        masks = [m for m, w in zip(states, s) if w > 1.e-14]
        charge = {m: self.cost(m, f) for m in range(1 << self.n)}
        def da(m):
            return charge[m & cap]
        flux = sum(a*(da(m | j)-da(m)) for m, a in zip(states, us)
                   for j in self.bit if j & reach(m))
        eq(flux, sum(a*da(m) for m, a in zip(states, end))-da(start), "WT10 unconditioned")
        q = [self.mean(m, f) for m in states]
        out = sum(a*np.sqrt(g) for a, g in zip(s, q))**2/h**2
        le(self.q @ out, self.q @ f, "WT21 per name")
        le(self.weight(rel_entr(r, out)), self.weight(rel_entr(r, f))
           +sum(a*self.cost(m, r) for m, a in zip(states, s))/h, "WT13")
        sq = 0
        for j in self.bit:
            c = np.array([self.cost(j, g) for g in q])
            for m, v in zip(states, c):
                if not (m | reach(m)) & j:
                    le(v, charge[j], "remote")
                le(v, charge[m | j]-charge[m], "WT9")
            aj = sqrt(self.cost(j, out))
            le(aj, 10*s @ np.sqrt(c)/h, "WT5")
            on = np.array([bool(j & reach(m)) for m in states])
            sec = np.array([charge[m | j]-charge[m] for m in states])
            le(s @ on, 1/gamma, "boundary time")
            z2 = max(0., 100*(s @ on)*(s @ (on*sec))/h**2)
            sq += z2
            le(aj, (0 if start & j else 10*sqrt(charge[j]))+sqrt(z2), "WT8")
        le(sq, 100*charge[cap]/(gamma*h)**2, "WT10 sum")
        for target in (1, 3, 7, 9, 17):
            bound = max(charge[(m | target) if (m | reach(m)) & target else target] for m in masks)
            le(self.cost(target, out), 100*bound, "WT11")
        le(self.cost(9, out), self.cost(1, out)+self.cost(8, out), "WT12")
        return out

def verify():
    perspective()
    for n in (6, 7):
        cap = 2**n-1
        for b in (-.27, .03, .84, 1.64):
            law = Law(n, b, 0)
            u = law.u
            i = u & 1
            match = i == (u >> 3) & 1
            r = np.eye(2)[i]*match[:, None]
            for j in range(1, 1 << n):
                if j & 9 != 9:
                    le(law.cost(j, r), 2*(1-law.weight(r)), "exterior label")
            f = r.copy()
            for t, st in enumerate(law.bit):
                f = law.step(f, r, st, cap if t else cap-8, (0.2, 1., 2.)[t % 3])
                le(f.sum(axis=1), 1., "WT21 subprobability")
            for theta in (.15, .5, .9, .999):
                law.channel(f, theta)
            mass = law.weight(r)
            kl = law.weight(rel_entr(r/mass, f/mass))
            le(mass*np.exp(-kl), law.q @ f[u, i], "WT21 read")
            for k in range(1, 20):
                a = (u[:, None]+np.array([4, 7, 10, 17]))*k
                amp = np.where(a % 7 == 0, 0, np.exp(.75*((a*a) % 23-11)))
                z = [amp, np.roll(amp, 9, axis=0), np.roll(amp, 13, axis=0)]
                p = np.array([.11, .37, .52])
                g = sum(x*y for x, y in zip(p, z))
                for j in law.bit:
                    le(sqrt(law.cost(j, g*g)), 10*sum(
                        x*sqrt(law.cost(j, y*y)) for x, y in zip(p, z)), "WT5 spread")
    # Spin 0 and 3 have no common factor in the unperturbed trial law.
    law = Law(6, 0., 1.7)
    f = (law.spin[:, :1]+1)/2
    eq(law.cost(8, f), 0, "remote initial")
    assert law.cost(8, law.mean(1, f)) > .04
    print("WT 3-25", dict(sorted(stats.items())))
    print("remote chord counterexample", format(law.cost(8, law.mean(1, f)), ".10f"))
    print("PASS", sum(stats.values()), "finite scalar comparisons")


if __name__ == "__main__":
    verify()
