"""Finite Wilson actions and ordered-cell counterchecks. No sampling chains."""
from math import pi
import numpy as np


def qmul(x, y):
    w, a = x[..., :1], x[..., 1:]
    v, b = y[..., :1], y[..., 1:]
    return np.concatenate([w*v-np.sum(a*b, axis=-1, keepdims=True),
                           w*b+v*a+np.cross(a, b)], axis=-1)


def rot(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(n), np.sinc(n/pi)*v], axis=-1)


def batch(labels, data, n):
    return np.bincount(labels.ravel(), data.ravel(), minlength=n)


class Lattice:
    """Flat arrays use one copy of each positively oriented face."""

    def __init__(self, n=8):
        self.n = n
        self.V = n**4
        self.M = self.V//256
        self.E = self.V*4
        self.beta = 17.
        self.r = self.beta**.5
        low = n//4
        coords = np.indices([n]*4).reshape(4, -1).T
        cells = np.indices([low]*4).reshape(4, -1).T
        self.coords = coords
        self.cell = np.repeat(np.ravel_multi_index((coords//4).T, [low]*4), 4)
        self.fwdcell = np.stack([
            np.ravel_multi_index(((cells+u)%low).T, [low]*4)
            for u in np.eye(4, dtype=int)], axis=-1)
        fwd = [np.ravel_multi_index(((coords+u)%n).T, [n]*4)
               for u in np.eye(4, dtype=int)]
        pos, dims = [], []
        x = np.arange(self.V)
        for i in range(4):
            for j in range(i+1, 4):
                pos.append(np.stack([4*x+i, 4*fwd[i]+j, 4*fwd[j]+i, 4*x+j], axis=-1))
                dims.extend([[i, j, i, j]]*self.V)
        self.edge = np.vstack(pos)
        self.ax = np.asarray(dims)
        self.fc = self.cell[self.edge]
        self.anchor = self.fc[:, 0]
        self.sgn = np.ones((4, 4))
        self.sgn[2:, 1:] = -1
        assert np.all(np.bincount(self.edge.ravel()) == 6)
        for j in (1, 2):
            k = 1 if j == 2 else 0
            assert np.all((self.fc[:, j] == self.anchor) |
                          (self.fc[:, j] == self.fwdcell[self.anchor, self.ax[:, k]]))

    def faces(self, fields):
        oriented = fields*self.sgn
        return qmul(qmul(oriented[:, 0], oriented[:, 1]),
                    qmul(oriented[:, 2], oriented[:, 3]))

    def value(self, U):
        return self.beta*(1-self.faces(U[self.edge])[:, 0])

    def partial(self, U):
        # Insert the generator before forward and after backward occurrences.
        v = U[self.edge]*self.sgn
        pair = [qmul(v[:, i], v[:, (i+1)%4]) for i in range(4)]
        cyc = [qmul(pair[i], pair[(i+2)%4])[:, 1:] for i in range(4)]
        return self.r*np.stack([cyc[0], cyc[1], -cyc[3], -cyc[0]], axis=1)

    def force(self, U):
        p = self.partial(U)
        return np.stack([batch(self.edge, p[..., i], self.E) for i in range(3)], axis=-1)

    def staged(self, left, right, order):
        # Vectorize the sequence of all cells by keeping only the four ranks on a face.
        ranks = order[self.fc]
        first, last = left[self.edge], right[self.edge]
        deltas = np.empty_like(ranks, dtype=float)
        for j in range(4):
            earlier = ranks < ranks[:, j:j+1]
            now = ranks == ranks[:, j:j+1]
            before = np.where(earlier[..., None], last, first)
            after = np.where((earlier | now)[..., None], last, first)
            change = self.beta*(self.faces(before)[:, 0]-self.faces(after)[:, 0])
            # Assign the cell's whole update to its first occurrence on the face.
            deltas[:, j] = change * (~np.any(now[:, :j], axis=1))
        return deltas

    def divergence(self, J):
        return J.sum(axis=1)-batch(self.fwdcell, J, self.M)


def stationary(lattice, near):
    g = lattice
    U = np.zeros((g.E, 4))
    U[:, 0] = 1
    n = g.coords[:, 0] % 4
    U[1::4, 0] = np.array([1., 0., -1., 0.])[n]
    U[1::4, 1] = np.array([0., 1., 0., -1.])[n]
    near("JC73 stationary full force", g.force(U), 0.)
    e = 4*np.ravel_multi_index((4, 0, 0, 0), (8,)*4)+1
    partial = g.partial(U)[..., 0]*(g.edge == e)
    naive = batch(g.anchor, partial.sum(axis=1), g.M)
    near("JC73 anchor price", naive@naive, 2*g.beta)
    h = 1e-4
    endpoint = U.copy()
    endpoint[e] = qmul(rot(np.array([h, 0., 0.])), U[e])
    increments = g.staged(U, endpoint, np.arange(g.M))
    staged = batch(g.fc, increments, g.M)
    near("JC73 single changed cell", staged[g.cell[e]], 4*g.beta*(1-np.cos(h)))
    near("JC73 other cells", np.delete(staged, g.cell[e]), 0.)
    anchor = batch(g.anchor, g.value(endpoint)-g.value(U), g.M)
    assert np.linalg.norm(anchor) > 4000*np.linalg.norm(staged)
    print("JC73  stationary 8^4 SU(2) field, squared anchor derivative 34, full force zero")


def check(near):
    g = Lattice()
    rng = np.random.default_rng(174065)
    U = rot(rng.normal(size=(g.E, 3))*.22)
    f = g.force(U)
    shifted = U[g.edge]
    trace = 0.
    # Full diagonal trace, re-evaluated on two rotations of every occurrence.
    h0 = .71
    for axis in range(3):
        for root in range(4):
            q = np.eye(3)[axis]
            signs = []
            for sign in (-1, 1):
                offset = shifted.copy()
                offset[:, root] = qmul(rot(sign*h0*q), shifted[:, root])
                signs.append(g.faces(offset)[:, 0])
            trace += np.sum((2*g.faces(shifted)[:, 0]-sum(signs))/(2*(1-np.cos(h0))))
            fd = g.r*(signs[0]-signs[1])/(2*np.sin(h0))
            near("JC69 edge rotations", batch(g.edge[:, root], fd, g.E),
                 batch(g.edge[:, root], g.partial(U)[:, root, axis], g.E))
    near("JC21 trace", trace, 72*g.V-12*g.value(U).sum()/g.beta)
    hy = np.sum(f*f)-trace
    z = hy/32/g.M**.5

    # A nonconstant speed path.  All amplitudes are deterministic after the seed.
    W = rng.normal(size=(g.E, 3))
    W /= np.linalg.norm(W)
    m = 529
    phase = lambda t: t+.13*np.sin(2*pi*t)/(2*pi)
    speed = lambda t: 1+.13*np.cos(2*pi*t)
    path = lambda t: qmul(rot((m**.5/g.r)*phase(t)*W), U)
    points, weights = np.polynomial.legendre.leggauss(7)
    times = np.array([0., .08, .25, .51, .77, 1.])
    orders = (np.arange(g.M), np.arange(g.M)[::-1], rng.permutation(g.M))
    total, currents, largest = np.zeros(3), np.zeros(3), 0.
    worst, ordergap = 0., 0.
    for lo, hi in zip(times[:-1], times[1:]):
        left, right = path(lo), path(hi)
        work = sum(w*speed(t)*np.sum(g.partial(path(t))*W[g.edge], axis=-1)
                   for t, w in zip((hi+lo+(hi-lo)*points)/2, weights))
        work *= m**.5*(hi-lo)/2
        diff = g.value(right)-g.value(left)
        near("JC70 face work", work.sum(axis=1), diff)
        bycell = batch(g.fc, work, g.M)
        length = phase(hi)-phase(lo)
        largest = max(largest, length)
        bound = m*length**2*np.sum(W[g.edge]**2, axis=(1, 2))
        zr = (np.sum(g.force(right)**2)-72*g.V+12*g.value(right).sum()/g.beta)/32/g.M**.5
        for oi, order in enumerate(orders):
            inc = g.staged(left, right, order)
            near("JC66 ordered face", inc.sum(axis=1), diff)
            byupdate = batch(g.fc, inc, g.M)
            near("JC66 filtered zero", np.sum(byupdate)/g.M**.5-(zr-z),
                 (diff.sum()/g.M**.5)-(zr-z))
            err = inc-work
            flux = np.zeros((g.M, 4))
            for j in (1, 2):
                touched = g.fc[:, j] != g.anchor
                direction = g.ax[:, 1 if j == 2 else 0]
                np.add.at(flux, (g.anchor[touched], direction[touched]), -err[touched, j])
                worst = max(worst, np.max(abs(err[touched, j])/bound[touched]))
            near("JC71 adjacent flow", g.divergence(flux), byupdate-bycell)
            total[oi] += np.sum(diff)
            currents[oi] += np.sum(flux**2)/m/(hi-lo)
            if oi == 0:
                baseline = byupdate
            else:
                ordergap = max(ordergap, np.linalg.norm(byupdate-baseline))
        z = zr
    near("JC66 telescoping total", total, np.sum(g.value(path(1.))-g.value(U)))
    assert worst < 2 and ordergap > 1e-3
    assert np.min(currents) > 0 and max(currents) < 100*m*largest**2
    print("JC65–72  8^4 SU(2), 24,576 faces, 3 orders, 5 unequal intervals, "
          "max corner ratio %.4g, order gap %.4g" % (worst, ordergap))
    stationary(g, near)
