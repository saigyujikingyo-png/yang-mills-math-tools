"""Offline deterministic checks of finite CF identities. Python 3 and NumPy only."""
import os
for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, exp, expm1
import numpy as np

nchecks = Counter()


def le(a, b, name):
    x, y = np.broadcast_arrays(a, b)
    assert np.isfinite(x).all() and np.isfinite(y).all(), name
    assert (x <= y + 3e-11 * (1 + abs(x) + abs(y))).all(), (
        name, np.max(x - y))
    nchecks[name] += x.size


def eq(a, b, name):
    le(abs(np.asarray(a) - b), 0., name)


def flux():
    # E[Y^k] from the geometric recursion, then test CF7 independently.
    for p in (Fraction(1, 128), Fraction(1, 7), Fraction(1, 4), Fraction(2, 3)):
        moments = [Fraction(1)]
        for k in range(1, 17):
            m = p / (1-p) * sum(comb(k, j)*moments[j] / (k-j+1)
                                for j in range(k))
            left = k*moments[k-1] if k > 1 else p
            right = p*sum(comb(k, j)*moments[j] for j in range(k))
            assert left == right
            nchecks["CF7 exact"] += 1
            moments.append(m)

    # A family of intersecting supports with two length scales.
    centers = np.array([3, 10, 16, 0, 4, 8, 12, 16])
    sizes = np.array([4]*3+[2]*5)
    x = np.arange(19)
    phi = np.clip(2-abs(x[None, :]-centers[:, None])/sizes[:, None], 0, 1)
    overlap = ((phi @ phi.T) > 0)
    earlier = np.tril(overlap, -1)
    states = np.array(list(product((0, 1), repeat=len(sizes))))
    v = 2.**(-1 - states @ earlier.T)
    le((states*v) @ phi, 1, "CF8")
    # CF9 for an increasing continuous test 1-exp(-a.(t+height)).
    # Integrate exactly using the compound geometric Laplace transform.
    for c in (.07, .9, 1.6, 4.):
        p = c*np.arange(1, len(sizes)+1)/40.
        for k in range(1, 12):
            a = (2.1+np.sin(k*x))/(10*k)
            b = sizes*(phi @ a)
            laplace = (1-p)/(1-p*(-np.expm1(-b)/b))
            eq((p/sizes)*(-np.expm1(-b))*laplace,
               (phi @ a)*(laplace-(1-p)), "CF7 Laplace")
            factors = np.where(earlier, .5*(laplace+1-p), laplace)
            ev = .5*factors.prod(axis=1)
            coeff = np.sum(p/sizes*(-np.expm1(-b))*ev)
            for end in (.14, 2.5, 50):
                time = -expm1(-a.sum()*end)/a.sum()
                le(coeff*time, time*a.sum()*laplace.prod(), "CF9")
                le(time*a.sum()*laplace.prod(), 1., "CF9")

    # Genuine one-site discontinuous set potential. Below one unit of
    # height, P(Y<x)=(1-p)*exp(p*x). Integrate the jump contribution.
    for p in (.03125, .21, .49, .75):
        for t in np.arange(1, 33)/32:
            jump = .5*p*(1-p)*expm1(p*t)/p
            le(jump, (1-p)*exp(p*t), "CF9 step")
    # Geometry behind CF13/14 for rising kernels, including non-flat skirts.
    for r, z, seed in product((1, 2, 4), range(5, 12), (2, 7, 11)):
        height = (np.arange(len(sizes)) % 3*seed/9) @ (sizes[:, None]*phi)
        D = abs(x-z) <= 2*r
        E = abs(x-z) <= 2*r+1
        width = height[E].max()-height[E].min()
        s = r
        while s < 10*r+width:
            s *= 2
        left, right = (x-height)[E].min(), (x-height)[D].max()
        for t in np.linspace(left, right, 7):
            le(x[D], t+height[D]+s, "CF13 cover")
        le(right-left, 5*r+width, "CF14 dwell")


class Chain:
    def __init__(self, n, coupling):
        self.n = n
        self.a = np.arange(1 << n)
        bits = self.a[:, None] >> np.arange(n) & 1
        spin = 2*bits-1
        logp = coupling*(spin[:, 1:]*spin[:, :-1]).sum(axis=1)
        logp = logp + .07*spin.sum(axis=1)
        self.p = np.exp(logp-logp.max())
        self.p /= self.p.sum()
        self.H = ((bits[:, 0]+bits[:, -3]+bits[:, 5]) >= 2).astype(float)
        self.row, self.profile = {}, {}

    def P(self, D, f):
        if D not in self.row:
            a = self.a & ~D
            self.row[D] = a, np.bincount(a, self.p)[a]
        a, denom = self.row[D]
        return np.bincount(a, self.p*f)[a]/denom

    def h(self, D):
        if D not in self.profile:
            self.profile[D] = self.P(D, self.H)
        return self.profile[D]

    def sq(self, f):
        return self.p @ (f*f)


def submasks(mask):
    a = mask
    while a:
        yield a
        a = (a-1) & mask
    yield 0


def prefix(k):
    return (1 << k)-1


def projection_tests(law):
    H, P, avg, sq = law.H, law.P, law.h, law.sq
    p, labels = law.p, law.a
    b = 8
    e = sq(H-avg(prefix(b)))
    # Nonconstant weight depends only on the outside of the enlarged set.
    for endpoint in (5, 7, 9):
        G = prefix(endpoint)
        w = .03+.91*((labels >> endpoint) & 1)
        for i, j in product(range(1, endpoint), repeat=2):
            B = (prefix(i) | 1 << ((i+2) % endpoint))
            D = (1 << j) | (1 << (j-1))
            plus = B | D
            cost = p @ (w*(avg(B)-P(D, avg(B)))**2)
            change = p @ (w*((H-avg(plus))**2-(H-avg(B))**2))
            eq(change, p @ (w*(avg(B)-avg(plus))**2), "CF13")
            le(cost, change, "CF13")
            le(change, p @ (w*(H-avg(G))**2), "CF13")

    # Use 2-way refinement for the finite algebra, including both random
    # non-prefix sets and deterministic prefixes in the same strip.
    ref = sum(avg(prefix(s)) for s in range(b))/b
    levels, strips = [], []
    for N in (1, 2, 4):
        d = b//N
        row, X = [], []
        for u in range(0, b, d):
            items = list(submasks(prefix(u+d) ^ prefix(u)))
            weights = np.array([.2+.7*((i*7+1) % 13) for i in items])
            sets = [(prefix(u) | i, w) for i, w in zip(items, weights/weights.sum())]
            row.append(sets)
            h = sum(w*avg(B) for B, w in sets)
            h0 = sum(avg(prefix(t)) for t in range(u, u+d))/d
            x = h-h0
            X.append(x)
            eq(P(prefix(u), x), x, "CF18")
            eq(P(prefix(u+d), x), 0., "CF18")
            le(sq(x), 4*sq(avg(prefix(u))-avg(prefix(u+d))), "CF18")
        levels.append(ref+sum(X)/N)
        strips.append(row)
        eq(sq(sum(X)), sum(map(sq, X)), "CF18 orthogonal")
        le(sum(map(sq, X)), 4*e, "CF18")
        for t in (1., 2., -1., -2.):
            for k in range(N):
                cond = P(prefix((k+1)*d), np.exp(t*sum(X[:k+1])))
                le(cond, exp((k+1)*t*t/2), "CF19")
    levels.append(ref)

    # Paired-field restriction, checked pointwise for each tested fiber.
    size = len(levels)-1
    mask = [np.ones_like(ref, dtype=bool)]
    out, hit = ref, 0
    for n in range(size-1, -1, -1):
        delta = .03125*4**(-n)
        changed = abs(levels[n]-out) > delta
        hit += changed.sum()
        le(changed.astype(int), (abs(levels[n]-ref) > delta/2).astype(int),
           "CF17")
        out = np.clip(levels[n], out-delta, out+delta)
    mask.extend(abs(levels[n]-ref) > .03125*4**(-n)/2 for n in range(size))
    le(abs(out-ref), .03125*4/3, "CF16")
    assert hit

    for j in range(2, law.n):
        D = (1 << j) | (1 << (j-1))
        Dplus = D | (D << 1) | (D >> 1)
        for subset in submasks(D):
            bfield = labels ^ subset
            bound = np.maximum.reduce([abs(f-f[bfield])*(a | a[bfield])
                                       for f, a in zip(levels, mask)])
            le(abs(out-out[bfield]), bound, "CF21")
        W = H-P(D, H)
        W0 = sum((P(prefix(t), W) for t in range(min(b, j-2))),
                 np.zeros_like(H))/b
        far = []
        for row in strips:
            N = len(row)
            G = sum((weight*avg(B) for strip in row for B, weight in strip
                     if not Dplus & B), np.zeros_like(H))/N
            J = sum((weight*avg(B) for strip in row for B, weight in strip
                     if Dplus & B and D & ~B), np.zeros_like(H))/N
            V = G-P(D, G)
            eq(V+J-P(D, J), levels[len(far)]-P(D, levels[len(far)]), "CF23 split")
            le(sq(V-W0), 16*sq(W)/N, "CF23 far")
            far.append(V)
        le(sq(np.maximum.reduce(list(map(abs, far)))), 70*sq(W), "CF23 max")
        if j >= 4:
            # A left-side event weighted by the integrated pair variance.
            J = avg(prefix(j-2))
            energy = (J-P(D,J))**2+P(D,(J-P(D,J))**2)
            left, exterior = (labels & 1).astype(float), prefix(j-3)
            eq(P(exterior, energy), energy, "CF25 inside")
            eq(p @ (left*energy), p @ (P(exterior,left)*energy), "CF25 inside")
            right = (labels >> (j+1)) & 1
            eq(p @ (right*energy), 2*p @ (right*(J-P(D,J))**2), "CF25 outside")
    return int(hit)


def decoder():
    kappa = 1./64
    # All relative shifts on the actual one-axis torus. Take fourth
    # powers for the four independent translation coordinates.
    lower = 1.
    for L in (513, 1024, 2133, 4096):
        x = np.arange(L)
        T = (abs((x+L/8+L/2) % L-L/2) > L/16+L/256+2) & (
            abs((x-L/8+L/2) % L-L/2) > L/16+L/256+2)
        overlaps = np.array([np.mean(T & np.roll(T, q)) for q in x])**4
        le(kappa, overlaps, "CF32")
        lower = min(lower, overlaps.min())

    # A small four-coordinate system, with one forbidden value on each axis.
    coords = np.array(list(product(range(4), repeat=4)))
    T = (coords[:, None, :] != coords[None, :, :]).all(axis=2).astype(float)
    intersection = T @ T.T / len(T)
    le(kappa, intersection, "CF32 toy")
    rows = T / T.sum(axis=1)[:, None]
    omega = 100*np.log(len(T))/kappa
    eta = kappa/100
    a0, a1 = 1-kappa/4, 1-kappa/8

    def score(V):
        v = rows @ V
        top = v.max(axis=0)
        s = top+np.log(np.exp(omega*(v-top)).mean(axis=0))/omega
        le(s, top, "CF33")
        le(top-s, eta, "CF33")
        le((s >= a0).sum(), 1., "CF33 supports")
        return s

    for j in range(7):
        anchor = np.eye(7)[np.full(len(T), j)]
        for ix in range(0, len(T), 3):
            alternative = np.eye(7)[(j+1+np.arange(len(T)) % 6) % 7]
            A = np.where(T[ix, :, None], anchor, alternative)
            for sign in (-1., 1.):
                V = np.clip(A+eta*sign*(1-T[ix,:,None]), 0, 1)
                s = score(V)
                le(a1, s[j], "CF34")
                le(np.delete(s,j), a0, "CF34")
    # Test the max surrogate near a winning coordinate, with competing
    # columns and two different cell-wise perturbations.
    for r in np.linspace(.985, 1., 30):
        anchor = np.column_stack([np.full(len(T), r), np.full(len(T), 1-r)])
        V = np.clip(anchor+eta*.9*np.cos(coords[:, :2]+r), 0, 1)
        W = np.clip(anchor+eta*.9*np.sin(coords[:, :2]+r), 0, 1)
        le(abs(score(V)-score(W)), abs(V-W).mean(axis=0)/kappa, "CF36")
    return lower


def entropy():
    # Scaled FO16 handles the otherwise tiny exp(-1/(x-a0)) factors.
    k = 1./64
    a0, a1 = 1-k/4, 1-k/8
    t = (a0+a1)/2 + np.arange(-64, 65)*1e-7
    logit = 2*(-1/(t-a0)+1/(a1-t))
    values = np.append([0., 1.], 1/(1+np.exp(-logit)))
    x, y = np.meshgrid(values, values)
    loss = 0.
    for r in np.exp2(-np.arange(1, 53)):
        m = r*x+(1-r)*y
        with np.errstate(invalid="ignore", divide="ignore"):
            terms = [np.where(a > 0, a*np.log(a/m), 0) for a in (x,y)]
        cost = r*terms[0]+(1-r)*terms[1]
        var = r*(1-r)*(np.sqrt(x)-np.sqrt(y))**2
        osc = abs(x**.125-y**.125)
        le(cost, 1024*var+256*osc**8, "CF37 endpoint")
        loss = max(loss, -np.log(r)/(1-r))
        # Uniform positive offsets. Check both KL directions on ratios
        # bounded by e and compare with the elementary two-point formulas.
        x1, y1 = .1+.9*x, .1+.9*y
        m1 = r*x1+(1-r)*y1
        fwd = r*x1*np.log(x1/m1)+(1-r)*y1*np.log(y1/m1)
        bwd = m1*(r*np.log(m1/x1)+(1-r)*np.log(m1/y1))
        eq(fwd+bwd, r*(1-r)*(x1-y1)*np.log(x1/y1), "CF39")
        mask = abs(np.log(x1/y1)) <= 1.
        le(bwd[mask], np.exp(1.)*fwd[mask], "CF39 bounded")
    assert loss > 35.
    return loss


def profile_tests():
    # Off-diagonal data are small but never zero. The mixed cost
    # minimizer is not one of the candidates.
    for n in (2, 3, 8, 16, 32, 64):
        diagonal = np.eye(n)
        eq(diagonal.sum(axis=0), 1, "CF29 deletion counterexample")
        assert np.min(diagonal.max(axis=1)) == 1
        A = diagonal+.07
        mixtures = A.mean(axis=0)
        eq(mixtures, .07+1/n, "CF29 minimax")
        for k in range(1, n+1):
            weights = 1.+np.sin(np.arange(n)*k)
            weights /= weights.sum()
            le(np.min(A @ weights), .07+1/n, "CF29 minimax")
        features = np.sqrt(A)
        le(features.mean(axis=0)**2, mixtures, "CF29 convexity")


def main():
    flux()
    clips = sum(projection_tests(Chain(10, c)) for c in (0., .4, 1., 2., 3.))
    lower = decoder()
    loss = entropy()
    profile_tests()
    print("finite checks", sum(nchecks.values()))
    print("strict clips", clips, "minimum four-axis overlap", f"{lower:.8g}")
    print("rare entropy / root variance", f"{loss:.8g}")
    for k, v in sorted(nchecks.items()):
        print(k, v)


if __name__ == "__main__":
    main()

