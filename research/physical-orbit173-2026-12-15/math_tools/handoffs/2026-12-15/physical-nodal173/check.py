"""Offline finite checks of ND1–63. No generated data and no production chains."""
from __future__ import annotations

import argparse
from fractions import Fraction
from itertools import combinations, product
from math import ceil, exp, log, sqrt
import os
from pathlib import Path
import re
import subprocess

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(17320261217)


def step(x, i, k=1):
    return x[:i] + (x[i]+k,) + x[i+1:]


def maxabs(a):
    return np.max(np.abs(a), initial=0.)


class Box:
    """Build all incidences by face traversal, never from a Laplace stencil."""

    def __init__(self, n):
        self.n = n
        vertices = list(product(*(range(m+1) for m in n)))

        def depth(x):
            return min(min(a, b-a) for a, b in zip(x, n))

        sites = [x for x in vertices if depth(x)]
        point = {x: j for j, x in enumerate(sites)}
        edges = [(x, i) for x in vertices for i in range(4) if x[i] < n[i]]
        eid = {edge: j for j, edge in enumerate(edges)}
        self.eid, self.edges = eid, edges
        self.I = np.array([j for j, (x, i) in enumerate(edges)
                           if depth(x) or depth(step(x, i))])
        self.W = np.setdiff1d(np.arange(len(edges)), self.I)
        self.rho = np.array([1+min(depth(x), depth(step(x, i))) for x, i in edges])
        self.w = min(n)/self.rho
        self.delta = np.zeros((len(sites), len(self.I)), dtype=int)
        for a, j in enumerate(self.I):
            x, i = edges[j]
            y = step(x, i)
            if x in point:
                self.delta[point[x], a] = -1
            if y in point:
                self.delta[point[y], a] = 1
        self.faces = [(x, i, j) for x in vertices for i, j in combinations(range(4), 2)
                      if x[i] < n[i] and x[j] < n[j]]
        self.idx = np.array([[eid[x, i], eid[step(x, i), j],
                              eid[step(x, j), i], eid[x, j]] for x, i, j in self.faces])
        self.sign = np.array([1, 1, -1, -1])
        self.D = np.zeros((len(self.idx), len(edges)), dtype=int)
        self.D[np.arange(len(self.idx))[:, None], self.idx] = self.sign
        self.d = self.D[:, self.I]
        self.T = self.d.T @ self.d + self.delta.T @ self.delta
        self.K = np.linalg.solve(self.T, self.d.T)

    def stencils(self):
        # Independent diagonal Neumann/Dirichlet operators and eight boundary sources.
        T = np.zeros_like(self.T)
        rhs = np.zeros((len(self.I), len(self.edges)), dtype=int)
        ii = {self.edges[j]: k for k, j in enumerate(self.I)}
        for k, a in enumerate(self.I):
            x, i = self.edges[a]
            for j in range(4):
                for h in (-1, 1):
                    y = step(x, j, h)
                    if j == i and not 0 <= y[i] < self.n[i]:
                        continue
                    T[k, k] += 1
                    if (y, i) in ii:
                        T[k, ii[y, i]] -= 1
                    else:
                        rhs[k, self.eid[y, i]] += 1
            for end, orientation in [(0, -1), (self.n[i], 1)]:
                if x[i] == min(end, self.n[i]-1):
                    y = step(x, i, end-x[i])
                    for j in range(4):
                        if i != j:
                            rhs[k, self.eid[step(y, j, -1), j]] += orientation
                            rhs[k, self.eid[y, j]] -= orientation
        assert np.array_equal(T, self.T)
        assert np.array_equal(rhs[:, self.W], -self.d.T @ self.D[:, self.W])
        assert not np.any(rhs[:, self.I])
        assert not np.any(self.d @ self.delta.T)
        assert maxabs(self.delta @ self.K) < 5e-15
        # D*P=D* and delta K=0 suffice to test the orthogonal projection.
        assert maxabs((self.d.T @ self.d) @ self.K - self.d.T) < 5e-14
        a = RNG.normal(size=(len(self.edges), 3))
        h = a.copy()
        h[self.I] = np.linalg.solve(T, rhs @ a)
        assert maxabs(self.delta @ h[self.I]) < 5e-14
        assert maxabs(self.D @ h - (self.D @ a-self.d @ (self.K @ (self.D @ a)))) < 5e-14
        return rhs

    def bracket(self, z):
        f = z[self.idx] * self.sign[None, :, None]
        return sum(np.cross(f[:, i], f[:, j]) for i, j in combinations(range(4), 2))

    def transform(self, z):
        answer = z.copy()
        answer[self.I] += self.K @ self.bracket(z)
        return answer

    def inverse(self, u):
        z = u.copy()
        for _ in range(20):
            z[self.I] = u[self.I]-self.K @ self.bracket(z)
        assert maxabs(self.transform(z)-u) < 3e-15
        return z

    def action(self, z):
        f = z[self.idx] * self.sign[None, :, None]
        norm = np.linalg.norm(f, axis=2)
        C = np.cos(norm)
        S = np.sinc(norm/np.pi)[:, :, None]*f
        a, b = np.ones(len(f)), np.zeros((len(f), 3))
        for t in range(4):
            a, b = (a*C[:, t]-np.sum(b*S[:, t], axis=1),
                    a[:, None]*S[:, t]+C[:, t, None]*b+np.cross(b, S[:, t]))
        assert maxabs(a*a+np.sum(b*b, axis=1)-1) < 1e-14
        # Use chordal distance to avoid loss of precision near the identity.
        return ((1-a) @ (1-a) + np.sum(b*b))/2

    def norm4(self, z):
        return np.sum(self.w*np.sum(z*z, axis=-1)**2)**.25


def hodge():
    counts = np.zeros(4, dtype=int)
    for n in [(2,)*4, (2, 3, 2, 4), (3,)*4, (4, 3, 3, 2), (4,)*4]:
        box = Box(n)
        box.stencils()
        counts += (len(box.I), len(box.W), len(box.faces), len(box.I)*len(box.W))
    print("ND1–3       integer stencils in 5 boxes, interior/wall/face/source counts", *counts)


def layers():
    # Scalar transfer in a transverse eigenmode. Check both orientations and all depths.
    worst, count = np.zeros(3), 0
    for n in range(2, 67):
        k = np.arange(n)
        neu = np.diag(np.where((k == 0) | (k == n-1), 1., 2.))
        neu -= np.eye(n, k=-1)+np.eye(n, k=1)
        e = np.eye(n)
        for lam in np.geomspace(n**-2, 12, 24):
            u = np.linalg.solve(neu+lam*e, e[:, 0])*sqrt(lam)
            d = np.linalg.solve(neu[:-1, :-1]+lam*e[:-1, :-1]+np.diag(e[0, :-1]),
                                e[:-1, 0])
            v = np.r_[1., d, 0.]
            assert np.min(v) >= 0 and np.max(v) <= 1
            for y in (u, v):
                t = np.arange(1, len(y)+1)
                worst = np.maximum(worst, [maxabs(y), maxabs(t[:-1]*np.diff(y)),
                                            maxabs(t*sqrt(lam)*y)])
                count += len(y)
    assert np.all(worst < 5)
    print("ND4–8      ", count, "layer-mode values, maxima", np.round(worst, 6))


def obstruction():
    # Three directed colours in one 2x2x2x2 lattice. Here 48*T^{-1} is integral.
    b = Box((2,)*4)
    f = b.faces.index(((0, 0, 1, 1), 0, 1))
    z = np.zeros((len(b.edges), 3), dtype=int)
    z[b.idx[f, :3]] = np.eye(3, dtype=int)*b.sign[:3, None]
    X = 14*np.eye(len(b.I), dtype=int)-b.T
    assert not np.any(b.T @ X-48*np.eye(len(X), dtype=int))
    curv, bracket = b.D @ z, b.bracket(z)
    assert np.sum(curv*bracket) == 1
    residual48 = 48*curv - b.d @ (X @ (b.d.T @ curv))
    coeff = Fraction(int(np.sum(residual48*bracket)), 48)
    assert coeff == Fraction(17, 24)
    assert np.array_equal(bracket[f], np.array([1, -1, 1]))
    reverse = z.copy()
    reverse[b.idx[f, :3]] = z[b.idx[f, [1, 0, 2]]]
    assert np.sum((b.D @ reverse)*b.bracket(reverse)) == -1
    def slope(t):
        y = t*z
        return (b.action(y)-np.sum((b.D @ b.transform(y))**2)/2)/t**3
    g = (slope(0.0005)+slope(-0.0005))/2
    assert abs(g-float(coeff)) < 3e-7
    print("ND10–15     exact cubic 1, fixed-wall residual", coeff,
          "signed quaternion discrepancy %.3g" % abs(g-float(coeff)))


def rotation(z, theta):
    aa, bb = (z[::2]+z[1::2])/sqrt(2), (z[::2]-z[1::2])/sqrt(2)
    c, s = np.cos(theta)[:, None], np.sin(theta)[:, None]
    cc = np.stack([c*bb[0]-s*bb[1], s*bb[0]+c*bb[1]])
    result = np.empty_like(z)
    result[::2], result[1::2] = (aa+cc)/sqrt(2), (aa-cc)/sqrt(2)
    return result


def nonlinear():
    b = Box((3,)*4)
    errors = np.zeros(4)
    for trial in range(30):
        z = RNG.normal(0, .007, size=(4, len(b.edges), 3))
        raw = RNG.uniform(-np.pi, np.pi, len(b.edges))
        theta = [np.zeros_like(raw), np.full_like(raw, np.pi),
                 np.full_like(raw, -np.pi/3), raw][trial % 4]
        u = np.array([b.transform(x) for x in z])
        target = rotation(u, theta)
        y = np.array([b.inverse(x) for x in target])
        back = rotation(np.array([b.transform(x) for x in y]), -theta)
        restored = np.array([b.inverse(x) for x in back])
        errors[0] = max(errors[0], maxabs(restored-z))
        if trial % 4 < 2:
            assert maxabs(y-(z if not trial % 4 else z[[1, 0, 3, 2]])) < 2e-15
        for x, v, goal in zip(z, y, target):
            errors[1] = max(errors[1], maxabs(b.delta @ (v-goal)[b.I]))
            assert b.norm4(v) < 4*b.norm4(x)
            for field in (x, v):
                f, d, q = b.bracket(field), b.D @ field, b.D @ b.transform(field)
                a = b.d @ (b.K @ f)
                h = d-b.d @ (b.K @ d)
                err = np.sum(d*d)/2 + np.sum(d*f)-np.sum(q*q)/2
                errors[2] = max(errors[2], abs(err-(np.sum(h*f)-np.sum(a*a)/2)))
                scale = np.sum((field*field).sum(axis=1)**2)
                errors[3] = max(errors[3], abs(b.action(field)-np.sum(q*q)/2-np.sum(h*f))/scale)
    assert max(errors[:3]) < 5e-14 and errors[3] < 15
    # Interior-only nonabelian test: the raw Wilson cubic is one, then vanishes.
    x = np.zeros_like(z[0])
    f = b.faces.index(((1, 1, 1, 1), 0, 1))
    x[b.idx[f, :3]] = np.eye(3)*b.sign[:3, None]
    assert np.all(x[b.W] == 0)
    ratios = []
    for t in (.02, .01, .005, .0025):
        raw = b.action(t*x) - .5*np.sum((b.D @ (t*x))**2)
        corrected = b.action(t*x) - .5*np.sum((b.D @ b.transform(t*x))**2)
        assert abs(raw/t**3-1) < 2*t
        ratios.append(corrected/t**4)
    assert max(ratios)-min(ratios) < .1
    print("ND13–21     30 four-block conjugations, max errors/normalised remainder",
          ["%.3g" % x for x in errors], "interior ratios", np.round(ratios, 6))


def jacobian():
    b = Box((2, 3, 2, 2))
    worst = 0.
    for _ in range(7):
        z = RNG.normal(0, .018, size=(len(b.edges), 3))
        cols = []
        for i, j in product(b.I, range(3)):
            unit = np.zeros_like(z)
            unit[i, j] = 1
            # Quadratic polarization gives the exact linearization without a small step.
            v = (b.bracket(z+unit)-b.bracket(z-unit))/2
            cols.append((b.K @ v).ravel())
        A = np.array(cols).T
        assert not np.any(np.diag(A))
        assert np.linalg.norm(A, 2) < .5
        sign, value = np.linalg.slogdet(np.eye(len(A))+A)
        assert sign == 1 and abs(value) <= np.sum(A*A)
        h = RNG.normal(size=z.shape)
        h[b.W] = 0
        y = b.transform(z)
        eps = 1e-6
        deriv = ((b.inverse(y+eps*h)-b.inverse(y-eps*h))/(2*eps))[b.I].ravel()
        worst = max(worst, maxabs(deriv+A @ deriv-h[b.I].ravel()))
    assert worst < 1e-9
    print("ND16–20     7 trace-free Jacobians, inverse differential residual %.3g" % worst)


def grids():
    counts = np.zeros(3, dtype=int)
    worst = 0.
    for s in range(1, 61):
        for k in (8, 10, 14):
            n = 3*k*s//2
            q = s//8
            x = np.arange(n)
            parent = n/(1+np.minimum(x, n-x-1))
            total = np.zeros(n)
            for o in range(-q, q+1):
                cuts = [0]+[i*n//k+o for i in range(1, k)]+[n]
                assert s <= min(np.diff(cuts)) <= max(np.diff(cuts)) <= 2*s
                for a, b in zip(cuts, cuts[1:]):
                    total[a:b] += s/(1+np.minimum(x[a:b]-a, b-1-x[a:b]))
                counts[0] += 1
            avg = total/(2*q+1)
            worst = max(worst, np.max(avg/(parent*(1+log(s)))))
            counts[1] += n
    assert worst < 5
    for J in range(1, 21):
        for M in range(1, 12):
            beta = 2**(2*M*J)
            r = [2**(M*(J-i)) for i in range(J+1)]
            assert r[0]**2 == beta and r[-1] == 1
            cnt = [int(i) for i in RNG.integers(1, 2000, len(r))]
            N = sum(cnt)
            p = [sum(c*t**a for c, t in zip(cnt, r)) for a in range(1, 5)]
            assert p[0]**4 <= p[3]*N**3 and p[2]**4 <= p[3]**3*N
            L = 2**(M*J+6)
            assert (L**3//r[0])**4 == beta**4*(L**4//beta**2)**3 == L**8*(L**4//beta**2)
            counts[2] += 1
    print("ND23–36    ", *counts, "offsets, positions, exact hierarchies, weight ratio %.4f" % worst)


def adaptive_angles():
    # 16^4 periodic grid with unbalanced subdivisions. Root and child planes overlap.
    n = 16
    x = np.indices((n,)*4, dtype=int)
    part = np.full(x.shape[1:], 8, dtype=int)
    part[x[0] < 8] = 4
    part[np.max(x, axis=0) < 4] = 2
    part[np.max(x, axis=0) < 2] = 1
    r = 1+np.min(np.minimum(x % part, (-x) % part), axis=0)
    for i in range(4):
        assert maxabs(np.roll(r, 1, axis=i)-r) == 1
    assert set(np.unique(r)) == {1, 2, 3, 4, 5}
    worst, sums = 0., 0
    for i in range(4):
        t = x[i]
        count = np.zeros_like(t)
        for k in range(n):
            # Average the indicator of an interval of length n/2. Constants are exact.
            h = np.zeros_like(t)
            for j in range(-int(r.max()), int(r.max())+1):
                h += (abs(j) <= r) & ((t+j-k) % n < n//2)
            rate = h/(2*r+1)
            count += (0 < h) & (h < 2*r+1)
            for j in range(4):
                worst = max(worst, maxabs((np.roll(rate, 1, axis=j)-rate)*r))
            sums += h.size
        assert np.all(count <= 4*r)
        assert np.all(count[r == 1] == 4)
        # Uniform smoothing at maximal width would touch all sites on these cuts.
        assert np.any((r == 1) & (count < n))
    assert worst <= 2
    print("ND37–43    ", sums, "varying-radius angle tests, max d*neighbour difference", worst)


def signed():
    worst = 0.
    count = 0
    sign = np.array([1, 1, -1, -1])
    for d in range(1, 129):
        for _ in range(12):
            # Exact rotation by different angles on the four edges of a face.
            u = RNG.normal(size=(4, 4, 3))
            delta = RNG.uniform(-1, 1, 4)/d
            theta = RNG.uniform(-np.pi, np.pi)
            su = u*sign[None, :, None]
            v = np.sum(su, axis=1)
            w = np.sum(su*delta[None, :, None], axis=1)
            Jw = np.stack([(w[3]-w[2])/2, (w[2]-w[3])/2,
                           (w[0]-w[1])/2, (w[1]-w[0])/2])
            linear = np.sum(v*Jw)
            price = []
            for s in (1, -1):
                q = np.sum(rotation(su, s*(theta+delta)), axis=1)
                value = (np.sum(q*q)-np.sum(v*v))/2
                price.append(value)
                worst = max(worst, abs(value-s*linear)*d*d/np.sum(u*u))
                count += 1
            assert abs(sum(price))*d*d < 8*np.sum(u*u)
    assert worst < 4
    print("ND44–48    ", count, "signed face prices, maximal scaled remainder %.5g" % worst)


def q8():
    # A fixed old vertex and two new vertices, one of them in the change band.
    el = np.r_[np.eye(4, dtype=int), -np.eye(4, dtype=int)]
    a, u = el[:, :1], el[:, 1:]
    sc = a@a.T-u@u.T
    im = (a[:, None, :]*u[None, :, :]+a[None, :, :]*u[:, None, :]
          +np.cross(u[:, None, :], u[None, :, :]))
    table = np.concatenate([sc[:, :, None], im], axis=2) @ el.T
    mul = table.argmax(axis=-1)
    inv = (mul == 0).argmax(axis=1)
    assert np.any(mul != mul.T) and np.all(inv[inv] == np.arange(8))
    def act(field, frame):
        return mul[mul[frame, field], inv[np.roll(frame, -1, axis=-2)]]
    fields = np.array(list(product(range(8), repeat=3)))
    frames = np.array([[0, *pair] for pair in product(range(8), repeat=2)])
    weight = np.array([13, 3, 3, 3, 1, 3, 3, 3])
    part = weight[act(fields[:, None, :, None], frames[None, :, :, None])[..., 0]]
    part = part.prod(axis=-1).sum(axis=1).reshape((8,)*3)
    def ratio(field, g):
        q = act(field, g)
        den = part[field[:, 0], field[:, 1], field[:, 2]]
        num = weight[q].prod(axis=1)
        return num.prod(axis=1), den.prod(axis=1)
    frames = np.array(list(product(range(8), repeat=4))).reshape(-1, 2, 2)
    hist = []
    for _ in range(9):
        g = np.concatenate([np.broadcast_to(RNG.integers(8, size=(1, 2)),
                                            (len(frames), 1, 2)), frames], axis=1)
        y = RNG.integers(8, size=(3, 2))
        def pull(frame):
            f = act(y, frame)
            f[:, :2] = f[:, :2, ::-1]
            return act(f, inv[frame])
        fixed = g.copy()
        fixed[:, 1] = RNG.integers(8, size=(1, 2))
        gv = g.copy()
        gv[:, 1] = mul[mul[g[:, 1, ::-1], inv[fixed[:, 1, ::-1]]], fixed[:, 1]]
        num, den = ratio(pull(g), g)
        nu, de = ratio(pull(fixed), gv)
        assert np.array_equal(num, nu) and np.array_equal(den, de)
        lhs = (64**2*num/den).reshape(64, 64).mean(axis=0)
        nu, de = ratio(pull(fixed), g)
        rhs = (64**2*nu/de).reshape(64, 64).mean(axis=0)
        assert maxabs(lhs-rhs) < 2e-12
        hist.append(float(np.mean(lhs)))
    assert np.max(np.abs(np.array(hist)-1)) > .05
    print("ND49–55    ", 9*len(frames), "Q8 numerator/denominator identities, mixed mass",
          np.round([min(hist), max(hist)], 6))


def compensation():
    # P(p,x)=p+x^2/2, R=partial_p, A(p,x)=(p,x+a*p).
    # The variable compensation time depends on the original point.
    count = 0
    for i, j, k in product(range(-5, 6), range(-5, 6), range(-3, 4)):
        p, x, a = Fraction(i, 7), Fraction(j, 9), Fraction(k, 8)
        y = x+a*p
        ell = a*p*y - a*a*p*p/2
        q = p-ell
        assert p+x*x/2 == q+y*y/2
        # Exact determinant and implicit scalar inversion.
        det = (1-a*x-a*a*p) + a*a*p
        assert det == 1-(a*y-a*a*p) and det > Fraction(1, 2)
        assert ell == a*(q+ell)*y-a*a*(q+ell)**2/2
        count += 1
    print("ND56–59    ", count, "exact nonconstant-time compensation tests")


def controls():
    # Continuum limit is taken at each fixed aspect before lengthening one axis.
    n = 8*4096
    values = []
    for m in (1, 2, 4, 8, 16, 32, 64):
        N = n*m
        energy = 2*n*np.arcsinh(np.sin(np.pi/N))
        assert abs(energy-2*np.pi/m) < 1e-7
        values.append(energy)
    assert values[0] > 6 and values[-1] < .1
    assert abs(8*np.sin(np.pi/4)**2-4) < 2e-15
    col = RNG.normal(size=(37, 4, 1))*np.array([1, 0, 0])
    assert all(not np.any(np.cross(col[:, i], col[:, j])) for i, j in combinations(range(4), 2))
    print("ND60–63     collinear bracket zero, UV pair 4, Maxwell YE", np.round(values, 6))


def audit():
    tags = []
    for path in HERE.glob("*.md"):
        doc = path.read_text()
        tags.extend(map(int, re.findall(r"\\tag\{ND([0-9]+)\}", doc)))
        for link in re.findall(r"\]\(([^)]+)\)", doc):
            dest = link.split("#")[0]
            assert (HERE/dest).is_file(), (path.name, link)
    assert sorted(tags) == list(range(1, 64)), sorted(tags)
    assert not re.search(r"\b(axiom|sorry|admit)\b", (HERE/"Audit.lean").read_text())
    print("ND1–63      unique equation tags and local files present")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("read-only Mathlib caches not found")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(str(p) for p in libs))
    subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean", "-j2",
                    "-DwarningAsError=true", "Audit.lean"], cwd=HERE, env=env, check=True)
    print("Lean 4.32.0 finite algebra passed with warnings as errors")


def main():
    if not __debug__:
        raise RuntimeError("checks need Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    for check in [hodge, layers, obstruction, nonlinear, jacobian, grids, adaptive_angles,
                  signed, q8, compensation, controls, audit]:
        check()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()

