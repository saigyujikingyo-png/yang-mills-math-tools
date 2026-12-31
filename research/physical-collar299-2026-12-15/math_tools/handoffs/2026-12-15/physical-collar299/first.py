"""Finite checks of the rectangle, compression and force identities. No samples from a Wilson history."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import cos, sin, exp, log, sqrt
import numpy as np

rng = np.random.default_rng(299031)
max_err = 0.0


def close(lhs, rhs, tol=1e-10):
    global max_err
    err = float(np.max(np.abs(np.asarray(lhs) - np.asarray(rhs))))
    max_err = max(err, max_err)
    assert err < tol, (lhs, rhs, err)


def geometry():
    periods = (96, 96, 3, 3)
    w, d = 24, 6

    def edge(v, j):
        return (tuple(a % n for a, n in zip(v, periods)), j)

    def shift(v, j, step):
        z = list(v)
        z[j] += step
        return tuple(z)

    def box(x0, x1, y0, y1):
        return {edge((x, y, z, t), j)
                for x, y, z, t, j in product(range(x0, x1 + 1), range(y0, y1 + 1),
                                             range(3), range(3), range(4))
                if (j != 0 or x < x1) and (j != 1 or y < y1)}

    def incident(e):
        v, j = e
        for k in range(4):
            if k == j:
                continue
            for lower in (0, -1):
                p = shift(v, k, lower)
                yield {edge(p, j), edge(p, k), edge(shift(p, k, 1), j),
                       edge(shift(p, j, 1), k)}

    def yvalue(e):
        y = e[0][1]
        return y if y < 48 else y - 96

    total = inward = 0
    for seed in range(5):
        grid = {}
        for j, i in enumerate((0, -d, d)):
            caps = set()
            ends = set()
            for side in (0, w):
                a = 2 + (seed + j + (side == w)) % 6
                r = 2
                cap = a if side == 0 else w - a
                lo, hi = sorted((side, cap))
                rect = box(lo, hi, i - r, i + r)
                wall = box(lo, lo, i - r, i + r) | box(hi, hi, i - r, i + r)
                a0 = box(lo, hi, i, i) - wall
                b0 = (box(lo, hi, i - r, i - r) | box(lo, hi, i + r, i + r)) - wall
                private = rect - wall - b0
                assert len(a0) == (a + 2*(a-1))*9
                assert len(b0) == 2*len(a0)
                for e in private:
                    for face in incident(e):
                        assert face <= rect
                        total += 1
                for e in a0 | b0:
                    cross = [f for f in incident(e) if f <= rect and any(t[1] == 1 for t in f)]
                    assert len(cross) == (2 if e in a0 else 1)
                    assert all(not (f & a0 and f & b0) for f in cross)
                    inward += len(cross)
                grid[i, side] = (private, a0, b0, wall)
                caps |= box(cap, cap, i - r, i + r)
                ends |= a0
            ywall = box(0, w, i, i) - box(0, 0, i, i) - box(w, w, i, i)
            ui = (ywall - ends) | caps
            assert all(2 <= e[0][0] <= w - 2 and abs(yvalue(e)-i) <= 2 for e in ui)
            grid[i] = (ui, ui | ywall)
        h = box(0, 0, -8, 8) | box(w, w, -8, 8)
        for i, side in product((0, -d, d), (0, w)):
            private, a0, b0, wall = grid[i, side]
            public = h | grid[i][0]
            assert wall <= public
            assert not (private & public or b0 & public)
            for j in (0, -d, d):
                if j != i:
                    assert not grid[j][1] & (private | b0)
            assert not (private & grid[i, w-side][1])
    print(f'geometry: 30 rectangles, {total} private face incidences, {inward} inward electric faces')


def chain():
    # Nine y rows of three binary spins, two strips linked by one inner cap.
    # The extra public variable h changes all weights. Exact integer contractions.
    rows = np.array(list(product((0, 1), repeat=3)))
    transfer = np.empty((2, 8, 8), dtype=object)
    for h, i, j in product((0, 1), range(8), range(8)):
        l, u, r = map(int, rows[i])
        ll, uu, rr = map(int, rows[j])
        transfer[h, i, j] = 2**((l == ll) + (r == rr) + (u == uu) +
                               (l == (u ^ h)) + (r == u) + (u == h))
    hmask = 1 << 27

    def bit(i, k):
        return 1 << (3*(i % 9)+k)

    def core(i):
        return bit(i-1, 1) | bit(i, 1) | bit(i+1, 1)

    def v(i):
        return bit(i, 0) | bit(i, 1) | bit(i, 2)

    valid = {(m, b): np.asarray([x for x in range(8) if x & m == b], dtype=int)
             for m in range(8) for b in range(8) if b & m == b}

    @lru_cache(None)
    def mass(mask, vals):
        allowed = [valid[(mask >> (3*j)) & 7, (vals >> (3*j)) & 7] for j in range(9)]
        total = 0
        for h in (0, 1):
            if mask & hmask and bool(h) != bool(vals & hmask):
                continue
            matrix = np.eye(len(allowed[0]), dtype=object)
            for j in range(9):
                # rows use the reversed bit order of binary integer labels
                x, y = allowed[j], allowed[(j+1) % 9]
                matrix = matrix @ transfer[h][np.ix_(x, y)]
            total += (h+1)*int(np.trace(matrix))
        return total

    def ratio(a, b, c, conf):
        assert not (a & b or a & c or b & c)
        def p(m):
            return mass(m, conf & m)
        return F(p(a|b|c)*p(c), p(a|c)*p(b|c))

    cf4 = 0
    for _ in range(96):
        conf = int(rng.integers(1 << 28))
        def ir(a, b, c=0):
            return ratio(a, b, c, conf)
        u, un = core(0), core(3) | core(6)
        a, an = v(0), v(3) | v(6)
        x, y = a | u, an | un
        assert (ir(x, y, hmask) == ir(a, an, hmask)*ir(x-a, an, hmask|a)
                * ir(x, y-an, hmask|an))
        assert (ir(x, y, hmask) == ir(u, un, hmask)*ir(x-u, y, hmask | u)
                * ir(u, y-un, hmask | un))
        assert (ir(u, un, hmask) == ir(u, un)*ir(hmask, u|un) /
                (ir(hmask, u)*ir(hmask, un)))
        for ii, known, target in (([0], u, y), ([3, 6], un, u)):
            known |= hmask
            for i, k in product(ii, (0, 2)):
                aa, bb = bit(i, k), bit(i-1, k) | bit(i+1, k)
                z = hmask | core(i)
                rest = known - z
                assert (ir(aa, target, known) == ir(aa, bb, z) /
                        (ir(aa, rest, z)*ir(aa, bb, known | target)))
                known |= aa
                cf4 += 1

    # Given Z, the exterior need not factor over the two endpoint strips.
    count = correlated = 0
    for h, left, mid, right in product((0, 1), repeat=4):
        z = core(0) | hmask
        cfg = h*hmask + left*bit(-1, 1)+mid*bit(0, 1)+right*bit(1, 1)
        aa, bm, bp = bit(0, 0), bit(-1, 0), bit(1, 0)
        denom = mass(z, cfg)
        tab = [[F(mass(z|aa|bm|bp, cfg + a*aa + (b//2)*bm + (b%2)*bp), denom)
                for b in range(4)] for a in range(2)]
        assert sum(map(sum, tab)) == 1
        if tab[0][0]*tab[0][3] != tab[0][1]*tab[0][2]:
            correlated += 1
        ra = [sum(row) for row in tab]
        rb = list(map(sum, zip(*tab)))
        rr = [[tab[a][b]/ra[a]/rb[b] for b in range(4)] for a in range(2)]
        assert sum(tab[a][b]/rr[a][b] for a, b in product(range(2), range(4))) == 1
        for a, b in product(range(2), range(4)):
            assert sum(ra[y]*rr[y][b] for y in range(2)) == 1
            assert sum(rb[t]*rr[a][t] for t in range(4)) == 1
            count += 1
    assert correlated > 0
    print(f'exact: {cf4} contact identities, {count} exchange checks, {correlated}/16 coupled exterior tables')


def spectral():
    ranks = 0
    for _ in range(32):
        n = 8
        k = [np.exp(rng.normal(size=(n, n))) for _ in range(2)]
        exterior = np.exp(rng.normal(size=(n, n)))
        p = k[0][:, :, None]*k[1][:, None, :]*exterior[None, :, :]
        p /= p.sum()
        pa, pb = p.sum((1, 2)), p.sum(0)
        base = pa[:, None, None]*pb[None, :, :]
        ir = np.log(p / base)
        for rank in (1, 2, 3):
            hh = []
            for j in range(2):
                test = rng.normal(size=(n, rank)) @ rng.normal(size=(rank, n))
                ratio = test / k[j]
                ratio /= sqrt((p.sum(2-j)*ratio**2).sum())
                hh.append(ratio)
            h = hh[0][:, :, None]*hh[1][:, None, :]
            q = (p*h).reshape(n, -1)
            row, col = abs(q).sum(1), abs(q).sum(0)
            Q = q / np.sqrt(row[:, None]*col[None, :])
            sv = np.linalg.svd(Q, compute_uv=False)
            assert sv[0] <= 1+1e-12 and (sv > 1e-11).sum() <= rank**2
            u = row / pa
            v = col.reshape(n, n) / pb
            close((p*np.exp(ir)*h*h/(u[:, None, None]*v[None, :, :])).sum(), (sv**2).sum())
            assert (sv**2).sum() <= rank**2+1e-10
            ranks += 1
        # CF17--19 hold for any test form. Use a weighted graph with known spectrum.
        f = np.sqrt(p/base).reshape(n, -1)
        w = rng.uniform(size=(n, n))
        w = w+w.T
        lap = (np.diag(w.sum(1))-w)/np.sqrt(pa[:, None]*pa[None, :])
        vals, basis = np.linalg.eigh(lap)
        vec = basis.T @ (np.sqrt(pa[:, None])*f)
        energy = (pb.ravel() * ((vals[:, None]*vec**2).sum(0))).sum()
        close(energy, .5*(w[:, :, None]*(f[:, None, :]-f[None, :, :])**2*pb.ravel()).sum())
        for D, t in product(range(1, n), (0.5, 1., 1.5, 2.)):
            rem = (vec[D:]**2*pb.ravel()).sum()
            prob = p[ir > t].sum()
            assert sqrt(prob) <= sqrt(D*exp(-t))+sqrt(rem)+1e-12
            assert rem <= energy/vals[D]+1e-12
        for s in (0.01, 0.1, 1):
            assert (p*ir.clip(0, 5)).sum() <= log(np.exp(-s*vals).sum())+s*energy+3*log(6)+3
    n = 256
    K = np.full((n, n), float(n)**(-3))
    np.fill_diagonal(K, 1.)
    p = K / K.sum()
    info = (p*np.log(n*n*p)).sum()
    K[0] *= n**3
    tail_upper = (K[1:]**2).sum()/(K**2).sum()
    assert info > log(n)-.001 and tail_upper < 1e-11
    print(f'spectral: {ranks} signed compressions, 896 projection tails, 96 heat tests')
    print(f'countercheck: n={n} I={info:.8f} log(n)={log(n):.8f} rank-one HS tail <= {tail_upper:.3g}')



def subsegments():
    # The second arm and exterior have been integrated into a nonseparable endpoint weight.
    gen = np.random.default_rng(299032)
    d = 4
    n = 6
    count = 0

    def integer_matrix(rows, cols, low=1):
        return gen.integers(low, 6, size=(rows, cols)).astype(object)

    for _ in range(12):
        steps = [integer_matrix(d, d) for _ in range(n)]
        exterior = integer_matrix(d, d)

        def segment(start, end):
            out = np.eye(d, dtype=object)
            for step in steps[start:end]:
                out = out @ step
            return out

        def weighted_error(k, w, trial):
            return sum(F(int(x)*(int(a)-int(c))**2, int(a))
                       for a, x, c in zip(k.flat, w.flat, trial.flat))

        k = segment(0, n)
        mass = (k*exterior).sum()
        for s in range(n):
            for t in range(s+1, n+1):
                l, middle, r = segment(0, s), segment(s, t), segment(t, n)
                weight = l.T @ exterior @ r.T
                assert (weight*middle).sum() == mass
                assert np.array_equal(l @ middle @ r, k)
                for rank in (1, 2):
                    u, v = integer_matrix(d, rank, -5), integer_matrix(rank, d, -5)
                    trial = u @ v
                    propagated = l @ trial @ r
                    assert np.array_equal(propagated, (l @ u) @ (v @ r))
                    assert weighted_error(k, exterior, propagated) <= weighted_error(middle, weight, trial)
                    count += 1
    print(f'subsegments: {count} exact signed compositions and true marginal Jensen checks')


def quaternion():
    basis = np.eye(4)

    def unit():
        x = rng.normal(size=4)
        return x / np.linalg.norm(x)

    def mul(x, y):
        a, b, c, d = x
        w, u, v, t = y
        return np.array([a*w-b*u-c*v-d*t, a*u+b*w+c*t-d*v,
                         a*v-b*t+c*w+d*u, a*t+b*v-c*u+d*w])

    def bar(x):
        return x*np.array([1., -1., -1., -1.])

    def haar(v):
        # Integral of exp(v.X) over S^3, via sum z^n/(n!(n+1)!), z=|v|^2/4.
        z = v @ v / 4
        out = []
        for p in range(3):
            term = (1., .5, 1./6)[p]
            total = term
            for n in range(1, 72):
                term *= z/(n*(n+p+1))
                total += term
            out.append(total)
        z0, z1, z2 = out
        mean = z1/z0*v/2
        cov = (z1/z0)*np.eye(4)/2 + (z2/z0-(z1/z0)**2)*np.outer(v, v)/4
        close(np.trace(cov)+mean@mean, 1.)
        return log(z0), mean, cov

    def rotate(x, j, s):
        return cos(s)*x + sin(s)*mul(basis[j], x)

    checks = 0
    for rep in range(32):
        beta = (0.2, 1.25, 3.2, 6.7)[rep % 4]
        a, b, s, t, u, v, h, mag, ext = [unit() for _ in range(9)]
        # Re(a s X^-1 t^-1 + X u b^-1 v^-1) plus an independent tilt on the middle link.
        def ca(x):
            return mul(mul(bar(t), x), s)

        def cb(x):
            return mul(mul(v, x), bar(u))

        def value(x, y):
            return haar(beta*(ca(x)+cb(y)+h))[0] + mag@x + ext@y

        _, mean, cov = haar(beta*(ca(a)+cb(b)+h))
        f = np.array([ca(mul(g, a)) for g in basis[1:]])
        g = np.array([cb(mul(q, b)) for q in basis[1:]])
        probe = unit()
        close(ca(a)@probe, mul(mul(mul(a, s), bar(probe)), bar(t))[0])
        close(cb(b)@probe, mul(mul(mul(probe, u), bar(b)), bar(v))[0])
        close(f@probe, -mul(mul(mul(a, s), bar(probe)), bar(t))[1:])
        close(g@probe, -mul(mul(mul(b, bar(u)), bar(probe)), v)[1:])
        target = beta**2 * f @ cov @ g.T
        for i, j in product((1, 2, 3), repeat=2):
            def mixed(d):
                return sum(k*l*value(rotate(a, i, k*d), rotate(b, j, l*d))
                           for k, l in product((-1, 1), repeat=2)) / (4*d*d)
            estimate = (4*mixed(0.001)-mixed(0.002))/3
            close(estimate, target[i-1, j-1], 3e-7)
            checks += 1
    print(f'quaternion: {checks} mixed derivatives, 32 Haar bridge covariances, four couplings')


if __name__ == '__main__':
    geometry()
    chain()
    spectral()
    subsegments()
    quaternion()
    print(f'OK maximum floating identity error {max_err:.3g}')
