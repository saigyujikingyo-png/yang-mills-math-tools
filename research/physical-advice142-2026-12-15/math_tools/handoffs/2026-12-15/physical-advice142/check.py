"""Exact finite checks and small matrix comparisons for AD, AC and NO. No input."""
from fractions import Fraction as F
from itertools import combinations, product
import numpy as np


def horizon(n, start, radii):
    """Check every edge and every potentially crossing plaquette in a 4-torus."""
    grids = np.ogrid[tuple(slice(n) for _ in range(4))]

    def norm(x):
        return np.minimum(x % n, (-x) % n)

    t = norm(grids[0]-start[0])
    near = [np.minimum(np.minimum(norm(grids[1]-start[1]-i*n//4),
                                  norm(grids[2]-start[2]-i*n//4)),
                       norm(grids[3]-start[3]-i*n//4)) for i in range(4)]

    def full(a):
        return np.broadcast_to(np.asarray(a, dtype=bool if a.dtype == bool else np.int8), (n,)*4)

    def shift(x, i):
        return np.roll(full(x), -1, i)

    def edges(mask):
        return [mask & shift(mask, i) for i in range(4)]

    def sides(e, i, j):
        return (e[i], shift(e[j], i), shift(e[i], j), e[j])

    def band(i):
        a = full(t <= radii[i]).copy()
        for j in range(i):
            a &= near[j] <= radii[i]
        return edges(a)

    counts = []
    for i in range(4):
        p, r = radii[i:i+2]
        prev, cur = band(i), band(i+1)
        D = edges((t <= r) & (near[i] >= r))
        assert not (i == 3 and any(x.any() for x in cur))
        scores = [abs(t), *(near[j] for j in range(i))]
        # 1-Lipschitz field w on vertices, max on each edge.
        w = full(scores[0])
        for s in scores[1:]:
            w = np.maximum(w, s)
        edge_w = [np.maximum(w, shift(w, h)) for h in range(4)]
        M, E, W, inner = [], [], [], []
        for h in range(4):
            m = prev[h] & ~cur[h]
            wall = cur[h] & D[h]
            da = [full(t == r)] + [full(norm(grids[j]-start[j]-i*n//4) == r)
                                    for j in range(1, 4)]
            boundary = D[h] & np.logical_or.reduce([b for j, b in enumerate(da) if j != h])
            out = boundary & ~wall
            assert not (wall & ~boundary).any()
            assert not np.any(m & ~D[h])
            assert not np.any(m & boundary)
            assert not np.any(wall & m)
            assert np.all(edge_w[h][m] <= p)
            assert np.all(edge_w[h][out] >= r)
            assert not np.any(D[h] & (t == n//2-radii[0]))
            M.append(m)
            W.append(wall)
            E.append(out)
            inner.append(D[h] & ~boundary)
        touched = 0
        for h, j in combinations(range(4), 2):
            f = np.logical_or.reduce(sides(inner, h, j))
            assert not (f & ~np.logical_and.reduce(sides(D, h, j))).any()
            osc = sides(edge_w, h, j)
            assert np.max(np.maximum.reduce(osc)-np.minimum.reduce(osc)) <= 1
            touched += int(f.sum())
        a, b, c = (sum(int(u.sum()) for u in q) for q in [M, W, E])
        assert a and c and (bool(b) == (i != 3))
        counts.append((a, b, c, touched))
    return counts


def posterior():
    # Random positive chains. Enumerate all colors for small tables and all z.
    rng = np.random.default_rng(142)
    passed = 0
    active = 0
    bad_nonempty = 0
    for m in [3, 4, 5]:
        letters = np.arange(m)
        b = 3
        for _ in range(12):
            h = m+1
            M = rng.integers(1, 21, (h, h)).astype(float)
            V = rng.integers(1, 8, (h, m)).astype(float)
            boost = float(rng.choice([0, 9, 3000, 10000]))
            M += boost*np.eye(h)
            V += boost*np.eye(h, m)
            M /= M.sum()
            V /= V.sum(1, keepdims=True)
            tab = M @ V
            k = int(rng.integers(1, 3))
            list1 = np.zeros((h, m), dtype=bool)
            for j in range(h):
                size = int(rng.integers(0, k+1))
                if size:
                    list1[j, rng.choice(letters, size, replace=False)] = True
            early = (tab*(list1.any(1)[:, None] & ~list1)).sum()
            true = (tab*list1).sum()
            bad_nonempty += int(early > .01)
            avg_ok, avg_false, color_lists = 0., 0., []
            for code in product(range(b), repeat=m):
                candidates = np.zeros(m, dtype=bool)
                for l in range(b):
                    mask = np.equal(code, l)
                    f = (list1 & mask).sum(1) == 1
                    if not f.any():
                        continue
                    reply = (list1 & mask) & f[:, None]
                    joint = (f[:, None]*tab)*mask
                    table = reply.T @ joint
                    z = joint.sum()
                    g = V @ mask
                    sel = M*f[:, None]*g
                    assert abs(sel.sum()-z) < 1.e-11
                    ok = np.trace(table)
                    avg_ok += ok
                    avg_false += z-ok
                    sv = values(sel)
                    lam = .15
                    rank = (sv >= 1-lam-1.e-12).sum()
                    hit = np.diag(table)
                    good = ((hit > 0) & (hit >= (1-lam/4)*np.maximum(
                        table.sum(axis=1), table.sum(axis=0))))
                    assert good.sum() <= rank
                    assert z-table.sum(0)[good].sum() <= 8*(z-ok)/lam+1.e-11
                    if rank <= 2:
                        candidates |= good
                    passed += 1
                    active += int(rank >= 2)
                assert candidates.sum() <= 2*b
                color_lists.append(candidates)
            assert avg_ok/b**m >= (1-k/b)*true-1.e-12
            assert avg_false/b**m <= (k/b)*early+1.e-12
            assert (np.mean(color_lists, 0) >= .5).sum() <= 4*b
    assert active and bad_nonempty
    return passed, active, bad_nonempty


def values(x):
    y = x[x.sum(1) > 0, :][:, x.sum(0) > 0]
    return np.linalg.svd(y/np.sqrt(np.outer(y.sum(1), y.sum(0))), compute_uv=False)


def noise():
    n = 0
    sharp = 0
    for q in [2, 3, 4]:
        weights = [np.array(p)/sum(p) for p in product([0, 1, 3], repeat=q)
                   if sum(p)]
        for f, g in product(weights, repeat=2):
            for delta in [.02, .3, .99]:
                a = (1-delta)*q
                law = (a*np.eye(q)+delta)*np.outer(f, g)
                sv = values(law)
                d = np.sqrt(f*g)*a/np.sqrt((a*f+delta)*(a*g+delta))
                assert np.all(sv[1:] <= np.sort(d)[::-1][:len(sv)-1]+1.e-11)
                for lam in [.001, .03, .12, .47]:
                    rank = (sv >= 1-lam).sum()
                    lim = 1+a*(2*lam-lam**2)/(delta*(1-lam)**2)
                    assert rank <= lim+1.e-11
                    n += 1
                    sharp += int(rank > 1)
                if np.all(f == g) and len(set(f[f > 0])) == 1:
                    assert np.max(abs(sv[1:]-a/(a+len(sv)*delta)), initial=0) < 1.e-11
    assert sharp
    return n, sharp


def constants():
    n = 0
    for N, inv, a0 in product([4, 8], [10001, 15000, 100000, 2**30],
                               [F(5, 4), F(2), F(3)]):
        eps = F(1, inv)
        size = [F(7+v) for v in range(N)]
        lam = [F(1, 10+v) for v in range(N)]
        X = 4*a0/(eps**(3*N-4))
        for r in size:
            X *= r
        for l in lam[2:]:
            X /= l
        b = size[0]/eps
        lhs = 2*a0*b*size[1]
        for k, l in zip(size[2:], lam[2:]):
            lhs *= k/(eps**2*l)
        assert lhs <= eps**(N-1)*X
        err = eps*lam[0]*lam[1]
        base = eps+8*err/lam[0]+64*err*eps/(lam[0]*lam[1])+2*eps+2*err
        extra = (N-2)*9*eps
        assert base+(1-100*eps+extra)/(1-eps) < 1
        n += 1
    return n


if __name__ == "__main__":
    assert __debug__
    for n, radii in [(44, (1, 2, 3, 4, 5)), (52, (1, 2, 4, 5, 6))]:
        assert 8*radii[-1] < n
        print("AC1-4", n, horizon(n, (0, 9, 3, 2), radii))
    print("AD4-7", posterior())
    print("AD12 AC6", constants())
    print("NO1-2", noise())
