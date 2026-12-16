"""Local checks for FA and FG. NumPy, no external data. Run with assertions."""
from itertools import combinations, product
from fractions import Fraction as F
import numpy as np


def grid(period, q, origin):
    n = period*q
    coords = np.ogrid[tuple(slice(0, n) for _ in range(4))]
    c = [(x-origin[j]) % (n if j == 0 else period) for j, x in enumerate(coords)]
    c = [np.minimum(x, (n if j == 0 else period)-x) for j, x in enumerate(c)]

    def full(x):
        return np.broadcast_to(x, (n,)*4)

    def edges(mask):
        a = full(mask)
        return [a & np.roll(a, -1, i) for i in range(4)]

    def C(j):
        return edges((c[0] <= j+1) & (sum(x <= j+1 for x in c[1:]) >= j))

    def wall(mask, axes, b):
        f = full(mask)
        return [f & np.roll(f, -1, i) &
                full(sum((c[j] == b for j in axes if j != i), 0) > 0)
                for i in range(4)]

    def sides(fields, i, j):
        return (fields[i], np.roll(fields[j], -1, i),
                np.roll(fields[i], -1, j), fields[j])

    count = 0
    def box(old, new, long, short, b, serial=False):
        nonlocal count
        aux = [full(c[i] <= b) for i in short] + [full(c[i] >= b) for i in long]
        mask = np.logical_and.reduce(aux)
        d = edges(mask)
        w = wall(mask, long, b)
        e = [s & ~t for s, t in zip(wall(mask, short, b), w)]
        assert all(np.array_equal(D & Cn, W) for D, Cn, W in zip(d, new, w))
        free = [D & ~(E | W) for D, E, W in zip(d, e, w)]
        inner = edges(mask & np.logical_and.reduce([full(c[i] < b) for i in short]))
        m = [a & ~W for a, W in zip(inner, w)]
        if serial:
            assert all(np.array_equal(D & ~N, M) for D, N, M in zip(old, new, m))
        assert all(not np.any(M & ~U) for M, U in zip(m, free))
        for i, j in combinations(range(4), 2):
            touched = np.logical_or.reduce(sides(free, i, j))
            enclosed = np.logical_and.reduce(sides(d, i, j))
            assert not np.any(touched & ~enclosed)
            count += int(touched.sum())
        assert all(not np.any(f & full(c[0] == n//2-1)) for f in free[1:])
        return m, d, free

    for j in range(4):
        old, new = C(j), C(j+1)
        cover = [a.copy() for a in new]
        boxes = []
        for s in combinations((1, 2, 3), j):
            v = [a for a in (1, 2, 3) if a not in s]
            m, d, free = box(old, new, v, (0,)+s, j+2)
            for d2, f2 in boxes:
                assert not any(np.any(x & y) for x, y in zip(d, f2))
                assert not any(np.any(x & y) for x, y in zip(d2, free))
            boxes.append((d, free))
            for i in range(4):
                cover[i] |= m[i]
        assert not any(np.any(x & ~y) for x, y in zip(old, cover))
    if q == 1:
        old = C(0)
        for j in range(1, 4):
            new = edges(np.logical_and.reduce([full(x <= j+1) for x in c[:j+1]]))
            box(old, new, (j,), tuple(range(j)), j+1, True)
            old = new
    return count


def points(q):
    return np.array([(0,)*i+(1,)+v for i in range(4)
                     for v in product(range(q), repeat=3-i)], dtype=np.int64)


def flags(q):
    p = points(q)
    n, d = len(p), q*q+q+1
    K = ((p @ p.T) % q == 0).astype(np.int64)
    assert n == q*d+1
    assert np.all(K @ K.T == (d-q-1)*np.eye(n, dtype=int)+(q+1))
    N = d+(d-1)*(q+1)
    good = bad = trials = 0
    colors = np.zeros(q+1, dtype=np.int64)
    for i, j in zip(*np.nonzero(K)):
        u, a = p[i], p[j]
        kk = np.flatnonzero(K[:, j])
        ll = np.flatnonzero(K[i])
        x = K[np.ix_(kk, ll)]
        reg = x * ((kk != i)[:, None] & (ll != j)[None, :])
        assert x.sum() == N and reg.sum() == q*q*(q+1)
        trials += N
        z = (u[0]*p[kk, 1:3]-np.outer(p[kk, 0], u[1:3])) % q
        col = np.array([q if b and not a0 else -1 if not a0 else
                        int(b)*pow(int(a0), -1, q) % q for a0, b in z])
        inside = col >= 0
        colors += np.bincount(col[inside], weights=reg.sum(1)[inside],
                              minlength=q+1).astype(int)
        if u[0] and a[-1]:
            good += 1
            assert np.all(np.bincount(col[inside], minlength=q+1) == q)
            # Every non-hub l meets j in exactly one line, recovered from k.
            per = reg.T @ np.eye(q+1, dtype=int)[col]
            assert np.all(per.max(axis=1)[ll != j] == q)
            if good == 1:
                op = x/np.sqrt(np.outer(x.sum(1), x.sum(0)))
                sv = np.linalg.svd(op, compute_uv=False)
                assert np.max(abs(sv[1:q+1]-q/(q+1))) < 3.e-14
        else:
            bad += 1
    assert np.ptp(colors) == 0 and good+bad == n*d and bad <= 2*d*d
    # Positive perturbation by q^-20 via integer Gram.
    a = q**20
    row = d*a*a+n-d
    off = (q+1)*a*a+2*(d-q-1)*a+n-2*d+q+1
    trace = n*(row*row+(n-1)*off*off)
    assert 0 < trace-trials*a**4 <= n**4*a**3
    return trials, good, bad

def normmat(j):
    sel = j.sum(axis=1) > 0
    rows = j[sel][:, j.sum(axis=0) > 0]
    return rows/np.sqrt(np.outer(rows.sum(axis=1), rows.sum(axis=0)))


def spec(j):
    return np.linalg.svd(normmat(j), compute_uv=False)


def audit():
    rng = np.random.default_rng(141)
    checks = 0
    nontrivial = 0
    for m, sharp in product([3, 5, 9, 16], [0, 1, 2]):
        # M -> E -> V. Test two transitions with positive (and sharp) weights.
        for _ in range(32):
            raw = rng.integers(1, 10, (m+2, m+1)) / 10
            gv = rng.integers(1, 10, (m+1, m)) / 10
            if sharp:
                gain = [0, 80, 1000000][sharp]
                raw += np.eye(m+2, m+1)*gain
                gv += np.eye(m+1, m)*gain
            raw /= raw.sum()
            gv /= gv.sum(axis=1, keepdims=True)
            law = raw @ gv
            s = spec(raw)
            assert (spec(law)**2).sum() <= (s[:m]**2).sum()+1.e-11
            q = law.sum(axis=0)
            p = law/law.sum(1, keepdims=True)
            for R, eta in [(1.5, .3), (2.4, .2), (4., .18)]:
                hits = p >= R*q[None, :]
                t = np.minimum(eta*R*q, 1.)
                assert (hits @ t).max() <= eta+1e-11
                for trial in range(5):
                    # Exact integration in y for this fixed vector a.
                    a = rng.random(m)
                    cuts = np.unique(np.r_[0., 1., a, (a+t) % 1.])
                    zall = wrong = fee = 0.
                    lam, r = .04, 1
                    for l, h in zip(cuts, cuts[1:]):
                        y = (l+h)/2
                        active = (y-a) % 1 < t
                        alive = hits & active[None, :]
                        f = alive.sum(1) == 1
                        if not f.any():
                            continue
                        g = gv @ (active/t)
                        sel = (raw*f[:, None])*g[None, :]
                        Z = sel.sum()
                        assert Z > 0
                        tab = (law * f[:, None])*(active/t)[None, :]
                        assert abs(tab.sum()-Z) <= 1.e-11
                        dec = (alive*f[:, None]).T @ tab
                        err = dec.sum()-np.trace(dec)
                        diag = np.diag(dec)
                        good = ((diag > 0) & (diag >= (1-lam/4)*np.maximum(
                            dec.sum(1), dec.sum(0))))
                        rank = int((spec(sel) >= 1-lam-1.e-12).sum())
                        assert good.sum() <= rank
                        assert dec[:, ~good].sum() <= 8*err/lam+1.e-9
                        assert dec[:, good].sum() <= rank/(eta*R)+1.e-11
                        zall += (h-l)*Z
                        wrong += (h-l)*err
                        fee += (h-l)*Z*(rank > r)
                        checks += 1
                    assert zall <= 1+1.e-11
                    assert zall <= fee+r/(eta*R)+8*wrong/lam+1.e-10
                    nontrivial += int(fee > .001)
                # Integrate random independent origins exactly by independence.
                active_other = (1.-hits*t).prod(axis=1, keepdims=True)
                pr_good = (law*hits*active_other /
                           np.where(hits, 1.-t, 1.)).sum()
                pr_wrong = (law*(~hits)*(
                    active_other*(hits*t/(1.-t)).sum(1, keepdims=True))).sum()
                assert pr_good >= (1.-eta)*law[hits].sum()-1.e-11
                assert 0 <= pr_wrong <= eta+1.e-11
    assert nontrivial > 0
    return checks, nontrivial


def posterior():
    total = 0
    for k in [2, 3, 4, 5]:
        for st in range(20):
            def val(i, j, h):
                return 1+(st+3*i+7*i*j+5*j*j+11*h) % 13
            # C fixed. Weights b[e,v] times M-kernel A[e,m]. Reused V only.
            den = sum(val(e, v, 1) for e, v in product(range(k), repeat=2))
            b = [[F(val(e, v, 1), den) for v in range(k)] for e in range(k)]
            K = [[F(val(e, j, 2), sum(val(e, h, 2) for h in range(k)))
                  for j in range(k)] for e in range(k)]
            q = [sum(row[v] for row in b) for v in range(k)]
            G = [F(val(j, st, 0), sum(val(h, st, 0) for h in range(k)))
                 for j in range(k)]
            # Deliberately compute the previous posterior on a smaller record.
            den0 = [sum(b[e][v]*K[e][j] for e, v, j in product(range(k), repeat=3)
                        if j % 2 == t) for t in range(2)]
            old = [[sum(b[e][v]*K[e][j] for e, j in product(range(k), repeat=2)
                        if j % 2 == t)/den0[t] for v in range(k)] for t in range(2)]
            assert sum(b[e][v]*K[e][j]*old[j % 2][v]*G[j]/(q[v]*K[e][j])
                       for e, v, j in product(range(k), repeat=3)) == 1
            total += k**3
    return total


if __name__ == "__main__":
    assert __debug__
    for p, q in [(14, 1), (16, 1), (18, 1), (12, 2)]:
        print("FA12-13 plaquettes", p, q, grid(p, q, (3, 0, 6, 5)))
    for q in [2, 3, 5]:
        print("FG4-7 regular and exceptional flags", q, flags(q))
    print("FA5 rational terms", posterior())
    print("FA17-20 intervals and positive rank events", audit())
