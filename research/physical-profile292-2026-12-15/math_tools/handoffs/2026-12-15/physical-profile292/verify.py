"""Independent finite checks for PI292 and the two PV notes. No network or writes."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import exp, expm1, log, prod, sqrt
import numpy as np


def close(x, y, tol=2e-11):
    assert abs(x - y) <= tol * max(1, abs(x), abs(y)), (x, y)


def entropy(ps):
    return -sum(float(p) * log(float(p)) for p in ps if p > 0)


def mi(p):
    return entropy(p.sum(0)) + entropy(p.sum(1)) - entropy(p.flat)


def integer_cycle():
    # Active sector reset, base weight M*I+1. Inactive sectors stay constant.
    # Use all positions, including interior points of two-step label intervals.
    cases, n, m = 0, 8, 3
    w = np.eye(m, dtype=object) * m + np.ones((m, m), dtype=object)
    power = [np.linalg.matrix_power(w, d) for d in range(n + 1)]
    total = Counter()
    num = Counter()
    for x in product(range(m), repeat=n):
        wt = prod(w[x[i - 1], x[i]] for i in range(n))
        kind = x[0] if len(set(x[::2])) == 1 else -1
        total[kind] += wt
        for left in range(n):
            for d in range(1, n // 2 + 1):
                right = (left + d) % n
                num[left, right, kind, x[left], x[right]] += wt
    assert sum(total.values()) == np.trace(power[n])
    assert total[-1] == (m - 1) * m**n + (2*m)**n - m * (m*m + 3*m)**(n//2)
    for left in range(n):
        for d in range(1, n//2 + 1):
            right = (left + d) % n
            for a, b in product(range(m), repeat=2):
                full = power[d][a, b] * power[n - d][b, a]
                sub = []
                for label in range(m):
                    pinned = {j: label for j in range(0, n, 2)}
                    clash = any(pinned.get(j, t) != t for j, t in ((left, a), (right, b)))
                    pinned.update({left: a, right: b})
                    order = sorted(pinned)
                    restricted = 0 if clash else prod(
                        power[(v - order[i-1]) % n][pinned[order[i-1]], pinned[v]]
                        for i, v in enumerate(order))
                    assert num[left, right, label, a, b] == restricted
                    sub.append(restricted)
                    cases += 1
                assert full - sum(sub) == num[left, right, -1, a, b]
                cases += 1
    print("PI2/PI5/PI10 integer off-grid rows", cases,
          "empty mass", Fraction(total[-1], sum(total.values())))


def reset_curve():
    # Model parameters bT=log N. N cancels against the active denominator.
    worst = []
    for k in (20, 45, 80, 150):
        n, m = 2**k, 2**(k//2)
        a0 = k * log(2) / 65536
        excess = m * expm1(65536 * np.log1p(expm1(a0)/m))
        delta = []
        for r in list(range(1, 32769, 127)) + [32768]:
            t = a0*r
            f, h = expm1(t), expm1((65536 - r)*a0)
            same = (f + h + f*h/m - excess)/(n-1-excess)
            assert 0 <= same <= 1
            val = same*log(m*same) + (1-same)*log(m*(1-same)/(m-1))
            asym = exp(-t)*log(m)-entropy([exp(-t), -expm1(-t)])
            delta.append(abs(val-asym)/log(n))
        worst.append(max(delta))
    assert all(y < x for x, y in zip(worst[:2], worst[1:3]))
    print("PI2/PI44 sampled max normalized errors", *(f"{v:.4g}" for v in worst))
    # Positive-width arms: calibration alone does not imply I<=log X.
    n = 100
    F = lambda t: n + expm1(t)
    D = lambda t: 1 + expm1(t)/n
    def mean(t):
        p = n*D(t)*D(1-t)/F(1)
        return p*log(D(t))+(1-p)*log(expm1(t)/n)
    surplus = log(F(1)) + 2*(mean(.1)-mean(.6)) - log(F(1)**2/F(2))
    assert surplus > 0.047
    print("PV3 check, positive-width reset arms I-log X", f"{surplus:.9f}")


def axis():
    # S common, Jt sorted multiset of iid private observations, remaining
    # axes independent multisets with the same entropy. U_i=(S, private_i).
    tables = 0
    for alphabet in (2, 3, 7, 19):
        for r in (2, 3, 4):
            rows = Counter()
            for word in product(range(alphabet), repeat=r):
                rows[tuple(sorted(word)), word[0]] += 1
            total = sum(rows.values())
            proj = Counter()
            for (label, v), weight in rows.items():
                proj[label] += weight
            h = entropy(v/total for v in proj.values())
            gap = entropy(v/total for v in rows.values()) - log(alphabet)
            assert h <= gap*r/(r-1) + 1e-11
            assert gap + 3*h <= 7*gap + 1e-11
            # PI47 lower for U_i sharing one fair bit; upper exact here.
            tc = (r-1)*log(2)
            assert (r-1)*(h + log(2)) - r*gap <= tc + 1e-11
            close(tc, (r-1)*(h + log(2) - h))
            tables += 1
    print("PI46/47 exchangeable tables", tables)


def posterior_tests():
    # Nonuniform priors and non-product real law P with the same marginals.
    gen = np.random.default_rng(292)
    cases = 0
    for m, dim, cap in product((3, 8, 19), (2, 7, 21), (2., 4.)):
        for _ in range(25):
            x = m + .125
            prob = gen.uniform(.75, 1.25, m)
            prob /= prob.sum()
            a, b = [gen.dirichlet(np.full(dim, .3), size=m) for _ in range(2)]
            Q = (a.T * prob) @ b
            R = Q.sum(1)[:, None] * Q.sum(0)[None, :]
            P = .97 * Q + .03 * R
            p = a * prob[:, None]
            post = p / p.sum(0)
            reduced = np.sum(p * np.minimum(-np.log(post), cap/2))
            lq = np.log(x*R/Q)
            lp = np.log(x*R/P)
            central = np.sum(Q * np.minimum(lq, cap))
            bound = reduced + log(x) - entropy(prob)
            assert central >= bound - 1e-12
            for lo in (-1., 0.):
                target = np.sum(P*np.clip(lp, lo, cap))
                assert target >= central - (cap+2)*np.abs(P-Q).sum() - 1e-12
            u, v = gen.dirichlet(np.ones(dim)), gen.dirichlet(np.ones(dim))
            mark = max(x, np.max(P/(u[:, None]*v[None, :])))
            d = log(mark) - mi(P)
            tail = np.sum(P*np.maximum(-lp-1, 0))
            assert tail <= 2*d + log(mark/x) + 1e-12
            cases += 1
    # Ratios close to the clip break and rare cells including exact zeros.
    slope = 0.
    for H in (.1, 1., 3., 19.):
        for lo in (-1., 0.):
            z = np.geomspace(1e-20, 1e6, 2000)
            f = z*np.clip(np.log(16/z), lo, H)
            s = np.max(np.abs(np.diff(f)/np.diff(z)))
            assert s <= H+2+1e-7
            slope = max(slope, s)
    print("PV8/PI45 nonuniform channels", cases, "max clipped slope", f"{slope:.5f}")


def half_moment():
    # Calibrate a nonuniform, strictly positive semigroup on integer slices.
    gen = np.random.default_rng(13292)
    cases = 0
    worst = 0.
    for dim, n, rep in product((3, 5, 8), (8, 12, 16), range(9)):
        raw = gen.uniform(0., 1., size=(dim, dim))
        w = raw@raw.T + (1+rep)*np.eye(dim)
        w /= np.linalg.eigvalsh(w)[-1]
        f = lambda j: np.trace(np.linalg.matrix_power(w, j))
        w *= (f(n)/f(2*n))**(1/n)
        X = f(n)
        close(f(2*n), X)
        T = np.linalg.matrix_power(w, n//2)
        for g in range(1, n//2):
            h = n//2 - g
            u = np.linalg.matrix_power(w, g)
            v = np.linalg.matrix_power(w, h)
            t = u[:, None, :]*v[None, :, :]
            P = T[:, :, None]*t/X
            close(P.sum(), 1)
            R = P.sum(2)[:, :, None]*P.sum((0, 1))[None, None, :]
            val = np.sum(P*np.sqrt(P/(X*R)))
            mid = np.sum(np.sqrt(np.diag(u@u)*np.diag(v@v)))/X
            cap = sqrt(f(2*g)*f(2*h))/X
            assert val <= mid+1e-12 and mid <= cap+1e-12
            table = np.zeros((dim, 2))
            a, b, c = np.indices(P.shape)
            np.add.at(table, ((a+b)%dim, c%2), P)
            ratio = table / np.outer(table.sum(1), table.sum(0))
            lost = np.sum(table*np.sqrt(ratio/X))
            assert lost <= val+1e-12
            worst = max(worst, val/cap)
            cases += 1
    z = np.linspace(-150, 120, 10000)
    assert np.all(np.maximum(z-1, 0) <= 2*(np.expm1(z/2)-z/2)+1e-12)
    print("PV13 calibrated half-arm/slice checks", cases,
          "max ratio to bound", f"{worst:.7f}")


def swap():
    # Average top-layer vector under all independent pair flips using
    # integer arithmetic. Check the cross terms, then perturb one atom.
    gen = np.random.default_rng(9292)
    count = 0
    for k in range(2, 10):
        d = gen.integers(-7, 8, size=(k, 5))
        first = sum(int(d[i]@d[i]) for i in range(k))
        values = []
        for flip in product((-1, 1), repeat=k):
            diff = np.array(flip) @ d
            values.append(int(diff@diff))
        assert sum(values) == 2**k*first
        count += len(values)
        h = 17
        lhs = Fraction(sum(values) + h*values[0], (len(values)+h)*k*k)
        rhs = Fraction(first, k*k) + Fraction(h*5*7**2, len(values)+h)
        assert lhs <= rhs
    print("PV5 exact pair-flip checks", count)


def finite_update():
    # Two disjoint arrays of three reads, a hidden 4-state G, independently
    # erased sites. Empty branch also has the erasure law. Every update keeps
    # one full array; weights need not be equal. Build the spectral witness
    # on all 320 states in the normalized indicator basis.
    m = 4
    k = 3
    L = log(m)
    rows = [(g, mask) for g in range(-1, m)
            for mask in product((0, 1), repeat=2*k)]
    cases = 0
    for keep in (.43, .88):
        hidden = np.array([g for g, mask in rows])
        p = np.array([(.5 if g < 0 else .5/m) *
                      keep**sum(mask)*(1-keep)**(2*k-sum(mask)) for g, mask in rows])
        close(sum(p), 1)
        reads = np.array([[0 if not ok else g+2 for ok in mask] for g, mask in rows])
        prior = np.bincount(reads[:, 0], weights=p, minlength=m+2)
        ratio = np.zeros((m, m+2))
        for i in range(m):
            mask = hidden == i
            ratio[i] = np.bincount(reads[mask, 0], weights=p[mask], minlength=m+2)
            ratio[i] /= p[mask].sum()*prior
        assert np.max(np.abs(ratio @ prior - 1)) < 2e-13
        for alpha in (.3, .9):
            for weight in (.3, .5):
                weights = (weight, 1-weight)
                gamma = min(weights)
                xi = .4*gamma
                limit = exp(alpha*L)
                a0 = alpha
                idx = hidden >= 0
                # Given G>=0, the true posterior reveals its label iff kept.
                a = np.where(idx, keep, 0.)
                b = a.copy()
                g2 = np.where(idx, np.minimum(2*a/a0, b), 0.)
                scale = p@g2
                obs = np.zeros((len(p), len(p)))
                trans = obs.copy()
                err = 0.
                for s, w in enumerate(weights):
                    table = reads[:, k*s:k*(s+1)]
                    _, uid = np.unique(table, axis=0, return_inverse=True)
                    uid = uid.ravel()
                    marginal = np.bincount(uid, weights=p)
                    sq = np.sqrt(p / marginal[uid])
                    trans += w * (uid[:, None] == uid[None, :]) * np.outer(sq, sq)
                    A = np.clip((np.log(marginal[uid])-np.log(prior[table]).sum(1))/(k*L), 0, 1)
                    anyhit = ratio.max(0)[table] >= limit
                    B = anyhit.mean(1)
                    h2 = np.minimum(2*A/a0, B)
                    err += w*(p @ np.abs(h2-g2))
                    for r, i in product(range(k), range(m)):
                        atom = (~anyhit[:, :r].any(1)) & (ratio[i, table[:, r]] >= limit)
                        assert p[atom].sum() <= 1/limit+1e-12
                        v = np.sqrt(h2*p)*atom
                        obs += w*np.outer(v, v)
                lam = np.linalg.eigvalsh(trans)
                rank = (lam > gamma-xi).sum()
                close(lam[-1], 1)
                assert np.linalg.eigvalsh(obs)[-1] <= 1/limit+1e-12
                tr = np.trace(obs)
                pair = (trans*obs).sum()
                assert abs(tr-scale) <= err+1e-12
                assert pair >= gamma*scale-err-1e-12
                assert pair <= (gamma-xi)*tr+rank/limit+1e-11
                assert xi*.5*keep <= rank/limit+(1+gamma-xi)*err+1e-11
                cases += 1
    print("PI61/62 and PV12 true conditional updates", cases, "states", len(rows))


def uneven():
    # G uniform, 1/4 singleton classes + one large class. On the empty
    # half, Y=0. Resampling conditional on the class has rank m/4+2.
    for power in (8, 16, 32, 64):
        x = 2**power
        r = x//4 + 2
        mean = .25 + .75*log(4/3)/log(x)
        rankexp = log(r)/log(x)
        assert rankexp > mean and r >= x/4
        print(f"PV9 finite split log2X={power:2d} mean={mean:.6f} "
              f"upper-tail exponent=1 rank exponent={rankexp:.6f}")


if __name__ == "__main__":
    integer_cycle()
    reset_curve()
    axis()
    posterior_tests()
    half_moment()
    swap()
    finite_update()
    uneven()
    print("Finite checks passed. No Wilson asymptotic assumptions tested.")
