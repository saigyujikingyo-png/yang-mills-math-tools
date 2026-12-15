"""Deterministic finite checks for the closed-band comparison. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, fsum, lcm, log, prod


K = 5
T = ((501, 1, 2), (1, 101, 200), (2, 200, 401))
assert len(set(map(sum, T))) == 3


def jump(x, y, d):
    # Summing the two possible keys yields 4 T(x,y).
    a = 1 + (x == 2) + (y == 2)
    return T[x][y] * (a if d else 4 - a)


def fields():
    for x in product(range(3), repeat=K):
        for d in product(range(2), repeat=K):
            w = prod(jump(x[i - 1], x[i], d[i - 1]) for i in range(K))
            yield x, d, (x.count(2), sum(d)), w


rows = list(fields())
true = [w for x, d, v, w in rows]
V = [v for x, d, v, w in rows]
U = [int(x[0] != 0) for x, d, v, w in rows]
m = len(set(V))
total = sum(true)
marginal = Counter()
for x, d, v, w in rows:
    marginal[x[0]] += w
pi = (F(1),) + tuple(F(marginal[s], marginal[1] + marginal[2]) for s in (1, 2))


def synthesize(points):
    # Reweight only the selected endpoint marginal. Retain every conditional bridge.
    keys = [tuple(x[i] for i in points) for x, d, v, w in rows]
    mass = Counter()
    for key, w in zip(keys, true):
        mass[key] += w
    change = {}
    for key, weight in mass.items():
        same = len({s != 0 for s in key}) == 1
        target = prod(pi[s] for s in key) / 2 if same else F(0)
        change[key] = target / weight
    scale = lcm(*(r.denominator for r in change.values()))
    factors = {key: int(scale * r) for key, r in change.items()}
    model = [w * factors[key] for key, w in zip(keys, true)]
    assert sum(model) == scale
    tv2 = sum(abs(p * scale - q * total) for p, q in zip(true, model))
    assert tv2 == sum(w * abs(scale - total * factors[e]) for e, w in mass.items())
    return model, F(tv2, 2 * total * scale)


def closed(i, n):
    return [(x[i:i+n], d[i:i+n-1]) for x, d, v, w in rows]


def independent(weights, a, b, c):
    wc, wac, wbc, wabc = (Counter() for _ in range(4))
    for w, x, y, z in zip(weights, a, b, c):
        if w:
            wc[z] += w
            wac[x, z] += w
            wbc[y, z] += w
            wabc[x, y, z] += w
    # The right-hand side also sums to total mass, so support checks suffice.
    return all(w * wc[z] == wac[x, z] * wbc[y, z] for (x, y, z), w in wabc.items())


def loss(weights, observed):
    by, joint = Counter(), Counter()
    for w, o, v in zip(weights, observed, V):
        if w:
            by[o] += w
            joint[o, v] += w
    s = sum(weights)
    return (fsum((w/s) * log(by[o]/w) for (o, v), w in joint.items()),
            fsum((w/s) * (1 - w/by[o]) for (o, v), w in joint.items()))


def errors(e):
    p = float(e)
    assert 0 < p < 0.5
    return p * log(m/p) - (1-p) * log(1-p), 2*p


def compare_bands():
    obs = [U] + [closed(0, n) for n in range(1, K+1)]
    L = [loss(true, o) for o in obs]
    full, eps = synthesize(range(K))
    model_L = [loss(full, o) for o in obs]
    eta = F(0)
    for n in range(1, K):
        start = min(n, K-n)
        a, b = obs[n], closed(start, n)
        c = U if 2*n <= K else closed(start, 2*n-K)
        points = sorted({0, n-1, start, start+n-1})
        model, e = synthesize(points)
        eta = max(e, eta)
        assert independent(model, a, b, c)
        assert not independent(true, a, b, c)
        la, lb, lc, lab = [loss(model, o) for o in (a, b, c, list(zip(a, b)))]
        low, high = max(0, 2*n-K), min(K, 2*n)
        for j in (0, 1):
            assert la[j] + lb[j] + 1e-12 >= lc[j] + lab[j]
            assert 2*L[n][j] + 4*errors(e)[j] + 1e-12 >= L[low][j] + L[high][j]
    assert 0 < eta < eps
    for n in range(1, K+1):
        t = n/K
        for j in (0, 1):
            assert model_L[n][j] + 1e-12 >= (1-t)*model_L[0][j]
            assert L[n][j] + (2-t)*errors(eps)[j] + 1e-12 >= (1-t)*L[0][j]
            assert L[n][j] + 4*errors(eta)[j] + 1e-12 >= (1-t)*L[0][j] + t*L[K][j]
    print(f"fields={len(rows)}, TV for used cuts <= {float(eta):.9g}, full TV={float(eps):.9g}")


def binomial(d, p):
    pmf = [comb(d, i) * p**i * (1-p)**(d-i) for i in range(d+1)]
    assert sum(pmf) == 1
    var = sum(w * (i - d*p)**2 for i, w in enumerate(pmf)) / K**2
    return var, -fsum(float(w) * log(float(w)) for w in pmf)


def equality():
    ratios = []
    for p in (F(1, 2), F(1, 100), F(1, 10**8), F(1, 10**24)):
        base, h = binomial(K, p)
        for n in range(1, K):
            risk, entropy = binomial(K-n, p)
            assert risk * K == (K-n) * base
            assert entropy * K > (K-n) * h
            if n == 2:
                ratios.append(entropy/h)
    assert ratios == sorted(ratios, reverse=True) and 0.6 < ratios[-1] < 0.61
    print("n=2, k=5, entropy ratios", [round(x, 7) for x in ratios], "limit 0.6")


def spacing():
    for M in range(6, 41):
        for k in range(M, 160):
            t = (k+M-1)//M
            N = k//t
            assert M <= 2*N and t <= k - (N-1)*t < 2*t and t*M >= k
            for span in range(k+1):
                n = 1 + (span+t-1)//t
                assert n*k <= span*N + 3*k
    print("nondividing spacings and band rounding passed")


if __name__ == "__main__":
    compare_bands()
    equality()
    spacing()

