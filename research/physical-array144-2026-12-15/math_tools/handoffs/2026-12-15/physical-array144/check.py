"""Small finite checks for AR. No Wilson data, files or network are used."""
from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import exp, log, comb
from random import Random
from collections import defaultdict
import numpy as np

seed = Random(14413)
rng = np.random.default_rng(142144)
B = (0, 1)
bits = lambda n: tuple(product(B, repeat=n))


def normalized(a):
    return [F(i, sum(a)) for i in a]


def trials(n):
    return normalized([seed.randint(1, 41) for _ in range(n)])


def multiply(a):
    y = F(1)
    for x in a:
        y *= x
    return y


def selection():
    # Three rooms after conditioning on W and C. First two form a kept
    # subtree, the last one is a singleton. K given E is local.
    nchecks = 0
    for rep in range(20):
        child = trials(4)
        singleton = trials(2)
        kernels = [[trials(2) for _ in B] for _ in range(3)]
        prior = {e: child[2*e[0]+e[1]]*singleton[e[2]] for e in bits(3)}
        pred = [[sum(prior[e]*kernels[i][e[i]][m] for e in prior)
                 for m in B] for i in range(3)]
        data = []
        for e, m in product(bits(3), repeat=2):
            k = [kernels[i][e[i]][m[i]] for i in range(3)]
            # Positive real score, truncated at an integer multiplier.
            scale = [min(4, max(1, int(k[i]/pred[i][m[i]]))) for i in range(3)]
            a = prior[e]*multiply(k)
            data.append((e, m, k, a, scale))
        assert sum(row[3] for row in data) == 1
        # Release exactly one coordinate selected by a score. Some omitted
        # columns have conditional zeros. Check the sign of the correction.
        winners = defaultdict(F)
        conditional = defaultdict(F)
        for e, m, k, a, scale in data:
            t = max(range(3), key=lambda i: (scale[i], k[i], -i))
            z = (t, e, m[:t]+m[t+1:])
            winners[z] += a
            conditional[z, m[t]] += a
        for z, pz in winners.items():
            t, e, other = z
            correction = sum(conditional[z, i]/pz * kernels[t][e[t]][i]
                             / (conditional[z, i]/pz) for i in B if conditional[z, i])
            assert 0 < correction <= 1
            nchecks += 1
        for length in (1, 2, 3):
            for A in combinations(range(3), length):
                factors = defaultdict(F)
                denominators = defaultdict(F)
                forecast = {}
                for e, m, k, a, scale in data:
                    z = tuple((e[i], m[i]) for i in range(3) if i not in A)
                    if z not in forecast:
                        forecast[z] = dict(zip(bits(length), trials(2**length)))
                    ratio = forecast[z][tuple(m[i] for i in A)]/multiply(k[i] for i in A)
                    if 2 in A:
                        ratio *= scale[2]
                    factors[z] += ratio*a
                    denominators[z] += a
                for z in factors:
                    assert factors[z] <= denominators[z]*(1+(2 in A))
                    nchecks += 1
        # An online rule always opens 2 first.  It then queries 0 or 1,
        # using all information from the first room.  Optional stop.
        total = 0
        for e, m, k, a, scale in data:
            weight = (F(5, 6) if m[2] else F(1, 6))*scale[2]/(2*k[2])
            if m[2] != e[2]:
                i = e[2]
                weight *= (F(2, 7) if m[i] else F(5, 7))/k[i]
            total += a*weight
        assert total <= 1
        nchecks += 1
    # Looking at all answers first breaks a free choice of one location.
    # Uniform M, predictor a point mass on 1, choose any 1 if possible.
    win = sum(F(2, 8) for row in bits(3) if 1 in row)
    assert win == F(7, 4) > 1
    return nchecks


def stopping():
    # Nodes use different laws on a fixed list of leaf coordinates.
    checks = 0
    for trial in range(40):
        laws = {(d, a): dict(zip(bits(8 >> d), trials(2**(8 >> d))))
                for d in range(4) for a in range(2**d)}
        tv = {}
        local_bad = {}
        threshold = F(9+trial, 4)
        for d in range(3):
            for a in range(2**d):
                law = laws[d, a]
                k = 4 >> d
                left, right = [laws[d+1, 2*a+i] for i in B]
                local_bad[d, a] = sum(p for x, p in law.items()
                                      if p > threshold*left[x[:k]]*right[x[k:]])
                for i, target in enumerate((left, right)):
                    q = defaultdict(F)
                    for x, p in law.items():
                        q[x[i*k:(i+1)*k]] += p
                    tv[d+1, 2*a+i] = sum(abs(q[y]-target[y]) for y in q)/2
        prob = [F(0)]*8
        for z, p in laws[0, 0].items():
            density = F(1)
            keep = F(1)
            stack = [(0, 0, z)]
            while stack:
                d, a, x = stack.pop()
                val = laws[d, a][x]
                if d == 3:
                    keep *= val
                    continue
                y = len(x)//2
                r = val/(laws[d+1, 2*a][x[:y]]*laws[d+1, 2*a+1][x[y:]])
                if r > threshold:
                    keep *= val
                    for i in range(a*len(x), (a+1)*len(x)):
                        prob[i] += p
                    continue
                density *= r
                stack += [(d+1, 2*a, x[:y]), (d+1, 2*a+1, x[y:])]
            assert density*keep == p
            checks += 1
        for i in range(8):
            err = sum(local_bad[d, i >> (3-d)] for d in range(3))
            err += sum(tv[d, i >> (3-d)] for d in (1, 2))
            assert prob[i] <= err
            checks += 1
    return checks

def spectral():
    checks = 0
    for m in (2, 5, 11):
        for r in (3, 7, 23):
            for _ in range(30):
                # Symmetric joint law for the two measured sheets.
                a = rng.lognormal(0, 1, size=(r, m))
                a /= a.sum()
                s = a.sum(1)
                v = a/s[:, None]
                pi = a.sum(0)
                g = np.sqrt(s)[:, None]*v
                w = (g*g).sum(0)
                result = g @ np.diag(1/pi) @ g.T
                assert np.linalg.eigvalsh(result)[-1] <= 1+1e-12
                c = rng.random((r, r))
                c /= c.sum(1)[:, None]
                joint = c*s[:, None]
                t = joint/np.sqrt(s[:, None]*joint.sum(0)[None, :])
                D = t @ t.T
                eig = np.linalg.eigvalsh(D)[::-1]
                d = ((g-D @ g)*g).sum(0)/w
                for p in (1, 2, 4, 16):
                    total = (eig[:m]**p).sum()+m*exp(-p)
                    assert np.dot(w/pi, np.exp(-2*p*d)) <= total+2e-11
                    lhs = np.dot(w, np.maximum(-np.log(w*total), 0))
                    assert lhs <= 2*p*w @ d+1-w.sum()+exp(-1)+1e-13
                    checks += 1
                # AR36, including truncated rank approximants with signs.
                x, sv, y = np.linalg.svd(joint, full_matrices=False)
                root = np.linalg.svd(np.sqrt(joint), compute_uv=False)
                ratio = joint/(s[:, None]*joint.sum(0)[None, :])
                for q in (1, 2):
                    est = (x[:, :q]*sv[:q]) @ y[:q]
                    for cap in (1.5, 4.5, 10.5):
                        lo = joint[ratio < cap].sum()
                        assert (root[:q]**2).sum() <= (lo**0.5+(q/cap)**0.5)**2+1e-12
                        assert abs(est-joint).sum() >= 1-lo-2*q/cap-1e-12
                        checks += 1
    # A diffuse diagonal plus a positive background makes the rank test active.
    for m in (32, 64, 128):
        law = .96*np.eye(m)/m+.04/m**2
        root = np.linalg.svd(np.sqrt(law), compute_uv=False)
        for d in (1, 2, 4):
            q = law[(m*m*law) < .9*m].sum()
            assert sum(root[:d]**2) <= (q**.5+(d/(.9*m))**.5)**2 < 1
            assert abs(law-1/m**2).sum() >= 1-q-2*d/(.9*m) > 0
            checks += 1
    return checks


def penalties():
    # Grouped product mixtures, y vs y+dy.  Even the first variation is absent.
    count = 0
    for dim in (2, 3, 4, 5):
        for b in (2, 3, 4):
            for _ in range(8):
                weights = np.array(list(map(float, trials(4))))
                components = np.array([list(map(float, trials(dim))) for _ in range(4)])
                base = weights @ components
                variation = .5*abs(components-base).sum(1)
                first = sum(weights[j]*(components[j]-base) for j in range(4))
                assert abs(first).sum() < 1e-13
                def tensor(x):
                    z = x
                    for __ in range(b-1):
                        z = np.kron(z, x)
                    return z
                diff = .5*abs(sum(weights[j]*tensor(components[j])
                                  for j in range(4))-tensor(base)).sum()
                assert diff <= .5*(3**b-1-2*b)*(weights @ (variation**2))+1e-13
                # AR29 in both directions
                for row in components:
                    tv = .5*abs(row-base).sum()
                    for a in (.1, 1, 20):
                        assert row @ np.clip(np.log(row/base), 0, a) <= a*tv/(1-exp(-a))+1e-12
                        assert row @ np.maximum(np.log(base/row), 0) <= tv+1e-12
                        count += 1
    return count


def matching():
    n = 4
    cases = 0
    v = np.array(list(permutations(range(n))))
    for _ in range(45):
        rows = rng.integers(0, 9, size=(4, n))
        scores = (rows[0]+rows[1][v][:, None, None, :]+rows[2][v][None, :, None, :]
                  +rows[3][v][None, None, :, :])
        price = float(seed.randint(8, 24))
        # Delete the single worst row after deciding the permutations.
        z = np.exp(-np.sort(scores, axis=-1)[..., 1:]/4).sum(-1)
        witness = scores[np.unravel_index(z.argmin(), z.shape)]
        A = 1+exp(price/4)*float(z.min())/n
        deficits = np.maximum(0, price-witness)
        for s in range(1, n+1):
            for subset in combinations(range(n), s):
                assert sum(deficits[list(subset)]) <= 4*s*log(n*A/s)+price+1e-11
                assert log(comb(n, s)) <= s*(1+log(n/s))
                cases += 1
    return cases


if __name__ == "__main__":
    print("联合预测及选后积分", selection())
    print("八叶异律截树和固定路径", stopping())
    print("往返谱及有符号阵", spectral())
    print("分组、截断密度比", penalties())
    print("配行与选批", matching())
    print("AR 小表检验通过")
