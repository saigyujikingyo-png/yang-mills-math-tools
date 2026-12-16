"""Deterministic finite checks for CH, SG and NW. No production inputs."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, fsum, log, sqrt
from random import Random

rng = Random(160146)
bits = (0, 1)
def norm(w):
    total = sum(w.values())
    return {a: F(b, total) for a, b in w.items()}


def endpoint():
    n = 0
    for j in range(1, 81):
        m = j % 4 + 2
        p = norm({(a, b): (1 + (a == b) if j == 1 else rng.randint(1, 9))
                  for a, b in product(range(m), repeat=2)})
        for (a, b), w in p.items():
            r = sum(p[a, i] for i in range(m))*sum(p[i, b] for i in range(m))
            flows = sum(min(w*v, p[c, b]*p[a, d]) for (c, d), v in p.items())
            assert flows <= min(w, r)
            if j == 1 and (a, b) == (0, 1):
                assert w == F(1, 12) and flows < w < r
            n += 1
    return n


def sequence():
    # Non-nested C_i on five bits, where index 4 is the distant record.
    c = [(0, 1, 2), (1, 2, 3), (2, 3), (3,), ()]
    states = list(product(bits, repeat=5))
    read = lambda s, I: tuple(s[i] for i in I)
    n = 0
    for sample in range(10):
        law = norm({s: rng.randint(1, 49) for s in states})
        # For the 1st release, C1 is larger than C0 outside M1.
        forecast = []
        path = {(s, (), read(s, c[0])): w for s, w in law.items()}
        for i in range(4):
            active = [j for j in range(4) if j not in c[i+1]]
            old = sorted(set(c[i]) - set(c[i+1]))
            outer = c[i+1] + (4,)
            # True update conditional on outer, weight by reverse forecast.
            transition, g, prior = {}, {}, {}
            for s in states:
                key = read(s, outer)
                mark = key[:-1]
                if key not in transition:
                    transition[key] = norm({z: law[z] for z in states if read(z, outer) == key})
                if mark not in g:
                    raw = {}
                    for y in states:
                        if read(y, c[i+1]) == mark:
                            h = read(y, old)
                            raw[h] = raw.get(h, 0) + (law[y] if sample % 2 == 0 else
                                                     rng.randint(1, 13))
                    g[mark] = norm(raw)
                prior[key] = norm({r: sum(w for y, w in transition[key].items()
                                           if read(y, old) == r) for r in g[mark]})
            forecast.append((old, g))
            newer = defaultdict(F)
            for (s, marks, start), w in path.items():
                key = read(s, outer)
                r = read(s, old)
                weight = g[key[:-1]][r]/prior[key][r]
                for z, v in transition[key].items():
                    assert all(z[j] == s[j] for j in range(5) if j not in active)
                    newer[z, marks + (r,), start] += w * weight * v
            path = newer
        eta = defaultdict(F)
        for (s, marks, start), w in path.items():
            ratio = F(1)
            known = {}
            for i in reversed(range(4)):
                old, g = forecast[i]
                ratio *= g[tuple(known[j] for j in c[i+1])][marks[i]]
                known.update(zip(old, marks[i]))
            assert start == tuple(known[j] for j in c[0])
            assert w == ratio * law[s]
            eta[start] += w
            n += 1
        assert sum(path.values()) == 1
        if sample % 2 == 0:
            for z, v in eta.items():
                assert v == sum(w for s, w in law.items() if read(s, c[0]) == z)
    # Counterexample to dropping the output in CH22.
    for k in range(2, 51):
        q = F(k, k+1)
        costs = [F(0), F(0)]
        for u, v, h in product(bits, repeat=3):
            r = (q if u == v else 1-q)
            for i, h_new in enumerate((h, u)):
                costs[i] += r / 4 * int(h_new == u) / r
        assert costs == [1, 2]
    return n


def transitions():
    # q is a finite history ending in (z,lam). Its predecessor states are
    # summed out only after replacing the *last* z. Include interleaved steps.
    count = 0
    model = list(product(bits, repeat=2))
    for b in range(1, 4):
        for sample in range(3):
            action = {s: rng.randint(1, 9) for s in model}
            Q = {s: norm({t: rng.randint(1, 7) for t in model}) for s in model}
            def gen(history):
                x = F(1, len(model))
                for h, k in zip(history, history[1:]):
                    x *= Q[h][k]
                return x
            histories = list(product(model, repeat=b+1))
            for m in bits:
                f0, f1 = {}, {}
                for h in histories:
                    z, lam = h[-1]
                    r = h[:-1] + ((m, lam),)
                    for xi in bits:
                        f0[xi, h] = gen(h)*action[m, xi]
                        f1[xi, h] = gen(r)*action[z, xi]
                final = sum(gen(h) for h in histories if h[-1][0] == m)
                # Unnormalised change of measure; one sweep on xi at each step.
                mass, prev = norm(f0), f0
                for a in (F(1, 4), F(3, 5), F(1)):
                    step = {s: (1-a)*f0[s]+a*f1[s] for s in f0}
                    after = defaultdict(F)
                    for (xi, h), v in mass.items():
                        w = v*step[xi, h]/prev[xi, h]
                        for y, q in norm({y: step[y, h] for y in bits}).items():
                            after[y, h] += w*q
                    assert all(after[s] == step[s]/sum(action[m, j] for j in bits) for s in f0)
                    count += len(f0)
                    prev, mass = step, after
                for z, xi in model:
                    out = sum(v for (a, h), v in mass.items() if a == xi and h[-1][0] == z)
                    assert out == final*action[z, xi]/sum(action[m, j] for j in bits)
    return count

def cuts():
    # Arbitrary positive even sign weights, including genuine local factors.
    cases, orbits = 0, 0
    for n, nfree, kin in product(range(4, 8), range(3), range(1, 3)):
        if nfree+kin >= n:
            continue
        full = (1 << n)-1
        m = (1 << kin)-1
        free = ((1 << nfree)-1) << kin
        outside = full ^ m ^ free
        for rep in range(3):
            masks = rng.sample([sum(1 << j for j in J)
                                for J in combinations(range(n), min(3, n))], 4)
            factors = {q: {min(y, q^y): rng.randint(1, 12)
                            for y in range(full+1) if y & q == y} for q in masks}
            def f(s, q):
                return factors[q][min(s & q, (~s) & q)]
            weight = {}
            for s in range(full+1):
                w = 1
                for q in masks:
                    w *= f(s, q)
                weight[s] = w
            if rep == 0:
                common = {q: min(factors[q].values()) for q in masks}
                # Exact cost of sampling the active constraints, check the
                # master involution for every sign and active graph.
                sent = defaultdict(int)
                for s, w in weight.items():
                    all_mass = 0
                    for a in range(16):
                        acc, block = 1, m
                        for i, q in enumerate(masks):
                            acc *= (f(s, q)-common[q]) if a & (1 << i) else common[q]
                        for _ in range(len(masks)):
                            for i, q in enumerate(masks):
                                if a & (1 << i) and block & q:
                                    block |= q
                        all_mass += acc
                        if block & outside:
                            continue
                        t = s ^ block
                        assert t & outside == s & outside
                        assert t & m == (~s) & m
                        sent[t] += acc
                    assert all_mass == w
                assert all(v <= weight[t] for t, v in sent.items())
            elif rep == 1:
                for s in weight:
                    if s < full ^ s:
                        weight[s] = weight[full ^ s] = rng.randint(1, 40)
            else:
                weight = {s: 1 for s in weight}
            # CH39, direct symmetrisation and explicit attaining orbits.
            margin = defaultdict(int)
            for s, w in weight.items():
                margin[s & (m|outside)] += w
            goal = sum(min(w, margin[key ^ m]) for key, w in margin.items())
            used = defaultdict(F)
            choose = 1 << (n-1)
            for key, w in margin.items():
                if key & (1|choose):
                    continue
                goal_key = min(w, margin[key ^ m])
                for x, y in product(range(1 << nfree), repeat=2):
                    s = key | (x << kin)
                    t = (key ^ m) | (y << kin)
                    assert (s ^ t) & m == m and not ((s ^ t) & outside)
                    val = F(goal_key*weight[s]*weight[t], w*margin[key ^ m])
                    orbit = {s, t, s ^ full, t ^ full}
                    assert len(orbit) == 4 and {j ^ s ^ t for j in orbit} == orbit
                    for r in orbit:
                        used[r] += val
                    orbits += 1
            assert all(used[s] <= weight[s] for s in weight)
            assert all(used[s] == used[s ^ full] for s in weight)
            assert sum(used.values()) == goal
            if rep == 0:
                assert sum(sent.values()) <= goal
            cases += 1
    return cases, orbits


def clipping():
    n = 0
    for B, t, a in product(range(2, 6), range(0, 3), range(0, 4)):
        for x in product((-6, -2, 0, 3, 7), repeat=B):
            total, d = sum(x), sum(min(t, xi) for xi in x)
            u = B*t + a
            for ell in (-12, -1, 0, 1, 6, 12, 31):
                D = total-ell
                assert min(u, D) >= d-max(ell, -a)
                assert min(u, D) >= d-max(-a, min(u, ell))-max(0, -a-D)
                n += 1
    return n


def window():
    n = 0
    for sample in range(360):
        m = 2 + sample % 12
        weights = sorted(norm({i: rng.randint(1, 35) for i in range(m)}).values(),
                         reverse=True)
        rows = [sorted([0]+[rng.randint(1, 70) for _ in range(m-1)]) for i in range(5)]
        tops = [max(x) for x in zip(*rows)]
        cost = max(sum(a*t for a, t in zip(weights, x)) for x in rows)
        for t in range(1, 72, 2):
            r = min(sum(u <= t for u in x) for x in rows)
            assert sum(u <= t for u in tops) == r
            assert sum(weights[r:])*t <= cost
            n += 1
    # NW7 with no matrix allocation: block masses and eigenvalue levels.
    C0 = .8
    j0 = 4
    values = []
    for J in (16, 32, 64, 128, 256, 384):
        X = 2**(2*J)
        a = {j: ((X*(C0-1/X**2)/(2**j*j*(j+1)*log(2)))//1)/X
             for j in range(j0, J+1)}
        assert min(a.values()) > 0
        assert sum(2**j*x for j, x in a.items()) < 1/2
        test = [((2+2**(i+1)-2**j0), (i+1)*log(2)) for i in range(j0-1, J)]
        for i in range(j0-1, J):
            assert (i+1)*log(2)*fsum(2**j*a[j] for j in range(i+1,J+1)) <= C0+1e-12
        Xi = max(r*exp(-max([v for d, v in test if d < r]+[0]))
                 for r in [d for d, v in test]+[2**(J+1)-2**j0+1])
        assert 1 <= Xi <= 2**j0+1e-9
        loss = fsum(2**j*x*max(0, -log(x)-log(Xi)) for j, x in a.items())
        values.append(round(loss, 6))
        assert abs(loss-C0*log(log(X))) < 5
    assert values == sorted(values)
    return n, values


def diagonal():
    for x in range(2, 201):
        d = F(1, x**3)
        c = (1-F(1, x))/x+d
        assert x*c+(x*x-x)*d == 1
        assert x*min(c, F(1, x*x))+(x*x-x)*min(d, F(1, x*x)) == F(2*x-1, x*x)
    return 199


if __name__ == "__main__":
    print("CH7-9 endpoint cells", endpoint(), "diagonal laws", diagonal())
    print("CH16-20 weighted sweep states", transitions())
    print("CH21-24 reconstructed records", sequence())
    print("CH36-39 even factor graphs and separated orbits", cuts())
    print("SG1-2 signed checks", clipping())
    print("NW2 windows and NW7 log losses", window())
