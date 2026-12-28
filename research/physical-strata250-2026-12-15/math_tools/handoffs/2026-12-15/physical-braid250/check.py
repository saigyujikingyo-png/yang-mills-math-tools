"""Offline BRD finite checks. No Wilson sampling, cache writes or network."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import fsum, log, prod
from pathlib import Path
import os
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    source = path.read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe)\b", source)
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Braid250\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Braid250\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", source, flags=re.MULTILINE)
    assert len(results) == len(set(names)) == 28
    assert sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


def powers(K, n):
    d = len(K)
    S = range(d)
    P = [[[int(i == j) for j in S] for i in S]]
    for _ in range(n):
        P.append([[sum(P[-1][i][k] * K[k][j] for k in S) for j in S] for i in S])
    return P


def trace(K):
    return sum(row[i] for i, row in enumerate(K))


def ordinary(P, n, s, x, z):
    return F(P[s][x][z] * P[2*n-s][z][x], trace(P[2*n]))


def ratio(P, n, t, h, a, b, x, z):
    return F(P[h][x][z] * P[n][a][b], P[t+h][a][z] * P[n-t][x][b])


def pair_laws(P, n, t, h):
    """Unconditional masses including both endpoint values."""
    S = range(len(P[1]))
    norm = trace(P[2*n])
    M, R = {}, {}
    for a, b, x, z in product(S, repeat=4):
        key = (a, b, x, z)
        M[key] = F(P[n][a][b] * P[t][a][x] * P[h][x][z] * P[n-t-h][z][b], norm)
        R[key] = F(P[t][a][x]*P[n-t][x][b]*P[t+h][a][z]*P[n-t-h][z][b], norm)
        assert M[key] / R[key] == ratio(P, n, t, h, a, b, x, z)
    assert sum(M.values()) == sum(R.values()) == 1
    for x, z in product(S, repeat=2):
        assert sum(p for (_, _, i, j), p in M.items() if (i, j) == (x, z)) == ordinary(P, n, h, x, z)
        assert sum(p for (_, _, i, j), p in R.items() if (i, j) == (x, z)) == ordinary(P, n, 2*t+h, x, z)
    return M, R


def kl(M, N):
    return fsum(float(M[x]) * log(M[x]/N[x]) for x in M)


def marginal(M, idx):
    out = defaultdict(F)
    for key, mass in M.items():
        out[tuple(key[j] for j in idx)] += mass
    return dict(out)


def tails(M, N, factor):
    return sum(p for k, p in M.items() if p > factor*N[k])


def cross_tails(K, n, h):
    P = powers(K, 2*n)
    u = (n-h)//2
    C, R = pair_laws(P, n, u, h)
    S = range(len(K))
    table = Counter()
    for a, b, x, z, y, w in product(S, repeat=6):
        r = F(P[h][x][z] * P[h][y][w], P[h][x][w] * P[h][y][z])
        pair = C[a, b, x, z] * C[a, b, y, w] / ordinary(P, n, n, a, b)
        table[r] += pair
    assert sum(table.values()) == 1
    for s in (F(6, 5), F(2), F(3), F(9), F(17)):
        G = sum(p for r, p in table.items() if r > s)
        G4 = sum(p for r, p in table.items() if r > s**4)
        assert G4 <= 2*(tails(C, R, s)+tails(R, C, s))
        assert max(tails(C, R, s**4), tails(R, C, s**4)) <= G+3/s
    return len(S)**6


def six(K, n, h, t):
    P = powers(K, 2*n)
    u = (n-h)//2
    assert 0 < t < u and 2*u+h == n
    C, R = pair_laws(P, n, u, h)
    Cj, Rj = pair_laws(P, n, t, h)
    S = range(len(K))
    M, N, Q = {}, {}, {}
    for key in product(S, repeat=6):
        l, a, x, z, r, b = key
        w = F(P[u-t][l][a] * P[t][a][x] * P[h][x][z] * P[u][z][r]
              * P[u-t][r][b] * P[u+h+t][b][l], trace(P[2*n]))
        M[key] = w
        Q[key] = w / ratio(P, n, t, h, a, b, x, z)
        N[key] = w / ratio(P, n, u, h, l, r, x, z)
        ca = ratio(P, n, u-t, t+h, l, r, a, z)
        cb = ratio(P, n, t, u+h, a, b, x, r)
        assert Q[key] / N[key] == ca / cb
    assert sum(M.values()) == sum(Q.values()) == sum(N.values()) == 1
    assert marginal(M, (0, 4, 2, 3)) == C and marginal(N, (0, 4, 2, 3)) == R
    assert marginal(M, (1, 5, 2, 3)) == Cj and marginal(Q, (1, 5, 2, 3)) == Rj
    ca, ra = pair_laws(P, n, u-t, t+h)
    cb, rb = pair_laws(P, n, t, u+h)
    assert marginal(Q, (0, 4, 1, 3)) == ca and marginal(Q, (1, 5, 2, 4)) == rb
    I, W = kl(C, R), kl(R, C)
    assert kl(Cj, Rj) <= I + 1e-12 and kl(Q, N) <= I + W + 1e-12
    assert abs(kl(Q, N) - kl(ca, ra) - kl(rb, cb)) < 1e-12
    assert abs(kl(N, M) - W) < 1e-12
    score = fsum(float(ordinary(P, n, h, x, z) - ordinary(P, n, n, x, z))*log(P[h][x][z])
                 for x, z in product(S, repeat=2))
    assert abs(I + W - score) < 1e-12
    for d in (F(6, 5), F(2), F(3), F(9), F(17)):
        # Exact tails with exp(w/2) = d, exp(v) = d**6.
        assert tails(Cj, Rj, d**6) <= 2*tails(C, R, d) + 1/d + 1/d**2
        assert tails(Rj, Cj, d**6) <= (tails(C, R, d) + tails(R, C, d)
                                      + 2/d + d**4*tails(R, C, d**2))
        v = 6*log(d)
        assert float(tails(Cj, Rj, d**6))*v <= I + log(2) + 1e-12
        if v > W + log(2):
            assert float(tails(Rj, Cj, d**6))*log(v/(W+log(2))) <= I + W + log(2) + 1e-12
    return len(M)


def chain_weight(P, path, steps):
    return prod(P[s][x][z] for s, x, z in zip(steps, path[:-1], path[1:], strict=True))


def sign(a, b):
    return int(a > b) - int(a < b)


def swap(K, h, pad, m):
    n = 2*pad+m*h
    P = powers(K, 2*n)
    S = range(len(K))
    steps = [pad]+[h]*m+[pad]
    count = mass = mismatch = event = active = after = 0
    ratios = {}
    for a, b in product(S, repeat=2):
        paths = list(product(S, repeat=m+1))
        weights = {x: chain_weight(P, (a, *x, b), steps) for x in paths}
        assert sum(weights.values()) == P[n][a][b]
        for x in paths:
            # Full chain vs the product of its even and odd marginals.
            den = 1
            for color in (0, 1):
                times = [0]+[pad+j*h for j in range(color, m+1, 2)]+[n]
                den *= chain_weight(P, (a, *x[color::2], b),
                                    [r-l for l, r in zip(times, times[1:])])
            r = F(weights[x]*P[n][a][b], den)
            r1 = prod(ratio(P, n, pad+j*h, h, a, b, x[j], x[j+1]) for j in range(m))
            r2 = prod(ratio(P, n, pad+j*h, 2*h, a, b, x[j], x[j+2]) for j in range(m-1))
            assert r == r1 / r2
        for x, y in product(paths, repeat=2):
            count += 1
            xx, yy = list(x), list(y)
            xx[1::2], yy[1::2] = yy[1::2], xx[1::2]
            xx, yy = tuple(xx), tuple(yy)
            w = weights[x]*weights[y]
            v = weights[xx]*weights[yy]
            mass += w
            after += v
            a0, a1 = sign(x[::2], y[::2]), sign(x[1::2], y[1::2])
            assert (sign(xx[::2], yy[::2]), sign(xx[1::2], yy[1::2])) == (a0, -a1)
            mismatch += w * (a0 != a1)
            active += w * (a0 != 0)
            event += w * (a0 == a1 != 0)
            cross = prod(F(P[h][x[j]][x[j+1]] * P[h][y[j]][y[j+1]],
                           P[h][x[j]][y[j+1]] * P[h][y[j]][x[j+1]]) for j in range(m))
            assert cross == F(w, v)
            ratios[(a, b, x, y)] = (w, v)
    assert mass == after == trace(P[2*n])
    assert event >= active - mismatch
    for d in (F(21, 20), F(6, 5), F(2), F(3), F(7)):
        tail = sum(p for p, q in ratios.values() if p > d**(4*m)*q)
        assert active - (1+d**(4*m))*mismatch <= tail
        bound = 0
        for j in range(m):
            Cj, Rj = pair_laws(P, n, pad+j*h, h)
            bound += 2*(tails(Cj, Rj, d)+tails(Rj, Cj, d))
        assert tail <= mass*bound
    return count


def deletion():
    K = [[5, 1], [1, 8]]
    n = 5
    P = powers(K, n)
    paths = list(product(range(2), repeat=n-1))
    binary = list(product(range(2), repeat=2))
    thresholds = {2: F(3, 8), 3: F(1, 5), 4: F(1, 7)}
    tests = 0
    for a, b in product(range(2), repeat=2):
        mu = {x: F(chain_weight(P, (a, *x, b), [1]*n), P[n][a][b]) for x in paths}
        assert sum(mu.values()) == 1
        prefix = {}
        caps = {}
        for j in (2, 3, 4):
            groups = {p: [x for x in paths if x[:j-2] == p] for p in product(range(2), repeat=j-2)}
            prefix[j] = groups
            cap = 0
            for p, xs in groups.items():
                left = p[-1] if p else a
                s = sum(mu[x] for x in xs)
                nu = {(i, k): F(P[1][left][i] * P[1][i][k] * P[n-j][k][b], P[n-j+2][left][b])
                      for i, k in product(range(2), repeat=2)}
                assert nu == {pair: sum(mu[x] for x in xs if x[j-2:j] == pair) / s for pair in nu}
                best = 0
                for phi, psi in product(binary, repeat=2):
                    mismatch = sum(w for (i, k), w in nu.items() if phi[k] != psi[i])
                    if mismatch < thresholds[j]:
                        p1 = sum(w for (i, k), w in nu.items() if phi[k])
                        best = max(best, 2*p1*(1-p1))
                cap += s*best
            caps[j] = cap
        for left_table, right_table in product(product(range(2), repeat=4), repeat=2):
            f = [{x: left_table[2*x[0]+x[2]] for x in paths},
                 {x: right_table[2*x[1]+x[3]] for x in paths}]
            error = sum(mu[x] for x in paths if f[0][x] != f[1][x])
            p1 = sum(mu[x] for x in paths if f[1][x])
            cost = 0
            bound = error
            for j in (4, 3, 2):
                color = (j-1) % 2
                replacement = {}
                for p, xs in prefix[j].items():
                    s = sum(mu[x] for x in xs)
                    prob = sum(mu[x] for x in xs if f[color][x])/s
                    key = p[color::2]
                    chosen = int(2*prob > 1)
                    assert replacement.setdefault(key, chosen) == chosen
                for x in paths:
                    val = replacement[x[:j-2][color::2]]
                    cost += mu[x] * (f[color][x] != val)
                    f[color][x] = val
                bound = (1 + 1/thresholds[j])*bound + caps[j]
                assert error+cost <= bound
            assert len(set(f[1].values())) == 1 and p1*(1-p1) <= cost
            tests += 1
    return tests


def residue(x):
    return (x+2) % 5 - 2


def read(path, color):
    xs = (path[0], *path[1+color:-1:2], path[-1])
    return sum(residue(v-u) for u, v in zip(xs, xs[1:]))


def winding():
    S = range(5)
    K = [[3 if i == j else int(abs(residue(i-j)) == 1) for j in S] for i in S]
    P = powers(K, 10)
    paths = graphs = 0
    collision = {}
    for a, b in product(S, repeat=2):
        counts = Counter()
        for inner in product(S, repeat=4):
            path = (a, *inner, b)
            weight = chain_weight(P, path, [1]*5)
            if not weight:
                continue
            value = sum(residue(y-x) for x, y in zip(path, path[1:]))
            assert value == read(path, 0) == read(path, 1)
            counts[value] += weight
            paths += 1
        assert sum(counts.values()) == P[5][a][b] and len(counts) >= 2
        collision[a, b] = sum(F(w, P[5][a][b])**2 for w in counts.values())
        assert 0 < collision[a, b] < 1
        for j in (1, 2, 3):
            edges = []
            for x, z in product(S, repeat=2):
                assert P[5-j][x][b] * P[j+1][a][z] > 0
                if P[j][a][x] * K[x][z] * P[4-j][z][b]:
                    edges.append((x, 5+z))
            seen = {edges[0][0]}
            for _ in range(10):
                for x, z in edges:
                    if x in seen or z in seen:
                        seen.update((x, z))
            assert len(seen) == (10 if j == 2 else 8)
            assert all(x in seen and z in seen for x, z in edges)
            graphs += 1
    norm = trace(P[10])
    inactive = sum(F(P[5][a][b]**2, norm)*c for (a, b), c in collision.items())
    assert paths == 5*3**5
    return paths, graphs, max(collision.values()), 1-inactive


def polynomial_product(A, B):
    """Laurent polynomials in n and polynomials in b. Coefficients are nonnegative."""
    out = defaultdict(F)
    for (i, j), c in A.items():
        for (k, l), d in B.items():
            out[i+k, j+l] += c*d
    return out


def polynomial_sum(terms):
    out = defaultdict(F)
    for A in terms:
        for i, c in A.items():
            out[i] += c
    return out


def leading(A):
    first = min(j for i, j in A)
    degree = max(i for i, j in A if j == first)
    return first, degree, A[degree, first]


def off_center():
    a = {(-3, 0): 1}
    b = {(0, 1): 1}
    o = {(0, 0): 1}
    h = {(0, 0): F(1, 2)}
    d = {(2, 0): 1}
    K = [[o, b, h, a], [b, o, h, a], [h, h, o, a], [a, a, a, d]]
    S = range(4)
    P = [[[o if i == j else {} for j in S] for i in S]]
    for _ in range(10):
        P.append([[polynomial_sum(polynomial_product(P[-1][i][k], K[k][j]) for k in S)
                   for j in S] for i in S])
    norm = polynomial_sum(P[10][i][i] for i in S)
    assert leading(norm) == (0, 20, 1)
    ps = [leading(P[j][0][1]) for j in (3, 5, 7)]
    assert [t[:2] for t in ps] == [(0, 0), (0, 0), (0, 4)]
    def pair(s, x, z):
        return polynomial_product(P[s][x][z], P[10-s][z][x])
    assert leading(pair(1, 0, 1))[:2] == (1, 8)
    assert leading(pair(5, 0, 1))[:2] == (0, 0)
    assert leading(pair(3, 0, 1))[:2] == (0, 4)
    for s in (1, 3, 5):
        rem = polynomial_sum(pair(s, x, z) for x, z in product(S, repeat=2) if (x, z) != (3, 3))
        assert leading(rem)[:2] == (0, 10)
        assert polynomial_sum([rem, pair(s, 3, 3)]) == norm
    return [str(t[2]) for t in ps]


def main():
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("use check.py [--lean]")
    matrices = (
        [[4, 1], [1, 6]],
        [[1, 1], [1, 1]],
        [[999, 1], [1, 991]],
        [[4, 1, 2], [1, 8, 1], [2, 1, 5]],
        [[23, 1, 3], [1, 81, 1], [3, 1, 9]],
    )
    configs = [(n, h, t) for n, h in ((5, 1), (6, 2), (7, 1), (8, 2), (9, 1), (10, 4))
               for t in range(1, (n-h)//2)]
    rows = sum(six(K, *args) for K, args in product(matrices, configs))
    print(f"BRD6-17 six-slice tables={len(configs)*len(matrices)} rows={rows}")
    central = sorted({(n, h) for n, h, _ in configs})
    cross_rows = sum(cross_tails(K, *args) for K, args in product(matrices, central))
    print(f"BRD15a central pairs of arms={cross_rows}")
    pairs = sum(swap(K, h, pad, m) for K, (h, pad, m) in product(
        matrices, ((1, 2, 1), (1, 1, 2), (1, 1, 3), (2, 1, 3))))
    print(f"BRD4-5,18 swap pairs={pairs}")
    print(f"BRD20-22 binary deletion tables={deletion()}")
    paths, graphs, collision, active = winding()
    print(f"BRD24-25 paths={paths} connected graphs={graphs} max collision={collision} active={active}")
    print(f"BRD26-27 leading coefficients for p3,p5,p7={off_center()}")
    if "--lean" in sys.argv:
        lean()


if __name__ == "__main__":
    main()
