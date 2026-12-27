"""Independent finite checks for DS229. No samples from a four-dimensional run."""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
from collections import Counter
from random import Random
import math
import os
import re
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
COUNTS = Counter()
SEED = 22920261227
RNG = Random(SEED)


def lean():
    release = "leanprover/lean4:v4.32.0"
    libs = [x for x in os.environ.get("LEAN_PATH", "").split(os.pathsep) if x]
    roots = [Path(os.environ["VERIFIED_CORE"])] if "VERIFIED_CORE" in os.environ else []
    roots += [p / "VerifiedCore" for root in (HERE, Path.cwd()) for p in (root, *root.parents)]
    for root in roots:
        stamp = root / "lean-toolchain"
        if stamp.is_file() and stamp.read_text().strip() == release:
            built = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib").is_dir() for p in built):
                libs = list(map(str, built)) + libs
                break
    if not any((Path(p) / "Mathlib").is_dir() for p in libs):
        raise RuntimeError("Set VERIFIED_CORE to a Lean 4.32.0 checkout with Mathlib built, or set LEAN_PATH.")
    source = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(sorry|admit|axiom|partial|unsafe)\b", source)
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert names and len(names) == len(set(names))
    assert names == re.findall(r"^#print axioms Sieve229\.(\w+)", source, re.M)
    result = subprocess.run(["elan", "run", release, "lean", "-j2",
                             "-DwarningAsError=true", "Audit.lean"], cwd=HERE,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(libs)),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(result.stdout, end="")
    result.check_returncode()
    usage = re.findall(r"'Sieve229\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    usage.extend((x, "") for x in re.findall(
        r"'Sieve229\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(x for x, _ in usage) == sorted(names)
    assert all(not u or set(u.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, u in usage)
    print(release, "kernel-checked", len(names))


def geometry():
    # One representative of each parity class suffices. The positive plaquette
    # has two positive edges in each direction, based at opposite corners.
    for v in product(range(2), repeat=4):
        step = lambda i: tuple(a ^ int(j == i) for j, a in enumerate(v))
        for i, j in combinations(range(4), 2):
            assert len({(v, i), (step(j), i), (v, j), (step(i), j)}) == 4
            COUNTS["四维面颜色"] += 1
    for k in range(32, 513):
        assert (k // 16 - 1) + (k // 8) + 2 < k // 2
        COUNTS["外框余量"] += 1


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def expectation(mass, values):
    return dot(mass, values) / sum(mass)


def delta(samples, n, j, stride=1):
    return math.comb(n, j)*sum((-1)**i * math.comb(j, i) * samples[(n-j+i)*stride]
                               for i in range(j+1))


def bit_chain():
    # Seven spins. Give only the last spin, or no spin. Same elementary updates
    # in both cases except that attempts to change the last spin can be skipped.
    length = 7
    size = 1 << length
    d = length - 3
    word = list(product((-1, 1), repeat=length))
    mass0 = [F(math.prod(4+x*y for x, y in zip(s, s[1:]))) for s in word]
    mass0 = [x / sum(mass0) for x in mass0]
    for candidate in (-1, 1):
        # Density w.r.t. a fair spin, for the first spin given the rest.
        w = [F(4+candidate*s[1], 4) for s in word]
        a = expectation(mass0, w)
        assert a == 1
        for rho in (None, F(1, 3), F(3)):
            mass = mass0 if rho is None else [p*(t+rho) for p, t in zip(mass0, w)]
            f = [t-a if rho is None else t/(t+rho)-a/(a+rho) for t in w]
            assert dot(mass, f) == 0

            def average(values, y):
                return sum(t*p for t, p, s in zip(values, mass, word) if s[-1] == y) / sum(
                    p for p, s in zip(mass, word) if s[-1] == y)

            # Precompute exact one-site conditional rates.
            neighbors = [[i ^ (1 << (length-j-1)) for j in range(length)] for i in range(size)]
            rate = [[mass[m] / ((mass[i]+mass[m])*length) for m in neighbors[i]]
                    for i in range(size)]

            def heat(values, fixed):
                return [v + sum(r*(values[m]-v) for m, r in
                                zip(neighbors[i][:length-fixed], rate[i]))
                        for i, v in enumerate(values)]

            n = 15
            layers = [[f], [f]]
            for t in range(1, 2*n+1):
                for fixed in (0, 1):
                    p = heat(layers[fixed][-1], fixed)
                    assert dot(mass, p) == 0
                    layers[fixed].append(p)
                if t <= d:
                    assert layers[0][t] == layers[1][t]
                    COUNTS["同场短传播"] += 1
            assert layers[0][d+2] != layers[1][d+2]
            projected = [average(f, s[-1]) for s in word]
            goal = dot(mass, [x*x for x in projected])
            assert goal > 0
            correlations = [[dot(mass, [a1*b1 for a1, b1 in zip(f, row)])
                             for row in side] for side in layers]
            for t in range(2*d+1):
                assert correlations[0][t] == correlations[1][t]
                COUNTS["双倍阶矩"] += 1
            for y in (-1, 1):
                p = expectation([v for v, s in zip(mass0, word) if s[-1] == y],
                                [v for v, s in zip(w, word) if s[-1] == y])
                pred = [average(row, y) for row in layers[0]]
                assert pred[0] == (p-a if rho is None else p/(p+rho)-a/(a+rho))
                assert all(v == pred[0] for v in pred[:d+1])
                for stride in (1, 2):
                    coeffs = [delta(pred, n, j, stride) for j in range(n+1)]
                    for order in range(d//stride+1):
                        assert sum((F(j, n)**order)*b for j, b in enumerate(coeffs)) == (
                            pred[0] if order == 0 else 0)
                        COUNTS["条件差分矩"] += 1
            for stride in (1, 2):
                basis = [[delta(c, n, j, stride) for j in range(n+1)] for c in correlations]
                assert min(min(row) for row in basis) >= 0
                basis[1][0] -= goal
                assert basis[1][0] >= 0
                signed = [v-u for v, u in zip(*basis)]
                assert min(signed) < 0 < max(signed)
                for order in range(2*d//stride+1):
                    assert sum(F(j, n)**order*b for j, b in enumerate(signed)) == (
                        goal if order == 0 else 0)
                    COUNTS["去固定投影的带号矩"] += 1


def lagrange_zero(xs):
    return [math.prod(y/(y-x) for y in xs if y != x) for x in xs]


def jacobi(xs, ws, d):
    # Row polynomial convention. Orthogonalization common through degree d.
    def pair(u, v):
        return sum(a*b*w for a, b, w in zip(u, v, ws))
    polys, sq, at0 = [], [], []
    for i in range(d+1):
        p = [x**i for x in xs]
        u = F(int(i == 0))
        for prev, q, zero in zip(polys, sq, at0):
            factor = pair(prev, p) / q
            p = [x-factor*y for x, y in zip(p, prev)]
            u -= factor*zero
        norm = pair(p, p)
        assert norm > 0 and u != 0
        polys.append(p)
        sq.append(norm)
        at0.append(u)
    pi_raw = [u*u/q for u, q in zip(at0, sq)]
    pi = [v/sum(pi_raw) for v in pi_raw]
    matrix = [[pair([u*x for u, x in zip(polys[i], xs)], polys[j]) / sq[j] * at0[j]/at0[i]
               for j in range(d+1)] for i in range(d+1)]
    return pi, matrix


def endpoint_models():
    # Rational node families for the operator identities. The asymptotic
    # Lobatto node estimate is tested separately, to avoid rounding here.
    for d in range(2, 10):
        nodes = [F(i*i, 8*(2*d+1)**2) for i in range(1, 2*d+2)]
        w = lagrange_zero(nodes)
        sub = lagrange_zero(nodes[::2])
        total = sum(w[::2])
        assert all(y*(-1)**i > 0 for i, y in enumerate(w))
        for j in range(2*d+1):
            assert sum(t*x**j for t, x in zip(w, nodes)) == int(j == 0)
            COUNTS["带号插值"] += 1
        pi0, A = jacobi(nodes[::2], [t/total for t in w[::2]], d)
        pi, B = jacobi([F(0), *nodes[1::2]], [1/total, *[-t/total for t in w[1::2]]], d)
        assert pi[0] == 1/total
        ids = range(d+1)
        T = [[int(i == j)-B[i][j] for j in ids] for i in ids]
        odd = [[int(i == j)-A[i][j] for j in ids] for i in ids]
        gap = A[d][d]-B[d][d]
        assert 0 < gap <= F(1, 8)
        for i in ids:
            assert sum(T[i]) == 1
            for j in ids:
                assert A[i][j]-B[i][j] == (gap if i == j == d else 0)
                assert pi[i]*T[i][j] == pi[j]*T[j][i]
                assert T[i][j] >= 0 and odd[i][j] >= 0
                assert (T[i][j] > 0) == (abs(i-j) <= 1)
                COUNTS["Jacobi 末点差"] += 1
        # Explicitly average on disjoint pairs, preserving the sign.
        for i in range(d):
            rate = T[i][i+1]+T[i+1][i]
            assert 0 < rate <= F(1, 4)
            assert rate*pi[i+1]/(pi[i]+pi[i+1]) == T[i][i+1]
            COUNTS["点对条件平均"] += 1
        raw = [F(int(i == 0)) for i in ids]
        frozen = raw[:]
        for j in range(2*d+7):
            if j <= d:
                assert raw == frozen
            assert dot(raw, pi) == sum(t*(1-z)**j for z, t in zip(nodes[::2], sub))/total
            dif = (raw[0]-frozen[0])/total + 1/total**2
            assert dif == sum(t*(1-z)**j for z, t in zip(nodes, w))/total**2
            COUNTS["末点真投影和双边谱"] += 1
            raw = [dot(row, raw) for row in odd]
            frozen = [dot(row, frozen) for row in T]


def alt_strength(seq, m):
    # Independent enumeration on small arrays. Positive and negative are
    # treated symmetrically, except in the signed mean test.
    return max((min(map(abs, row)) for row in combinations(seq, m)
                if all(u*v < 0 for u, v in zip(row, row[1:]))), default=0)


def test_alternation():
    cases = list(product((-1, 0, 1), repeat=7))
    for _ in range(100):
        cases.append(tuple(RNG.randint(-10, 10) for _ in range(10)))
    for seq in cases:
        for m in (1, 2, 3, 4):
            t = alt_strength(seq, m)
            for initial in (-1, 1):
                roots = []
                sign = initial
                for j, v in enumerate(seq, 1):
                    if sign*v > t:
                        roots.append(j)
                        sign *= -1
                assert len(roots) < m
                for j, v in enumerate(seq, 1):
                    if abs(v) > t:
                        assert initial*v*math.prod(i-j for i in roots) <= 0
                COUNTS["交替和选根"] += 1


def sparse_amplitude(seq, angles, gap, m):
    # Dynamic decision for a given strict amplitude threshold.
    def passes(t):
        memo = {(0, 0): 0}
        for j, x in enumerate(seq, 1):
            update = {}

            def record(key, n):
                update[key] = min(n, update.get(key, m+len(seq)))

            for (last, sign), cost in memo.items():
                if abs(x) <= t:
                    record((last, sign), cost)
                else:
                    nxt = 1 if x > 0 else -1
                    record((last, nxt), cost+int(nxt != sign))
                if angles[j]-angles[last] >= gap:
                    record((j, sign), cost)
            memo = update
        return min(memo.values()) < m
    cand = [0] + sorted(set(map(abs, seq))-{0})
    lo, hi = -1, len(cand)-1
    while hi-lo > 1:
        pivot = (hi+lo)//2
        if passes(cand[pivot]):
            hi = pivot
        else:
            lo = pivot
    return cand[hi]


def test_sparse():
    for _ in range(120):
        n = RNG.randint(4, 9)
        seq = [RNG.randint(-7, 7) for _ in range(n)]
        t = [0] + sorted(RNG.sample(range(1, 80), n))
        m = RNG.randint(1, 5)
        gap = RNG.randint(8, 40)
        exact = max(map(abs, seq))
        for mask in range(1 << n):
            deleted = [0] + [j+1 for j in range(n) if mask & (1 << j)]
            if all(t[b]-t[a] >= gap for a, b in zip(deleted, deleted[1:])):
                kept = [x for j, x in enumerate(seq) if not mask & (1 << j)]
                exact = min(exact, alt_strength(kept, m))
        result = sparse_amplitude(seq, t, gap, m)
        noisy = [x+RNG.choice((-1, 0, 1)) for x in seq]
        assert result == exact and abs(result-sparse_amplitude(noisy, t, gap, m)) <= 1
        COUNTS["间距删法与误差"] += 1


def cheb(n, x):
    a, b = 1, x
    for _ in range(n):
        a, b = b, 2*x*b-a
    return a


def sign_compression():
    # Actual exact angular polynomials. Place several extremely close roots.
    for size in (4000, 7000, 10020):
        for J in (15, 32, 79):
            step = int(1/(2*math.sqrt(J/size)))
            roots = [1, 3, 4, J-1]
            xx = [cheb(step, 1-F(2*j, size)) for j in range(J+1)]
            assert all(xx[i] > xx[i+1] for i in range(J))
            for j, y in enumerate(xx):
                q = math.prod((y-xx[i])/(1-xx[i]) for i in roots)
                assert ((q > 0)-(q < 0)) == np.sign(math.prod(i-j for i in roots))
                assert abs(q) <= F((80*J)**len(roots), math.factorial(len(roots)))
                COUNTS["压缩多项式"] += 1


def positive_interpolation():
    for support in (180, 310, 900, 1500):
        gap = 16*math.pi / support
        centers = []
        p = gap
        while p <= math.pi/2:
            centers.append(p)
            p += gap*RNG.uniform(1.01, 1.6)
        centers = np.array(centers)
        nodes = np.concatenate((-centers[::-1], centers))
        n = np.arange(1-support, support)
        w = (support-abs(n))/support**2
        Z = np.exp(1j*nodes[:, None]*n)
        G = ((Z*w) @ Z.T.conj()).real
        r = (Z @ w).real
        assert np.linalg.norm(G-np.eye(len(G)), ord=1) < 1/64+1e-12
        assert np.linalg.norm(r, ord=1) < 1/64+1e-12
        coeff = np.linalg.solve(G, -r)
        assert np.linalg.norm(coeff, ord=1) <= 1/63
        prob = w*(1+coeff @ Z.real)
        prob /= sum(prob)
        assert min(prob) > 0
        assert max(abs(Z @ prob)) < 1e-11 and max(abs(prob-prob[::-1])) < 1e-12
        for s in nodes:
            for dx in (-1e-7, 1e-8, 5e-6):
                val = dot(np.cos(n*(s+dx)), prob)
                assert abs(val) < abs(dx)*support+1e-10
                COUNTS["正插值邻域"] += 1
        COUNTS["对称 Fourier 零点"] += len(nodes)


def coarse_time():
    for u in (17, 62, 150, 800):
        for d in (4, 11, 15, 28):
            tail = F(sum(math.comb(2*u, u+i) for i in range(d+1, u+1)), 4**u)
            assert float(2*tail) <= 2*math.exp(-d*d/u)
            for t in (0, 1, 3, 4, 7, 8):
                x = F(t, 8)
                q = F(math.comb(2*u, u), 4**u)+2*tail
                q += sum(2*F(math.comb(2*u, u+i), 4**u)*cheb(i, 2*x-1)
                         for i in range(1, min(d, u)+1))
                assert abs(q-x**u) <= 4*tail
                COUNTS["短多项式代替长时间"] += 1
    # Recover an actual starting expectation using ONLY late times in the
    # polynomial. Endpoint difference bound via closed high-node mass.
    for n, step, D in ((52, 1, 18), (46, 3, 18), (38, 5, 20)):
        # Full signed quadrature has degree D. In the stride branch, a degree
        # ell <= D/step suffices for this exact control experiment.
        nodes = [F(i*i, 2*(D+1)**2) for i in range(1, D+2)]
        w = lagrange_zero(nodes)
        moments = [sum(y*(1-x)**s for y, x in zip(w, nodes)) for s in range(0, n*step+1, step)]
        bins = [delta(moments, n, j) for j in range(n+1)]
        cut = F(1, 5)
        degree = D // (2*step)
        q = [(cheb(degree, (1+cut-2*F(j, n))/(1-cut)) /
              cheb(degree, (1+cut)/(1-cut)))**2 for j in range(n+1)]
        assert dot(bins, q) == 1
        J = n//5
        assert abs(dot(bins[:J+1], q[:J+1])-1) <= max(q[J+1:])*sum(map(abs, w))
        assert max(q[J+1:]) <= 4*math.exp(-4*degree*math.sqrt(float(cut)))
        COUNTS["末段准确插值"] += 1


def entropy_and_norms():
    def h(a, v):
        return (a+v)*math.log1p(v/a)-v if v > -a else a
    for _ in range(600):
        a = 10**RNG.uniform(-3, 2)
        u = a*RNG.uniform(0.0001, 1)
        v1, v2 = a*RNG.random(), a*RNG.random()
        h0 = h(a, u)
        tol = a*1e-12
        assert h0 <= h(a, -u)+tol <= 4*h0+2*tol
        assert h0 <= u*u/(2*a)+tol
        assert h(a, u+v1+v2) <= 3*(h0+h(a, v1)+h(a, v2))+tol
        x = 10**RNG.uniform(-3, 2)
        t = math.log(x/a)
        assert x*abs(t) <= (1+abs(t))*abs(x-a)+tol
        COUNTS["熵和截断"] += 1
    # The transform integral in DS23; integrate in log rho.
    u, coef = np.polynomial.legendre.leggauss(256)
    rho = np.exp(45*u)
    for a, x in product((.1, 1., 4.), (.2, 2., 8.)):
        v = 45*np.dot(coef, rho**2 * (x-a)**2 / ((x+rho)*(a+rho)**2))
        assert abs(h(a, x-a)-v) < 2e-8
        COUNTS["局部熵权积分"] += 1


def sharpness():
    for d in (60, 88, 116, 144):
        for near in (6, 10, 14):
            h = (math.log(d)/d)**2
            near_pts = np.linspace(1/d**2, 2/d**2, near)
            far_pts = h+(1/8-h)*np.sin(np.linspace(0, math.pi/2, 2*d-near+1))**2
            for hop in (1, 2):
                lo = near_pts[::hop]
                hi = far_pts[::hop]
                b = len(hi)-1
                # Use only logarithms in the high condition number branch.
                logs = []
                for j, v in enumerate(hi):
                    rest = np.delete(hi, j)
                    logs.append(float(np.log(rest/abs(rest-v)).sum()))
                logmax = max(logs)
                tv = logmax+math.log(sum(math.exp(t-logmax) for t in logs))
                arg = b*math.acosh((.125+h)/(.125-h))
                assert abs(tv-math.log(math.cosh(arg))) < 1e-9
                for zz in hi:
                    c = float(np.log(lo/(zz-lo)).sum())
                    assert c <= len(lo)*math.log(4/math.log(d)**2)+1e-12
                for zz in lo:
                    c = float(np.log(hi/(hi-zz)).sum())
                    assert c <= 4*np.sum(1/hi)/d**2+1e-12
                COUNTS["两簇权上界"] += 1

    for d in range(2, 10):
        h = F(1, 16*d)
        xs = [h+(F(1, 8)-h)*F(j*j, 4*d*d) for j in range(2*d+1)]
        w = lagrange_zero(xs)
        W = sum(w[::2])
        ws = lagrange_zero(xs[::2])
        for u in (d, 2*d+1, 100, 160):
            value = sum(v*(1-x)**u for x, v in zip(xs[::2], ws))/W
            assert value**2*W <= (1-h)**(2*u)
            if value:
                # Single exact coefficient for half the target, squared.
                coeff = 1/(2*value*W)
                assert coeff**2*4*W*(1-h)**(2*u) >= 1
            COUNTS["末时刻放大"] += 1


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Usage: python3 -IB check.py [--lean], without -O")
    print("DS229 finite arithmetic and numerical controls / seed", SEED, flush=True)
    for test in (geometry, bit_chain, endpoint_models, test_alternation, test_sparse, sign_compression,
                 positive_interpolation, coarse_time, entropy_and_norms, sharpness):
        test()
        print(test.__name__, "ok", flush=True)
    print(dict(COUNTS), flush=True)
    if "--lean" in sys.argv:
        lean()


if __name__ == "__main__":
    main()

