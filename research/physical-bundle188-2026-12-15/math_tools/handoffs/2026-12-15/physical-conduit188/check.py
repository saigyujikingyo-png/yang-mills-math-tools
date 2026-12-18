"""Deterministic finite checks for FMC1–44. Uses installed NumPy and, with --lean, compiled Mathlib."""
import argparse
from fractions import Fraction as F
from itertools import product, permutations, combinations
from collections import deque
import math
import os
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(1881218)


def close(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def docs():
    md = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{FMC(\d+)\}", md)
    assert tags == [str(i) for i in range(1, 45)], tags
    for l, r in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        assert md.count(l) == md.count(r), (l, md.count(l), md.count(r))
    for expr in re.findall(r"\\\[(.*?)\\\]", md, re.S):
        assert expr.count("{") == expr.count("}")
        stack = []
        for op, env in re.findall(r"\\(begin|end)\{([^}]+)\}", expr):
            if op == "begin":
                stack.append(env)
            else:
                assert stack.pop() == env
        assert not stack
    local = set(re.findall(r"\]\(([^)]+)\)", md))
    for p in local:
        assert (HERE / p).is_file(), p
    count = len(re.findall(r"^theorem (\w+)", (HERE / "Audit.lean").read_text(), re.M))
    assert f"核验 {count} 条" in md
    print(f"README       {len(tags)} displays, {len(local)} local links OK")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert any(p.parts[-5] == "mathlib" for p in libs), libs
    path = HERE / "Audit.lean"
    body = path.read_text()
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide)\b", body)
    names = re.findall(r"^theorem (\w+)", body, re.M)
    assert len(set(names)) == len(names)
    assert names == re.findall(r"^#print axioms (\w+)", body, re.M)
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    axs = re.findall(r"'Conduit188\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axs += [(name, "") for name in re.findall(
        r"'Conduit188\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in axs) == sorted(names), proc.stdout
    for name, dep in axs:
        assert not dep or set(dep.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, name
    print(f"Lean         {len(names)} theorems, standard axioms only, {release} OK")



def random_row(n):
    seq = [F(int(x)) for x in RNG.integers(1, 37, n)]
    return [x/sum(seq) for x in seq]


def finite_fibres():
    # Two tickets use the same Haar proxy on latent coordinates. Different
    # normalizers for the two label choices must be taken in opposite order.
    steps = 0
    for _ in range(64):
        n = int(RNG.integers(2, 6))
        h = random_row(n)
        x, y = ([F(int(k), 40) for k in RNG.integers(1, 41, n)] for _ in range(2))
        A, B = [sum(a*b for a, b in zip(h, z)) for z in (x, y)]
        p = B/(A+B)
        g = sum(m*a*b/(a+b) for m, a, b in zip(h, x, y))
        a, b = g/A, g/B
        assert (1-p)*a == p*b
        assert 0 < a+b <= 1 and a == p*(a+b)
        assert p*(1-p)*(1-a-b) == p*(1-b)-p*p
        assert a <= min(1, B/A) and a <= p
        bound = max(max(i/j, j/i) for i, j in zip(x, y))
        assert a+b >= 2/(1+bound)
        # Conditional projection P onto ticket, and H onto fixed coordinates.
        m = np.array([float(u*v/(A+B)) for row in (x, y) for u, v in zip(h, row)])
        P, H = np.zeros((2*n, 2*n)), np.zeros((2*n, 2*n))
        for i in range(2*n):
            rows = slice((i//n)*n, (i//n+1)*n)
            P[i, rows] = m[rows]/m[rows].sum()
            H[i, i % n::n] = m[i % n::n]/m[i % n::n].sum()
        close(H@H, H)
        close(P@P, P)
        close(m@H, m)
        close(m@P, m)
        P1 = P@H@P
        clean = np.sqrt(m)[:, None]*P1/np.sqrt(m)
        close(clean, clean.T)
        assert np.linalg.eigvalsh(clean)[0] >= -1.e-12
        ticket = np.array([-float(p)]*n+[1-float(p)]*n)
        for j in (1, 2, 4, 7):
            K = np.linalg.matrix_power(P1, j)
            alpha = 1-(1-a-b)**j
            close(K[:n, n:].sum(1), float(p*alpha))
            close(K[n:, :n].sum(1), float((1-p)*alpha))
            close(np.dot(m*ticket, K@ticket), float(p*(1-p)*(1-alpha)))
            th = (A+B)/2
            # Probability of success with output B by the first accepted proposal.
            first = sum((1-th)**i * B/2 for i in range(j))
            assert first == (1-(1-th)**j)*p
            steps += 1
    print(f"FMC7–15      64 rational fibres, {steps} restart and compression checks OK")


def quaternion(u, v):
    return np.concatenate([(u[..., 0]*v[..., 0] -
                            np.sum(u[..., 1:]*v[..., 1:], axis=-1))[..., None],
                           (u[..., :1]*v[..., 1:]+v[..., :1]*u[..., 1:]
                            +np.cross(u[..., 1:], v[..., 1:]))], axis=-1)


def wilson():
    # No production ensemble. Compare the full four-dimensional action with
    # the affected plaquettes only on two arbitrary finite SU(2) fields.
    L = 3
    vertices = np.indices((L,)*4)
    conj = np.array([1., -1., -1., -1.])
    def terms(U, mask):
        out, hit = [], []
        for i in range(4):
            for j in range(i+1, 4):
                a = U[..., i, :]
                b = np.roll(U[..., j, :], -1, axis=i)
                c = np.roll(U[..., i, :], -1, axis=j)
                d = U[..., j, :]
                face = quaternion(quaternion(a, b), quaternion(c*conj, d*conj))
                out.append(1.-face[..., 0])
                hit.append(mask[..., i] | np.roll(mask[..., j], -1, axis=i)
                           | np.roll(mask[..., i], -1, axis=j) | mask[..., j])
        return np.array(out), np.array(hit)
    for run in range(24):
        U, V = RNG.normal(size=(2, L, L, L, L, 4, 4))
        for arr in (U, V):
            arr /= np.linalg.norm(arr, axis=-1, keepdims=True)
        mask = np.zeros(U.shape[:-1], dtype=bool)
        axis = run % 4
        mask[vertices[axis] == (run//4) % L] = True
        mask[..., axis] = False
        mask &= RNG.random(mask.shape) < (run+1)/24
        mask[(0, 0, 0, 0, (axis+1) % 4)] = True
        W = np.where(mask[..., None], V, U)
        Z = np.where(mask[..., None], U, V)
        A, hit = terms(U, mask)
        A += terms(V, mask)[0]
        B = terms(W, mask)[0] + terms(Z, mask)[0]
        assert 0 <= A.sum() <= 24*L**4 and 0 <= B.sum() <= 24*L**4
        assert hit.sum() <= 6*mask.sum()
        close(A[~hit], B[~hit])
        dS = A.sum()-B.sum()
        close(dS, (A-B)[hit].sum())
        assert abs(dS) <= 24*mask.sum()
        beta = .6
        a = 1/(1+math.exp(-beta*dS))
        b = 1/(1+math.exp(beta*dS))
        close(math.exp(-beta*dS)*a, b)
    print("FMC10–13     24 pairs of four-dimensional SU(2) actions and swap supports OK")


def one_population(mu, nu, q, X):
    n = len(mu)
    m, v = [q*x for x in mu], [X*y for y in nu]
    G = list(map(min, m, v))
    R = sum(G)
    L = [y/x for x, y in zip(mu, nu)]
    E = [i for i in range(n) if L[i] >= q/X]
    comp = [i for i in range(n) if i not in E]
    e0, e1 = sum((m[i] for i in E), F()), sum((v[i] for i in comp), F())
    assert e0+e1 == R and e0*e1 <= R*R/4
    assert sum(mu[i]*G[i]/m[i] for i in range(n)) == R/q
    assert sum(nu[i]*G[i]/v[i] for i in range(n)) == R/X
    c = F(1, 2)
    alpha = [[F(int(t), 20) for t in RNG.integers(10, 21, n)] for _ in range(n)]
    p = [[x/(x+y) for y in L] for x in L]
    K = [[m[i]*v[j]*alpha[i][j]*p[i][j] for j in range(n)] for i in range(n)]
    g = 2*sum(G[i]*G[j]*p[i][j]*alpha[i][j] for i, j in product(range(n), repeat=2))/R**2
    assert c <= g <= 1
    assert 2*sum(G[i]*G[j]*p[i][j] for i, j in product(range(n), repeat=2)) == R**2
    for i, j in product(range(n), repeat=2):
        assert c*G[i]*G[j]/2 <= K[i][j] <= min(m[i]*v[j], m[j]*v[i])
    assert sum(K[i][j] for i in comp for j in E) <= e0*e1
    best = math.inf
    lists = [[i for i in range(n) if subset >> i & 1] for subset in range(2**n)]
    for U, V in product(lists, repeat=2):
        C = sum((m[i] for i in U), F()) + sum((v[j] for j in V), F())
        M = sum((K[i][j] for i in range(n) if i not in U
                 for j in range(n) if j not in V), F())
        assert M >= c*max(F(), R-C)**2/2
        best = min(best, float(C)+math.sqrt(M))
    assert float(R)/2-1.e-12 <= best <= 1.5*float(R)+1.e-12
    return len(lists)**2


def population():
    count = 0
    for n, q in product((2, 3, 4, 5), (F(1), F(4), F(16))):
        for _ in range(3):
            count += one_population(random_row(n), random_row(n), q, F(16))
    print(f"FMC16–24     {count} rational population deletions, common-measure bounds OK")


def all_cuts(D, u, v):
    n, m = D.shape
    rows = np.array(list(product((0, 1), repeat=n)))
    cols = np.array(list(product((0, 1), repeat=m)))
    rest = (1-rows) @ D @ (1-cols).T
    cost = u*rows.sum(1)[:, None]+v*cols.sum(1)[None, :]
    return cost+np.sqrt(u*v*rest)


def mincut(D, u, v, edge):
    # Independent Edmonds–Karp implementation, row-column bipartite network.
    n, m = D.shape
    end = n+m+1
    exact = all(isinstance(x, int) for x in (u, v, edge))
    cap = np.zeros((end+1, end+1), dtype=object if exact else float)
    if exact:
        D = D.astype(object)
    small = 0 if exact else 1.e-13
    cap[0, 1:n+1] = u
    cap[n+1:end, end] = v
    cap[1:n+1, n+1:end] = edge*D
    flow = 0
    while True:
        queue = deque([0])
        pred = [-1]*(end+1)
        pred[0] = 0
        while queue and pred[end] < 0:
            a = queue.popleft()
            for b, capacity in enumerate(cap[a]):
                if capacity > small and pred[b] < 0:
                    pred[b] = a
                    queue.append(b)
        if pred[end] < 0:
            return flow
        bottleneck = math.inf
        b = end
        while b:
            a = pred[b]
            bottleneck = min(bottleneck, cap[a, b])
            b = a
        b = end
        while b:
            a = pred[b]
            cap[a, b] -= bottleneck
            cap[b, a] += bottleneck
            b = a
        flow += bottleneck


def graph_value(D, u, v):
    scale = math.sqrt(u*v)
    best = mincut(D, u, v, scale)
    for k in range(1, int(D.sum())+1):
        tangent = scale/(2*math.sqrt(k))
        best = min(best, mincut(D, u, v, tangent)+k*tangent)
    return best


def clears_price(D, u, v, h):
    """Decide the threshold in FMC21 using integer cuts. u,v,h are Fractions."""
    n, m = D.shape
    scale = math.lcm(u.denominator, v.denominator, h.denominator)
    U, V, H = [int(x*scale) for x in (u, v, h)]
    # t = 0 has no restriction. Every possible positive maximizer is present.
    candidates = {H-U*i-V*j for i in range(n+1) for j in range(m+1)
                  if H > U*i+V*j}
    return all(mincut(D, 2*t*U, 2*t*V, U*V) >= 2*t*H-t*t
               for t in sorted(candidates, reverse=True))


def two_chamber_bit(first, second, X, h):
    """FMC1. The two binary arrays must come from the same fixed root."""
    A, B = np.asarray(first), np.asarray(second)
    if (A.ndim != 2 or A.shape[0] == 0 or A.shape[0] != A.shape[1]
            or B.shape != A.shape
            or any(not np.isin(D, (0, 1)).all() for D in (A, B))):
        raise ValueError("two nonempty binary square tables of equal size required")
    if not all(isinstance(x, (int, F)) for x in (X, h)) or X < 1 or h <= 1:
        raise ValueError("use integer or Fraction X >= 1 and h > 1")
    A, B = A.astype(int), B.astype(int)
    X, h, q, n = F(X), F(h), F(1), len(A)
    while q <= X:
        if (clears_price(A, q/n, X/n, h)
                and clears_price(B, X/(q*n), X/n, h)):
            return 1
        q *= 2
    return 0


def matching_table():
    tables = 0
    for n, m in ((2, 3), (3, 3), (3, 2)):
        d = min(n, m)
        pairs = ([(tuple(range(n)), p) for p in permutations(range(m), n)] if n <= m
                 else [(p, tuple(range(m))) for p in permutations(range(n), m)])
        for bits in product((0, 1), repeat=n*m):
            D = np.array(bits).reshape(n, m)
            H = F(sum(bits), n*m)
            sums = [sum(int(D[i, j]) for i, j in zip(a, b)) for a, b in pairs]
            assert F(sum(sums), len(pairs)) == d*H
            assert 2**(-float(d*H)) <= sum(2.**(-k) for k in sums)/len(pairs)+1.e-14
            u, v = 2.25/n, 5./m
            cuts = all_cuts(D, u, v)
            close(cuts.min(), graph_value(D, u, v))
            # Use integer row/column weights and compare to every deletion.
            U, V, H0 = 7, 11, 5+sum(bits)
            direct = all((U*sum(out)+V*sum(off) >= H0 or
                          U*V*sum(int(D[i, j]) for i in range(n) for j in range(m)
                                  if not out[i] and not off[j]) >=
                          (H0-U*sum(out)-V*sum(off))**2)
                         for out in product((0, 1), repeat=n)
                         for off in product((0, 1), repeat=m))
            assert clears_price(D, F(U, 3), F(V, 3), F(H0, 3)) == direct
            # Check every rectangle and every deletion at the same time.
            for A in range(1, 1 << n):
                I = [i for i in range(n) if A >> i & 1]
                for B in range(1, 1 << m):
                    J = [j for j in range(m) if B >> j & 1]
                    g = min(1., 4.*D[np.ix_(I, J)].mean())
                    R = 2*min(u*len(I), v*len(J))
                    assert np.all(cuts >= g*R/16-1.e-14)
            tables += 1
    print(f"FMC21–30     {tables} binary tables, exhaustive cuts, matching averages and min-cuts OK")


def enumerated_batches():
    # Integrate the complete two-by-two experiment, without treating
    # entries in a common row or column as independent after averaging.
    n = 2
    X = F(16)
    patterns = list(product((0, 1), repeat=n*n))
    checks = 0
    for _ in range(4):
        mu, nu = random_row(3), random_row(3)
        odds = [y/x for x, y in zip(mu, nu)]
        dist = [F() for _ in patterns]
        for ys in product(range(3), repeat=2*n):
            pr = math.prod(mu[i] for i in ys[:n])*math.prod(nu[j] for j in ys[n:])
            p = [odds[i]/(odds[i]+odds[j]) for i in ys[:n] for j in ys[n:]]
            for idx, bits in enumerate(patterns):
                cond = math.prod(a if b else 1-a for b, a in zip(bits, p))
                dist[idx] += pr*cond
        assert sum(dist) == 1
        def event(test):
            return sum(d for code, d in zip(patterns, dist) if test(code))
        a = event(lambda w: w[0])
        assert event(lambda w: w[0] and w[3]) == a*a
        assert event(lambda w: w[0] and w[1]) > a*a
        for q in (F(1), F(2), F(4), F(9), X):
            R = sum(min(q*x, X*y) for x, y in zip(mu, nu))
            Fvals = [all_cuts(np.array(w).reshape(n, n), float(q/n), float(X/n)).min()
                     for w in patterns]
            e, e2 = [sum(float(d)*f**k for d, f in zip(dist, Fvals)) for k in (1, 2)]
            assert e <= 1.5*float(R)+1.e-12
            assert e2 <= float(F(5, 2)*R**2+2*X/n*R)+1.e-12
            checks += 1
    # Exponential estimate for a disjoint matching, tested where it is informative.
    for d, g in product((32, 128, 512), (F(1, 4), F(1, 2), F(3, 4), F(1))):
        p = g/2
        low = sum(math.comb(d, k)*p**k*(1-p)**(d-k)
                  for k in range(math.ceil(g*d/4)))
        assert float(low) <= math.exp(-float(g)*d/16)
        assert 2**float(g*d/4)*(1-float(g)/4)**d <= math.exp(-float(g)*d/16)
    print(f"FMC22–28     {checks} integrated batch laws, 12 matching tail checks OK")


def balance():
    for _ in range(40):
        n = int(RNG.integers(2, 6))
        X = float(RNG.integers(21, 301))
        A, B = [RNG.integers(0, 2, (n, n)) for _ in range(2)]
        def curves(q):
            return (all_cuts(A, q/n, X/n).min(),
                    all_cuts(B, X/(n*q), X/n).min())
        grid = [2.**j for j in range(int(math.log2(X))+1)]
        dyadic = max(min(curves(q)) for q in grid)
        h = F(16, 7)
        assert two_chamber_bit(A, B, int(X), h) == int(dyadic >= float(h))
        lo, hi = 1., X
        for _ in range(56):
            mid = math.sqrt(lo*hi)
            x, y = curves(mid)
            if x >= y:
                hi = mid
            else:
                lo = mid
        # A maximizer can be at the endpoint for an empty or sparse table.
        best = max(min(curves(q)) for q in (1., lo, hi, X))
        assert dyadic-1.e-11 <= best <= 2*dyadic+1.e-11
        for q in np.geomspace(1., X, 17):
            a, b = curves(q)
            assert best <= max(a, b)+1.e-10 and min(a, b) <= best+1.e-10
    full = np.ones((3, 3), dtype=int)
    for d in (F(-1, 10**50), F(), F(1, 10**50)):
        assert two_chamber_bit(full, full, 16, 4+d) == int(d <= 0)
    for h in (2, 5, 10, 100, 1000):
        X = 10000*h*h
        N = math.ceil(4*X/h)
        R = 64*h
        assert 6*math.exp(-N*h/X) < .11
        for g in (.5, .75, 1.):
            assert g*R/32 >= h
            assert 6*math.exp(-N*g*R/(32*X)) <= 6*math.exp(-N*h/X)
    print("FMC1–3/29    40 two-room tables, 680 crossings, 15 threshold checks OK")


def high_frequency():
    for exponent in range(5, 16):
        m = 2**exponent
        X = m**4
        eta = F(1, X**2)
        for r in (1, m, 16*m, m*m):
            e = F(r, X)
            mu = [eta, 1-eta]
            nu = [1-e+eta*e, e*(1-eta)]
            assert sum(nu) == sum(mu) == 1
            R = sum(min(m*m*x, X*y) for x, y in zip(mu, nu))
            assert r <= R <= r + m*m*eta
            assert min(m*m*sum(mu), X*sum(nu)) == m*m
            # Off-spike fake, on-spike real. Exact posterior refresh.
            A, B = mu[1]*nu[0], mu[0]*nu[1]
            assert A*B/(A+B) <= e*eta
            N = X//(m*r)
            assert N*(e+eta)+N*N*e*eta < F(2, m)
        delta = F(1, X**3)
        f = [1-delta/2, delta/2]
        g = f[::-1]
        assert sum(map(min, f, g)) == delta
        weights = [(a*b, c*d) for (a, d), (b, c) in product(zip(f, g), zip(g, f))]
        # Also compute directly with indices to catch an orientation error.
        direct = [(f[i]*g[j], g[i]*f[j]) for i, j in product(range(2), repeat=2)]
        assert sorted(weights) == sorted(direct)
        assert sum(x*y/(x+y) for x, y in direct) <= delta
        assert X**2*delta == F(1, X)
    for _ in range(60):
        n, m = (int(x) for x in RNG.integers(1, 20, 2))
        e, f, g = [F(int(x), 10000) for x in RNG.integers(0, 50, 3)]
        assert 1-(1-e)**n*(1-f)**m*(1-g)**(n*m) <= min(1, n*e+m*f+n*m*g)
    print("FMC31–36     44 spike scales, 11 hidden fibres and 60 error budgets OK")


def blind_order(items, earlier, remaining, pick):
    # Deliberately does not take the initial labels. None means exhausted.
    if len(items) < 2:
        return list(items)
    if remaining == 0:
        return None
    pivot = items[pick(len(items))]
    left, right = [], []
    for x in items:
        if x == pivot:
            continue
        choice = earlier(x, pivot)
        if choice is None:
            return None
        (left if choice else right).append(x)
    first = blind_order(left, earlier, remaining-1, pick)
    last = blind_order(right, earlier, remaining-1, pick)
    return None if first is None or last is None else first+[pivot]+last


def prefix_cost(order, labels, u, v):
    return min(u*sum(not labels[i] for i in order[:k])
               + v*sum(labels[i] for i in order[k:]) for k in range(len(order)+1))


def blind_checks():
    count = 0
    for m in range(2, 6):
        edges = list(combinations(range(m), 2))
        for orientations in product((0, 1), repeat=len(edges)):
            wins = [0]*m
            for (i, j), bit in zip(edges, orientations):
                wins[i if bit else j] += 1
            assert sum(k*(m-1-k) for k in wins) >= math.comb(m, 3)
            assert sum(max(k, m-1-k) for k in wins)*6 <= m*(5*m-4)
            count += 1
    ranks = 0
    for _ in range(120):
        n = int(RNG.integers(2, 12))
        X = int(RNG.integers(16, 2048))
        q = int(RNG.integers(1, X+1))
        labels = RNG.permutation([0]*n+[1]*n)
        odds = [F(2)**int(x) for x in RNG.integers(-16, 12, size=2*n)]
        def compare(i, j):
            if odds[i] >= 4*odds[j]:
                return True
            if odds[j] >= 4*odds[i]:
                return False
            return bool(RNG.integers(2))
        order = blind_order(list(range(2*n)), compare, 2*n, RNG.integers)
        for i, j in combinations(order, 2):
            assert 16*odds[i] >= odds[j]
        cost = prefix_cost(order, labels, F(q, n), F(X, n))
        bound = (F(q, n)*sum(not labels[i] and 4*X*w >= q for i, w in enumerate(odds))
                 + F(X, n)*sum(labels[i] and X*w < 4*q for i, w in enumerate(odds)))
        assert cost <= bound
        ranks += 1
    assert blind_order([0, 1], lambda i, j: None, 3, RNG.integers) is None
    assert blind_order([0, 1], lambda i, j: True, 0, RNG.integers) is None
    hidden = 0
    for m in range(2, 19):
        outside = m//2
        for a in range(1, m):
            b = m-a
            law = [F(math.comb(outside, j)*math.comb(m-outside, a-j), math.comb(m, a))
                   for j in range(a+1)]
            assert sum(law) == 1
            assert sum(2**j*mass for j, mass in enumerate(law)) <= F(3, 2)**a
            assert float(sum(mass for j, mass in enumerate(law)
                             if 4*j > 3*a)) <= math.exp(-a/12)
            if m <= 10:
                for locs in combinations(range(m), a):
                    flags = [i not in locs for i in range(m)]
                    if (4*sum(not v for v in flags[:m-outside]) >= a
                            and 4*sum(flags[outside:]) >= b):
                        assert prefix_cost(list(range(m)), flags, F(1, a), F(1, b)) >= F(1, 4)
            hidden += 1
    for k in (1, 3, 9, 33, 101):
        error = sum(F(math.comb(k, j)*4**j, 5**k) for j in range((k+1)//2))
        assert error <= F(4, 5)**k
    for m in (4, 16, 256, 4096):
        delta = F(1, m+2)
        D = math.ceil(math.log(4*m*m/float(delta))/math.log(6/5))
        k = 1
        while F(4, 5)**k > delta/(2*m*D):
            k += 2
        assert 2*m*m*F(5, 6)**D <= delta/2
        assert 2*m*D*F(4, 5)**k <= delta
    for k in range(-16, 17):
        x = F(2)**k
        assert int(x >= F(1, 4))+x*(x < 4) <= 5*min(1, x)
    print(f"FMC37–44     {count} tournaments, {ranks} blind rankings, {hidden} hidden label laws OK")


def controls():
    v1, v3 = (1/math.tanh(math.pi*j/32) for j in (1, 3))
    for k in (1, 3):
        assert 0 < (4*v1*v3/(v1+v3)**2)**k < 1
    assert F(2**6, 3**3) == F(64, 27)
    for x in (1., 10., 100., 1000.):
        a = x/100000
        E = 2*math.asinh(math.sin(math.pi*a/x))/a
        close(x*E, 2*math.pi, 1.e-9)
        assert 2*x*E < 32
        if x >= 100.:
            assert E < .1
    for p, q in product(range(1, 8), repeat=2):
        u, v = F(1), F(p+q, p+q+1)
        def trace(k):
            return p*u**k+q*v**k
        assert trace(1)*trace(3)-trace(2)**2 == p*q*u*v*(u-v)**2 > 0
    assert 2-40*F(1, 20) == 0
    for k in range(4, 29):
        L = 2**k
        assert 4*math.sin(math.pi/L)**2*math.log(L) < 1
        assert 1/L < 1/k and 16/L <= 1
    close(8*math.sin(math.pi/4)**2, 4.)
    print("Controls     U(1), Maxwell two box orders, BZ, thermal N=4, fixed Zc and bare UV OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true", help="check Lean and all printed axioms")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    docs()
    finite_fibres()
    wilson()
    population()
    matching_table()
    enumerated_batches()
    balance()
    high_frequency()
    blind_checks()
    controls()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
