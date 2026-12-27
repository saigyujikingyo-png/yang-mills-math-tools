"""Finite checks for RECT. No data files, network access or production sampling."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = Path(os.environ.get("VERIFIED_CORE", here.parents[3] / "VerifiedCore"))
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Rectangle240\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Rectangle240\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 52
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


errors = []


def check(x, y, tol=4e-10):
    e = np.max(np.abs(np.asarray(x) - np.asarray(y)))
    errors.append(float(e))
    assert e <= tol, e


def bound(x, y=1.):
    assert np.all(np.asarray(x) <= np.asarray(y) + 1.e-10), (x, y)


def norm(x):
    return x / x.sum()


def kl(p, r):
    return np.sum(p * np.log(p / r))


def geometry():
    # Axes x, t, y, z. Ownership is invariant under translations of y,z.
    faces = cut = local = 0
    for n, q, g, h in product((2, 3, 4), (2, 3, 5), (2, 3), (1, 2, 4)):
        step = 2*g+4
        T, N = step*q, h*n

        def edge(x, t, a):
            # Column after cut j, rectangle, left/right subrectangle.
            x, t = x % T, t % N
            j, r = divmod(x, step)
            i, s = divmod(t, h)
            base = s == 0 and a != 1
            inside = (r < 2*g if a == 0 else r <= 2*g)
            mid = a != 0 and r == g
            side = a != 0 and r in (0, 2*g)
            fixed = base and inside
            col = None if fixed or mid else (j - int(r < g)) % q
            cell = None if base or not inside or side else (j, i)
            half = None if cell is None or mid else int(r >= g)
            return col, cell, half, fixed, side, x, t, a

        for x, t in product(range(T), range(N)):
            for a, b in combinations(range(4), 2):
                f = [edge(x, t, a), edge(x, t, b),
                     edge(x+(a == 0), t+(a == 1), b),
                     edge(x+(b == 0), t+(b == 1), a)]
                faces += 1
                assert len({v[0] for v in f} - {None}) <= 1
                cells = {v[1] for v in f} - {None}
                assert len(cells) <= 1
                if cells:
                    j, i = next(iter(cells))
                    assert len({v[2] for v in f} - {None}) <= 1
                    for _, cell, _, fixed, side, xx, tt, d in f:
                        if cell is not None:
                            continue
                        # A face entering the box must meet exactly a base or an end wall.
                        assert xx//step == j
                        if fixed:
                            assert tt in (i*h, ((i+1)*h) % N) and d != 1
                        else:
                            assert side and tt//h == i and d != 0
                        local += 1
                cut += any(v[5] % step == g and v[7] != 0 for v in f)
    print("plaquettes", faces, "touching cuts", cut, "boundary incidences", local)


def omit(x, j, q):
    # Sum over one binary column, then pull the marginal back to every original entry.
    a = x.reshape((2,)*q+x.shape[1:])
    return np.broadcast_to(a.sum(axis=j, keepdims=True), a.shape).reshape(x.shape)


def dtc(p, q, d=2):
    # Columns first. Last dimension indexes conditions if present.
    a = p.reshape((d,)*q+(-1,))
    z = a.sum(axis=tuple(range(q)), keepdims=True)
    v = np.log(z/a)
    for j in range(q):
        v += np.log(a/a.sum(axis=j, keepdims=True))
    return v.reshape(p.shape)


def posterior_test(P, G, price, rng, q):
    pc = P.sum(axis=1)
    pmc = P @ G
    pm = pmc.sum(axis=0)
    full = pmc / pc[:, None]
    post = [omit(pmc, j, q)/omit(pc, j, q)[:, None] for j in range(q)]
    d = dtc(pc, q)
    ratio = sum(np.log(y) for y in post) - np.log(pm) - (q-1)*np.log(full)
    check(ratio, d[:, None])
    # Column product given the latent values, checked by full marginalization.
    independent = np.ones_like(pmc) * pm
    for j in range(q):
        u = pmc.reshape((2,)*q+(-1,)).sum(
            axis=tuple(i for i in range(q) if i != j), keepdims=True)
        independent *= np.broadcast_to(u, (2,)*q+(len(pm),)).reshape(pmc.shape)/pm
    check(np.log(pmc), np.log(independent))
    bound(pc @ d, P.sum(axis=0) @ price)
    # The mixed exponent, the joint exponent and a conditional Jensen consequence.
    h = P @ np.exp(-price/(q-1)) / pc
    mixed = pc @ (np.exp(d)*h**(q-1))
    ordinary = np.sum(P*np.exp((d[:, None]-price)/(q-1)))
    bound(mixed)
    bound(ordinary**(q-1), mixed)
    bound(pc @ np.exp(d-P @ price/pc), mixed)
    # Tilt both levels, leaving the kernel G unchanged. The last tilt is the
    # optimizer of the mixed exponential, independently of validity of the bound.
    tilts = [norm(P*np.exp(rng.normal(size=P.shape)*2)),
             norm(P*np.exp(rng.normal(size=(len(pc), 1)))),
             norm(P*np.exp(d[:, None]-price/(q-1))*h[:, None]**(q-2))]
    for k, S in enumerate(tilts):
        sc = S.sum(axis=1)
        smc = S @ G
        sm = smc.sum(axis=0)
        sf = smc / sc[:, None]
        a = kl(sc, pc)
        b = np.sum(S*np.log((S/sc[:, None])/(P/pc[:, None])))
        check(kl(S, P), a+b)
        I = np.sum(smc*np.log(sf/sm))
        d0, ds = kl(sm, pm), np.sum(smc*np.log(sf/full))
        dj = cost = 0.
        for j, proj in enumerate(post):
            y = omit(smc, j, q) / omit(sc, j, q)[:, None]
            dj += np.sum(smc*np.log(y/proj))
            cost += np.sum(smc*np.log(sf/y))
        check(sc @ d, I-cost+d0-dj+(q-1)*ds)
        bound(d0-dj, a)
        bound(ds, b)
        charge = S.sum(axis=0) @ price
        bound(I, charge)
        penalty = sc @ d - charge - a - (q-1)*b
        bound(penalty, 0.)
        if k == 2:
            check(penalty, np.log(mixed))
    return pmc.size, mixed


def true_rectangles(rng):
    tests = labels = entries = wrong = 0
    extrema = []
    for q, n, reps in ((2, 2, 12), (2, 3, 3), (3, 2, 4)):
        m, num = q*n, 2**(2*n*q)
        walls = np.arange(num, dtype=np.int64)[:, None]
        x = ((walls >> np.arange(2*m)) & 1).reshape(num, q, 2, n)
        # Each expanded column has its two own wall ends and one observed bit.
        h = (x.reshape(num, q, 2*n) @ (2**np.arange(2*n)))
        rows = np.array(list(product(range(2), repeat=q)))
        for _ in range(reps):
            Z = 4
            pz = norm(rng.uniform(.1, 1, Z))
            # Local base F is a strict projection of the nonuniform public variable Z.
            f = (np.arange(Z)[:, None] >> (np.arange(m) % 2)) & 1
            L, R = np.exp(rng.normal(size=(2, m, 2, 2, 2)))
            A = np.exp(rng.normal(size=(Z, q, 2, 2**(2*n))))
            tables = []
            marginal = np.zeros((m, 2, 2))
            for z in range(Z):
                prior = np.ones((len(rows), num))
                for j in range(q):
                    prior *= A[z, j, rows[:, j, None], h[:, j]]
                K, G = np.ones(num), np.ones((num, 1))
                local = []
                for e in range(m):
                    j, i = divmod(e, n)
                    l, r = x[:, j, 0, i], x[:, (j+1) % q, 1, i]
                    a, b = L[e, f[z, e]], R[e, f[z, e]]
                    weights = a[l] * b.T[r]
                    denom = (a @ b)[l, r]
                    check(weights.sum(axis=1), denom)
                    post = weights / denom[:, None]
                    K *= denom
                    G = (G[:, :, None]*post[:, None, :]).reshape(num, -1)
                    local.append(post)
                check(G.sum(axis=1), 1.)
                P = norm(prior * K)
                # Compare with the direct unsplit product before any normalizations.
                raw = np.ones_like(G)
                for e in range(m):
                    j, i = divmod(e, n)
                    l, r = x[:, j, 0, i], x[:, (j+1) % q, 1, i]
                    y = np.arange(2**m) >> (m-1-e) & 1
                    raw *= L[e, f[z, e], l[:, None], y] * R[e, f[z, e], y, r[:, None]]
                check(np.log(norm(prior @ raw)), np.log(P @ G))
                for e, g in enumerate(local):
                    marginal[e, f[z, e]] += pz[z]*(P.sum(axis=0) @ g)
                tables.append((P, G, local))
            marginal /= marginal.sum(axis=-1, keepdims=True)
            for z, (P, G, local) in enumerate(tables):
                r = marginal[np.arange(m), f[z]]
                fake = np.array([P.sum(axis=0) @ g for g in local])
                wrong += np.max(abs(r-fake)) > 1.e-6
                for base in (r, rng.dirichlet([1., 1.], m)):
                    price = sum((g*np.log(g/v)).sum(axis=1) for g, v in zip(local, base))
                    product_r = np.array([1.])
                    for v in base:
                        product_r = np.kron(product_r, v)
                    check(price, np.sum(G*np.log(G/product_r), axis=1))
                    size, mixed = posterior_test(P, G, price, rng, q)
                    entries += size
                    tests += 1
                    labels += G.size
                    extrema.append(mixed)
    assert wrong == tests//2
    print("posterior tests", tests, "entries", entries, "bridge entries", labels,
          "wrong denominator detected", wrong, "mixed range", min(extrema), max(extrema))


def group(p, q, d, keep):
    # p has one row per expanded configuration and one column per label.
    keys = p.reshape((d,)*q+(-1,))
    v = keys.sum(axis=tuple(i for i in range(q) if i not in keep), keepdims=True)
    return np.broadcast_to(v, keys.shape).reshape(p.shape)



def reduced(x, q, d, keep):
    # Projection onto a set of columns and the untouched final (label) axis.
    a = x.reshape((d,)*q+(-1,))
    return a.sum(axis=tuple(i for i in range(q) if i not in keep)).reshape(-1, a.shape[-1])


def tilted_trial(p, alt, G, q, code, d, dA, logcost, price, loss, trial):
    # Four independent changes of law, with every divergence measured using
    # its own marginalized reference. No Markov assumption on tilted columns.
    k, u, allj = q//2, q-1, frozenset(range(q))
    J = logcost.sum(axis=1)
    pc = np.bincount(code, weights=p)
    pj, qj = p[:, None]*G, alt[:, None]*G
    dc = dtc(pj, q, 4)
    py, qy = pj.sum(axis=0), qj.sum(axis=0)
    tilts = [norm(p*trial)]
    for gamma, V in (((q-k)/k, price+(q-k)/k*loss),
                     (2 if q == 3 else 1, price+(2 if q == 3 else 1)*loss),
                     (2 if q == 3 else 1, J)):
        alpha = 1+gamma
        H = np.bincount(code, weights=p*np.exp(-V/u))/pc
        w = np.exp(d/alpha-V/u) * H[code]**(u/alpha-1)
        h = np.sum(p*w)
        bound(h)
        bound(p @ np.exp((d-V)/max(u, alpha)))
        tilted = norm(p*w)
        tc = np.bincount(code, weights=tilted)
        check(tilted @ (d-V) - u*kl(tilted, p)-(alpha-u)*kl(tc, pc), alpha*np.log(h))
        tilts.append(tilted)
    blocks = [allj-{(r+2*i) % q for i in range(k)} for r in range(q)]
    for s in tilts:
        sc = np.bincount(code, weights=s)
        sj = s[:, None]*G
        sy = sj.sum(axis=0)
        t0, w0 = kl(sy, py), kl(sy, qy)
        a, h = kl(sc, pc), kl(s, p)
        b = h-a
        cache = {}

        def costs(B):
            B = frozenset(B)
            if B not in cache:
                cs, cp = (reduced(x, q, 2, B) for x in (sc, pc))
                m, n, v = (reduced(x, q, 4, B) for x in (sj, pj, qj))
                cache[B] = np.array([kl(cs, cp), kl(m.sum(1), n.sum(1)), kl(m, n), kl(m, v)])
            return cache[B]
        asum, hsum, tsum, _ = sum(costs(allj-{j}) for j in allj)
        _, _, tb, wb = sum(costs(B) for B in blocks)
        bound(tb, tsum)
        bound(q*w0, wb)
        gamma = q/k-1
        mean_dc = (sj*dc).sum()
        bound(s @ (d-dA), u*b-hsum+asum)
        bound(s @ (dA-price), mean_dc+t0-tsum+hsum)
        check(mean_dc-gamma*(s @ loss), (tb-wb)/k+w0-t0)
        bound(s @ (d-price-gamma*loss), u*b+asum-(1-1/k)*tsum-gamma*w0)
        bound(s @ (d-J), u*b+(3 if q == 3 else 2)*a)
        # Tilted segment entropies are computed as negative KL, without
        # subtracting any entropy of Y. The cyclic mean is concave.
        if q >= 4:
            g, f = [0.], [0.]
            for r in range(1, q+1):
                _, _, t, w = np.mean(
                    [costs({(i+j) % q for j in range(r)}) for i in allj], axis=0)
                g.append(t-t0)
                f.append(w0-w)
            bound(np.diff(f, n=2), 0.)
            c = (f[q]+g[q])-(f[q-1]+g[q-1])
            bound(f[3], 2*f[1]+c)
            mean_neighbours = np.mean([
                costs({(j-1) % q, (j+1) % q})[3] for j in range(q)])
            cn = f[3] - (w0-mean_neighbours)
            ct = f[q]-f[q-1]
            bound(ct, cn)
            bound(cn-ct, h-tsum/q)
            bound(f[3], 2*f[1]+cn)
            bound(2*f[q], q*f[1]+(q-2)*cn+2*ct)
            check(mean_dc, f[q]+g[q]-q*c)
            bound(mean_dc, -f[q]-g[q]+q*f[1]+2*g[q-1])
            bound(s @ (d-price-loss), u*b+asum-(1-2/q)*tsum-w0)
        # Recheck the tilted two-block Gram argument on every prefix.
        for j in range(q-1):
            P, S = (x.reshape(4**j, 4, -1) for x in (p, s))
            sn, pn = S.sum(axis=(1, 2), keepdims=True), P.sum(axis=(1, 2), keepdims=True)
            S, P = S/sn, P/pn
            ratio = P/(S.sum(axis=1, keepdims=True)*S.sum(axis=2, keepdims=True))
            cost = logcost[:, j].copy()
            if j == 0:
                cost += logcost[:, -1]
            bound((S*np.sqrt(ratio)*np.exp(-.5*cost.reshape(S.shape))).sum(axis=(1, 2)))


def sharp_families():
    # The two extremal families are strictly positive at every finite parameter.
    nmask = nsum = 0
    for q in range(2, 9):
        gamma = 2 if q == 3 else 1
        for d in (1, 3, 6, 9):
            x = 10.**(-d)
            noise = x**(q+1)
            K = np.array([[1., noise], [noise, x]])
            root = np.sqrt(x-noise**2)
            M = (K+root*np.eye(2))/np.sqrt(1+x+2*root)
            check(M @ M, K)
            # Keep extremely small off-axis products exact; even positive
            # tables have probabilities below the binary64 exponent range.
            xf = F(1, 10**d)
            sf = xf**(q+1)
            N = np.array([[1-sf, sf], [sf, 1-sf]], dtype=object)
            T = N @ np.array([[1, sf], [sf, xf]], dtype=object) @ N
            words = np.array(list(product(range(2), repeat=q)))
            weights = T[words, np.roll(words, -1, axis=1)].prod(axis=1)
            Z = np.trace(np.linalg.matrix_power(T, q))
            assert weights.sum() == Z
            logp = np.log(float(weights[-1]/Z))
            logr = np.log(float((1-sf)**(2*q)*xf**q/Z))
            delta = q*np.log(2*x)-np.log(float(Z))
            a, b = -logp, logp-logr
            score = (q-1)*logp-gamma*delta
            for j in range(q):
                others = np.delete(words, j, axis=1).all(axis=1)
                score -= np.log(float(weights[others].sum()/Z))
            bound(score, (1+gamma)*a+(q-1)*b)
            if d == 9:
                assert logr+score/(.9*(1+gamma)) > 0
            nmask += 1
        for m in (2, 3, 4):
            t = F(1, m**2)
            # Exact rational product around the circle, starting at a midpoint.
            T = np.full((m+1, m+1), t/(m+1), dtype=object)
            for i in range(m+1):
                T[i, i] += 1-t
            r = (1-t)**(3*q)
            matrices = []
            # Only the group block is translated; the exceptional symbol is fixed.
            for c in range(m):
                U = T.copy()
                U[:, 1:] = np.roll(U[:, 1:], c, axis=1)
                matrices.append(T @ U @ T)
            # Group the full word expansion by its sum. The recursion keeps
            # every cyclic product, including its ordering and multiplicity.
            tab = [np.eye(m+1, dtype=object)] + [np.zeros_like(T) for _ in range(m-1)]
            for _ in range(q):
                tab = [sum(tab[(i-c) % m] @ matrices[c] for c in range(m)) for i in range(m)]
            for i in range(m):
                assert np.trace(tab[i]) == m**(q-1)*(1+m*r*(i == 0))
            y = np.diag(sum(tab))/(m**q*(1+r))
            assert y[0] == (r+(1-r)/(m+1))/(1+r)
            assert all(z == (1-y[0])/m for z in y[1:])
            assert (T[0, 0]*(T @ T)[0, 0])**q/(m*(1+r)) > 0
            nsum += 1
        # Explicit lower contribution of one event for two smaller denominators.
        m = 10.**(3*q+8)
        r = (1-m**-2)**(3*q)
        # Use an upper bound on Bernoulli KL by minus log of the rarer mass.
        p0 = (r+(1-r)/(m+1))/(1+r)
        g = 1-(m/(m+1)**2)*m**-4 / ((1-m**-2)**2+(1-(1-m**-2)**2)/(m+1))
        assert .49 < p0 < .51 and .99 < g <= 1
        score = (q-1)*np.log((1+m*r)/(1+r)) + q*np.log(min(p0, 1-p0))
        logmass = -np.log(m*(1+r)) + 3*q*np.log(1-m**-2)
        assert logmass + score/(.9*(q-1)) > 0
    print("strictly positive rare-bit tables", nmask, "exact modular expansions", nsum)


def extreme_triangle():
    checks = triples = 0
    for B in range(2, 6):
        for d in range(1, 5):
            box = list(product(range(B), repeat=d))
            rings = {}
            for x in box:
                rings.setdefault(sum(i*i for i in x), set()).add(x)
            S = max(rings.values(), key=len)
            assert len(S)*(1+d*(B-1)**2) >= B**d
            twice = {tuple(2*i for i in x) for x in S}
            for x, y in product(S, repeat=2):
                assert (tuple(i+j for i, j in zip(x, y)) in twice) == (x == y)
                checks += 1
            distinct = [set() for _ in range(3)]
            for x, v in product(box, S):
                y = tuple(i+j for i, j in zip(x, v))
                z = tuple(i+2*j for i, j in zip(x, v))
                for i, pair in enumerate(((x, y), (y, z), (x, z))):
                    distinct[i].add(pair)
            assert all(len(a) == len(box)*len(S) for a in distinct)
            triples += len(box)*len(S)
    print("sphere checks", checks, "triangle triples", triples)


def cycle_checks(rng):
    tilt_rng = np.random.default_rng(24002)
    steps = count = states = gauges = 0
    for q in range(2, 7):
        t = q-1
        k = q//2
        gamma = (q-k)/k
        S = [{(j+2*i) % q for i in range(k)} for j in range(q)]
        assert all(sum(i in s for s in S) == k for i in range(q))
        assert all(not any((i+1) % q in s for i in s) for s in S)
        a = np.array(list(product(range(4), repeat=q)))
        h = a % 2
        c = a // 2
        code = (c @ (2**np.arange(t, -1, -1)))
        hcode = (h @ (2**np.arange(t, -1, -1)))
        for _ in range(6):
            U, V, X, Y = np.exp(rng.normal(size=(4, q, 2, 2)))
            K, D = U @ V, X @ Y
            prior = np.exp(rng.normal(size=(q, 4)))[np.arange(q), a].prod(axis=1)
            left, right = h, np.roll(h, -1, axis=1)
            Kprod = K[np.arange(q), left, right].prod(axis=1)
            Dprod = D[np.arange(q), left, right].prod(axis=1)
            p, alt = norm(prior*Kprod), norm(prior*Dprod)
            P = np.zeros((2**q, 2**q))
            P[code, hcode] = p
            pc = P.sum(axis=1)
            d = dtc(pc, q)[code]
            dA = dtc(p, q, 4)
            # Fully split the refinement loss, including the conditional DTC of the rest.
            extra = dtc(P.T, q).T[code, hcode]
            for j in range(q):
                other = np.asarray(sorted(set(range(q)) - {j}))
                hs = (h[:, other] @ (2**np.arange(t)))
                cj = (c[:, other] @ (2**np.arange(t)))
                both = np.bincount(hs + code*2**t, weights=p)[hs+code*2**t]
                without = np.bincount(hs + cj*2**t, weights=p)[hs+cj*2**t]
                extra += np.log(both / without * omit(pc, j, q)[code]/pc[code])
            check(dA, d+extra)
            # Gram witnesses from the exact nonnegative decomposition of each kernel.
            logcost = np.empty((len(a), q))
            G = np.ones((len(a), 1))
            price = np.zeros(len(a))
            for j in range(q):
                l, r = left[:, j], right[:, j]
                b = rng.uniform(.05, 1, 2)
                b /= np.linalg.norm(b)
                exact = U[j, l]*V[j].T[r]/K[j, l, r, None]
                logcost[:, j] = -2*np.log(exact @ b)
                g = X[j, l]*Y[j].T[r]/D[j, l, r, None]
                G = (G[:, :, None]*g[:, None, :]).reshape(len(a), -1)
                price += (g*np.log(g/(p @ g))).sum(axis=1)
            info = np.zeros(len(a))
            for j in range(t):
                z = p.reshape(4**j, 4, -1)
                ratio = z*z.sum(axis=(1, 2), keepdims=True)
                ratio /= z.sum(axis=1, keepdims=True)*z.sum(axis=2, keepdims=True)
                info += np.log(ratio).ravel()
                cost = logcost[:, j].copy()
                if j == 0:
                    cost += logcost[:, -1]
                term = ratio*np.exp(-cost.reshape(z.shape))
                bound((z*term).sum(axis=(1, 2)), z.sum(axis=(1, 2)))
                steps += len(z)
            check(info, dA)
            bound(p @ np.exp((d-logcost.sum(axis=1))/(3*q-2)))
            # Approximate kernel: Q has a conditional product, P a conditional cycle.
            pjoint, qjoint = p[:, None]*G, alt[:, None]*G
            py, qy = p @ G, alt @ G
            post, target = pjoint / py, qjoint / qy
            check(sum(np.log(group(target, q, 4, {j})) for j in range(q)),
                  np.log(target))
            charge = np.log((p @ (Dprod/Kprod))*Kprod/Dprod)
            check(np.log(p/alt), charge)
            ell = np.log(post/target)
            check(ell, charge[:, None]-np.log(py/qy))
            loss = np.zeros_like(post)
            for s in S:
                B = set(range(q))-s
                loss += np.log(group(post, q, 4, B)/group(target, q, 4, B))
            check(dtc(post, q, 4), gamma*ell-loss/k)
            bound(p @ d, p @ (price + gamma*charge))
            bound(p @ np.exp((d-price-gamma*charge)/(3*q+1+2*gamma)))
            tilted_trial(p, alt, G, q, code, d, dA, logcost, price, charge,
                         np.exp(2*tilt_rng.normal(size=p.shape)))
            # One-sided log error after optimal row/column shifts for each 2x2 table.
            error = np.zeros(len(p))
            for j in range(q):
                l, r = left[:, j], right[:, j]
                delta = np.log(D[j]/K[j])
                shifts = []
                for w in delta[0]-delta[1]:
                    u = np.array([w, 0.])
                    v = np.max(delta-u[:, None], axis=0)
                    shifts.append(u[l]+v[r]-delta[l, r])
                residual = min(shifts, key=lambda y: p @ y)
                bound(0., residual)
                s, b = p @ (l == 0), p @ (r == 0)
                t0 = p @ ((l == 0) & (r == 0))
                cross = delta[0, 0]+delta[1, 1]-delta[1, 0]-delta[0, 1]
                t1 = min(s, b) if cross >= 0 else max(0., s+b-1)
                check(p @ residual, (t1-t0)*cross)
                gauges += 1
                error += residual
            bound(p @ d, p @ (price+gamma*error))
            bound(p @ np.exp((d-price-gamma*error)/(3*q+1+2*gamma)))
            count += 1
            states += pjoint.size
    print("cycle tables", count, "prefixes", steps, "conditional entries", states,
          "binary row/column corrections", gauges)


def binary():
    # Exact rational weights. F1 is fixed. F2 reveals (b,c) with an independent
    # second wall pair. Independent noise is added to both private observations.
    K = [[F(9, 7) if x == y else F(1) for y in range(2)] for x in range(2)]
    L = [[2, 1], [1, 2]]
    R = [[F(11, 21), F(5, 21)], [F(5, 21), F(11, 21)]]
    total = np.zeros((2, 2), dtype=object)
    tests = 0
    for b, c in product(range(2), repeat=2):
        a = np.zeros((2, 2), dtype=object)
        for l, r in product(range(2), repeat=2):
            check_kernel = sum(L[l][m]*R[m][r] for m in range(2))
            assert check_kernel == K[l][r]
            a[l, r] = 3**((b == c)+(l == b)+(r != c))*K[l][r]
        assert a[0, 0]*a[1, 1] / (a[0, 1]*a[1, 0]) == F(81, 49)
        total += a
        det = lambda f: f[0, 0]*f[1, 1]-f[0, 1]*f[1, 0]
        for j in range(1, 32):
            t = F(j, 64)
            B = np.array([[1-t, t], [t, 1-t]], dtype=object)
            noisy = B @ a @ B.T
            assert det(noisy) == (1-2*t)**2*det(a) > 0
            tests += 1
    assert all(x == 36 for x in total.flat)
    # The gap in the odd triangle has an integer witness.
    p = np.array([1 if x[0] == x[1] == x[2] else 9 for x in product(range(2), repeat=3)])
    p = norm(p)
    gap = p @ (dtc(p, 3) - np.log(8*p))
    check(14*gap, 28*np.log(7.)-27*np.log(3.)-15*np.log(5.))
    assert gap > 0 and 7**28 > 3**27*5**15
    print("binary rational determinants", tests, "odd triangle gap", gap)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Run python3 -IB check.py [--lean] without optimization")
    rng = np.random.default_rng(24001)
    np.seterr(all="raise")
    geometry()
    true_rectangles(rng)
    cycle_checks(rng)
    binary()
    sharp_families()
    extreme_triangle()
    print("RECT maximum absolute residual %.5g" % max(errors))
    if "--lean" in sys.argv[1:]:
        lean()
