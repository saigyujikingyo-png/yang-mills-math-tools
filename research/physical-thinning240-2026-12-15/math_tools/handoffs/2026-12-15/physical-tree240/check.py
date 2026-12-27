"""Offline finite checks for TCU. No physical sampling and no file outputs."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import math
import os
import random
import re
import subprocess
import sys

import numpy as np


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
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Tree240\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Tree240\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(results) == len(set(names)) == 29
    assert sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


def exact_probabilities():
    # Two rows with a public bit and three private bits each.
    rows = list(product(range(2), repeat=4))
    w = [1 + (i*i+7*i+13) % 17 for i in range(16)]
    pi = dict(zip(rows, (F(x, sum(w)) for x in w)))
    q = {tuple(zip(x, y)): pi[x]*pi[y] for x, y in product(rows, repeat=2)}
    eps = min(q.values())/2
    p = {u: v + eps * (-1)**sum(map(sum, u)) for u, v in q.items()}
    assert sum(p.values()) == 1 and min(p.values()) > 0
    for h in range(2):
        for x in rows:
            assert sum(v for u, v in p.items() if tuple(t[h] for t in u) == x) == pi[x]

    def proj(u, drop):
        return tuple(t for i, t in enumerate(u) if i not in drop)

    def marginal(values, drop):
        out = {}
        for u, v in values.items():
            key = proj(u, drop)
            out[key] = out.get(key, F())+v
        return {u: out[proj(u, drop)] for u in values}

    minus = {}
    for i in (1, 2, 3):
        minus[i] = marginal(q, [i])
        assert minus[i] == marginal(p, [i])
    count = 0
    for k in (2, 3):
        for e in combinations((1, 2, 3), k):
            l = marginal(q, e)
            lp = marginal(p, e)
            for u in q:
                prod = math.prod(minus[i][u] for i in e)
                dt = q[u]**(k-1) * l[u]/prod
                dtp = p[u]**(k-1) * lp[u]/prod
                assert dtp == dt * (p[u]/q[u])**(k-1)
                assert dt / q[u]**(k-1) == l[u]/prod
                assert (p[u]/q[u])**(k-1) * dt / p[u]**(k-1) == l[u]/prod
                count += 1
    print("TCU exact density and deletion cases", count)
    # The I threshold and the DTC threshold can discard different masses.
    rows2 = {x: F(3 if x[0] == x[1] else 1, 8) for x in product(range(2), repeat=2)}
    kept = sum(a*b for a, b in product(rows2.values(), repeat=2) if 16*a*b >= 2)
    assert sum(rows2.values())**2 == 1 and kept == F(9, 16)
    print("TCU separate DTC event mass", kept)


def exact_rows():
    rng = random.Random(240519)

    def determinant(a):
        if len(a) == 1:
            return a[0][0]
        return sum((-1)**i * x * determinant([r[:i]+r[i+1:] for r in a[1:]])
                   for i, x in enumerate(a[0]))

    count = 0
    for r in (1, 2, 3):
        for _ in range(35):
            # The first r columns give coordinates, the rest are linear forms.
            forms = [[rng.randrange(-3, 4) for _ in range(r)] for _ in range(4)]
            base = [[int(i == j) for i in range(r)] for j in range(r)]
            base += [[rng.randrange(-5, 6) for _ in range(r)] for _ in range(5)]
            vals = []
            for x in base:
                row = x + [sum(a*b for a, b in zip(t, x)) for t in forms]
                if any(row):
                    vals.append([F(a, sum(map(abs, row))) for a in row])
            ref = max(combinations(vals, r),
                      key=lambda v: abs(determinant([u[:r] for u in v])))
            den = determinant([u[:r] for u in ref])
            for x in vals:
                c = [determinant([(x if j == h else y)[:r] for j, y in enumerate(ref)])/den
                     for h in range(r)]
                assert max(map(abs, c)) <= 1
                for col, a in enumerate(x):
                    assert a == sum(b*y[col] for b, y in zip(c, ref))
                    assert abs(a) <= sum(abs(y[col]) for y in ref)
                    count += 1
    print("TCU signed normalized rows, exact coordinates", count)


def tree_tests():
    tested = balanced = 0
    for q in range(2, 7):
        for word in product(range(q), repeat=q-2):
            deg = [1+word.count(i) for i in range(q)]
            edges = []
            for v in word:
                u = deg.index(1)
                edges.append((u, v))
                deg[u] -= 1
                deg[v] -= 1
            edges.append(tuple(i for i in range(q) if deg[i]))
            for cut in range(1, 1 << (q-1)):
                assert any(((cut >> i) ^ (cut >> j)) & 1 for i, j in edges)
                tested += 1
    for q in range(2, 25):
        for s in range(1, q//2+1):
            for k in range(s, q-s+1):
                assert F(k*(q-k), s*(q-s)) >= 1
                balanced += 1
    print("TCU labelled tree and cut pairs", tested, "balanced sizes", balanced)


def group_tests():
    count = splits = sharp = 0
    for size in (2, 4, 8):
        char = [[(-1)**((x & y).bit_count()) for y in range(size)] for x in range(size)]
        for q in range(2, 6):
            marg = [{} for _ in range(q)]
            good = []
            for x in product(range(size), repeat=q):
                s = 0
                for i in x:
                    s ^= i
                assert sum(math.prod(y[t] for t in x) for y in char) == size * (s == 0)
                if not s:
                    good.append(x)
                    for i in range(q):
                        key = x[:i]+x[i+1:]
                        marg[i][key] = marg[i].get(key, 0) + 1
                count += 1
            assert len(good) == size**(q-1)
            assert all(len(t) == len(good) and set(t.values()) == {1} for t in marg)
            for cut in range(1, 1 << (q-1)):
                i = (cut & -cut).bit_length()-1
                j = q-1
                # Identity minor, with rows and columns also grouped by XOR.
                minor = [x for x in good if all(t == 0 for b, t in enumerate(x)
                                                if b not in (i, j))]
                assert sorted((x[i], x[j]) for x in minor) == [(a, a) for a in range(size)]
                splits += 1
            # Orthogonal coordinate blocks of sizes m and h.
            for h in (d for d in (1, 2, 4, 8) if size % d == 0):
                m = size//h
                terms = m**(q-1)*h
                assert terms*h**(q-2) == size**(q-1)
                sharp += 1
    for k in range(2, 12):
        size, d = 2**k, 2**(k-1)
        eta = d**(k-1) * min(F(1, size**(k-1)), F(1, d**k))
        assert eta**k * size**(k-1) == 1
    print("TCU exact characters", count, "cut minors", splits, "hybrid counts", sharp)


residuals = []
slacks = []


def equal(x, y):
    err = np.max(np.abs(np.asarray(x)-np.asarray(y)))
    residuals.append(err)
    assert err < 4.e-10, (err, x, y)


def below(x, y):
    delta = np.max(np.asarray(x)-np.asarray(y))
    slacks.append(delta)
    assert delta < 4.e-10, (delta, x, y)


def conditional_tables():
    rng = np.random.default_rng(9640240)
    tests = cases = weighted = dual = 0
    for q, n in ((3, 2), (4, 2), (3, 3), (4, 3)):
        d = 2**n
        shape = (d,)*(q+1)
        grid = np.indices(shape)
        rows = [sum(((grid[j] >> i) & 1) << j for j in range(q+1)) for i in range(n)]
        ids = np.arange(2**(q+1))
        for rep in range(4):
            # The score has nonzero public data and correlated column margins.
            pi = rng.uniform(.2, 1.8, len(ids))
            pi /= pi.sum()
            Q = math.prod(pi[i] for i in rows)
            p = Q * np.exp(rng.uniform(-1.5, 1.5, shape))
            for _ in range(36):
                for row in rows:
                    marginal = np.bincount(row.ravel(), p.ravel())
                    p *= (pi/marginal)[row]
            for row in rows:
                equal(np.bincount(row.ravel(), p.ravel()), pi)
            I = np.log(p/Q)
            K = 1.+.09*rep
            mu = p.copy()
            minus = {}
            for j in range(1, q+1):
                minus[j] = Q.sum(axis=j, keepdims=True)
                mu *= np.minimum(1., K*minus[j]/mu.sum(axis=j, keepdims=True))
            for j in minus:
                below(mu.sum(axis=j, keepdims=True), K*minus[j])
            event = (rng.uniform(size=shape) > .24) & (I > -.5)
            u = mu*event
            for k in range(2, q+1):
                a = (k-1)/k
                pairs = list(combinations(range(1, q+1), k))
                lhs = {}
                D = {}
                for e in pairs:
                    lhs[e] = Q.sum(axis=e, keepdims=True)
                    D[e] = (k-1)*np.log(Q) + np.log(lhs[e])-sum(np.log(minus[j]) for j in e)
                    below(np.sum(p*np.exp(-D[e]/(n*(k-1)))), 1.)
                    pieces = []
                    for row in rows:
                        single = pi.copy()
                        def delete(axes):
                            mask = sum(1 << j for j in axes)
                            target = ids & ~mask
                            return np.bincount(target, single, minlength=len(single))[target]
                        val = (k-1)*np.log(single)+np.log(delete(e))-sum(np.log(delete([j])) for j in e)
                        below(np.sum(single*np.exp(-val/(k-1))), 1.)
                        pieces.append(val[row])
                        weighted += len(single)
                    equal(sum(pieces), D[e])
                    tests += p.size

                for pure in (False, True):
                    terms, prices, rates, cuts, ranks = [], [], [], [], []
                    dom = dict.fromkeys(pairs, 0.)
                    for _ in range(4):
                        perm = rng.permutation(q)+1
                        blocks = [tuple(map(int, x)) for x in np.array_split(perm, k)]
                        cuts.append(blocks[0])
                        reps = [tuple(sorted(x)) for x in product(*blocks)]
                        weights = rng.dirichlet(np.ones(len(reps)), size=d).T.reshape(
                            (len(reps), d) + (1,)*q)
                        for e, b in zip(reps, weights):
                            dom[e] = max(dom[e], float(b.max()))
                        rank = rng.integers(1, 4) if k == 2 else 1
                        ranks.append(rank)
                        F0 = np.zeros(shape, dtype=complex if pure else float)
                        for _r in range(rank):
                            f = 1.
                            for block in blocks:
                                dims = tuple(d if i in (0, *block) else 1 for i in range(q+1))
                                x = rng.normal(size=dims)
                                f = f*(x+1j*rng.normal(size=dims) if pure else x)
                            F0 += f
                        F0 /= np.linalg.norm(F0.ravel()) if pure else np.abs(F0).sum()
                        mass = np.abs(F0)**(2 if pure else 1)
                        terms.append(F0)
                        price = 0.
                        for e, b in zip(reps, weights):
                            h = mass.sum(axis=e, keepdims=True)
                            cost = (b*lhs[e]**(1/k)*(rank*h)**a).sum()
                            value = np.sum(b*u*np.exp(D[e]/k)*(mass/Q)**a)
                            below(value, K*cost)
                            price += cost
                        below(price, rank**a)
                        prices.append(price)
                        rates.append(k*np.log(sum(b*np.exp(D[e]/k) for e, b in zip(reps, weights))))
                    T = np.minimum.reduce(rates)
                    B = sum(dom.values())
                    below(np.exp(-T/(n*(k-1))),
                          sum(dom[e]*np.exp(-D[e]/(n*(k-1))) for e in pairs))
                    y = np.abs(sum(terms))
                    test = y**(2 if pure else 1)
                    c = sum(t**(1/(2*a)) for t in prices)**(2*a) if pure else sum(prices)
                    value = np.sum(u*np.exp(T/k)*(test/Q)**a)
                    below(value, K*c)
                    nu = u*np.minimum(1., (test/p)**a)
                    delta = np.sum(nu)
                    den = k+n*(k-1)
                    btrue = np.sum(nu*np.exp(-T/(n*(k-1))))
                    below(btrue, B)
                    below(np.sum(nu*np.exp(I*(k-1)/den)),
                          (K*c)**(k/den) * btrue**(n*(k-1)/den))
                    below(delta**den*math.exp(-.5*(k-1)), (K*c)**k * B**(n*(k-1)))
                    below(np.minimum(test, p)[event].sum()-(p-mu).sum(), delta)
                    m = u.sum()
                    below(m-np.abs(test[event]-p[event]).sum(), delta)
                    if pure:
                        l2 = np.linalg.norm((y-np.sqrt(p))[event])
                        below(m*max(0., 1-l2/math.sqrt(m))**(2*a), delta)
                        new = np.sqrt(p)*(1.+rng.uniform(-.3, .3, shape))
                        dnew = np.sum(u*np.minimum(1., (new/np.sqrt(p))**(2*a)))
                        lnew = np.linalg.norm((new-np.sqrt(p))[event])
                        below(m*max(0., 1-lnew/math.sqrt(m))**(2*a), dnew)
                    if k == 2:
                        def opmax(kernel):
                            op = []
                            for cut in cuts:
                                other = [h for h in range(1, q+1) if h not in cut]
                                flat = kernel.transpose(0, *cut, *other).reshape(d, d**len(cut), -1)
                                op.append(np.linalg.svd(flat, compute_uv=False)[:, 0])
                            return np.maximum.reduce(op)
                        witness = u*np.exp((I+T)/2)/np.sqrt(p)
                        uz = Q.reshape(d, -1).sum(axis=1)
                        below(opmax(witness), K*np.sqrt(uz))
                        options = (witness, np.sqrt(p)*event, u*np.exp(-I))
                        for psi in options:
                            yz = np.minimum(np.sqrt(p), np.sqrt(test))*event
                            charge = np.sum(psi*yz)
                            lcost = sum(np.sqrt(r*(np.abs(t)**(2 if pure else 1)).reshape(
                                d, -1).sum(axis=1)) for r, t in zip(ranks, terms))
                            below(charge**2, np.sum(lcost**2)*np.sum(opmax(psi)**2))
                            dual += 1
                    cases += 1
    print("TCU nonproduct row states", weighted, "joint states", tests, "mixed laws", cases,
          "whole-cut tests", dual)


def auxiliary_checks():
    rng = np.random.default_rng(240402)
    total = 0
    for r, nx, ny, ax, ay in product(range(1, 6), (3, 6), (4, 7), (1, 3), (1, 2)):
        for _ in range(4):
            x = rng.uniform(.1, 1., nx)
            y = rng.uniform(.1, 1., ny)
            x /= x.sum()
            y /= y.sum()
            v = rng.uniform(.1, 1., (nx, ny))
            v /= max(np.max(v.sum(axis=0)/y), np.max(v.sum(axis=1)/x))
            v *= rng.uniform(size=(nx, ny)) > .2
            op = v/np.sqrt(np.outer(x, y))
            rho = np.linalg.svd(op, compute_uv=False)[0]
            below(rho, math.sqrt(np.max(v.sum(axis=0)/y)*np.max(v.sum(axis=1)/x)))
            def gaussian(a, b):
                return rng.normal(size=(a, b))+1j*rng.normal(size=(a, b))
            amp = gaussian(nx*ax, r) @ gaussian(r, ny*ay)
            sv = np.linalg.svd(amp, compute_uv=False)
            weight = np.linalg.norm(amp.reshape(nx, ax, ny, ay), axis=(1, 3))
            below(np.sum(op*weight), rho*sv.sum())
            below(sv.sum(), math.sqrt(r)*np.linalg.norm(amp))
            total += 1
    print("TCU auxiliary Hilbert spaces and local operators", total)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    if "--lean" in sys.argv:
        lean()
    exact_probabilities()
    exact_rows()
    tree_tests()
    group_tests()
    conditional_tables()
    auxiliary_checks()
    print("TCU floating equality and upper checks", len(residuals), len(slacks),
          "max residual", max(residuals), "max positive excess", max(0., max(slacks)))
