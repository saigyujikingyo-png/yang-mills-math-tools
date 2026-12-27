"""Independent finite checks for EXN 229. Runs entirely from the three-file export."""
import argparse
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from math import comb, factorial, prod
import os
from pathlib import Path
import re
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
COUNT = Counter()
RNG = np.random.default_rng(22920261227)


def lean():
    stamp = "leanprover/lean4:v4.32.0"
    env = os.environ.copy()
    libraries = list(filter(None, env.get("LEAN_PATH", "").split(os.pathsep)))
    roots = [Path(env["VERIFIED_CORE"])] if env.get("VERIFIED_CORE") else []
    for base in (HERE, Path.cwd()):
        roots.extend(p / "VerifiedCore" for p in (base, *base.parents))
    for root in roots:
        toolchain = root / "lean-toolchain"
        if toolchain.is_file() and toolchain.read_text().strip() == stamp:
            dirs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib").is_dir() for p in dirs):
                libraries = [str(p) for p in dirs] + libraries
                break
    if not any((Path(p) / "Mathlib").is_dir() for p in libraries):
        raise RuntimeError("Set VERIFIED_CORE to the project with Mathlib built for Lean 4.32.0, or set LEAN_PATH.")
    env["LEAN_PATH"] = os.pathsep.join(libraries)
    code = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe|partial)\b", code)
    names = re.findall(r"^theorem (\w+)", code, re.M)
    assert len(names) == len(set(names)) > 0
    assert names == re.findall(r"^#print axioms Near229\.(\w+)$", code, re.M)
    run = subprocess.run(["elan", "run", stamp, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
                         cwd=HERE, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    run.check_returncode()
    used = re.findall(r"'Near229\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    used += [(n, "") for n in re.findall(r"'Near229\.(\w+)' does not depend on any axioms", run.stdout)]
    assert sorted(n for n, _ in used) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in used)
    print(stamp, "checked", len(names))


def close(x, y):
    np.testing.assert_allclose(x, y, atol=4e-11, rtol=2e-10)


def le(x, y):
    assert np.all(np.asarray(x) <= y + 2e-10 * (1 + np.abs(y))), (x, y)


def marginal(p, keep):
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in keep), keepdims=True)


def mat(p, cols):
    cols = tuple(cols)
    order = cols + tuple(i for i in range(p.ndim) if i not in cols)
    return p.transpose(order).reshape(prod(p.shape[i] for i in cols), -1)


def sing(p, cols):
    return np.linalg.svd(mat(p, cols), compute_uv=False)


def subsets(indices):
    for k in range(1, len(indices)+1):
        yield from combinations(indices, k)


def setup(p, expv):
    m = p.ndim-1
    hp = p.sum(axis=(0, m), keepdims=True)
    a, b = p.sum(axis=m, keepdims=True)/hp, p.sum(axis=0, keepdims=True)/hp
    active = p > expv*hp*a*b
    ratios = {}
    constants = {}
    for i in range(1, m):
        left, right = marginal(p, range(i)), marginal(p, range(i+1, m+1))
        gap = p.sum(axis=i, keepdims=True)
        # One admissible global product envelope. Only the proof needs the Wilson envelope.
        M = np.max(gap/(left*right))
        phi, chi = left/left.sum(axis=0, keepdims=True), right/right.sum(axis=m, keepdims=True)
        t = np.sqrt((a/phi)*(b/chi))
        omega = M*left.sum(axis=0, keepdims=True)*right.sum(axis=m, keepdims=True)/gap.sum(axis=(0, m), keepdims=True)
        le(gap, gap.sum(axis=(0, m), keepdims=True)*omega*phi*chi)
        close((omega*gap).sum(), M)
        le(((p/hp)/t).sum(axis=(0, m)), 1)
        le((phi*chi*t*active).sum(axis=(0, m)), 1/expv)
        ratios[i], constants[i] = t, M
    return active, ratios, constants


def cuts():
    for r in range(1, 5):
        m = r+1
        for rep in range(32):
            sizes = tuple(RNG.integers(2, 5, size=m+1))
            p = np.exp(RNG.uniform(-5, 5, size=sizes))
            p /= p.sum()
            expv = RNG.uniform(1, 7)
            active, t, C = setup(p, expv)
            F = np.sqrt(p)*active
            delta = RNG.uniform(.03, .99)
            mask = np.logical_and.reduce([v >= delta for v in t.values()])
            le(p[~mask].sum(), r*delta)
            for U in subsets(range(1, m+1)):
                sv = sing(F, U)
                M = 1 if m in U else min(C[i] for i in U)
                le((sv**4).sum(), M/expv)
                for rank in (1, min(3, len(sv)), len(sv)):
                    le((sv[:rank]**2).sum()**2, rank*M/expv)
                if m in U:
                    le(sv[0]**2, 1/expv)
                else:
                    le(sing(F*mask, U)[0]**2, M/(expv*delta))
                    for i in U:
                        neg, pos = mat(F/np.sqrt(t[i]), U), mat(F*np.sqrt(t[i]), U)
                        le((neg**2).sum(), 1)
                        le(np.linalg.norm(pos, 2)**2, C[i]/expv)
                        K = neg @ pos.T
                        le((sv**4).sum(), np.trace(K @ K))
                        le(np.trace(K @ K), (K**2).sum())
                        le((K**2).sum(), C[i]/expv)
                        COUNT["alternating_cycles"] += 1
                COUNT["all_cuts"] += 1


def rare():
    for s in (4, 8, 16, 32, 64, 128, 256):
        p = np.zeros((s+1, 2, s+1))
        p[:-1, 0, :-1] = np.eye(s)/s**2
        p[-1, 0, -1] = 1-1/s
        p[:, 0, :] = (1-s**-5)*p[:, 0, :] + s**-5/(s+1)**2
        z = np.r_[np.full(s, (1-s**-5)/s), s**-5]
        p[:, 1, :] = np.outer(z, z)
        p *= .5
        active, _, _ = setup(p, s*s/2)
        q = np.r_[np.full(s, 1/(2*s)), .5]
        le(p.sum(axis=1), 4*np.outer(q, q))
        F = active*np.sqrt(p)
        sv = sing(F, (1,))
        assert active.sum() == s
        le(.49/s, sv[0]**2)
        le((sv**4).sum(), 8/s**2)
        COUNT["strict_rare"] += 1


def false_density(p, n, expv):
    m = p.ndim-1
    mask, _, C = setup(p, expv)
    f = mask*p
    nu = np.zeros_like(p)
    eps = 0.
    for U in subsets(range(1, m+1)):
        # Count other source rows, not merely distinct values of the observed columns.
        anchor = marginal(p, set(range(m+1))-set(U))
        mixed = np.zeros_like(p)
        for sources in product(range(1, n), repeat=len(U)):
            mixed += prod(marginal(p, [j for j, b in zip(U, sources) if b == a]) for a in set(sources))
        g = anchor*mixed
        num = (n-1)**len(U)
        close(g.sum(), num)
        nu += g
        const = 1 if m in U else min(C[i] for i in U)
        exponent = .5 if m in U else 1/3
        err = (num*const/expv)**exponent
        le(np.sum(f**(1-exponent)*g**exponent), err)
        le(np.minimum(f, g).sum(), err)
        eps += err
        COUNT["false_groups"] += 1
    close(nu.sum(), n**m-1)
    le(np.minimum(f, nu).sum(), eps)
    return f, nu


def shuffle_trials():
    for r in range(1, 4):
        for n in range(2, 6):
            for _ in range(6):
                p = np.exp(RNG.uniform(-4, 4, size=(3,)*(r+2)))
                false_density(p/p.sum(), n, RNG.uniform(1, 4))


def exact_law(w, n):
    # Count ordered observations and all hidden permutations with integer weights.
    p = w/w.sum()
    m = p.ndim-1
    f, nu = false_density(p, n, 1.1)
    truth = f > 0
    accepts = f > nu
    assert np.min(np.abs(f-nu)) > 1.e-12
    perms = tuple(permutations(range(n)))
    num_outcomes = int(w.sum())**n * factorial(n)**m
    labels = tuple(product(range(w.shape[0]), repeat=n))
    all_obs = [{} for _ in range(m)]
    extra = [{} for _ in range(m-1)]
    successes = errors = true_rejected = false_accepted = 0
    other = np.zeros_like(w, dtype=np.int64)

    def record(table, key, sigma, weight):
        if key not in table:
            table[key] = np.zeros((n, n), dtype=np.int64)
        table[key][range(n), sigma] += weight

    for y in product(labels, repeat=m+1):
        options = []
        all_slots = []
        for slots in product(range(n), repeat=m):
            z = (y[0][0],) + tuple(c[a] for c, a in zip(y[1:], slots))
            all_slots.append((slots, z))
            if accepts[z]:
                options.append(slots)
        for sigmas in product(perms, repeat=m):
            rows = tuple((y[0][i],)+tuple(c[s[i]] for c, s in zip(y[1:], sigmas)) for i in range(n))
            weight = prod(int(w[row]) for row in rows)
            target = tuple(s[0] for s in sigmas)
            if len(options) == 1:
                if options[0] == target:
                    successes += weight
                else:
                    errors += weight
            true_rejected += weight*int(truth[rows[0]] and target not in options)
            false_accepted += weight*(len(options)-int(target in options))
            for slots, z in all_slots:
                if slots != target:
                    other[z] += weight
            record(all_obs[0], y, sigmas[-1], weight)
            for i in range(1, m):
                shortened = y[:i]+y[i+1:]
                record(all_obs[i], shortened, sigmas[-1], weight)
                inv = tuple(sigmas[-1].index(a) for a in range(n))
                internal = sigmas[:i-1]+tuple(tuple(s[j] for j in inv) for s in sigmas[i:-1])
                record(extra[i-1], (shortened, internal), sigmas[-1], weight)
            COUNT["exact_alignments"] += 1
    close(other/num_outcomes, nu)
    overlap = np.minimum(f, nu).sum()
    close((true_rejected+false_accepted)/num_outcomes, overlap)
    le(f.sum()-overlap, successes/num_outcomes)
    le(f.sum()-overlap, (successes-errors)/num_outcomes)
    le(errors/num_outcomes, overlap)
    I = np.eye(n)-np.ones((n, n))/n
    gains, maps = [], []
    for j, table in enumerate(all_obs+extra):
        cov = np.zeros((n*n, n*n))
        collision = Fr(0)
        optimal = mass = 0
        for W in table.values():
            q = int(W[0].sum())
            assert np.all(W.sum(axis=0) == q) and np.all(W.sum(axis=1) == q)
            delta = (W/q-1/n).ravel()
            cov += (q/num_outcomes)*np.outer(delta, delta)
            mass += q
            collision += Fr(sum(int(x)**2 for x in W[0]), q*num_outcomes)
            optimal += sum(int(x) for x in W.max(axis=1))
        assert mass == num_outcomes
        opt = Fr(optimal, n*mass)
        gain = (n*collision-1)/(n-1)
        close(cov, float(gain)/(n-1)*np.kron(I, I))
        assert 0 <= gain <= collision <= opt <= 1
        if j == 0:
            assert collision >= Fr(successes-errors, mass)
            assert gain >= Fr(successes*(n-1)-errors*(n+1), mass*(n-1))
            le(f.sum()-(1+2/(n-1))*overlap, float(gain))
        gains.append(gain)
        maps.append(opt)
        COUNT["exact_covariances"] += 1
    for i in range(1, m):
        assert gains[i] <= min(gains[i+m-1], gains[0])
        assert maps[i] <= min(maps[i+m-1], maps[0])
    # Direct compression on the span of zero-row, zero-column scores.
    basis = np.eye(n)[:-1]-np.eye(n)[-1]
    V = np.kron(basis, basis)
    for i in range(1, m):
        op = np.zeros((len(V), len(V)))
        for y, W in all_obs[0].items():
            Z = all_obs[i][y[:i]+y[i+1:]]
            op += np.outer(V@W.ravel(), V@Z.ravel()/Z[0].sum())/num_outcomes
        close(op, float(gains[i])*(V@V.T)/(n-1))
        COUNT["compressions"] += 1
    if n % 2 == 0:
        sign = np.r_[np.ones(n//2), -np.ones(n//2)]
        for i in range(1, m):
            tv = h2 = clean = 0.
            for y, W in all_obs[0].items():
                Z = all_obs[i][y[:i]+y[i+1:]]
                v = W[0] @ sign/W[0].sum()
                u = Z[0] @ sign/Z[0].sum()
                mass = W[0].sum()/num_outcomes
                tv += mass*abs(u-v)/2
                h2 += mass*(1-np.sqrt(1-v*v))
                clean += mass*(u-v)**2
            full, erased = float(gains[0]), float(gains[i])
            close(clean, full-erased)
            le((full-np.sqrt(erased))/2, tv)
            le(tv, np.sqrt(max(0, full-erased))/2)
            le(full/2, h2)
            le(h2, full)
            COUNT["binary_transports"] += 1
    return float(gains[0])


def score_tests(gain):
    for T in range(2, 13):
        x = np.arange(2**T, dtype=np.int64)[:, None]
        signs = 2*((x >> np.arange(T)) & 1)-1
        close(signs.T @ signs, (2**T)*np.eye(T))
        for N in range(2, T+1):
            if T % N:
                continue
            b = T//N
            far = np.repeat(np.eye(N), b, axis=1)
            far_v = signs @ (1-far).T/np.sqrt(T)
            for F in range(b, T):
                choices = np.arange(F)
                omitted = np.zeros((N, T))
                for row in omitted:
                    row[RNG.choice(choices, b, replace=False)] = 1
                vals = signs @ (1-omitted).T/np.sqrt(T)
                gap = np.mean(vals.mean(axis=1)**2-far_v.mean(axis=1)**2)
                le(gain*(b*b/F-b/N)/T, gain*gap)
                if F == b:
                    close(gain*gap, gain*(N-1)/N**2)
                for h in (1., 2., 3., 4.):
                    u, v = vals.mean(axis=1), np.clip(vals, -h, h).mean(axis=1)
                    le(abs(np.mean(u*u-v*v)), 4*np.exp(-h*h/4))
                    # Integrate the upper envelope on its affine pieces.
                    levels = np.unique(np.r_[-h, v, 0., h])
                    z = np.array([np.maximum(v-t, 0).mean()-max(-t, 0) for t in levels])
                    close(np.sum((z[1:]+z[:-1])*np.diff(levels)), np.mean(v*v))
                COUNT["score_laws"] += 1


def erasure_check():
    # Exact likelihoods under a global product envelope, with non-uniform endpoint masses.
    for n in (2, 3, 4):
        ps = list(permutations(range(n)))
        for w in (np.array([[5, 1], [2, 3]]), np.array([[97, 2], [1, 1]])):
            X = list(product(range(2), repeat=n))
            den = int(w.sum())**n*factorial(n)
            M = max(Fr(int(w[i, j]*w.sum()), int(w[i].sum()*w[:, j].sum()))
                    for i, j in product(range(2), repeat=2))
            moments = [0]*(n+1)
            for left, right in product(X, repeat=2):
                terms = [prod(int(w[left[i], right[s[i]]]) for i in range(n)) for s in ps]
                W = np.zeros((n, n), dtype=np.int64)
                for weight, s in zip(terms, ps):
                    W[range(n), s] += weight
                pick = np.argmax(W, axis=1)
                for weight, s in zip(terms, ps):
                    hits = int(np.sum(pick == s))
                    for k in range(n+1):
                        moments[k] += weight*comb(hits, k)
            assert moments[0] == den
            for k in range(1, n+1):
                assert Fr(moments[k], den) <= comb(n, k)*M**k/factorial(k)
                COUNT["factorial_moments"] += 1
    for j in range(2, 20):
        n = j*j
        p = np.r_[1-1/j, np.full(j, 1/n)]
        q = np.sqrt(p)
        q /= q.sum()
        le(np.diag(p), 4*np.outer(q, q))
        le((1-np.exp(-1))*j, (1-(1-p)**n).sum())
        COUNT["rare_hit_lower"] += 1


def arc_check():
    # Two free gaps surrounding two blocks of two observed sites each.
    for d in (2, 3, 4):
        for _ in range(12):
            G = RNG.random((d, d))
            S = G @ G.T
            S /= np.linalg.eigvalsh(S)[-1]
            g, h = map(int, RNG.integers(1, 5, size=2))
            U, V = np.linalg.matrix_power(S, g), np.linalg.matrix_power(S, h)
            dg, dh = np.sqrt(U.diagonal()), np.sqrt(V.diagonal())
            Z = np.trace(np.linalg.matrix_power(S, g+h+2))
            p = np.einsum("ab,bc,cd,da->abcd", S, U, S, V)/Z
            left = np.einsum("a,ab,b->ab", dh, S, dg)
            right = np.einsum("c,cd,d->cd", dg, S, dh)
            W = np.einsum("ab,cd->abcd", left, right)/Z
            close(p.sum(), 1)
            le(p, W)
            le(W.sum(), np.trace(U)*np.trace(V)/Z)
            # D publishes arbitrary partial information on each block.
            total = 0
            for b, c in product(range(d), repeat=2):
                mass = p[:, b, c, :].sum()
                M = left[:, b].sum()*right[c, :].sum()/Z/mass
                ell, rho = left[:, b]/left[:, b].sum(), right[c, :]/right[c, :].sum()
                le(p[:, b, c, :]/mass, M*np.outer(ell, rho))
                total += mass*M
            close(total, W.sum())
            COUNT["true_circle_dominance"] += 1


def hidden_chain():
    for d in (2, 4, 8):
        D = d**3
        x, u, v = np.indices((d, d, d)).reshape(3, -1)
        shift = (u[:, None] & v) ^ (v[:, None] & u)
        R = ((x[:, None] ^ x) == shift).astype(float)/(d*d)
        assert np.array_equal(R, R.T)
        assert not np.any(shift.diagonal())
        close(R.sum(axis=0), np.ones(D))
        S = (np.eye(D)+R)/2
        eig = np.linalg.eigvalsh(S)
        close(eig[-1], 1.)
        le(.25, eig[0])
        le(eig[-2], .75)
        for k in (4, 8, 16, 32):
            eps = k**-5
            T = (1-eps)*S+eps/D
            assert T.min() > 0.
            close(T.sum(axis=1), np.ones(D))
            for t in (k, 2*k, 4*k):
                U = np.linalg.matrix_power(T, t)
                le(np.abs(U-1/D), .75**t)
                le(np.trace(U)-1, D*.75**t)
                COUNT["positive_transfer_powers"] += 1
            if d <= 4:
                # Sum over actual reports in the forward arc, retaining the return kernel.
                back = np.linalg.matrix_power(T, 2*k)
                clean = np.linalg.matrix_power(S, 2*k)
                mass = matched = 0.
                for a, b in product(range(D), repeat=2):
                    term = back[b, a]*back[a, b]
                    mass += term
                    matched += ((1-eps)**(2*k))*clean[a, b]*back[b, a]
                close(mass, np.trace(np.linalg.matrix_power(T, 4*k)))
                le(1-2*k*eps, matched/mass)
                COUNT["true_return_checks"] += 1


def orbits(sigmas):
    n = len(sigmas[0])
    remaining = set(range(n))
    sizes = []
    while remaining:
        component = {min(remaining)}
        while True:
            bigger = component | {s[i] for i in component for s in sigmas}
            if component == bigger:
                break
            component = bigger
        remaining -= component
        sizes.append(len(component))
    return sizes


def overlap_checks():
    for n, m, d in ((2, 2, 4), (3, 2, 4), (4, 2, 2), (3, 3, 2)):
        X = np.indices((d,)*(n*m)).reshape(m, n, -1)
        counts = Counter()
        for sigmas in product(permutations(range(n)), repeat=m):
            sizes = orbits(sigmas)
            c = len(sizes)
            counts[c] += 1
            fixed = sum(all(s[i] == i for s in sigmas) for i in range(n))
            assert fixed == sizes.count(1)
            residual = np.zeros((n, X.shape[-1]), dtype=np.int64)
            for block, sigma in zip(X, sigmas):
                residual ^= block ^ block[list(sigma)]
            good = int(np.count_nonzero(np.all(residual == 0, axis=0)))
            assert good*d**n == X.shape[-1]*d**c
            COUNT["two_replica_orbits"] += 1
        for c in range(1, n+1):
            assert Fr(counts[c], factorial(n)**m) <= (
                Fr(comb(n-1, c-1), factorial(c))*Fr(factorial(n-c+1), factorial(n))**(m-1))
            COUNT["orbit_count_bounds"] += 1


def same_table():
    # Same-C two-column likelihoods. Integrate the mixture directly on the product base.
    for n in (2, 4):
        for w in (np.array([[7., 1.], [1., 7.]]), np.array([[41., 5.], [1., 3.]])):
            p = w/w.sum()
            a, b = p.sum(axis=1), p.sum(axis=0)
            ratio = p/np.outer(a, b)
            permutations_n = list(permutations(range(n)))
            codes = np.array([1 if s[0] < n//2 else -1 for s in permutations_n])
            mu = eta = moment = tv = 0.
            for x, y in product(product(range(2), repeat=n), repeat=2):
                base = prod(a[i] for i in x)*prod(b[j] for j in y)
                likelihoods = np.array([prod(ratio[x[i], y[s[i]]] for i in range(n))
                                        for s in permutations_n])
                L, R = likelihoods.mean(), codes @ likelihoods/len(codes)
                mu += base*L
                eta += base*R*R/L
                tv += base*abs(R)
                row = np.zeros(n)
                for s, weight in zip(permutations_n, likelihoods):
                    row[s[0]] += weight
                row /= row.sum()
                moment += base*L*(row@row)
                COUNT["same_base_lists"] += 1
            close(mu, 1)
            close(eta, (n*moment-1)/(n-1))
            le(eta, tv)
            le(tv*tv, eta)
            for v in np.linspace(-2, 5, 29):
                alpha = p[np.log(ratio) > v].sum()
                le(alpha-(n-1)*np.exp(-v)-1/(n-1), eta)
                le(eta, alpha+2*np.sqrt(np.exp(1+v)/n))
                COUNT["same_base_tails"] += 1


def quat_product(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:], a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def columns():
    # Endpoint-fixed gauge action is transitive on every equal-product path fiber.
    for l in range(2, 10):
        for _ in range(16):
            path = RNG.normal(size=(l, 4))
            path /= np.linalg.norm(path, axis=1)[:, None]
            gauge = RNG.normal(size=(l+1, 4))
            gauge /= np.linalg.norm(gauge, axis=1)[:, None]
            unit = np.array([1., 0., 0., 0.])
            gauge[0] = gauge[-1] = unit
            star = np.array([1., -1., -1., -1.])
            rec = u = v = unit
            for j, a in enumerate(path):
                b = quat_product(quat_product(gauge[j], a), star*gauge[j+1])
                u, v = quat_product(u, a), quat_product(v, b)
                rec = quat_product(quat_product(star*b, rec), a)
                close(rec, gauge[j+1])
            close(u, v)
            close(rec, unit)
            COUNT["quaternion_fibers"] += 1


def angular_geometry():
    for k in (1, 2, 4):
        L, W = 8*k, 32*k
        edges = Counter()
        for y0 in range(0, L, 4):
            for z0 in range(0, W, 2):
                block = []
                for y, z in product(range(y0, y0+4), range(z0, z0+2)):
                    if (y+z) % 2:
                        continue
                    face = (("y", y, z), ("z", (y+1) % L, z),
                            ("y", y, (z+1) % W), ("z", y, z))
                    edges.update(face)
                    block.append(face)
                assert len(block) == 4 and len(set(sum(block[:3], ()))) == 12
                COUNT["transverse_blocks"] += 1
        assert len(edges) == 2*L*W and max(edges.values()) == 1
    for k in (32, 40, 48, 64, 96):
        b, h = k//2, k//16
        A = {(0, t) for t in range(1, h)}
        W = {(x, 0) for x in range(b)} | {(0, t) for t in range(h, b)}
        B = {(x, t) for x, t in product(range(-b, b+1), repeat=2) if max(abs(x), abs(t)) == b}
        assert (0, 1) in A and (b, 1) in B and (b, 0) in B and (b-1, 0) in W
        assert all((x, 1) not in W for x in range(b+1))
        assert all((x, 0) in W for x in range(b))
        assert not (A & W or A & B or B & W)
        COUNT["corner_slots"] += 1


def soft_transfer():
    # One-bit chain, soft state at every station, all quadrature in the tilted three-sphere law.
    spin = np.indices((2, 2, 2)).reshape(3, -1)
    x, u, v = spin
    R = ((x[:, None] ^ x) == ((u[:, None] & v) ^ (v[:, None] & u))).astype(float)/4
    S = (np.eye(8)+R)/2
    assert set((8*S).ravel()) == {0., 1., 5.}
    theta = np.pi*np.arange(1, 513)/513
    base, r = (2/513)*np.sin(theta)**2, np.cos(theta)
    close(base.sum(), 1.)
    for beta in (8., 9., 10., 12., 14., 16.):
        W = 8*S+np.exp(-beta)
        T = W/(8*(1+np.exp(-beta)))
        weights = base*np.cosh(beta*r)**2
        wrong = 1/(1+np.exp(2*beta*abs(r)))
        le(weights @ wrong, 1.)
        weights /= weights.sum()
        probs = np.column_stack((1/(1+np.exp(2*beta*r)), 1/(1+np.exp(-2*beta*r))))
        close(probs.T@weights, [.5, .5])
        delta = weights @ wrong
        le(delta, 20*beta**1.5*np.exp(-2*beta))
        Q = 2*(probs.T*weights)@probs
        close(Q.sum(axis=0), np.ones(2))
        VstarV = np.kron(np.kron(Q, Q), Q)
        eig = np.linalg.eigvals(T @ VstarV)
        le(np.max(abs(eig.imag)), 1.e-10)
        eig = np.sort(eig.real)
        close(eig[-1], 1.)
        le(eig[-2], .75)
        le(0., eig[0])
        h = (1/(1+np.exp(2*beta)))
        C = np.prod(np.where(spin[:, :, None] == spin[:, None, :], 1-h, h), axis=0)
        a, b, c = 0, 2, 5
        for M in (W, C @ W @ C.T):
            D = -np.log(M/np.sqrt(np.outer(M.diagonal(), M.diagonal())))
            defect = D[a, c]-2*D[a, b]-2*D[b, c]
            le(beta-5., defect)
            assert defect > 0.
            COUNT["shift_triangles"] += 1
        COUNT["soft_site_spectra"] += 1
    for _ in range(256):
        X = RNG.normal(size=(3, 7, 4))
        X /= np.linalg.norm(X, axis=2, keepdims=True)
        beta = RNG.uniform(.5, 10)
        D = beta*(7-np.einsum("ijk,ljk->il", X, X))
        close(D, beta*.5*np.sum((X[:, None]-X)**2, axis=(2, 3)))
        le(D[0, 2], 2*D[0, 1]+2*D[1, 2])
        end = RNG.normal(size=3)
        L = end[:, None]+end-D
        close(-L+np.add.outer(L.diagonal(), L.diagonal())/2, D)
        COUNT["wilson_triangles"] += 1


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true", help="also run Lean and check every theorem's axiom list")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use Python without -O so all checks are enabled.")
    cuts()
    rare()
    shuffle_trials()
    gains = []
    for n, m, d in ((2, 2, 4), (3, 2, 2), (2, 3, 2)):
        w = 1+90*(np.sum(np.indices((d,)*(m+1)), axis=0) % d == 0)
        gains.append(exact_law(w, n))
        w = RNG.integers(1, 20, size=(d,)*(m+1))
        gains.append(exact_law(w, n))
    score_tests(gains[0])
    erasure_check()
    arc_check()
    same_table()
    columns()
    hidden_chain()
    overlap_checks()
    angular_geometry()
    soft_transfer()
    print("seed", 22920261227, "full gains", *(f"{g:.9f}" for g in gains))
    for name in sorted(COUNT):
        print(name, COUNT[name])
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
