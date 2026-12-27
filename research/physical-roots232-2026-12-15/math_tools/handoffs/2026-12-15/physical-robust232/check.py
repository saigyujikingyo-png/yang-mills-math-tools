"""RBT232. Exhaustive finite tests, no sampling or file writes."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, e, exp, fsum, isclose, log, prod, sqrt
import os
from pathlib import Path
import re
import subprocess


def verify_lean():
    here = Path(__file__).resolve().parent
    src = (here / "Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(names) == len(set(names)) == 51
    assert names == re.findall(r"^#print axioms Robust232\.(\w+)", src, re.M)
    assert not re.search(r"\b(sorry|admit|axiom|opaque|unsafe|set_option|native_decide)\b", src)
    release = "leanprover/lean4:v4.32.0"
    roots = [Path(os.getenv("VERIFIED_CORE", "."))]
    roots += [p / "VerifiedCore" for p in (*here.parents, Path.cwd(), *Path.cwd().parents)]
    for root in roots:
        spec = root / "lean-toolchain"
        libs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
        if (spec.is_file() and spec.read_text().strip() == release and
                any((p / "Mathlib/Analysis/MeanInequalities.olean").is_file() for p in libs)):
            break
    else:
        raise RuntimeError("请设置 VERIFIED_CORE，指向已有 Lean 4.32.0 和 Mathlib 的 VerifiedCore")
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
                           str(here / "Audit.lean")], cwd=here,
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(str(p.resolve()) for p in libs)),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    deps = re.findall(r"'Robust232\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    deps += [(x, "") for x in re.findall(
        r"'Robust232\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(x for x, _ in deps) == sorted(names), proc.stdout
    assert all(not d or set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in deps)
    print("Lean 4.32.0 警告及公理审计通过", len(deps))



TOL = 4e-10
residual = 0.0


def near(x, y, tol=TOL):
    global residual
    residual = max(residual, abs(float(x-y)))
    assert isclose(x, y, abs_tol=tol, rel_tol=tol), (x, y)


def le(x, y, tol=TOL):
    assert x <= y + tol*(1+abs(y)), (x, y)


def law(a):
    total = sum(a.values())
    return {k: F(v, total) for k, v in a.items() if v}


def tv(p, q):
    return sum(abs(p.get(v, 0)-q.get(v, 0)) for v in p.keys() | q.keys()) / 2


def kl(p, q):
    return fsum(float(a)*log(a/q[v]) for v, a in p.items() if a)


def marginal(p, slots):
    out = defaultdict(int)
    for x, a in p.items():
        out[tuple(x[j] for j in slots)] += a
    return dict(out)


def subsets(m):
    return tuple(i for k in range(1, m+1) for i in combinations(range(m), k))


def partitions(m):
    if m == 0:
        yield ()
        return
    for pi in partitions(m-1):
        yield pi + ((m-1,),)
        for i, part in enumerate(pi):
            yield pi[:i] + (part + (m-1,),) + pi[i+1:]


def solve(a):
    n = len(a)
    m = [[F(x) for x in row]+[F(1)] for row in a]
    for col in range(n):
        j = next((i for i in range(col, n) if m[i][col]), None)
        if j is None:
            return
        m[j], m[col] = m[col], m[j]
        m[col] = [v/m[col][col] for v in m[col]]
        for i in range(n):
            if i != col and m[i][col]:
                m[i] = [x-m[i][col]*y for x, y in zip(m[i], m[col])]
    return tuple(row[-1] for row in m)


@lru_cache(None)
def covers(m):
    out = set()
    for supp in combinations(subsets(m), m):
        sol = solve([[int(j in s) for s in supp] for j in range(m)])
        if sol and min(sol) >= 0:
            out.add(tuple((s, z) for s, z in zip(supp, sol) if z))
    assert len(out) == {2: 2, 3: 6, 4: 42}[m]
    return tuple(out)


def scale(k, slots, m):
    """Return a probability, on the specified sets of axis slots."""
    n = len(slots)
    q = {v: float(k[v]) for v in product(slots, repeat=m)}
    for step in range(4000):
        err = 0.
        for j in (*range(1, m), 0):
            marg = {i: 0. for i in slots}
            for v, a in q.items():
                marg[v[j]] += a
            err = max(err, max(abs(z*n-1) for z in marg.values()))
            for v in q:
                q[v] /= n*marg[v[j]]
        if err <= 2e-14:
            return q
    raise AssertionError(("scale", err))


@lru_cache(None)
def permutations_by_root(m, n):
    return tuple(tuple(zip(range(n), *axes)) for axes in product(permutations(range(n)), repeat=m-1))


def posterior(kernel, m, n):
    out = defaultdict(int)
    total = 0
    for perm in permutations_by_root(m, n):
        w = prod(kernel[v] for v in perm)
        if w:
            total += w
            for v in perm:
                out[v] += w
    return {v: z/(total*n) for v, z in out.items()}


def panel_test():
    panels = cells = active = incomplete = saturated = witness = 0
    for m, n in ((2, 4), (3, 3), (4, 2)):
        alphabet = tuple(product((0, 1), repeat=m))
        p = law({x: 4+((13*i + 5*sum(x)**2) % 9) for i, x in enumerate(alphabet)})
        variants = [
            law({x: p[x]*(1+F(i % 5, 8)) for i, x in enumerate(p)}),
            law({x: a for x, a in p.items() if sum(x) != 1}),
            law({x: a for x, a in p.items() if x[-1] == 0}),
            law({(0,)*m: 17, (1,)*m: 1}),
        ]
        groups = {v: tuple(tuple(j for j in range(m) if v[j] == i)
                           for i in sorted(set(v))) for v in product(range(n), repeat=m)}
        for q in variants:
            panels += 1
            axes = subsets(m)
            marg = {s: marginal(q, s) for s in axes}
            mu = {x: prod(marg[(j,)].get((x[j],), 0) for j in range(m)) for x in p}
            support = [x for x, z in mu.items() if z]
            incomplete += int(len(support) < len(p))
            K = {x: p[x]/mu[x] for x in support}
            density = {(s, x): marg[s].get(tuple(x[j] for j in s), 0) /
                       prod(marg[(j,)][(x[j],)] for j in s) for s in axes for x in support}
            cap = {(s, x): min(F(1), density[s, x]/n**(len(s)-1))
                   for s in axes for x in support}
            prices = {(s, x): max(0., log(density[s, x]/n**(len(s)-1)))
                      for s in axes for x in q}
            cover = {x: max(fsum(float(w)*prices[s, x] for s, w in lam)
                            for lam in covers(m)) for x in q}
            saturated += sum(t > 0 for t in cover.values())
            rho = kl(q, p)
            near(rho, fsum(float(q[x])*log(density[tuple(range(m)), x]/K[x]) for x in q))
            by_partition = {}
            for pi in partitions(m):
                coeff = F(prod(n-k for k in range(len(pi))), n**len(pi))
                by_partition[pi] = coeff * sum(p[x]*prod(cap[s, x] for s in pi) for x in support)
            by_source = defaultdict(int)
            loss = diag = rmean = cmean = 0.
            for roots in product(q, repeat=n):
                active += 1
                z = prod(q[x] for x in roots)
                vals = {v: tuple(roots[i][j] for j, i in enumerate(v)) for v in groups}
                qv = {v: q.get(x, 0) for v, x in vals.items()}
                pv = {v: p[x] for v, x in vals.items()}
                P = posterior(qv, m, n)
                Q = scale(pv, range(n), m)
                for j in range(m):
                    assert all(a == F(1, n) for a in marginal(P, (j,)).values())
                    for a in marginal(Q, (j,)).values():
                        near(a, 1/n)
                weights = {}
                cost = 0.
                for v, raw_pi in groups.items():
                    cells += 1
                    x = vals[v]
                    key = tuple(sorted(raw_pi))
                    cut = prod(max(1, density[s, x]/n**(len(s)-1)) for s in raw_pi)
                    weights[v] = K[x]/(cut*n**m)
                    by_source[key] += z*weights[v]
                    cost += Q[v]*log(cut)
                gs = fsum(log(n**m*Q[(i,)*m]/K[x]) for i, x in enumerate(roots))/n
                near(gs, kl(Q, weights)-cost)
                le(cost, sum(cover[x] for x in roots)/n)
                loss += float(z)*kl(P, Q)
                diag += float(z)*fsum(log(P[(i,)*m]/Q[(i,)*m]) for i in range(n))/n
                rmean += float(z)*fsum(log(n**m*P[(i,)*m]/density[tuple(range(m)), x])
                                       for i, x in enumerate(roots))/n
                cmean += float(z)*cost
                if active % 37 == 1:
                    # Arbitrary factor of a single displayed slot does not change Q.
                    pref = {v: a*prod((i+2)*(j+3) for j, i in enumerate(v)) for v, a in pv.items()}
                    near(tv(Q, scale(pref, range(n), m)), 0.)
                    witness += 1
            assert all(by_source[pi] == value for pi, value in by_partition.items())
            mass = sum(by_partition.values())
            near(loss, diag)
            le(loss, rho + log(mass) + rmean + cmean)
            le(cmean, fsum(float(q[x])*cover[x] for x in q))
    assert incomplete and saturated
    print("RBT7–10 原律与实得律组", panels, "独立根表", active, "有理来源格", cells,
          "漏单列支持", incomplete, "非零覆盖", saturated, "单槽乘子", witness)


def perturbation_test():
    cases = 0
    for m in range(2, 6):
        for n in range(2, 5):
            cells = list(product(range(n), repeat=m))
            raw = {v: 1. + (sum((i+1)*(j+3) for j, i in enumerate(v)) % 21)/10 for v in cells}
            q = scale(raw, range(n), m)
            p = scale({v: a**2 for v, a in raw.items()}, range(n), m)
            for k in range(n+1):
                changed = {v for v in cells if min(v) < k}
                dk = {v: (sum((j+8)*(i+1) for j, i in enumerate(v)) % 19 - 9)/8
                      if v in changed else 0. for v in cells}
                q1 = scale({v: w*exp(dk[v]) for v, w in raw.items()}, range(n), m)
                for r in (q, p, {v: 1/len(q) for v in q}):
                    for z in (r, q1):
                        le(fsum(z[v] for v in changed), m*k/n)
                    cost = kl(r, q1)-kl(r, q)
                    near(cost, -kl(q1, q)+fsum((q1[v]-r[v])*dk[v] for v in cells))
                    le(cost, 2*m*k/n*max(abs(x) for x in dk.values()))
                    cases += 1
    print("RBT14 稀疏修改及平衡参照", cases)



def entropy(p):
    return -fsum(float(z)*log(z) for z in p if z)


def pilot_test():
    pilots = flags = masks = comparisons = 0
    for pa, qa in (
        ((2, 3, 1), (1, 4, 2)), ((4, 3, 7, 5), (2, 0, 3, 2)),
        ((1, 0, 9), (2, 1, 8)), ((3, 8, 0, 2), (0, 7, 3, 5)),
        ((1, 9, 4), (1, 9, 4)), ((0, 1), (1, 0)),
    ):
        p, q = law(dict(enumerate(pa))), law(dict(enumerate(qa)))
        delta = tv(p, q)
        overlap = {x: min(p.get(x, 0), q.get(x, 0)) for x in p.keys() | q.keys()}
        assert sum(overlap.values()) == 1-delta
        for u in (F(5, 4), F(2), F(3), F(7)):
            for a, b in ((p, q), (q, p)):
                bad = sum(z for x, z in a.items() if not (z/u <= b.get(x, 0) <= z*u))
                assert bad <= delta*(u+1)/(u-1)
                comparisons += 1
        # Include the extreme cases delta=0,1 with zero terms omitted.
        for m in range(2, 6):
            mark = {}
            ref = {}
            conditional = 0.
            for x, z in p.items():
                good = overlap[x]
                conditional += float(z)*entropy((good/z, 1-good/z))
                for flag, weight in enumerate((good, z-good)):
                    if weight:
                        mark[x, flag] = weight
                        ref[x, flag] = z*(delta if flag else 1-delta)**m
            near(kl(mark, ref), m*entropy((delta, 1-delta))-conditional)
            flags += 1
        W = {x: F(7, 3)*p.get(x, 0)/z for x, z in q.items()}
        for pilot, W0 in W.items():
            if not W0:
                continue
            pilots += 1
            c = W0*F(3, 7)
            assert c == p[pilot]/q[pilot]
            hits = {x: z*min(F(1), W[x]/W0) for x, z in q.items()}
            alpha = sum(min(p.get(x, 0), c*z) for x, z in q.items())
            s0 = sum(hits.values())
            assert alpha >= min(1, c)*(1-delta) and s0 == alpha/c
            assert min(alpha, s0) >= min(c, 1/c)*(1-delta)
            g = law(hits)
            le(kl(g, p), -log(alpha))
            # Joint probabilities of the first two acceptances, retaining the four-trial cap.
            prob = defaultdict(int)
            states = {**hits, None: 1-s0}
            for outcomes in product(states, repeat=4):
                values = tuple(x for x in outcomes if x is not None)
                if len(values) >= 2:
                    prob[values[:2]] += prod(states[x] for x in outcomes)
                    masks += 1
            success = sum(comb(4, j)*s0**j*(1-s0)**(4-j) for j in range(2, 5))
            assert sum(prob.values()) == success
            for x, y in product(g, repeat=2):
                assert prob[x, y] == success*g[x]*g[y]
    print("RBT4、15、18 双向密度门槛", comparisons, "扩展标记", flags,
          "有效校准根", pilots, "四提案接收序列", masks)


def band_test():
    models = atoms = axes = offsets = 0
    for N in (5, 6, 9, 11, 15, 19):
        for w in range(1, (N+1)//2):
            models += 1
            a = {s: F(3, 4*w) if s < w else F(1, 4) for s in range(w+1)}
            lam = {b: F(2*(b+1), w*(w+1)) for b in range(w)}
            loss = w-sum(a[s]*s for s in a)
            assert loss == F(3*(w+1), 8) and sum(lam.values()) == sum(a.values()) == 1
            alpha = loss/(N+loss)
            # Exact rational floor. Here L0 = 2*N*log(2) >= N.
            tail = F(1, 2**(2*N))
            p, p0, contam, q, q0, witness = {}, {}, {}, {}, {}, {}
            for b, y in product(range(N), range(N+w)):
                s = y-b
                offsets += 1
                assert int(s != w) <= w-s+N*int(s < 0 or s > w)
                for x, bit in product(a, range(2)):
                    cell = b, x, y, bit
                    atoms += 1
                    p0[cell] = (a.get(s, 0)*(3*int(x == s)+a[x]))/(8*N)
                    p[cell] = (1-tail)*p0[cell]+tail*a[x]/(2*N*(N+w))
                    contam[cell] = lam.get(b, 0)*int(s == N)*a[x]/2
                    q[cell] = (1-alpha)*p[cell]+alpha*contam[cell]
                    q0[cell] = (1-alpha)*p0[cell]+alpha*contam[cell]
                    witness[cell] = ((1-alpha)*int(s == w)/N+alpha*lam.get(b, 0)*int(s == 0))*a[x]/2
                    assert witness[cell] <= 32*w*p[cell]
            assert all(sum(tab.values()) == 1 for tab in (p, q, p0, contam, q0, witness))
            assert alpha*(1-tail) <= tv(p, q) <= alpha
            le(kl(p, q), -log(1-alpha))
            le(kl(witness, p), log(32*w))
            assert sum((y-b)*z for (b, x, y, bit), z in q0.items()) == (1-alpha)*w
            for j in range(4):
                assert marginal(witness, (j,)) == marginal(q0, (j,))
                assert min(marginal(p, (j,)).values()) >= F(1, 8*N*w)
                axes += 1
            bxy, bx, by, b1 = [marginal(p, s) for s in ((0, 1, 2), (0, 1), (0, 2), (0,))]
            for b, s in product(range(N), range(w+1)):
                score = bxy[b, s, b+s]*b1[b,]/(bx[b, s]*by[b, b+s])
                frac = (1-tail)*a[s]/((1-tail)*a[s]+tail/(N+w))
                assert score == 1 + frac*F(3, 4)*(1/a[s]-1)
                if s == w:
                    assert log(score) > 1
            assert sum(v for (b, x, y, bit), v in p0.items() if y-b == w == x) == F(13, 64)
            assert sum(v for (b, x, y, bit), v in p0.items() if y-b == x < w) >= F(9, 16)
    # Explicit simplification of the expectation bound, with no sample generation.
    for N in (10**4, 10**6, 10**8, 10**12):
        for w, L in ((1, 1000*N), (round(N**.25), N*N)):
            t = 1/N**5
            assert 5*log(N) <= L   # e**(-L) <= t
            alpha = 3*(w+1)/(8*N+3*(w+1))
            gamma = 4*t+sum(sqrt(z/N**5) for z in (N, N+w, w+1, 2))/2
            osc = L+log(8*N*w*(N+w))
            chi = (alpha*w+2*N*t+N*(log(128*w)+gamma*(osc+log(2*N*(N+w)*(w+1))))/L)
            if w == 1 and N >= 10**6:
                assert chi < .005
                assert chi*(1+1/(1-e**(-.5))) < .018
            if w > 1 and N >= 10**8:
                assert chi < .0001
    print("RBT19–23 带状模型", models, "有理原子", atoms, "边缘相等", axes,
          "位移不等式", offsets)



def deletion_test():
    panels = prefixes = conditional = 0
    for m, n in ((2, 4), (3, 4), (4, 3)):
        slots = tuple(range(n))
        cells = tuple(product(slots, repeat=m))
        # Balanced cyclic kernel with positive single-axis factors.
        base = {v: 1+(sum(v)+1) % n for v in cells}
        p = law({v: z*prod(x+j+1 for j, x in enumerate(v)) for v, z in base.items()})
        mu = [marginal(p, (j,)) for j in range(m)]
        h = {v: p[v]/prod(mu[j][x,] for j, x in enumerate(v)) for v in cells}
        H = {v: n*z for v, z in law(base).items()}
        assert all(set(marginal(H, (j,)).values()) == {1} for j in range(m))
        assert any(H[v]*n**(m-1) != h[v] for v in H)
        for mode in (0, 1):
            panels += 1
            kernel = {v: (1+(v[0]+sum(i*i for i in v)) % 7)
                      if not mode or len(set(v)) == 1 or sum(v) % 3 else 0 for v in cells}
            matches = {perm: prod(kernel[v] for v in perm)
                       for perm in permutations_by_root(m, n)}
            matches = law(matches)

            @lru_cache(None)
            def reduced(remaining):
                # Recompute the posterior with all used slots removed.
                a = len(remaining[0])
                weights = defaultdict(int)
                total = 0
                for axes in product(*(permutations(s) for s in remaining[1:])):
                    perm = tuple(zip(remaining[0], *axes))
                    mass = prod(kernel[v] for v in perm)
                    total += mass
                    for v in perm:
                        weights[v] += mass
                return {v: F(w, total) for v, w in weights.items() if w}

            for order in permutations(slots, 2):
                joint = defaultdict(int)
                for perm, weight in matches.items():
                    joint[tuple(perm[i] for i in order)] += weight
                assert sum(joint.values()) == 1
                mean = 0
                for path, z in joint.items():
                    prefixes += 1
                    remaining = (slots,)*m
                    zprod = bprod = lprod = F(1)
                    for v in path:
                        conditional += 1
                        cond = reduced(remaining)[v]
                        a = len(remaining[0])
                        Z = a**(m-1)*cond/h[v]
                        G = n**(m-1)*H[v]/h[v]
                        zprod *= (Z/G)*F(n, a)**(m-1)
                        bprod *= H[v]
                        lprod *= cond
                        remaining = tuple(tuple(x for x in s if x != v[j])
                                          for j, s in enumerate(remaining))
                    assert lprod == z and zprod*bprod == z
                    mean += zprod*bprod
                assert mean == 1
    print("RBT25–29 删根表", panels, "已揭配对前缀", prefixes, "余表条件概率", conditional)


def subsample_test():
    moments = counts = 0
    for n in range(2, 13):
        z = tuple(F(i*i+3, i+2) for i in range(n))
        for r in range(1, n+1):
            # Exact elementary symmetric average, without replacement.
            lhs = sum(prod(t) for t in combinations(z, r))/comb(n, r)
            assert lhs <= (sum(z)/n)**r
            moments += 1
    for n in range(2, 101):
        for b in range(1, n//2+1):
            gamma = F(b, n)
            assert sum(comb(n, k) for k in range(b+1))*gamma**b*(1-gamma)**(n-b) <= 1
            counts += 1
    print("RBT27–30 无放回正矩", moments, "候选槽数界", counts)


def scores(R):
    b, bx, by, bxy = [marginal(R, s) for s in ((0,), (0, 1), (0, 2), (0, 1, 2))]
    return {v: log(bxy[v[:3]]*b[v[:1]]/(bx[v[:2]]*by[v[0], v[2]])) for v in R}


def tournament_test():
    comparisons = failures = radii = families = 0
    for m in (3, 4):
        for n in (3, 4, 5):
            slots = tuple(range(n))
            cells = tuple(product(slots, repeat=m))
            k = {v: 2+(sum((j+3)*(i+1) for j, i in enumerate(v))**2+prod(v)) % 11
                 for v in cells}
            observed = {(i,)*m: 1/n for i in slots}
            alt = {tuple(s): scale(k, s, m) for r in range((n+1)//2, n+1)
                   for s in combinations(slots, r)}
            info = {s: scores(R) for s, R in alt.items()}
            for j in range(1, (n-1).bit_length()+1):
                families += 1
                sets = tuple(s for s in alt if len(s) >= n-(n >> j))
                D = {s: 0. for s in sets}
                for s, t in product(sets, repeat=2):
                    comparisons += 1
                    p, q = alt[s], alt[t]
                    diff = tuple(v for v in p if p[v] > q.get(v, 0))
                    distances = {u: fsum(alt[u].get(v, 0) for v in diff) for u in sets}
                    freq = fsum(observed.get(v, 0) for v in diff)
                    for u in sets:
                        D[u] = max(D[u], abs(distances[u]-freq))
                    eps = tv(p, q)
                    near(eps, distances[s]-distances[t])
                    for eta in (.2, 1., 4.):
                        err = fsum(z for v, z in q.items()
                                   if v not in p or abs(info[t][v]-info[s][v]) > eta)
                        le(err, 4*(exp(eta/4)+1)/(exp(eta/4)-1)*eps)
                        for c in (-1., .2, 1.):
                            mass = fsum(z for v, z in p.items() if info[s][v] > c)
                            hi = fsum(z for v, z in q.items() if info[t][v] > c-eta)
                            lo = fsum(z for v, z in q.items() if info[t][v] > c+eta)
                            le(mass, hi+eps+err)
                            le(lo, mass+eps+err)
                            failures += 1
                selected = min(sets, key=D.get)
                for s in sets:
                    le(tv(alt[selected], alt[s]), 2*D[s])
                    radii += 1
    print("RBT24、30–31 选择族", families, "比较集合", comparisons,
          "最小偏差核查", radii, "边缘与门槛比较", failures)


def level_test():
    # TV between Bernoulli laws is just the distance between their parameters.
    # Units of 1/64. These artificial radii audit the selection inequality alone.
    radii = (32, 8, 2, 1)
    checked = 0
    for estimates in product(range(0, 65, 8), repeat=len(radii)):
        level = max(j for j in range(len(radii))
                    if all(abs(estimates[j]-estimates[i]) <= 2*(radii[i]+radii[j])
                           for i in range(j+1)))
        for reference in range(0, 65, 8):
            for j, r in enumerate(radii):
                if abs(estimates[j]-reference) > 2*r:
                    break
                assert level >= j and abs(estimates[level]-reference) <= 6*r
                checked += 1
    print("RBT30 四级选择的确定性半径", checked)



def fixed_margin_panel():
    # One attainable panel of four empirical margins, no chain and no random data.
    N, w, n = 6, 1, 6**5
    a, alpha = (F(3, 4), F(1, 4)), F(1, 9)
    tail = F(1, 2**30)
    target = ([(1-alpha)/N + alpha*int(i == 0) for i in range(N)],
              a, [alpha]+[(1-alpha)/N]*N, [F(1, 2), F(1, 2)])
    assert all((n*z).denominator == 1 for row in target for z in row)
    p = {}
    for b, x, y, bit in product(range(N), range(2), range(N+w), range(2)):
        s = y-b
        z = a[s]*(3*int(s == x)+a[x])/(8*N) if s in (0, 1) else 0
        p[b, x, y, bit] = (1-tail)*z+tail*a[x]/(2*N*(N+w))
    R = {v: float(z) for v, z in p.items()}
    for sweep in range(5000):
        err = 0.
        for j in (1, 2, 3, 0):
            marg = marginal(R, (j,))
            ratio = {i: float(z)/marg[i,] for i, z in enumerate(target[j])}
            err = max(err, max(abs(z-1) for z in ratio.values()))
            for v in R:
                R[v] *= ratio[v[j]]
        if err < 2e-14:
            break
    assert err < 2e-14
    for j in range(4):
        for (i,), z in marginal(R, (j,)).items():
            near(z, target[j][i])
    score_p, score_q = scores(p), scores(R)
    before = fsum(z for v, z in p.items() if score_p[v] > .5)
    after = fsum(z for v, z in R.items() if score_q[v] > .5)
    assert .203 < before < .204 and .041 < after < .042
    print("RBT23 固定可达边缘 N=6 n=7776 整轮", sweep+1,
          "原律门槛概率 %.9f 配平读数 %.9f" % (before, after))


def qmul(p, q):
    a, b, c, d = p
    w, x, y, z = q
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def qstar(q):
    a, b, c, d = q
    return a, -b, -c, -d


def grid_test():
    # A finite neighborhood at each of four unit quaternions.
    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    shift = F(399, 401), F(40, 401), 0, 0
    a2 = F(4, 401)
    links = basis + [qmul(t, shift) for t in basis]
    for j, v in enumerate(links):
        assert qmul(v, qstar(v)) == basis[0]
        assert sum((x-y)**2 for x, y in zip(v, basis[j % 4])) <= a2

    def face(vs):
        a, b, c, d = vs
        return qmul(qmul(a, b), qmul(qstar(c), qstar(d)))

    p, p0 = {}, {}
    beta = 1/8
    for v in product(range(8), repeat=4):
        x = face([links[i] for i in v])
        y = face([basis[i % 4] for i in v])
        assert sum((u-w)**2 for u, w in zip(x, y)) <= 16*a2
        p[v], p0[v] = exp(beta*x[0]), exp(beta*y[0])
    delta = beta*4*sqrt(a2)
    for s in subsets(4):
        left, right = marginal(p, s), marginal(p0, s)
        le(max(abs(log(left[k]/right[k])) for k in left), delta)
    z, z0 = fsum(p.values()), fsum(p0.values())
    le(kl({v: a/z0 for v, a in p0.items()}, {v: a/z for v, a in p.items()}), 2*delta)
    print("RBT33–34 有理四元数面", len(p), "给值后求和", len(subsets(4)))


def main():
    if not __debug__:
        raise RuntimeError("复算需要启用断言")
    cli = ArgumentParser()
    cli.add_argument("--lean", action="store_true")
    args = cli.parse_args()
    panel_test()
    perturbation_test()
    pilot_test()
    band_test()
    fixed_margin_panel()
    deletion_test()
    subsample_test()
    tournament_test()
    level_test()
    grid_test()
    print("浮点等式 near() 最大绝对残差 %.3g" % residual)
    if args.lean:
        verify_lean()


if __name__ == "__main__":
    main()

