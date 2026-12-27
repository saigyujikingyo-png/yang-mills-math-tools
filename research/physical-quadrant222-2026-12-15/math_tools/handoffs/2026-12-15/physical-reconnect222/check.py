"""DRC222. Exact finite checks. No network, no new gauge samples, no output files."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import asinh, factorial, pi, prod, sin, log
from pathlib import Path
import os
import re
import subprocess
import sys

DIR = Path(__file__).resolve().parent
N = Counter()
one = F(1)
zero = F(0)


def lean():
    base = DIR.parents[3] / 'VerifiedCore'
    version = (base / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((base / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert any((lib / 'Mathlib').is_dir() for lib in libs)
    f = DIR / 'Audit.lean'
    src = f.read_text()
    assert not re.search(r'\b(sorry|admit|unsafe|partial|axiom)\b', src)
    defs = re.findall(r'^theorem (\w+)', src, re.M)
    prints = re.findall(r'^#print axioms Reconnect222\.(\w+)', src, re.M)
    assert defs and sorted(defs) == sorted(prints) and len(set(defs)) == len(defs)
    r = subprocess.run(['elan', 'run', version, 'lean', '-j2', '-DwarningAsError=true', str(f)],
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(r.stdout, end='')
    r.check_returncode()
    got = re.findall(r"'Reconnect222\.(\w+)' depends on axioms: \[([^\]]+)\]", r.stdout)
    got += [(s, '') for s in re.findall(r"'Reconnect222\.(\w+)' does not depend on any axioms", r.stdout)]
    assert sorted(k for k, _ in got) == sorted(defs)
    assert all(not a or set(a.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, a in got)
    print(version, len(got), 'theorems checked')


def norm(a):
    return tuple(F(x, sum(a)) for x in a)


def matrix(a):
    return tuple(norm(row) for row in a)


def suffix(rows):
    out = [None] * len(rows)
    out[-1] = rows[-1]
    for j in reversed(range(len(rows)-1)):
        out[j] = tuple(tuple(sum(p * out[j+1][v][b] for v, p in enumerate(row))
                             for b in range(len(out[-1][0]))) for row in rows[j])
    return out


def candidates(rows, policy, path, idx=()):
    """Enumerate null trees directly; only live children are represented."""
    j = len(idx)
    if j == len(policy):
        yield one, ((idx, path),)
        return
    children = []
    for u in range(policy[j][path[-1]]):
        choices = []
        for v, p in enumerate(rows[j][path[-1]]):
            for q, result in candidates(rows, policy, path + (v,), idx + (u,)):
                choices.append((p*q, result))
        children.append(choices)
    for chosen in product(*children):
        yield prod(q for q, _ in chosen), sum((r for _, r in chosen), ())


def path_law(rows, policy, A):
    q = {(A,): one}
    for j in range(len(policy)):
        q = {path+(v,): r*t for path, r in q.items()
             for v, t in enumerate(rows[j][path[-1]])}
    return q


def mass(path, policy):
    w = [one]
    for s, a in zip(policy, path):
        w.append(w[-1]/s[a])
    return w


def coeff(path, policy):
    w = mass(path, policy)
    return [a-b for a, b in zip(w, w[1:]+[zero])]


def first_distribution(hits):
    """Average lexicographic first hit over all independent child priorities."""
    if not hits:
        return {}
    digits = {}
    for idx in hits:
        for j, r in enumerate(idx):
            digits.setdefault(idx[:j], set()).add(r)
    return {idx: one/prod(len(digits[idx[:j]]) for j in range(len(idx)))
            for idx in hits}


def forecast(path, b, suffixes, nu):
    return [k[x][b]/nu[b] for k, x in zip(suffixes, path)]


def prefix_table(q, f):
    y = Counter()
    z = Counter()
    for path, r in q.items():
        for j in range(1, len(path)+1):
            y[path[:j]] += r * f[path]
            z[path[:j]] += r
    return {t: y[t]/z[t] for t in y}


def tree_audit(rows, policy, mu):
    ff = suffix(rows)
    nu = [sum(mu[a]*ff[0][a][j] for a in range(len(mu))) for j in range(len(ff[-1][0]))]
    for a in range(len(mu)):
        Q = path_law(rows, policy, a)
        trees = list(candidates(rows, policy, (a,)))
        assert sum(r for r, _ in trees) == 1
        N['null_trees'] += len(trees)
        w = {path: mass(path, policy)[-1] for path in Q}
        c = {path: coeff(path, policy) for path in Q}
        for b in range(len(nu)):
            # Given A,B use f / f0, a martingale of mean one on the null path.
            old = {path: forecast(path, b, ff, nu) for path in Q}
            f = {path: [v/u[0] for v in u] for path, u in old.items()}
            W = {p: sum(h*z for h, z in zip(c[p], f[p])) for p in Q}
            V = {p: W[p] - c[p][0] for p in Q}
            y = {p: f[p][-1] for p in Q}
            assert sum(Q[p]*y[p] for p in Q) == 1
            z = prefix_table(Q, y)
            for p in Q:
                assert all(z[p[:j+1]] == l for j, l in enumerate(f[p]))
            joint = Counter()
            Qkey = Counter()
            records = []
            for q, tree in trees:
                avg = sum(w[p] * y[p] for _, p in tree)
                assert sum(w[p] for _, p in tree) == 1
                for idx, path in tree:
                    joint[path] += q*w[path]*avg
                    Qkey[idx, path] += q
                records.append((q, tree, avg))
                N['planted_candidates'] += len(tree)
            for path in Q:
                assert joint[path] == Q[path]*W[path]
            assert sum(q*avg**2 for q, _, avg in records) == sum(Q[p]*y[p]*W[p] for p in Q)
            for T in sorted(set([F(1, 4), one, F(5, 2)] +
                                [x*F(99, 100) for x in W.values()])):
                X = [Counter(), Counter()]
                hit = zero
                for q, tree, _ in records:
                    hits = {i for i, p in tree if W[p] > T}
                    if hits:
                        winner = min(hits)
                        hit += q
                        first = first_distribution(hits)
                        assert sum(first.values()) == 1
                        for i, path in tree:
                            X[0][i, path] += q*(i == winner)
                            X[1][i, path] += q*first.get(i, 0)
                energy = []
                g = {}
                for j in (0, 1):
                    proj = {ip: X[j][ip]/q for ip, q in Qkey.items()}
                    energy.append(sum(q*sum(proj[ip] for ip in tree)**2 for q, tree, _ in records))
                    if j == 1:
                        for (idx, p), v in proj.items():
                            assert g.setdefault(p, v/w[p]) == v/w[p]
                    else:
                        # Check the upper triangle before replacing it by the full square.
                        tri, projected = zero, zero
                        for q, tree, _ in records:
                            win = next((i for i, p in tree if W[p] > T), None)
                            for i, ip in enumerate(tree):
                                remaining = sum(proj[v] for v in tree[i:])
                                tri += q*proj[ip]*remaining
                                projected += q*(win == ip[0])*remaining
                        assert tri == projected and tri <= hit and energy[0] <= 2*tri
                assert energy[1] <= energy[0] <= 2*hit
                gpre = prefix_table(Q, g)
                eg = dual = cut = zero
                for p in Q:
                    rest = T
                    for j, (r, v) in enumerate(zip(c[p], f[p])):
                        d = min(one, rest / (r*v)) if r*v else zero
                        h = gpre[p[:j+1]]
                        dual += Q[p]*r*h*v*d
                        cut += Q[p]*r*(v*d)**2
                        eg += Q[p]*r*h*h
                        rest -= r*v*d
                    assert T-rest == min(W[p], T)
                assert eg == energy[1] and cut <= T
                assert dual == T*hit and dual*dual <= eg*cut and T*hit <= 2
                for t in [F(1, 2), one, F(3)]:
                    exceptional = sum(q*w[p]*y[p] for q, tree, avg in records if avg <= t
                                      for _, p in tree if W[p] > T)
                    assert exceptional <= t*hit
                    N['maximal_tail_cases'] += 1
                N['first_hit_projections'] += 1
            for t in sorted(set(V.values())):
                vlow = {p: y[p] * (V[p] <= t) for p in Q}
                pre = prefix_table(Q, vlow)
                for p in Q:
                    k = sum(c[p][j]*pre[p[:j+1]] for j in range(1, len(p)))
                    assert k <= t
                    N['capped_low_prefixes'] += 1
                low = pre[(a,)]
                assert mass(next(iter(Q)), policy)[1] * low <= t
                var = sum(q * (sum(w[p]*vlow[p] for _, p in tree)-low)**2
                          for q, tree, _ in records)
                assert var <= t*low
                for alt in range(len(nu)):
                    s = zero
                    for p in Q:
                        other = forecast(p, alt, ff, nu)
                        u = sum(h*z/other[0] for h, z in zip(c[p][1:], other[1:]))
                        s += Q[p]*vlow[p]*u
                    assert s <= t
                    N['wrong_label_costs'] += 1


def sign(sigma):
    return (-1)**sum(x > y for u, x in enumerate(sigma) for y in sigma[u+1:])


def score(table, n):
    if n == 0:
        return one
    k = len(table[0])
    perms = list(permutations(range(n)))
    result = zero
    for left in product(range(len(table)), repeat=n):
        for right in product(range(k), repeat=n):
            terms = [prod(table[left[i]][right[s[i]]] for i in range(n)) for s in perms]
            d = sum(terms)
            if d:
                result += sum(sign(s)*v for s, v in zip(perms, terms))**2/d
                N['posterior_lists'] += 1
    return result/factorial(n)


def revealed(high, low, n):
    tot = zero
    for left in product(range(len(high)), repeat=n):
        for right in product(range(len(high[0])), repeat=n):
            for mask in product(range(2), repeat=n):
                per = Counter()
                det = Counter()
                for s in permutations(range(n)):
                    key = tuple(s[i] for i in range(n) if mask[i])
                    wt = prod((high if mask[i] else low)[left[i]][right[s[i]]] for i in range(n))
                    per[key] += wt
                    det[key] += sign(s)*wt
                tot += sum(det[k]**2/v for k, v in per.items() if v)
                N['disclosed_lists'] += 1
    return tot/factorial(n)


def partial_labels(rows, policy, mu):
    ff = suffix(rows)
    nu = [sum(mu[a]*ff[0][a][j] for a in range(len(mu))) for j in range(len(ff[-1][0]))]
    original = [[mu[a]*v for v in row] for a, row in enumerate(ff[0])]
    expanded = []
    planted = []
    for a, mass_a in enumerate(mu):
        for q, tree in candidates(rows, policy, (a,)):
            expanded.append([mass_a*q*sum(mass(path, policy)[-1]*ff[-1][path[-1]][b]
                               for _, path in tree) for b in range(len(nu))])
        for path, q in path_law(rows, policy, a).items():
            for b, p in enumerate(ff[-1][path[-1]]):
                V = sum(h*l for h, l in zip(coeff(path, policy)[1:],
                                             forecast(path, b, ff, nu)[1:]))
                planted.append((a, b, mass_a*q*p, V))
    tpool = score(expanded, 2)
    assert score(original, 2) <= tpool <= 1
    previous = [one, one]
    for t in (zero, F(1, 9), F(2, 7), F(1, 2), F(7, 10), one, F(11, 8), F(5), F(99)):
        low = [[zero for _ in nu] for _ in mu]
        high = [[zero for _ in nu] for _ in mu]
        for a, b, p, V in planted:
            (high if V > t else low)[a][b] += p
        q = sum(map(sum, high))
        for n in (2, 3):
            observed = revealed(high, low, n)
            target = sum(F(factorial(n), factorial(r)*factorial(n-r))*q**(n-r)*score(low, r)
                         for r in range(n+1))
            assert observed == target and target <= previous[n-2]
            previous[n-2] = observed
            if n == 2:
                assert max(zero, tpool-target)**2 <= (2*n)**2*t
                assert (target-tpool)*t <= 8*n*(n-1)
            N['disclosure_identities'] += 1


def two_draws(rows, policy, A, B):
    """Condition on O. Integrate full joint law on first-child collision strata."""
    n = len(A)
    ff = suffix(rows)
    P = list(permutations(range(n)))
    prior = {s: prod(ff[0][a][B[j]] for a, j in zip(A, s)) for s in P}
    prior = {s: v/sum(prior.values()) for s, v in prior.items()}
    old_score = sum(sign(s)*v for s, v in prior.items())**2
    null = [list(candidates(rows, policy, (a,))) for a in A]
    paths = [path_law(rows, policy, a) for a in A]
    hv = {}
    wt = {}
    for i, Q in enumerate(paths):
        for p in Q:
            for j, b in enumerate(B):
                f = [K[x][b]/ff[0][A[i]][b] for K, x in zip(ff, p)]
                hv[i, p, j] = sum(c*v for c, v in zip(coeff(p, policy)[1:], f[1:]))
                wt[i, p, j] = f[-1]
    ideal = Counter()
    for s in P:
        for pp in product(*paths):
            ideal[s, pp] = prior[s]*prod(paths[i][p]*wt[i, p, s[i]] for i, p in enumerate(pp))
    assert sum(ideal.values()) == 1
    actual = Counter()
    diag = [zero]*n
    disjoint = Counter()
    second = Counter()
    allq = flip = mixed = true_score = zero
    for sample in product(*null):
        q = prod(m for m, _ in sample)
        assignment = {}
        for choice in product(*(tree for _, tree in sample)):
            first = tuple(idx[0] for idx, _ in choice)
            pp = tuple(path for _, path in choice)
            w = prod(mass(p, policy)[-1] for p in pp)
            for s in P:
                assignment[(s, pp), first] = assignment.get(((s, pp), first), zero) + (
                    prior[s]*w*prod(wt[i, p, s[i]] for i, p in enumerate(pp)))
        density = sum(assignment.values())
        allq += q*density
        score_sum = sum(sign(a[0])*v for (a, _), v in assignment.items())
        true_score += q*score_sum**2/density
        for (a, r), x in assignment.items():
            actual[a] += q*x
            for (b, u), y in assignment.items():
                v = q*x*y/density
                same = False
                for i in range(n):
                    if r[i] == u[i]:
                        diag[i] += v
                        same = True
                second[b] += v
                if not same:
                    disjoint[a, b] += v
                if sign(a[0]) != sign(b[0]):
                    flip += v
                mixed += v*sign(a[0])*sign(b[0])
                N['posterior_pairs'] += 1
    assert allq == 1 and actual == second == ideal
    assert old_score <= mixed == true_score == 1-2*flip
    assert all(v == disjoint[b, a] for (a, b), v in disjoint.items())
    # Add independent continuous marks to first children.  Collisions give a singular stratum.
    tv = 1-sum(min(v, ideal[a]*ideal[b]) for (a, b), v in disjoint.items())
    assert max(diag) <= tv and mixed-old_score <= 2*tv
    for t in sorted(set(hv.values()) | {F(1, 100), one, F(100)}):
        low = [a for a in ideal if all(hv[i, p, a[0][i]] <= t for i, p in enumerate(a[1]))]
        m = sum(ideal[a] for a in low)
        assert tv <= 1-m*m+n*t+(1+2*t)**n-1
        assert tv >= 1-m*m-4*n*n/t
        for i in range(n):
            high = sum(q for (s, pp), q in ideal.items() if hv[i, pp[i], s[i]] > t)
            assert high**2 <= diag[i]*(1+2*n/t)
        # The Jensen estimate before dropping terms involving wrong partners.
        w1 = [one/policy[0][i] for i in A]
        no_repeat = prod(1-w for w in w1)
        for a, b in product(low, repeat=2):
            sum_q = sum(prior[s]*prod(1-2*w1[i]+hv[i, a[1][i], s[i]]+hv[i, b[1][i], s[i]]
                                        for i in range(n)) for s in prior)
            assert no_repeat == 0 or disjoint[a, b]*sum_q >= no_repeat*ideal[a]*ideal[b]
            N['jensen_pairs'] += 1
        N['tv_cutoffs'] += 1


def binomial_collision():
    # One true match, M-1 competitors. Conditional on a match use a constant
    # likelihood on exactly 1/K of the null records. No computer randomness.
    for M, K in product((1, 2, 3, 8, 17, 32, 64, 128), (2, 3, 10, 32, 81)):
        p = one/K
        law = [one]
        for _ in range(M-1):
            law = [v*(1-p)+u*p for v, u in zip(law+[0], [0]+law)]
        return_prob = sum(z/(1+i) for i, z in enumerate(law))
        assert return_prob == K*(1-(1-p)**M)/M
        assert 1/(one+(M-1)*p) <= return_prob <= min(1, F(K, M))
        N['binomial_exact'] += 1


def critical():
    for d in (1, 2, 3, 4, 5, 7, 9, 10):
        delta = F(1, 2**(3*d+1))
        lam = [(1-delta)**(d-j+1) for j in range(d+1)]
        cost = [F(1, 2**(j+1)) for j in range(d)]+[F(1, 2**d)]
        W = sum(c*(1+r*(2**j-1)) for j, (c, r) in enumerate(zip(cost, lam)))
        assert all(1+r*(2**j-1) <= 2**j for j, r in enumerate(lam))
        hit = one
        base = one
        for j in reversed(range(1, d+1)):
            chance = (1-delta)/2 + delta/(2**j)
            hit = 1-(1-chance*hit)**2
            old = base
            base -= base**2/4
            assert 1/base-1/old == 1/(4-old)
        assert 0 <= base-hit <= d*delta and W*hit <= 2
        assert W >= (1-(d+1)*delta)*(1+F(d, 2))
        N['critical_rational'] += 1
    for M,n in ((2,2),(4,2),(4,3),(4,4),(8,2),(8,3),(8,4)):
        # Track occupancy states up to two copies per relevant label.
        occupancy = {(0,)*n: 1}
        for _ in range(M-1):
            new = Counter()
            for bin_count, v in occupancy.items():
                new[bin_count] += v*(M-n)
                for u in range(n):
                    k = list(bin_count)
                    k[u] = min(2,k[u]+1)
                    new[tuple(k)] += v
            occupancy = new
        assert sum(occupancy.values()) == M**(M-1)
        assert sum(v for k,v in occupancy.items() if not any(k[1:])) == (M-n+1)**(M-1)
        assert occupancy[(0,)+(1,)*(n-1)] == prod(range(M-n+1,M))*(M-n)**(M-n)
        N['flat_occupancies'] += 1
    p = 1.
    for d in range(1, 100001):
        p -= p*p/4
        if d in (10, 100, 1000, 10000, 100000):
            assert (1+d/2)*p < 2
            N['critical_numeric'] += 1
    assert (1+d/2)*p > 1.999


def complete_reports():
    """Independent check of planted finite reports and the exact condition on both lists."""
    for table in (((3, 1), (5, 3)), ((1, 4), (4, 1)), ((0, 1), (2, 0))):
        letters = list(product(range(2), repeat=2))
        q = {z: table[z[0]][z[1]] for z in letters if table[z[0]][z[1]]}
        Z = sum(q.values())
        p = {a: F(v, Z) for a, v in q.items()}
        nu = [sum(v for (_, y), v in p.items() if y == b) for b in range(2)]
        base = score([[F(x, Z) for x in row] for row in table], 2)
        prev = one
        for M in (1, 2, 3):
            seen = Counter()
            twice = Counter()
            change = zero
            # Enumerate all records first. Then sum both choices of right-column order.
            for u in product(q.keys(), repeat=2*M):
                h = prod(q[z] for z in u)
                for i,j in product(range(M), repeat=2):
                    A = (u[i][0], u[M+j][0])
                    for s in (0, 1):
                        B = (u[i][1], u[M+j][1])[::1-2*s]
                        seen[u,A,B,s] += h
                        N['finite_report_histories'] += 1
            scale = 2*M*M*Z**(2*M)
            assert sum(seen.values()) == scale
            score_sum = zero
            for u,A,B in set(k[:3] for k in seen):
                weights = []
                for s in (0, 1):
                    r = u[:M].count((A[0],B[s]))*u[M:].count((A[1],B[1-s]))
                    assert seen[u,A,B,s] == prod(q[z] for z in u)*r
                    weights.append(r)
                for s in (0, 1):
                    for t in (0, 1):
                        v = F(seen[u,A,B,s]*weights[t], scale*sum(weights))
                        twice[A,B,t] += v
                        score_sum += v*(-1)**(s+t)
                        change += (s!=t)*v
                        N['finite_report_updates'] += 1
            assert base <= score_sum <= prev
            prev = score_sum
            assert score_sum == 1-2*change and change <= 2*M*sum(v*v for v in nu)
            for A,B,s in product(list(product(range(2),repeat=2)),list(product(range(2),repeat=2)),range(2)):
                assert twice[A,B,s] == p.get((A[0],B[s]),0)*p.get((A[1],B[1-s]),0)/2


def changed_proposals():
    # Independent left endpoints are omitted. A cyclic permutation of old middle
    # states gives the real auxiliary proposals. Recompute KL loss after shuffling.
    for k, n in ((2,2),(3,2),(4,2),(5,2),(2,3),(3,3),(4,3),(3,4)):
        q = F(1,k**n)
        theta = F(3,4)
        full_old = Counter()
        full_new = Counter()
        forgotten = zero
        raw_kl = n*log(k)
        moment = 0.
        for old in product(range(k), repeat=n):
            other = old[1:]+old[:1]
            log_ratio = sum(log(k) - (u!=v)*log(2) for u,v in zip(old,other))
            forgotten += float(q)*log_ratio
            for b in product(range(k), repeat=n):
                p = q*prod((one-one/k)*(x==z)+F(1,k*k) for x,z in zip(old,b))
                full_old[old,b] += p
                full_new[other,b[1:]+b[:1]] += p
                # Keep each row conditionally independent in the reference law.
                zvalues = []
                s = 0.
                for i in range(n):
                    possible = []
                    for aux in range(k):
                        val = max((1+int(x==right)*(k-1)+one/k)/2
                                   for x in (old[i],aux) for h,right in enumerate(b) if h!=i)
                        possible.append(max(1.,float(val)/(3*(n-1)))**float(theta))
                        if aux == other[i]:
                            s += log(possible[-1])
                    zvalues.append(sum(possible)/k)
                assert s <= raw_kl+sum(log(v) for v in zvalues)+1.e-13
                moment += float(p)*sum(zvalues)/n
                N['interacting_roots'] += 1
        assert full_old == full_new and sum(full_old.values()) == 1
        assert raw_kl-n*log(2)-1.e-12 <= forgotten <= raw_kl+1.e-12
        assert moment <= float(1/(1-theta))


def quaternion_group():
    """Finite noncommutative cap: two parallel private links, two normal spins."""
    G = tuple(range(8))
    def mul(a, b):
        i, j = a % 4, b % 4
        neg = (a//4) ^ (b//4) ^ (i != 0 and j != 0 and
                  (i == j or (i, j) in ((2, 1), (3, 2), (1, 3))))
        return (i ^ j) + 4*neg
    def inv(a):
        return a ^ (4 if a % 4 else 0)
    def diff(a, b):
        return mul(a, inv(b))
    def w(a):
        # exp[-beta(1-Re q)] with beta=log 3
        return one if a == 0 else F(1, 9) if a == 4 else F(1, 3)
    z = sum(w(a) for a in G)/8
    states = list(product(G, repeat=4))
    assert mul(1, 2) != mul(2, 1)
    for C, D in (((1, 2), (3, 0)), ((3, 2), (5, 3))):
        def raw(u):
            a, b, h, k = u
            return (w(diff(a, b))*prod(w(diff(mul(e, g), v))
                    for g, row in ((h, C), (k, D)) for e, v in zip((a, b), row)))
        def rho(u):
            a, _, h, k = u
            return w(diff(mul(a, h), C[0]))*w(diff(mul(a, k), D[0]))/z**2
        def act(u, h):
            a, b, g, k = u
            rot = diff(h, g)
            return diff(a, rot), diff(b, rot), h, mul(rot, k)
        def dummy(d, u):
            a, b, _, k = act(u, d[2])
            return w(diff(d[0], a))*w(diff(d[1], b))*w(diff(d[3], k))/z**3
        rawtab = {u: raw(u) for u in states}
        Z = sum(rawtab.values())/len(states)
        assert 0 < Z <= z**3
        for a, b in product(G, repeat=2):
            assert sum(rho((a,b,h,k)) for h, k in product(G, repeat=2)) == 64
            N['normal_proposals'] += 1
        for u in states:
            assert rawtab[u] <= rho(u)*z**2
            assert rawtab[act(u, (u[0]+u[1]+u[3]) % 8)] == rawtab[u]
            N['cap_actions'] += 1
        for u in (states[113], states[703], states[3024]):
            qsum = zero
            K = sum(rawtab[u[:2]+(h,k)] for h, k in product(G, repeat=2))/64
            for d in states:
                q = dummy(d, u)
                qsum += q
                r = (rawtab[u]/rho(u))*(q/rawtab[d])
                assert (rawtab[d]/Z)*rho(u)*r == rawtab[u]*q/Z
                assert r == (K/Z)*(rawtab[u]/(rho(u)*K))*(q*Z/rawtab[d])
                N['cap_ratios'] += 1
            assert qsum == len(states)


def folded_return():
    """A small two-arm model. The two arms have different intermediate weights."""
    plus = (((5, 1), (2, 7)), ((3, 2), (1, 4)))
    minus = (((3, 1), (2, 6)), ((7, 2), (5, 1)))
    cuts = list(product(range(2), repeat=2))
    first = [[plus[0][a][x]*minus[0][a][y] for x, y in cuts] for a in range(2)]
    last = [[plus[1][x][b]*minus[1][y][b] for b in range(2)] for x, y in cuts]
    flat = [[sum(first[a][i]*last[i][b] for i in range(4)) for b in range(2)] for a in range(2)]
    rows = [matrix([[v*sum(last[i]) for i, v in enumerate(line)] for line in first]), matrix(last)]
    mu = norm([sum(line) for line in flat])
    assert suffix(rows)[0] == matrix(flat)
    separately = [[sum(plus[0][a][u]*plus[1][u][b] for u in range(2)) for b in range(2)]
                  for a in range(2)]
    assert matrix(separately) != matrix(flat)
    tree_audit(rows, ((2, 2),), mu)
    partial_labels(rows, ((2, 2),), mu)
    two_draws(rows, ((2, 2),), (0, 1), (0, 1))


def physics_scales():
    for k in (128, 4096, 2**18):
        square = 2*k*asinh(sin(pi/k))
        tube = 2*k*asinh(sin(pi/k**2))
        assert 0 < 2*pi-square < 22/k**2
        assert 0 < tube <= 2*pi/k
        assert 4*sin(pi/k)**2*log(k) < .02
        assert abs(8*sin(pi/4)**2-4) < 1.e-14
        N['dispersion'] += 4


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    mu = norm((3, 5))
    rows = [matrix(x) for x in (((7, 1), (2, 5)), ((2, 5), (4, 1)), ((7, 3, 1), (2, 3, 8)))]
    for plan in (((2, 2), (2, 2)), ((2, 3), (2, 1)), ((1, 1), (1, 3))):
        tree_audit(rows, plan, mu)
    two_draws(rows, ((2, 2), (1, 2)), (0, 1), (0, 1))
    two_draws(rows[1:], ((2, 2),), (0, 1, 1), (1, 0, 2))
    two_draws(rows[1:], ((1, 2),), (0, 1), (2, 2))
    partial_labels(rows[1:], ((2, 2),), mu)
    folded_return()
    binomial_collision()
    critical()
    complete_reports()
    changed_proposals()
    quaternion_group()
    physics_scales()
    for k, v in sorted(N.items()):
        print(f'{k:28s} {v}')
    if '--lean' in sys.argv:
        lean()
