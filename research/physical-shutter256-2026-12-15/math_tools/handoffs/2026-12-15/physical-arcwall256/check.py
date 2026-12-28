"""Offline scalar and finite-matrix checks. Run with python3 -IB check.py [--lean]."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random
import os
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Existing Mathlib cache required for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'ArcWall256\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'ArcWall256\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 48
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def array(n, function):
    return [[F(function(i, j)) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(t) for t in zip(*a)]


def mul(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in cols] for row in a]


def mt(*matrices):
    a = matrices[0]
    for b in matrices[1:]:
        a = mul(a, b)
    return sum(row[i] for i, row in enumerate(a))


def markov(n, u):
    return array(n, lambda i, j: u * int(i == j)+(1-u)/n)


def screen():
    # Ordinary probabilities at the two closing lengths in the *same* Markov model.
    trials = removed = 0
    for n, u, v, complement, g in product(range(2, 6), [F(1, 2), F(2, 3)],
                                          range(1, 6), range(2, 8),
                                          [F(1, 16), F(1, 4), F(3, 8)]):
        pairs = list(product(range(n), repeat=2))
        heat = lambda t: markov(n, u**t)
        k, h, b, b0, c = map(heat, [v, 1, complement, 12-v, 6-v])
        zh, z, z0 = mt(h), mt(k, b), mt(k, b0)
        # All diagonal entries of h are equal.
        zeta = array(n, lambda i, j: b[i][j]/h[0][0])
        nu = array(n, lambda i, j: k[i][j]/n)
        target = array(n, lambda i, j: k[i][j]*b[j][i]/z)
        w = array(n, lambda i, j: F(1+(13*i+7*j+v) % 11, i+2*j+1))
        mask = array(n, lambda i, j: zeta[i][j]+(-1)**(i+j)*g/4 >= g)
        removed += int(mt(mask) < n or any(not mask[i][j] for i, j in pairs))
        A = array(n, lambda i, j: mask[i][j]*w[i][j]*k[i][j])
        for i, j in pairs:
            assert target[i][j] == zh/z*zeta[i][j]*nu[i][j]
            assert (zeta[i][j] >= 2*g) <= mask[i][j] <= (zeta[i][j] >= g/2)
        M = mt(w, transpose(target))
        cost = sum(mask[i][j]*w[i][j]*nu[i][j] for i, j in pairs)
        assert cost <= 2*M*z/(zh*g)
        assert mt(A, c, transpose(A), c)/z0 <= zh**2*cost**2/z0 <= 4*z*z*M*M/(z0*g*g)
        trials += 1
    assert 0 < removed < trials
    print('ACW two closing lengths and screens, nontrivial screens', trials, removed)


def determinants():
    # Crossing roots with repeated multiplicities. Check the whole product,
    # including cancellation of coefficients beyond its degree.
    tests = crossings = 0
    for n, h, z in product(range(2, 10), [1, 2, 3], [F(1, 2), F(1), F(3, 2), F(2)]):
        roots = [(F(1, 8)*z**(j % 4))**h for j in range(n)]
        crossings += int(z == 1)
        factors = [F(1)]
        for v in roots:
            factors = [x-y*v for x, y in zip(factors+[0], [0]+factors, strict=True)]
        powers = [sum(v**j for v in roots) for j in range(n+4)]
        co = [F(1)]
        for j in range(1, n+4):
            co.append(-sum(powers[a]*co[j-a] for a in range(1, j+1))/j)
            assert co[j] == (factors+[0]*3)[j]
            tests += 1
        for v in set(roots):
            # Lagrange projection after merging collisions.
            for j, w in enumerate(roots):
                val = F(1)
                for other in set(roots)-{v}:
                    val *= (w-other)/(v-other)
                assert val == int(v == roots[j])
    print('ACW power-sum coefficients and fully merged crossings', tests, crossings)


def affine_bounds():
    tests = exact = 0
    # Affine log-roots with tied highest values at x=4. Include roots
    # which fall strictly behind and others which meet later.
    for slopes in combinations(range(-4, 5), 3):
        lines = [(F(m, 3), F(0)) for m in slopes]+[(F(3), F(-1)), (F(-3), F(-4))]
        def value(line, x):
            m, c = line
            return c+m*(x-4)
        def top(x):
            return max(value(line, x) for line in lines)
        for a, y in product([F(1), F(3), F(15, 4), F(31, 8)], [F(9, 2), F(5), F(23)]):
            rho = (y-a)/(4-a)
            slope = 3
            A4, Ay = top(a)+slope*(4-a), top(a)+slope*(y-a)
            for line in lines:
                p, q = value(line, 4), value(line, y)
                assert (p-top(a))/(4-a) <= (q-top(a))/(y-a)
                assert Ay-rho*(A4-p) <= q <= Ay-(A4-p)/rho
                if p == 0:
                    d = F(min(slopes), 3)
                    assert (y-4)*(-top(a)/(4-a)) <= (y-4)*d <= q
                    exact += int(q == (y-4)*d)
                tests += 1
    print('ACW affine upper envelopes, tight left slopes', tests, exact)


def rank(A):
    B = [list(map(F, row)) for row in A]
    row = 0
    for col in range(len(B[0])):
        nz = next((i for i in range(row, len(B)) if B[i][col]), None)
        if nz is None:
            continue
        B[row], B[nz] = B[nz], B[row]
        for i in range(row+1, len(B)):
            ratio = B[i][col]/B[row][col]
            if ratio:
                B[i] = [x-ratio*y for x, y in zip(B[i], B[row], strict=True)]
        row += 1
    return row


def rank_tests():
    rng = Random(2561301)
    count = separated = 0
    for n, trial in product(range(2, 9), range(36)):
        V = [[rng.randint(-5, 5) for _ in range(n)] for _ in range(n)]
        while rank(V) != n:
            V = [[rng.randint(-5, 5) for _ in range(n)] for _ in range(n)]
        U = [row[:n//2] for row in V]
        # Three independent witness menus. A root can have a zero of the
        # visibility coefficient at an isolated point but still be chargeable.
        menus = [rng.sample(range(n), rng.randint(1, n)) for _ in range(3)]
        stacks = []
        for t in [1, 2, 3, 4, 5]:
            stack = [[(t-j)*x for x in V[i]] for j in range(3) for i in menus[j]]
            protected = n-rank(stack)
            if t > 2:
                assert protected == n-len(set().union(*menus))
            stacks.extend(stack)
            count += 1
        assert n-rank(stacks) == n-len(set().union(*menus))
        separated += int(rank(stacks) > max(map(len, menus)))
        assert rank(mul(transpose(stacks), stacks)) == rank(stacks)
        assert rank(U) == n//2
    assert separated > 0
    hits = strict = 0
    for d in product(range(1, 5), repeat=3):
        for k in product(*(range(x+1) for x in d)):
            for j in product(*(range(x//2+1) for x in k)):
                # The second branch attains the leading value on an open interval.
                if j[1]:
                    continue
                sharp = 2*(k[0]//2+k[2]//2)
                assert 2*sum(j) <= sharp <= sum(k) <= sum(d)
                strict += int(sharp < 2*(d[0]//2+d[2]//2))
                hits += 1
    print('ACW stacked ranks, strict stack gains, odd counts, strict gains',
          count, separated, hits, strict)


def branches():
    tests = blocks = 0
    for d, e in product(range(1, 9), repeat=2):
        for k, l in product(range(d+1), range(e+1)):
            tmax = min(k, l)+min(d-k, e-l)
            for t in range(min(d, e)+1):
                compatible = k <= l+d-t and l <= k+e-t
                assert compatible == (t <= tmax)
                if t == d and compatible and l == 0:
                    assert k == 0
                tests += 1
    for d in range(1, 33):
        for k in range(d+1):
            assert (d*d == k*k+(d-k)**2) == (k in (0, d))
            blocks += 1
    print('ACW rank inequalities across branches, full matrix checks', tests, blocks)


def fine_groups():
    pairs = cuts = 0
    for a, b in product(product(range(4), repeat=3), repeat=2):
        n, m = sum(a), sum(b)
        rows = [i for i, x in enumerate(a) for _ in range(x)]
        cols = [i for i, x in enumerate(b) for _ in range(x)]
        dim = sum(i == j for i in rows for j in cols)
        assert dim == sum(x*y for x, y in zip(a, b, strict=True)) <= n*m
        if n*m:
            # Rectangular identity on each allowed block attains the bound.
            A = [[int(c == r and rows[:i].count(r) == cols[:j].count(c))
                  for j, c in enumerate(cols)] for i, r in enumerate(rows)]
            assert rank(A) == sum(map(min, a, b))
            pairs += 1
    for n in range(2, 15):
        for cuts_at in product([False, True], repeat=n-1):
            edges = [0]+[i+1 for i, flag in enumerate(cuts_at) if flag]+[n]
            D = sum((y-x)**2 for x, y in zip(edges, edges[1:]))
            assert (D > (n-1)**2+1) == (len(edges) == 2)
            cuts += 1
    print('ACW fine group rectangular ranks and proper-partition bounds', pairs, cuts)


def leading():
    # Each of two coarse groups contains one reflected pair. The first
    # excitation branch leads on a long interval, so cannot receive such a pair.
    tests = sharp = rows = 0
    for g1, g2 in product(range(1, 4), repeat=2):
        for cap in product(range(6), repeat=3):
            allowed = 2*(cap[1]//2+cap[2]//2)
            feasible = any(a+b <= cap[1]//2 and g1+g2-a-b <= cap[2]//2
                           for a in range(g1+1) for b in range(g2+1))
            assert feasible == (2*(g1+g2) <= allowed)
            sharp += int(feasible and 2*(g1+g2) == allowed)
            tests += 1
    # At a commuting corner, distinct output rows occupy orthogonal
    # subspaces in the source. Here a random invertible row transform is
    # avoided so the orthogonal row supports can also be checked directly.
    rng = Random(256242)
    for d, m in product(range(1, 7), range(1, 7)):
        for _ in range(4):
            support = [rng.randrange(m) for _ in range(d)]
            A = [[[F(rng.randint(1, 5) if support[c] == i else 0)
                   for c in range(d)] for i in range(m)] for j in range(3)]
            for a, b in product(A, repeat=2):
                M = mul(a, transpose(b))
                assert all(M[i][j] == 0 for i, j in product(range(m), repeat=2) if i != j)
            stack = [[x for a in A for x in a[i]] for i in range(m)]
            assert rank(stack) == len(set(support)) <= d
            rows += 1
    print('ACW excited odd budgets, tight cases, orthogonal rows', tests, sharp, rows)


def moments():
    # Only positive separating powers. Inside each pair there is no projection.
    rng = Random(2561602)
    roots = [F(1), F(1, 2), F(1, 2), F(1, 4)]
    distinct = sorted(set(roots))
    powers = {h: array(4, lambda i, j: roots[i]**h if i == j else 0)
              for h in range(1, len(distinct)+1)}
    tests = masks = 0
    for trial in range(6):
        inputs = [array(4, lambda i, j: rng.randint(-6, 6)) for _ in range(2)]
        for V in inputs:
            for row in V:
                if trial % 3 == 1:
                    row[2] = 3*row[1]
                if trial % 3 == 2:
                    row[1] = row[2] = 0
        A1, A2 = (mul(transpose(V), V) for V in inputs)
        A = array(4, lambda i, j: A1[i][j]+A2[i][j])
        words = {h: mul(A, heat) for h, heat in powers.items()}
        M = {gap: mt(*(words[h] for h in gap))
             for p in range(1, 4) for gap in product(powers, repeat=p)}
        for t in distinct:
            P = array(4, lambda i, j: roots[i] == t and i == j)
            # Lagrange polynomial with zero constant term, including t=1.
            coeff = [F(0), 1/t]
            for u in distinct:
                if u != t:
                    coeff = [(a-u*b)/(t-u) for a, b in zip([0]+coeff, coeff+[0], strict=True)]
            assert coeff[0] == 0
            for h in roots:
                assert sum(co*h**i for i, co in enumerate(coeff)) == int(h == t)
            rec = [None]
            for p in range(1, 4):
                value = sum(prod(coeff[j] for j in gap)*v for gap, v in M.items()
                            if len(gap) == p)
                assert value == mt(*([mul(A, P)]*p))
                rec.append(value)
                tests += 1
            direct = rank(mul(P, mul(A, P)))
            assert direct == int(rec[1] > 0)+int(rec[1]**2 > rec[2])
            masks += 1
    print('ACW ordinary mixed moments and recovered ranks', tests, masks)


def multiple_lengths():
    rng = Random(2562001)
    tests = cancelled = 0
    # For H=6, d=2 the first readout L=3.5 does not fit a mirror.
    # Use half-length units so that all powers are exact rationals.
    d, H, L = 4, 12, [7, 8, 9]
    for n in range(3, 9):
        roots = [F(1), F(1, 2), F(1, 2)]+[F(1, 2+i) for i in range(3, n)]
        for k in range(1, n):
            # Last k columns vanish. Do not require symmetry of the insertion.
            V = array(n, lambda i, j: 0 if j >= n-k else rng.randint(-3, 3))
            C = sum(v*v*roots[j]**(H-2*d) for row in V for j, v in enumerate(row))
            means = [sum(V[i][i]*t**(ell-d) for i, t in enumerate(roots)) for ell in L]
            K = array(3, lambda i, j: sum(t**(L[i]+L[j]-H) for t in roots[:n-k]))
            for z in product(range(-2, 3), repeat=3):
                rhs = sum(z[i]*z[j]*K[i][j] for i in range(3) for j in range(3))
                assert rhs == sum(sum(z[i]*t**(L[i]-H//2) for i in range(3))**2
                                  for t in roots[:n-k])
                assert sum(z[i]*means[i] for i in range(3))**2 <= C*rhs
                cancelled += int(sum(z) == 0 and any(z))
                tests += 1
    print('ACW variable closures and leading cancellations', tests, cancelled)


def characters():
    # Exact integer recurrence for sums of periodic rational sequences:
    # order k <= 6, recurrence polynomial a product of cyclotomic factors.
    cycl = {1: [-1, 1], 2: [1, 1], 3: [1, 1, 1],
            4: [1, 0, 1], 6: [1, -1, 1]}
    def val(t, p):
        return {1: [1], 2: [1, -1], 3: [2, -1, -1],
                4: [1, 0, -1, 0], 6: [2, 1, -1, -2, -1, 1]}[p][t % p]
    count = 0
    for n in range(1, 6):
        for periods in combinations(cycl, n):
            poly = [1]
            for p in periods:
                q = [0]*(len(poly)+len(cycl[p])-1)
                for i, j in product(range(len(poly)), range(len(cycl[p]))):
                    q[i+j] += poly[i]*cycl[p][j]
                poly = q
            assert poly[-1] == 1 and sum(map(abs, poly)) <= 2**(len(poly)-1)
            for i in range(-48, 49):
                assert sum(co*sum(p*val(i+j, p) for p in periods)
                           for j, co in enumerate(poly)) == 0
                count += 1
    print('ACW shifted finite recurrences', count)


def gram():
    rng = Random(342356)
    ntest = strict = 0
    for n in range(2, 11):
        for k, rep in product(range(1, n), range(15)):
            root = [rng.randint(1, 17) for _ in range(n)]
            z = sum(t*t for t in root)
            w = F(sum(t*t for t in root[:k]), z)
            M = [array(n, lambda i, j: 0 if min(i, j)<k else rng.randint(-4, 4))
                 for _ in range(3)]
            mu = [sum(t[i][i]*root[i] for i in range(n))/z for t in M]
            g = array(3, lambda a, b: mt(transpose(M[a]), M[b])/z)
            # All principal minors of (1-w) G - mu mu^T.
            T = array(3, lambda a, b: (1-w)*g[a][b]-mu[a]*mu[b])
            for i in range(3):
                assert T[i][i] >= 0
            for i, j in combinations(range(3), 2):
                assert T[i][i]*T[j][j] >= T[i][j]**2
            a, b, c = T[0]
            _, d, e = T[1]
            _, _, f = T[2]
            assert a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b >= 0
            ntest += 1
        # Strict improvement over the one-site success probability.
        for i, j in product(range(1, n+1), repeat=2):
            w = F(1, n)
            p, q = F(i, n), F(j, n)
            x = (1-w)*(p+q)/2
            y = (1-w)*(p*p+q*q)/2
            assert x*x <= (1-w)*y and w <= 1-2*x+y
            assert w <= 1-x*x/y <= 1-x
            strict += int(1-x*x/y < 1-x)
    print('ACW three-test Gram matrices and improved thresholds', ntest, strict)


def cycle():
    ntests = 0
    for r in (F(13, 25), F(11, 20), F(7, 12), F(3, 5)):
        d = r**4
        A = array(6, lambda i, j: d*int((i-j) % 6 in {1, 5})+d/60)
        B = markov(6, d)
        D = array(6, lambda i, j: B[i][j]-A[i][j])
        assert all(min(row)>0 for row in A+D)
        assert rank(D) == 4
        assert mt(A, markov(6, r)) == 2*d*(1-r)+d/10
        if r == F(3, 5):
            assert 2*d*r - mt(A, markov(6, r)) == 3*d/10
        for j in range(1, 25):
            T = markov(6, r**j)
            assert mt(transpose(A), T, A, T) >= 2*d*d*r**(2*j)
            ntests += 1
    for n in range(2, 301):
        assert n*F(1, n) == 1 and n*n*F(1, n) == n
    print('ACW six-cycle reflections, spikes', ntests, n-1)


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']) or not __debug__:
        raise SystemExit('Use python3 -IB check.py [--lean] without -O.')
    screen()
    determinants()
    affine_bounds()
    rank_tests()
    branches()
    fine_groups()
    leading()
    moments()
    multiple_lengths()
    characters()
    gram()
    cycle()
    if '--lean' in sys.argv:
        lean()
    print('ACW256 checks passed')
