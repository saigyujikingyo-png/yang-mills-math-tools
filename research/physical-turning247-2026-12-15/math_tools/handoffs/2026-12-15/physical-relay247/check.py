"""Reproduce finite RLY checks. No sampling from a Wilson ensemble."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Relay247\.(\w+)' depends on axioms: \[([^\]]+)\]",
                         proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Relay247\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 44
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def close(a, b):
    err = np.max(np.abs(a-b))
    assert err < 3e-11, err


def table(keys, factors, rng):
    """Strictly positive binary table. Sum out unread keys before every log."""
    assert len(set(keys)) == len(keys) and set(keys) == set(''.join(factors))
    law = np.ones((2,) * len(keys))
    for f in factors:
        law *= rng.integers(1, 31, size=tuple(2 if k in f else 1 for k in keys))
    law /= law.sum()
    cache = {}

    def lp(s):
        k = frozenset(s)
        assert k <= set(keys)
        if k not in cache:
            cache[k] = np.log(law.sum(axis=tuple(i for i, a in enumerate(keys)
                                                if a not in k), keepdims=True))
        return cache[k]

    def info(s, t, z=''):
        assert len(set(s+t+z)) == len(s+t+z)
        score = lp(s+t+z) + lp(z) - lp(s+z) - lp(t+z)
        close(np.sum(law * np.exp(-score)), 1)
        return score
    return law, info


def apertures():
    """RLY4-5 and RLY7. W is the shared separator, I the other possible cap."""
    rng = np.random.default_rng(247092)
    keys = 'XPABNhWRTJZKIYO'
    factors = ['XPABNhW', 'WRTJZKIY', 'XYO']
    law, info = table(keys, factors, rng)
    t0 = 'PABNKhRTJZ'
    t1 = t0.replace('A', '')
    t2 = t1.replace('T', '')
    for a, x, y, shoulders, rest, opp, before, after in (
        ('A', 'X', 'Y', 'P', 'NW', 'Bh', t0, t1),
        ('T', 'Y', 'X', 'R', 'ZW', 'JK', t1, t2),
    ):
        available = keys if a == 'A' else keys.replace('I', '')
        outer = ''.join(v for v in available if v not in a+x+shoulders+rest+opp)
        d = info(a, opp, x+shoulders+rest)
        full = info(a, rest+opp+outer, x+shoulders)
        close(info(a, outer, x+shoulders+rest+opp), 0)
        close(full, d+info(a, rest, x+shoulders))
        read = after.replace(shoulders, '')
        unused = ''.join(v for v in available if v not in a+x+y+after)
        lower = info(a, y, x+after)
        close(full, info(a, read, x+shoulders)+lower+info(a, unused, x+y+after))
        close(info(x, y, before)-info(x, y, after), lower-info(a, y, after))
    for cap in ['K', 'I']:
        close(info('T', 'J'+cap, 'YRWZ'), info('T', 'J', 'YRWZ')
              + info('T', cap, 'YRWZJ'))
    count = law.size
    # Move the wall(s). The remaining row variables are M and G.
    for right in ['', 'RY']:
        keys = 'XPUWMG'+right
        law, info = table(keys, ['UMGW', 'XPUW'+right], rng)
        close(info('XP'+right, 'MG', 'UW'), 0)
        close(info('XPU', right+'W', 'MG')-info('U', 'W', 'MG'),
              info('XPU', right+'W')-info('U', 'W')
              -info('XP', 'MG', 'U')-info(right, 'MG', 'W'))
        count += law.size
    print('RLY4-7 DLR table atoms', count)


def tip_scores():
    """RLY10,12,14,15. Gabc is the top row. Mr is the bottom row."""
    rng = np.random.default_rng(247109)
    count = 0
    for _ in range(16):
        law, I = table('UWGabcMr', ['UWGabcMr', 'MaU', 'rGbW'], rng)
        m, g = 'Mr', 'Gabc'
        omega = I('U', 'W', g+m)
        psi = I(g, m, 'UW')
        theta = I('U'+g, 'W'+m)
        close(theta, omega+I(g, m)+I('U', m, g)+I(g, 'W', m))
        close(theta, psi+I('U', 'W')+I('U', m, 'W')+I(g, 'W', 'U'))
        for u, w, x, y, tips in [('U', 'W', m, g, 'abc'), ('W', 'U', g, m, 'r')]:
            xi = I(x, u, w+y)
            close(omega-I(u, w, y), xi-I(x, u, y))
            close(I(x, u+y, w), xi+I(x, y, w))
            close(psi-I(x, y, w), xi-I(x, u, w))
            rest = ''.join(k for k in y if k not in tips)
            extra = 0
            for tip in tips:
                cut = y.replace(tip, '')
                r = I(x, tip, u+w+cut)
                close(xi, I(x, u, w+cut)+r-I(x, tip, w+cut))
                extra += r

            def dual(parts):
                z = u+w+rest
                total = 0
                for j, arm in enumerate(parts[:-1]):
                    total += I(arm, ''.join(parts[j+1:]), z)
                    z += arm
                return total
            close(dual(list(tips)+[x]), dual(list(tips))+extra)
        count += law.size
    print('RLY10,12,14-16 score atoms', count)


def occupancy():
    count = 0
    for n in range(25):
        for den in range(1, 25):
            for num in range(den+1):
                assert (n+1)*num*(den-num)**n <= den**(n+1)
                count += 1
    print('RLY20 occupancy integer cases', count)


def trace_tests():
    """RLY19,21-23. Every entry is a Fraction, including the bridge laws."""
    K = F(1, 10)*np.array([[6, 1, 2, 1], [1, 6, 1, 2],
                           [2, 1, 6, 1], [1, 2, 1, 6]], dtype=object)
    assert all(sum(row) == 1 for row in K) and np.array_equal(K, K.T)
    assert min(K[i, i] for i in range(4)) > F(1, 2)  # strict diagonal dominance
    eye = np.eye(4, dtype=object)
    shift = eye[[3, 0, 1, 2]]
    flip = eye[[1, 0, 3, 2]]
    mark = np.array([[1, 1, 0, 0], [0, 1, 1, 1], [1, 0, 1, 0], [0, 0, 0, 1]],
                    dtype=object)
    marks = [np.ones((4, 4), dtype=object), mark, (mark+flip@mark@flip)/F(2)]
    power = lambda n: np.linalg.matrix_power(K, n)
    rng = np.random.default_rng(247213)
    fixed, pairs, traces = 0, 0, 0
    for d, a, b in product([1, 3], [1, 2], [1, 3, 5]):
        V = power(d)*rng.integers(0, 8, size=(4, 4)).astype(object)/F(7)
        L = 2*(d+a+b)
        full = power(d+a+b)
        Z = np.trace(power(L))
        B = power(b)@V@power(a)
        f, prob = B/full, full*full/Z
        assert np.sum(prob) == 1 and f.min() >= 0 and f.max() <= 1
        for R in [shift, flip]:
            assert np.array_equal(R@K@R.T, K)
            fr = R@f@R.T
            mat = R@V.T@R.T
            joint = np.trace(V@power(2*a)@mat@power(2*b))/Z
            assert joint == np.sum(prob*f*fr)
            for h in marks:
                q, p = np.sum(prob*f*h), np.sum(prob*h)
                hit = np.sum(prob*h*f*fr)
                defect = np.sum(prob*h*(f-fr)**2)/2
                correction = np.sum(prob*abs(h-R.T@h@R))/2
                assert q*q <= p*(hit+defect+correction)
                pairs += 1
            if R is flip:
                plus, minus = (eye+R)/F(2), (eye-R)/F(2)
                odd = np.sum(prob*(f-fr)**2)/2
                sq = lambda X: np.sum(X*X)
                assert odd == sq(B-R@B@R)/(2*Z)
                assert odd == 2*(sq(plus@B@minus)+sq(minus@B@plus))/Z
                assert odd <= sum(np.trace((eye-R)@power(2*x)) for x in (a, b))/Z
                traces += 1
            for t, cap, delta in product([1, 4], [F(1, 2), F(1), F(3)],
                                         [F(1, 3), F(4, 5), F(3, 2)]):
                back = power(t)
                A = np.sum(power(d)*np.maximum(4*back.T-cap, F(0)))/4
                T = d+t
                short = np.trace(V@back)
                assert short/np.trace(power(T)) <= 1
                z = np.sum(V)/4
                low = sum(F(int(np.sum(4*power(2*x) < delta)), 16) for x in (a, b))
                assert z*z <= low + Z*joint/delta**2
                assert max(short-A, 0)**2 <= cap**2*(low+Z*joint/delta**2)
                fixed += 1
    print('RLY19 fixed, RLY21 marked and RLY23 odd trace cases', fixed, pairs, traces)


def quaternion_faces():
    """Real Wilson weight on Q8 inside SU(2) at beta=log(2), scaled by four.
    Integer calculations, including averaging all crossing links up to 1/64.
    Q8 is closed, so these checks include the noncommuting products.
    """
    q = range(8)
    def multiply(x, y):
        a, b = x % 4, y % 4
        minus = (x // 4) ^ (y // 4)
        if a == 0 or b == 0:
            return 4*minus+a+b
        if a == b:
            return 4*(minus ^ 1)
        if (a, b) not in ((1, 2), (2, 3), (3, 1)):
            minus ^= 1
        return 4*minus+6-a-b

    mul = [[multiply(i, j) for j in q] for i in q]
    inv = [i if i % 4 == 0 else i ^ 4 for i in q]
    assert mul[1][2] != mul[2][1]
    for x, y, z in product(q, repeat=3):
        assert mul[x][inv[x]] == 0 and mul[inv[x]][x] == 0
        assert mul[mul[x][y]][z] == mul[x][mul[y][z]]
    w = [4, 2, 2, 2, 1, 2, 2, 2]
    C = np.array([[w[mul[i][inv[j]]] for j in q] for i in q], dtype=np.int64)
    eye = np.eye(8, dtype=np.int64)
    flip = eye[[i ^ 4 for i in q]]
    assert np.array_equal(2*C, 4*np.ones_like(C)+2*eye+(eye-flip).T@(eye-flip))
    comparisons = 0
    for a, b, c, d in product(q, repeat=4):
        face = w[mul[mul[mul[a][b]][inv[c]]][inv[d]]]
        assert face == C[mul[a][b], mul[d][c]]
        assert face == C[mul[b][inv[c]], mul[inv[a]][d]]
        comparisons += 2
    # Gauge projection on the terminal wall with two periodic tangent links.
    P = np.zeros((64, 64), dtype=np.int64)
    state = list(product(q, repeat=2))
    for j, (u, v) in enumerate(state):
        for x, y in state:
            p, r = mul[mul[x][u]][inv[y]], mul[mul[y][v]][inv[x]]
            P[8*p+r, j] += 1
    kernel = np.kron(C, C)
    assert np.array_equal(P.T, P) and np.array_equal(P@P, 64*P)
    assert np.array_equal(P@kernel, kernel@P)
    # Direct integration in both cyclic orientations before any gauge change.
    T = kernel@P
    for i, (a, b) in enumerate(state):
        for j, (u, v) in enumerate(state):
            raw1 = 0
            raw2 = 0
            for x, y in state:
                raw1 += (w[mul[mul[mul[x][u]][inv[y]]][inv[a]]]
                         * w[mul[mul[mul[y][v]][inv[x]]][inv[b]]])
                raw2 += (w[mul[mul[mul[a][y]][inv[u]]][inv[x]]]
                         * w[mul[mul[mul[b][x]][inv[v]]][inv[y]]])
            assert T[i, j] == raw1 == raw2
    print('Q8 Wilson diagonal and full two-link transfer comparisons', comparisons, 2*T.size)


def cyclic_faces():
    """A real homogeneous two-axis plaquette table, section 5.3."""
    k = 2
    eps = F(1, k**4)
    w = lambda g: eps+3*(1-eps)*(g % 3 == 0)
    # Face orientation h[x,t] + v[x+1,t] - h[x,t+1] - v[x,t].
    for orient in (1, -1):
        for a, b, c, d in product(range(3), repeat=4):
            gram = eps+3*(1-eps)*((a+b-c-d) % 3 == 0)
            assert w(orient*(a+b-c-d)) == gram
    count = 0
    for m in (2, 3):
        vals = list(product(range(3), repeat=m))
        for direction in (1, -1):
            for v, u in product(vals, repeat=2):
                # Sum each crossing edge against probability Haar.
                actual = sum(math.prod(w(direction*(z[j]+u[j]-z[(j+1) % m]-v[j]))
                                       for j in range(m)) for z in vals)/3**m
                assert actual == 1+(1-eps)**m*(3*((sum(u)-sum(v)) % 3 == 0)-1)
                count += 1
    torus = 0
    joint = np.zeros((3, 3), dtype=object)
    for word in product(range(3), repeat=8):
        def index(x, t):
            return (x % 2)*2+(t % 2)

        h, v = word[:4], word[4:]
        mass = math.prod(w(h[index(x, t)]+v[index(x+1, t)]
                           -h[index(x, t+1)]-v[index(x, t)])
                         for x, t in product(range(2), repeat=2))/3**8
        torus += mass
        joint[sum(v[:2]) % 3, sum(v[2:]) % 3] += mass
    assert torus == 1+2*(1-eps)**4
    for i, j in product(range(3), repeat=2):
        assert joint[i, j] == (1+(1-eps)**2*(3*(i == j)-1))**2/9
    # k-by-2k torus, the two gaps each have k steps.
    prev = 1.
    for k in (2, 4, 8, 16, 32, 64, 128, 256):
        t = math.exp(k*k*math.log1p(-k**-4))
        same = (1+2*t)**2/(9*(1+2*t*t))
        fold = (1-t)**2/(9*(1+2*t*t))
        assert abs(same+2*fold-1/3) < 1e-14
        assert 0 < fold < prev
        prev = fold
    print('Z3 actual transfer entries and full torus atoms', count, 3**8)
    print(f'Z3 k={k} forward {same:.12g} folded {fold:.12g}')

def normalize(r):
    return [x/sum(r) for x in map(F, r)]


def one_arm():
    """RLY25-31. Nonuniform conditionals, marks and thinning. Exact fractions."""
    rows = 0
    checks = 0
    threshold_checks = 0
    expansions = 0
    cell_tests = 0
    classifiers = 0
    for c in (1, 2):
        yl = range(3)
        atoms = list(product(range(3), range(2)))
        prob = dict(zip(atoms, normalize([c, 1, 2, 3, 2, 4-c])))
        pm = {m: sum(p for z, p in prob.items() if z[0] == m) for m in range(3)}
        cond = {m: {z: p/pm[m] for z, p in prob.items() if z[0] == m}
                for m in pm}
        raw = {z: normalize([1+c*(4+(k == 1))*(j == (m+2*k) % 3)
                             + (j == 0) for j in yl])
               for z in atoms for m, k in [z]}
        mu = [sum(prob[z]*raw[z][y] for z in atoms) for y in yl]
        f = {z: [raw[z][y]/mu[y] for y in yl] for z in atoms}
        g = {z: [f[z][y]*(1-F(1, 9)*(y == z[1])) for y in yl] for z in atoms}

        def phi(z, y, t):
            return int(y != z[0])*int(t == z[1])

        def G(dist, vals, mark=False):
            return {(y, t): sum(p*vals[z][y]*vals[z][t]*(phi(z, y, t) if mark else 1)
                                for z, p in dist.items())
                    for y, t in product(yl, repeat=2)}

        def moment(func):
            return sum(mu[y]*mu[t]*func((y, t)) for y, t in product(yl, repeat=2))

        def overlap(P, Q):
            return sum(p*q*sum(mu[y]*g[z][y]*g[t][y] for y in yl)**2
                       for z, p in P.items() for t, q in Q.items())

        a = {m: G(cond[m], f) for m in pm}
        h = {m: G(cond[m], f, True) for m in pm}
        b = G(prob, f)
        A = {m: G(cond[m], g) for m in pm}
        B = G(prob, g)
        alpha = {z: sum(mu[y]*g[z][y] for y in yl) for z in atoms}
        loss = sum(p*(1-alpha[z]**2) for z, p in prob.items())
        assert loss == 1-moment(B.get)
        for ij in b:
            assert b[ij] == sum(pm[m]*a[m][ij] for m in pm)
            assert B[ij] == sum(pm[m]*A[m][ij] for m in pm)
            assert b[ij] > 0
        delta = {}
        for m in pm:
            assert moment(a[m].get) == 1
            delta[m] = moment(lambda i: (A[m][i]-B[i])**2)
            assert delta[m] == (overlap(cond[m], cond[m])
                                -2*overlap(cond[m], prob)+overlap(prob, prob))
            # Test Gram positivity with all small integral vectors on the arm.
            for x in product(range(-2, 3), repeat=len(yl)):
                lhs = moment(lambda i: x[i[0]]*x[i[1]]*A[m][i])
                rhs = sum(p*sum(mu[y]*x[y]*g[z][y] for y in yl)**2
                          for z, p in cond[m].items())
                assert lhs == rhs and lhs >= 0
                checks += 1
            rows += len(b)
        avg = sum(pm[m]*delta[m] for m in pm)
        assert avg == sum(pm[m]*overlap(cond[m], cond[m])
                          for m in pm)-overlap(prob, prob)
        compare = [(m, i, pm[m]*mu[i[0]]*mu[i[1]]) for m in pm for i in b]
        for mark in (a, h):
            for threshold, floor, K in product([F(11, 10), F(3, 2), F(2), F(4)],
                                                [F(1, 4), F(1, 2), F(3, 4)],
                                                list(delta.values())+[None]):
                hi = sum(p*mark[m][i] for m, i, p in compare
                         if a[m][i] > threshold*b[i])
                bad = 0 if K is None else sum(p*mark[m][i] for m, i, p in compare
                                              if delta[m] > K)
                err = max(F(0), hi-bad-loss-floor-1/threshold)
                assert err**2 <= (avg if K is None else K)/(floor*threshold)
                threshold_checks += 1

        # RLY39-41. Rebuild cells from one arm and a finite rectangular mark.
        def cell(mu_z, ix, iy, marked=False):
            total = 0
            for z, p0 in mu_z.items():
                left = sum(raw[z][y] for y in ix if not marked or y != z[0])
                right = sum(raw[z][t] for t in iy if not marked or t == z[1])
                total += p0*left*right
            return total

        parts = [[(0, 1, 2)], [(0, 2), (1,)], [(0,), (1,), (2,)]]
        for use_mark in (False, True):
            H = h if use_mark else a
            for s in (F(1, 3), F(1), F(3, 2), F(3), F(10)):
                true = sum(w*max(0, H[m][i]-s*b[i]) for m, i, w in compare)
                last = 0
                for intervals in parts:
                    cut = 0
                    for m, ix, iy in product(pm, intervals, intervals):
                        q = pm[m]*cell(prob, ix, iy)
                        value = pm[m]*cell(cond[m], ix, iy, use_mark)
                        assert value == sum(w*H[mm][i] for mm, i, w in compare
                                            if m == mm and i[0] in ix and i[1] in iy)
                        assert q == sum(w*b[i] for mm, i, w in compare
                                        if m == mm and i[0] in ix and i[1] in iy)
                        cut += max(value-s*q, 0)
                        cell_tests += 1
                    assert last <= cut <= true
                    last = cut
                assert last == true
                for t in (F(11, 10), F(2), F(5)):
                    lower = sum(w*H[m][i] for m, i, w in compare if a[m][i] > s*t*b[i])
                    upper = sum(w*H[m][i] for m, i, w in compare if a[m][i] > s*b[i])
                    assert lower-1/t <= true <= upper
            for size in (F(1, 10), F(1, 3), F(1, 2), F(9, 10)):
                # Optimal randomized test by likelihood ratio against Q.
                remain, best = size, 0
                for m, i, w in sorted(compare, key=lambda row:
                                      H[row[0]][row[1]]/b[row[1]], reverse=True):
                    mass = min(remain, w*b[i])
                    best += mass*H[m][i]/b[i]
                    remain -= mass
                assert remain == 0
                lower = sum(w*H[m][i] for m, i, w in compare if size*a[m][i] > b[i])
                for t in (F(11, 10), F(3, 2), F(2), F(4)):
                    upper = sum(w*H[m][i] for m, i, w in compare if a[m][i] > t*b[i])
                    assert lower <= best <= upper+t*size
                    classifiers += 1

        # Every term with p+q<=3 is reconstructed from one-arm data.
        # For h, the distinguished z0 has separate upper and lower multipliers.
        def single_moment(m, p, q, with_mark):
            result = 0
            for zs in product(*([cond[m]]*p+[prob]*q)):
                mass = (math.prod(cond[m][z] for z in zs[:p])
                        * math.prod(prob[z] for z in zs[p:]))
                row = [mu[y]*math.prod(f[z][y] for z in zs) for y in yl]
                if with_mark:
                    result += mass*sum(
                        p0*sum(row[y]*f[z][y] for y in yl if y != z[0])
                        *sum(row[t]*f[z][t] for t in yl if t == z[1])
                        for z, p0 in cond[m].items())
                else:
                    result += mass*sum(row)**2
            return result

        for marked in (False, True):
            H = h if marked else a
            cache = {}
            for p in range(1, 4):
                for q in range(4-p):
                    cache[p, q] = 0
                    for m in pm:
                        value = single_moment(m, p+(not marked), q, marked)
                        direct = moment(lambda i: H[m][i]*a[m][i]**p*b[i]**q)
                        assert value == direct
                        cache[p, q] += pm[m]*value
                        expansions += 1
            for s in (F(1, 2), F(1), F(9), F(100)):
                denom = [a[m][i]+s*b[i] for m in pm for i in b]
                D, lo = max(denom), min(denom)
                exact = sum(w*H[m][i]*a[m][i]/(a[m][i]+s*b[i]) for m, i, w in compare)
                for t in [F(11, 10), F(3, 2), F(2), F(4)]:
                    hi = sum(p*H[m][i] for m, i, p in compare if a[m][i] > t*b[i])
                    assert hi/(1+s/t) <= exact <= hi+t/s
                partial = 0
                for n in range(3):
                    old = partial
                    partial += sum(F((-1)**k*math.comb(n, k)*math.comb(k, q))
                                   *s**q/D**(k+1)*cache[1+k-q, q]
                                   for k in range(n+1) for q in range(k+1))
                    assert old <= partial <= exact
                    assert exact-partial <= (1-lo/D)**(n+1)
                    expansions += 1
    print('RLY25-31 atoms, Gram vectors, bounds, moments/truncations',
          rows, checks, threshold_checks, expansions)
    print('RLY39-41 cells and classifiers', cell_tests, classifiers)


def toys():
    count = 0
    for n in [2, 3, 5, 7, 11, 13]:
        e, r = F(1, n), 2*n+1
        # Common copy with independent noise, relative to uniform.
        raw = [[n*(1-e)*(x == y)+e for y in range(n)] for x in range(n)]
        overlap = sum((sum(a*b for a, b in zip(x, y))/n)**2
                      for x in raw for y in raw)/(n*n)
        assert overlap == 1+(n-1)*(1-e)**4
        # After sorting by distinct reported bits, second value minus first.
        # Sum the two noise choices from the original conditional table.
        noise = [(1-e)*(i == 0)+e/r for i in range(r)]
        diffs = [sum(noise[i]*noise[(i+j) % r] for i in range(r)) for j in range(r)]
        assert sum(diffs) == 1
        choices = list(range(1, 2*n, 2))
        base = [sum(diffs[(j-m) % r] for m in choices)/n for j in range(r)]
        for m in choices:
            for bit in [0, 1]:
                for t in range(r):
                    assert sum(noise[(t-k-bit*m) % r] for k in range(r))/r == F(1, r)
            assert diffs[0]/base[m] >= n*(1-e)**2
            assert diffs[0]/2 >= (1-e)**2/2
            count += 1
    print('Section 6.3 shared and hidden signal sizes / labels', 6, count)


def folded_pairs():
    """RLY33-37. Products under all involutions on up to four labels."""
    count = 0
    for n in range(1, 5):
        for sigma in product(range(n), repeat=n):
            if any(sigma[sigma[i]] != i for i in range(n)):
                continue
            for z in product(range(7), repeat=n):
                flip = [z[sigma[i]] for i in range(n)]
                joint = [min(x, y) for x, y in zip(z, flip)]
                products = sum(x*y for x, y in zip(z, flip))
                assert sum(joint)**2 <= n*products
                assert (2*sum(joint))**2 <= 4*n*products
                assert 2*(sum(x*x for x in z)-products) == sum(
                    (x-y)**2 for x, y in zip(z, flip))
                if products == 0:
                    # A horizontal pair can use at most one of its two positions.
                    # Nonfixed reflection pairs can carry only one time direction.
                    moved = sum(i != sigma[i] for i in range(n))
                    assert not any(z[i] for i in range(n) if sigma[i] == i)
                    assert 2*sum(z) <= 6*moved
                    if max(z) <= 3:
                        assert 4*sum(z) <= 6*moved
                count += 1
    print('RLY33-37 involutions and label masses', count)


def mirror_likelihood():
    """RLY38. Recompute original likelihoods for n=2,3 from the one-arm table.
    For fixed labels i,j, u,v are the two reported walls. Both condition the score.
    """
    count, comparisons = 0, 0
    for n in (2, 3):
        e = F(1, n*n)
        eta = 1-(1-e)**2
        letters = range(n)
        edges = [(i, j) for i in letters for j in letters if i < j]
        weight = lambda obs, true: (1-e)*(obs == true)+e/n
        law = {}
        for a in letters:
            for word in product(letters, repeat=len(edges)):
                K = dict(zip(edges, word))
                records = []
                for i in letters:
                    outgoing = [K[i, j] for j in letters if j > i]
                    incoming = [(a+K[j, i]) % n for j in letters if j < i]
                    for obs in product(letters, repeat=n-1):
                        val = (i, obs[:len(outgoing)], obs[len(outgoing):])
                        p = math.prod(weight(x, y) for x, y in zip(obs, outgoing+incoming))/n
                        records.append((val, p))
                assert sum(w for _, w in records) == 1
                for (r, p), (s, q) in product(records, repeat=2):
                    key = a, r, s
                    law[key] = law.get(key, 0)+p*q/n**(1+len(edges))
        assert sum(law.values()) == 1
        # B is independent. Sum out the unused cap before forming each score.
        joint, marginal, base, total = {}, {}, {}, {}
        for (a, r, s), p in law.items():
            f = r[:2], s[:2]
            for dic, key in [(joint, (a, f, r[2])), (marginal, (f, r[2])),
                             (base, (a, f)), (total, f)]:
                dic[key] = dic.get(key, 0)+p

        def ratio(a, r, s):
            f = r[:2], s[:2]
            return joint[a, f, r[2]]*total[f]/(marginal[f, r[2]]*base[a, f])

        low, both = 0, 0
        for (a, r, s), p in law.items():
            assert p == law[a, s, r] and p > 0
            for first, second in ((r, s), (s, r)):
                i, j = first[0], second[0]
                expected = 1
                if j < i:
                    delta = (first[2][j]-second[1][i-j-1]) % n
                    expected = n*(1-eta)*(delta == a)+eta
                assert ratio(a, first, second) == expected
                comparisons += 1
            low += p*(ratio(a, r, s) <= 1)
            both += p*(ratio(a, r, s) <= 1 and ratio(a, s, r) <= 1)
            count += 1
        assert both == F(1, n)+F(n-1, n)**2*eta
        assert 2*low == 1+both
    for n in (4, 16, 64, 256, 1024):
        e = F(1, n*n)
        both = F(1, n)+F(n-1, n)**2*(1-(1-e)**2)
        low = (1+both)/2
        assert both < low**2
    print('RLY38 original atoms and exact likelihood comparisons', count, comparisons)
    print(f'RLY38 n={n} single {float(low):.10g} joint {float(both):.10g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run without -O')
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    apertures()
    tip_scores()
    occupancy()
    trace_tests()
    quaternion_faces()
    cyclic_faces()
    one_arm()
    toys()
    folded_pairs()
    mirror_likelihood()
    if '--lean' in sys.argv:
        lean()
    print('All requested checks passed.')
