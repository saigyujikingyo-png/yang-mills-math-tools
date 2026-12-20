"""ESL 的只读复算。有限条件律用有理数，高斯格作用另由面边关联矩阵组装。"""
import argparse
from fractions import Fraction as F
from collections import defaultdict
from itertools import product, permutations

import math
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
BITS = (0, 1)


def manuscript():
    src = (HERE / 'README.md').read_text()
    labels = re.findall(r'\\tag\{ESL([0-9]+)\}', src)
    assert labels == [str(i) for i in range(1, 97)], labels
    refs = re.findall(r'\]\(([^()]+)\)', src)
    for ref in refs:
        assert ref.startswith(('../', './')) and (HERE / ref).is_file(), ref
    assert src.count(r'\[') == src.count(r'\]') >= len(labels)
    assert src.count(r'\(') == src.count(r'\)')
    assert all(ord(c) >= 32 or c == '\n' for c in src)
    assert src.count(r'\begin{split}') == src.count(r'\end{split}')
    assert len(re.findall(r'^#print axioms ', (HERE / 'Audit.lean').read_text(), re.M)) == 113
    assert '113 条定理' in src
    print('ESL', len(labels), 'equations,', len(refs), 'local references')


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert any('mathlib' in p.parts for p in libs), 'Read-only Mathlib cache needed'
    target = HERE / 'Audit.lean'
    src = target.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) == 113
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    result = subprocess.run(['elan', 'run', release, 'lean', '-j1',
                             '-DwarningAsError=true', str(target)],
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    output = re.findall(r"'Slices199\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    output += [(name, '') for name in re.findall(
        r"'Slices199\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in output) == sorted(names)
    for name, deps in output:
        assert not deps or set(deps.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean', len(names), release, 'warnings fatal, single thread, standard axioms only')


def prob(v):
    total = sum(v)
    assert total > 0
    return tuple(F(u, total) for u in v)


def close(a, b, eps=3e-10):
    np.testing.assert_allclose(a, b, atol=eps, rtol=eps)


def swapped():
    """同一条件底上只抽两对，逐原子查任意耦合和互换。"""
    checks = 0
    for size in (2, 3, 4, 5):
        states = range(size)
        for order in permutations(states):
            for offset in range(-2, 3):
                w = prob([1 + (3*j+offset)**2 for j in states])
                bad = tuple(i < order[i]+offset for i in states)
                q = sum(w[i]*bad[i] for i in states)
                h = F(0)
                for i, j in product(states, repeat=2):
                    x, y = i < order[j]+offset, j < order[i]+offset
                    assert bad[i]*bad[j] <= x+y
                    h += w[i]*w[j]*x
                assert q*q <= 2*h
                checks += 1
    # 共同稀事件，若把相关性当成独立会丢一个平方根。
    for k in (4, 13, 37):
        e = F(1, k)
        true = [(e, 1, 2), (1-e, 3, 0)]
        joint = sum(p for p, x, y in true if x < y)
        independent = sum(p*q for p, x, _ in true for q, _, y in true if x < y)
        assert joint == e and independent == e*e
    print('threshold swap', checks, 'weighted couplings, rare-event square root')


def frame_pair():
    """上下两侧公开不同顶边。真条件密度的两个核和行列相消。"""
    roots = tuple(product(range(3), BITS, BITS))
    n = 0
    for upper, lower in product(range(3), BITS):
        def v(g, z, top, ori):
            return F((g+ori+1)*(2+top+z)+(6+ori)*(g == (z+top) % 3), 3+ori)

        def raw(g, a, b, i):
            outside = 1+(1+i+lower)*(1+a+2*b)+(upper+2*i)*(a == b)
            return (2+g)*v(g, a, upper, 1)*v(g, b, lower, 2)*outside

        weights = {r: sum(raw(*r, i) for i in BITS) for r in roots}
        mu, xi = defaultdict(F), defaultdict(F)
        for (g, a, b), w in weights.items():
            mu[g] += w
            xi[a, b] += w
        z = sum(weights.values())

        def T(g, a, b):
            return weights[g, a, b]*z/(mu[g]*xi[a, b])

        for a, b in product(BITS, repeat=2):
            assert sum(mu[g]/z*T(g, a, b) for g in range(3)) == 1
            for i in BITS:
                for g in range(3):
                    assert raw(g, a, b, i)/sum(raw(k, a, b, i) for k in range(3)) == \
                        weights[g, a, b]/xi[a, b]
        for (g, a, b), (h, c, d) in product(roots, repeat=2):
            r = T(g, a, b)*T(h, c, d)/(T(h, a, b)*T(g, c, d))
            for l, u, top, ori in ((a, c, upper, 1), (b, d, lower, 2)):
                r *= v(h, l, top, ori)*v(g, u, top, ori)/(v(g, l, top, ori)*v(h, u, top, ori))
            assert r == 1
            n += 1
    print('two open halves', n, 'exact posterior pairs, both orientations')


def reflection():
    """真实目标边缘与比较边缘分别归一。撤销 PSD 时同时低事件可消失。"""
    total = 0
    for q in (2, 3, 4):
        A = np.array([[1 + (x*y+2*k+y) % 7 for y in range(q)]
                      for x in range(q+1) for k in (1, 2)], dtype=float)
        J = A.T @ A
        V = 1 + np.arange(1, 4)[:, None]**(1 + np.arange(q)[None, :])
        W = V/np.sqrt(np.diag(V @ J @ V.T))[:, None]
        joint = W[:, :, None]*J*W[:, None, :]
        close(joint.sum((1, 2)), 1.)
        for nu in (np.array([.2, .7, .1]), np.array([.6, .1, .3])):
            b = nu @ W
            assert b @ J @ b <= 1+1e-12
            close(nu @ (W/b), 1.)
            close(np.sum((b/W)*joint.sum(2), axis=1), W @ J @ b)
            for g in range(3):
                for mask in product(BITS, repeat=q):
                    u = np.array(mask)
                    p = joint[g]
                    assert (u @ p.sum(1))**2 <= u @ p @ u + 1e-12
                    total += 1
    p = np.array([[0, .5], [.5, 0.]])
    assert np.linalg.det(p) < 0 and p[0, 0] < p[0].sum()**2
    print('reflection', total, 'Gram inequalities, indefinite exchangeable counterexample')


def bridge():
    """给端点的真桥及其任意目标底。再查四结点真 Markov 链。"""
    G, X, Y, Z = map(range, [3, 4, 3, 2])
    l = {g: 1+g for g in G}
    P = {(g, x): F(1+(2*g+1)*(x+1)+(x == g), 2+x) for g, x in product(G, X)}
    M = {(x, y): F(1+(3*y+x*x)%7, 1+y) for x, y in product(X, Y)}
    Q = {(y, z): F((2+y*z)**2 + (z == y), 3) for y, z in product(Y, Z)}
    V = {(g, z): sum(P[g, x]*M[x, y]*Q[y, z] for x, y in product(X, Y))
         for g, z in product(G, Z)}
    N, nu, m = (2, 4, 7), prob([3, 2, 5]), prob([1, 3, 9, 2])
    B = {x: sum(P[g, x]*nu[g]/N[g] for g in G) for x in X}
    C = {y: sum(B[x]*M[x, y] for x in X) for y in Y}
    b = {z: sum(C[y]*Q[y, z] for y in Y) for z in Z}
    for z in Z:
        assert b[z] == sum(nu[g]*V[g, z]/N[g] for g in G)
        mean = F(0)
        for g in G:
            val = F(0)
            for x, y in product(X, Y):
                cond = P[g, x]*M[x, y]*Q[y, z]/V[g, z]
                T = V[g, z]/(N[g]*b[z])
                Tm = B[x]*M[x, y]/(m[x]*C[y])
                val += cond*T/Tm
            assert val == sum(P[g, x]*m[x]/(N[g]*B[x]) for x in X)
            mean += nu[g]*val
        assert mean == 1
    path = {r: l[r[0]]*P[r[:2]]*M[r[1:3]]*Q[r[2:]] for r in product(G, X, Y, Z)}
    mass = sum(path.values())
    joint = {r: w/mass for r, w in path.items()}
    marg = {}
    for mask in product(BITS, repeat=4):
        result = defaultdict(F)
        for r, w in joint.items():
            result[tuple(x for x, b0 in zip(r, mask) if b0)] += w
        marg[mask] = result

    def p(r, indices):
        mask = tuple(int(j in indices) for j in range(4))
        return marg[mask][tuple(x for j, x in enumerate(r) if j in indices)]

    def im(r, a, b0, z=()):
        return p(r, (a, b0)+z)*p(r, z)/(p(r, (a,)+z)*p(r, (b0,)+z))

    inner = {x: sum(l[g]*P[g, x] for g in G) for x in X}
    outer = {y: sum(inner[x]*M[x, y] for x in X) for y in Y}
    for r in joint:
        _, x, y, _ = r
        assert im(r, 1, 2)/im(r, 0, 3) == im(r, 1, 2, (3,))*im(r, 1, 3, (0,))
        assert im(r, 1, 2) == inner[x]*M[x, y]/(p(r, (1,))*outer[y])
    for y in Y:
        assert sum(p((0, x, y, 0), (1,))*im((0, x, y, 0), 1, 2) for x in X) == 1
    print('inner bridge', len(joint), 'exact Markov states, arbitrary PA19 base')


def strip_rank():
    """四条取非相同的正矩阵，左条按转置。分子只用低秩下包络。"""
    M, A = [], []
    for k in range(4):
        rows = [[F((2+x+y+k*x*y)**2+(x == y), 3+x+k) for y in range(3)] for x in range(3)]
        if k < 2:
            rows = list(map(list, zip(*rows)))
        h = rows[(1+k) % 3]
        left = [min(row[y]/h[y] for y in range(3)) for row in rows]
        approx = [[a*b for b in h] for a in left]
        for x, y in product(range(3), repeat=2):
            assert approx[x][y] <= rows[x][y]
            assert rows[x][y]/approx[x][y] == max(
                rows[x][y]*h[v]/(h[y]*rows[x][v]) for v in range(3))
        M.append(rows)
        A.append(approx)
    states = list(product(range(3), repeat=4))
    mu = prob([1+sum(x)**2 for x in states])
    base = [F(3+4*x[0]+sum(x), 7+2*x[1]*x[3]) for x in states]
    scaled = []
    for y in states:
        col = [math.prod(M[k][x[k]][y[k]] for k in range(4)) for x in states]
        approx = [math.prod(A[k][x[k]][y[k]] for k in range(4)) for x in states]
        norm = sum(w*b for w, b in zip(col, base))
        true = [w*b/(norm*p) for w, b, p in zip(col, base, mu)]
        val = [w*b/(norm*p) for w, b, p in zip(approx, base, mu)]
        assert all(x <= y for x, y in zip(val, true))
        assert sum(p*t for p, t in zip(mu, true)) == 1
        assert sum(p*t for p, t in zip(mu, val)) <= 1
        scaled.append(val)
    assert all(col[i]*scaled[0][0] == col[0]*scaled[0][i]
               for col in scaled for i in range(len(col)))
    envelope = [max(col[i] for col in scaled) for i in range(len(mu))]
    assert sum(p*t for p, t in zip(mu, envelope)) <= 1
    for threshold in (1, 2, 4, 8, 16):
        assert sum(p for p, t in zip(mu, envelope) if t >= threshold) <= F(1, threshold)
    # 交叉无上端时，常核可抄中整个大对角。
    dim = 2048
    kernel = (dim**3, 1)
    approx = (dim**3, dim**3)  # 常核秩一，在所有对角上相同。
    pdiag = F(kernel[0], kernel[0]+(dim-1)*kernel[1])
    assert pdiag > F(999, 1000) and kernel[0] == approx[0]
    col_cost = F(approx[0]+(dim-1)*approx[1], kernel[0]+(dim-1)*kernel[1])
    assert col_cost > dim-1 and approx[1] > kernel[1]
    print('four staggered strips', len(states)**2, 'exact entries, normalized envelope')


def transfer():
    """低列重合不置零。验证稠密步接续的单向上尾及逐片投影。"""
    # 两个正单位列，第一列含零，演示分母奇异质量只由边缘估计。
    fs = [(F(3, 5), F(4, 5), F(0)), (F(0), F(7, 25), F(24, 25))]
    states = range(len(fs[0]))
    pairs = tuple(product(states, repeat=2))
    assert all(sum(v*v for v in f) == 1 for f in fs)
    count = 0
    for f, h in permutations(fs):
        A = {(i, j): f[i]*f[j] for i, j in pairs}
        H = {(i, j): h[i]*h[j] for i, j in pairs}
        delta = sum(A[r]*H[r] for r in pairs)
        assert delta == sum(x*y for x, y in zip(f, h))**2 > 0
        for u in (1, 11, 33, 100):
            E = {(i, j): F((u*(i == j)+1)*(1+i+j), 41)-A[i, j]/2 for i, j in pairs}
            W = {r: A[r]+H[r]+E[r] for r in pairs}
            hs = sum(e*e for e in E.values())
            assert all(v > 0 for v in W.values())
            for s in (F(1, 4), F(1, 5), F(1, 9), F(1, 77)):
                hot = [r for r in pairs if A[r] < s*W[r]]
                p = sum(A[r]*W[r] for r in hot)
                t = sum(A[r]*E[r] for r in hot)
                assert sum(A[r]**2 for r in hot) <= s*p
                assert t*t <= s*p*hs and p <= s*p+delta+t
                assert p <= 2*delta+2*s*hs
                count += 1
            paths = list(product(states, repeat=4))
            raw = {r: f[r[0]]*math.prod(W[x, y] for x, y in zip(r, r[1:]))*f[r[-1]] for r in paths}
            z = sum(raw.values())
            p = {r: v/z for r, v in raw.items()}
            q = {r: math.prod(f[x]**2 for x in r) for r in paths}
            singular = sum(p[r] for r in paths if not q[r])
            assert 0 < singular <= sum(p[r] for r in paths for x in r if not f[x])
            for r in paths:
                if q[r]:
                    assert p[r]/q[r] == math.prod(W[x, y]/A[x, y] for x, y in zip(r, r[1:]))/z
            for cutoff, safety in product((1, 2, 5, 10), (2, 5, 21)):
                bad = sum(p[r] for r in paths if p[r] > cutoff*q[r])
                for mask in product(BITS, repeat=4):
                    left, right = defaultdict(F), defaultdict(F)
                    for r in paths:
                        key = tuple(x for x, m in zip(r, mask) if m)
                        left[key] += p[r]
                        right[key] += q[r]
                    projected = sum(v for k, v in left.items() if v > safety*cutoff*right[k])
                    assert projected <= bad+F(1, safety)
    print('transfer tails', count, 'exact HS cases, zeros, 1536 projections')


def posterior():
    """两张完整片作辅助记录，给号独立试验中的错率核算。"""
    fs = [(F(3, 5), F(4, 5), F(0)), (F(0), F(7, 25), F(24, 25)),
          (F(12, 13), F(0), F(5, 13))]
    # 先验为平方数归一，借此保持 Hellinger 上端为有理数。
    flags = range(3)
    for roots in permutations((1, 2, 4)):
        norm = sum(r*r for r in roots)
        pi = [F(r*r, norm) for r in roots]
        miss = mismatch = F(0)
        for x, y in product(flags, repeat=2):
            mass = [pi[i]*(fs[i][x]*fs[i][y])**2 for i in flags]
            t = sum(mass)
            miss += t-max(mass)
            mismatch += t-sum(v*v for v in mass)/t
        affinity = sum(F(roots[i]*roots[j], norm)*sum(
            fs[i][x]*fs[j][x] for x in flags)**2 for i in flags for j in flags if i < j)
        assert 0 < miss <= affinity and miss <= mismatch <= 2*miss

    # 逐原子验证截幅后的任意子表错配费用，给定另一侧可以任取列。
    allbits = tuple(product(BITS, repeat=4))
    f = [prob((i+1, 5-i)) for i in range(4)]
    base = {x: math.prod(f[i][x[i]] for i in range(4)) for x in allbits}
    true = dict(zip(allbits, prob([100*(x == (0,)*4)+1+sum(x)**2 for x in allbits])))
    good = [x for x in allbits if true[x] <= 2*base[x]]
    assert 0 < len(good) < len(allbits)
    for z in allbits:
        def score(i, r):
            w = [F(1+int(y == z[i])*(5+i)) for y in BITS]
            return w[r]/sum(f[i][a]*w[a] for a in BITS)
        for mask in allbits:
            v = {x: math.prod(score(i, x[i]) for i in range(4) if mask[i]) for x in allbits}
            assert sum(base[x]*v[x] for x in allbits) == 1
            assert sum(true[x]*v[x] for x in good) <= 2
        for x in allbits:
            v = tuple(score(i, x[i]) for i in range(4))
            assert math.prod(max(1, a) for a in v) == max(
                math.prod(a for a, bit in zip(v, mask) if bit) for mask in allbits)
    print('two-slice posterior and projected cross scores', len(allbits)**2, 'subtables')


def exponents():
    """不用浮点选最优幂。稠密列在两条线性约束下恰好饱和。"""
    for den in (9, 27, 90, 180):
        feasible = [F(2*den+r+s, den) for r in range(den+1) for s in range(den+1)
                    if 3*r <= den and 3*s <= 2*den+r]
        assert max(feasible) == F(28, 9)
    for x in (2, 5, 17, 101, 500):
        u, m, k, q = x**9, x**7, x**3, x
        assert m*k*u**2 == m**4 == x**28
        assert m//q*k == u and (m//q)**3 == u**2
        assert (k*m)**9 == u**10
    for n in (10, 20, 40, 60, 100):
        u = 2**n
        logu = math.log(u)
        j = int(math.log2(u/logu))
        levels = [2**r for r in range(j+1)]
        assert levels[-1]*logu <= u < 2*levels[-1]*logu
        groups = [(1, u**(-2/3))]
        groups += [(m, (u*u*m/2)**(-1/3)) for m in levels[1:]]
        groups.append((levels[-1], (u*u*levels[-1])**(-1/3)))
        assert sum(m for m, _ in groups) < 3*u/logu
        assert sum(m*b for m, b in groups)*logu**(2/3) < 5
        assert all(m*(u/m) >= .999*u for m in levels)
    # 早晚四条在同一 x 轴不相交。
    strips = [(-58, -56), (-53, -51), (51, 53), (56, 58)]
    assert all(r-l == 2 for l, r in strips)
    assert min(v[0]-u[1] for u, v in zip(strips, strips[1:])) == 3
    print('geometry 28/9, sparse width, even rounding margins')


def edge_matrix(n, r, L, with_center, beta, slit=False):
    """(t,x,y,z) 正面各一次。先装真实边，再将内时间边约束到同列常值。
    隙型保留两个端点全部横向分量。整室型另保留中央片 G，所有内部变量消元。
    """
    assert not (with_center and slit)
    width = 2*r+2 if with_center else 2*r if slit else r
    middle = r+1
    yz = tuple(product(range(L), repeat=2))
    variables = {}
    groups = defaultdict(list)

    def keep(key, group):
        assert key not in variables
        groups[group].append(len(variables))
        variables[key] = len(variables)

    # 0 时间，1 空间横距，2、3 绕满方向。
    for x in range(1, width):
        if slit and x == r:
            continue
        for y, z in yz:
            keep((0, 0, x, y, z), 'bulk')
    for t in range(1, n):
        for x in range(width+1):
            for y, z in yz:
                if x < width:
                    keep((1, t, x, y, z), 'bulk')
                for a in (2, 3):
                    where = 'left' if x == 0 else 'right' if x == width else 'bulk'
                    keep((a, t, x, y, z), 'target' if slit and x == r else where)
    if with_center:
        for y, z in yz:
            for a in (1, 2, 3):
                keep((a, 0, middle, y, z), 'target')
            keep((1, 0, middle-1, y, z), 'target')
    precision = np.zeros((len(variables),)*2)

    def edge(a, loc, sign, coeff):
        t, x, y, z = loc
        key = (a, t if a else 0, x, y % L, z % L)
        if key in variables:
            coeff[variables[key]] += sign if a else sign/n

    def move(loc, axis):
        return [v+int(i == axis) for i, v in enumerate(loc)]

    nfaces = 0
    for t in range(n):
        for x in range(width+1):
            for y, z in yz:
                loc = [t, x, y, z]
                for a in range(3):
                    for b in range(a+1, 4):
                        if (a != 0 and t == 0) or (1 in (a, b) and x == width):
                            continue
                        coeff = defaultdict(float)
                        edge(a, loc, 1, coeff)
                        edge(b, move(loc, a), 1, coeff)
                        edge(a, move(loc, b), -1, coeff)
                        edge(b, loc, -1, coeff)
                        for i, vi in coeff.items():
                            for j, vj in coeff.items():
                                precision[i, j] += beta*vi*vj
                        nfaces += 1
    assert nfaces == L*L*(n*(3*width+2)+(n-1)*(3*width+1))
    ids = groups['target']+groups['left']+groups['right']
    bulk = groups['bulk']
    bb = precision[np.ix_(bulk, bulk)]
    np.linalg.cholesky(bb)
    cross = precision[np.ix_(bulk, ids)]
    full = precision[np.ix_(ids, ids)]-cross.T @ np.linalg.solve(bb, cross)
    close(full, full.T)
    return full, len(groups['target']), len(variables)


def spectrum(n, r, L, beta):
    alphas, diagonal = [], []
    for j, y, z in product(range(1, n), range(L), range(L)):
        m = 2*math.sin(math.pi*j/(2*n))
        k2 = 4*(math.sin(math.pi*y/L)**2+math.sin(math.pi*z/L)**2)
        lam = m*m+k2
        gamma = 2*math.asinh(math.sqrt(lam)/2)
        for stiff in (1., m*m/lam):
            d = beta*stiff*(math.sinh(gamma)/math.tanh(r*gamma)+lam/2)
            c = beta*stiff*math.sinh(gamma)/math.sinh(r*gamma)
            assert 0 < c/d <= 1/math.cosh(r*gamma)+1e-13
            diagonal.append(d)
            alphas.append(c/d)
    return np.array(sorted(alphas)), np.array(sorted(diagonal))


def gaussian():
    """精确从离散面得到的 Schur 补与闭式端点系数比较。"""
    rng = np.random.default_rng(199)
    count = 0
    for n, r, L, beta in [(2, 1, 2, .7), (3, 2, 3, 1.), (4, 3, 2, 2.5),
                          (5, 4, 3, .35), (3, 8, 3, 1.3), (3, 5, 4, .5)]:
        K, cut, size = edge_matrix(n, r, L, False, beta)
        assert cut == 0
        ratio, d = spectrum(n, r, L, beta)
        q = len(d)
        assert K.shape == (2*q, 2*q)
        dl = K[:q, :q]
        dr = K[q:, q:]
        cc = -K[:q, q:]
        close(dl, dr)
        close(cc, cc.T)
        close(np.linalg.eigvalsh(dl), d)
        root = np.linalg.cholesky(dl)
        normalized = np.linalg.solve(root, cc) @ np.linalg.inv(root.T)
        close(np.linalg.eigvalsh(normalized), ratio)
        count += q

    # 整室另用随机非局域正外二次型。用四个端点计算原始对数比和精确高斯二阶矩。
    for n, r, L, beta in [(2, 3, 2, .8), (3, 4, 2, 1.3), (4, 5, 3, .7), (3, 8, 2, 3.)]:
        K, cut, size = edge_matrix(n, r, L, True, beta)
        ratio, d = spectrum(n, r, L, beta)
        assert len(K)-cut == 2*len(d)
        assert min(np.linalg.eigvalsh(K)) >= -1e-10
        # 中央片上可任意点规。保持一个实际的零方向计数。
        assert np.count_nonzero(np.linalg.eigvalsh(K) < 1e-10) == L*L
        C = -K[:cut, cut:]
        L0 = rng.normal(size=(len(K), 6))*.07
        prior = L0 @ L0.T + .19*np.eye(len(K))
        cov = np.linalg.inv(K+prior)
        effect = np.zeros_like(K)
        effect[:cut, cut:] = C
        effect[cut:, :cut] = C.T
        H = np.linalg.cholesky(cov)
        gram = H.T @ effect @ H
        # 两独立根之差协方差是 2 cov，因此对数比为标准正态二次型。
        l2 = math.sqrt(2*np.sum(gram*gram)+np.trace(gram)**2)
        bound = 4*ratio.sum()/(1-ratio.max())  # 两个隙
        assert 0 < l2 < bound
        # 任意均值及一次项在交叉差中消去。
        source = rng.normal(size=len(K))
        def raw(g, s):
            v = np.concatenate([g, s])
            return -.5*v @ K @ v + source @ v
        for _ in range(20):
            v, w = rng.normal(size=(2, len(K))) @ H.T+source
            g, h, s, t = v[:cut], w[:cut], v[cut:], w[cut:]
            close(raw(g, s)+raw(h, t)-raw(g, t)-raw(h, s), (g-h) @ C @ (s-t))
        print('open Gaussian n,r,L', n, r, L, 'variables', size,
              f'rms={l2:.6g}, L1 bound={bound:.6g}')
    print('Maxwell gap Schur', count, 'Dirichlet polarization modes')


def midpoint():
    """给侧边桥密度与自由端密度不同。真实外部耦合下的四条条件概率恒等式。"""
    X, D, Y = range(3), range(4), range(3)
    left = {(x, d): F(1+x+2*d+4*(x == d), 7+x) for x, d in product(X, D)}
    right = {(d, y): F(2+y+d*d+7*(d == y+1), 1+d) for d, y in product(D, Y)}
    endpoints = {(x, y): sum(left[x, d]*right[d, y] for d in D) for x, y in product(X, Y)}
    free = {d: sum(left[x, d] for x in X)*sum(right[d, y] for y in Y)/sum(endpoints.values())
            for d in D}
    assert sum(free.values()) == 1
    counts = 0
    for a, b in product(range(1, 6), repeat=2):
        joint = {(x, d, y): (1+a*x)*left[x, d]*right[d, y]*(b+2*y) for x, d, y in product(X, D, Y)}
        total = sum(joint.values())
        joint = {k: v/total for k, v in joint.items()}
        px, py, pd, pxy, pxd, pdy = (defaultdict(F) for _ in range(6))
        for (x, d, y), p in joint.items():
            px[x] += p
            py[y] += p
            pd[d] += p
            pxy[x, y] += p
            pxd[x, d] += p
            pdy[d, y] += p
        assert pd != free
        for (x, d, y), p in joint.items():
            k = left[x, d]*right[d, y]/endpoints[x, y]
            assert p == pxd[x, d]*pdy[d, y]/pd[d]
            assert p/pxy[x, y] == k
            assert k/pd[d] == pxy[x, y]/(px[x]*py[y]) * \
                (p*py[y]/(pdy[d, y]*pxy[x, y])) * (p*px[x]/(pxd[x, d]*pxy[x, y]))
            counts += 1
        # 限制集合上的二元相对熵下端
        info = sum(float(p)*math.log(p/(pxy[x, y]*pd[d])) for (x, d, y), p in joint.items())
        for t in (1.01, 1.25, 2., 3.5):
            prob_high = sum(p for (x, d, y), p in joint.items() if math.log(p/(pxy[x, y]*pd[d])) >= t)
            assert info + 1e-12 >= prob_high*(t-1)
    print('three-slice posterior', counts, 'exact states and free-end likelihood')


def slit_gaussian():
    """由格面装配左右边和中截面的全部实模，分别验证边缘与条件协方差。"""
    rng = np.random.default_rng(75082)
    def logdet(mat):
        sign, val = np.linalg.slogdet(mat)
        assert sign > 0
        return val

    for n, r, L, beta in [(2, 2, 2, .8), (3, 4, 2, 1.3), (4, 5, 3, .7), (3, 8, 2, 3.)]:
        K, cut, size = edge_matrix(n, r, L, False, beta, slit=True)
        assert K.shape == (3*cut, 3*cut)
        np.linalg.cholesky(K)
        D, add, theta = [], [], []
        for j, p, q in product(range(1, n), range(L), range(L)):
            m = 2*math.sin(math.pi*j/(2*n))
            lam = m*m + 4*(math.sin(math.pi*p/L)**2+math.sin(math.pi*q/L)**2)
            gamma = 2*math.asinh(math.sqrt(lam)/2)
            for stiff in (1., m*m/lam):
                D.append(beta*stiff*math.sinh(gamma)/math.tanh(r*gamma))
                add.append(beta*stiff*lam/2)
                theta.append(1/math.cosh(r*gamma))
        D, add, theta = map(np.asarray, (D, add, theta))
        close(np.linalg.eigvalsh(K[:cut, :cut]), np.sort(2*D))
        close(np.linalg.eigvalsh(K[cut:2*cut, cut:2*cut]), np.sort(D+add))
        close(np.linalg.eigvalsh(-K[:cut, cut:2*cut]), np.sort(D*theta))
        close(K[cut:2*cut, 2*cut:], 0.)
        H = rng.normal(size=(cut*2, 13))*.13
        K[cut:, cut:] += H @ H.T
        cov = np.linalg.inv(K)
        true = .5*(logdet(K[:cut, :cut])+logdet(cov[:cut, :cut]))
        upper = -.5*np.log1p(-theta*theta).sum()
        assert -1e-12 <= true <= upper+1e-12
        print('Gaussian slit n,r,L', n, r, L, 'variables', size,
              f'conditional information={true:.8g} <= {upper:.8g}')


def physical():
    c1, c3 = [1/math.tanh(math.pi*i/32) for i in (1, 3)]
    affinity = 4*c1*c3/(c1+c3)**2
    assert abs(affinity-.759396) < 1e-6 and abs(affinity**3-.437930) < 1e-6
    flux = [F(1, j**3) for j in (1, 2, 3)]
    assert flux[0]*flux[2]/flux[1]**2 == F(64, 27)
    assert 2-40*F(1, 20) == 0
    for m, n, u, v in product(range(1, 6), repeat=4):
        assert (m*u+n*v)*(m*u**3+n*v**3)-(m*u**2+n*v**2)**2 == m*n*u*v*(u-v)**2
    for n in (1, 7, 90, 110):
        for q in (2, 3, 10):
            # 真空一枚与固定能量 n 枚，逐分数核对 vacuumTerm。
            y = F(1, q)
            K = [1+n*y**j for j in (1, 2, 3)]
            X, mean = K[0]**2/K[1], K[1]/K[0]
            v = K[2]/K[0]-mean**2
            assert X*v/mean**2 >= (1-mean)**2/mean**3
    e = lambda n, x: 2*n*math.asinh(math.sin(math.pi/x))
    assert abs(e(200000, 200000)-2*math.pi) < 1e-8
    assert 2*e(200000, 200000) < 32 and e(1000, 10**9) < 1e-5
    for n in (16, 32, 64):
        j = np.arange(n)
        for k in (1, 2, n//4):
            a = np.sin(2*math.pi*k*j/n)
            b = np.cos(2*math.pi*k*j/n)
            close(a*a+b*b, 1.)
            close(np.sum(np.diff(np.append(a, a[0]))**2)/(n/2), 4*math.sin(math.pi*k/n)**2)
    assert abs(8*math.sin(math.pi/4)**2-4) < 1e-12
    assert 4*math.sin(math.pi/10**6)**2*math.log(10**6) < 1e-8
    print('compact affinity', f'{affinity:.6f}', f'{affinity**3:.6f}', 'Maxwell 64/27 and UV')


def temporal_gauge():
    """置换群检验有序时间积、顶片变换和遗漏中间规范的反例。"""
    G = tuple(permutations(range(3)))
    unit = G[0]
    mul = {(a, b): tuple(a[k] for k in b) for a, b in product(G, repeat=2)}
    inv = {x: next(y for y in G if mul[x, y] == unit) for x in G}

    def word(*args):
        v = unit
        for x in args:
            v = mul[v, x]
        return v

    def char(x):
        return sum(i == v for i, v in enumerate(x))

    def weight(x):
        return 1+char(x)

    fail = total = 0
    for h, k, u, v, a, b in product(G, repeat=6):
        a1 = word(h, a, inv[k])
        b1 = word(h, u, b, inv[mul[k, v]])
        p = word(u, b, inv[v], inv[a])
        assert word(b1, inv[a1]) == word(h, p, inv[h])
        assert weight(p) == weight(word(b1, inv[a1]))
        assert word(inv[h], a1, k) == a
        bad = word(u, h, b, inv[mul[v, k]])
        fail += weight(p) != weight(word(bad, inv[a1]))
        total += 1
    assert fail > 0
    # 两步，一条空间边，两条独立竖直线。固定时间键时按群双射补中片。
    n = 0
    for u, v, r, t in product(G, repeat=4):
        a, c = G[2], G[4]
        raw = {b: weight(word(u, b, inv[v], inv[a]))*weight(word(r, c, inv[t], inv[b]))
               for b in G}
        top = word(u, r, c, inv[mul[v, t]])
        moved = {word(u, b, inv[v]): x for b, x in raw.items()}
        direct = {b: weight(word(b, inv[a]))*weight(word(top, inv[b])) for b in G}
        assert moved == direct
        n += 1
    # 有理数下验证两端比较在共同的条件桥下收缩。
    def kernels(end):
        a, c = end
        return prob([weight(word(b, inv[a]))*weight(word(c, inv[b])) for b in G])

    ends = tuple(product(G, repeat=2))
    kernel = [kernels(end) for end in ends]
    mu = prob([1+weight(x)*weight(y) for x, y in ends])
    nu = prob([1+weight(mul[x, y]) for x, y in ends])
    source = sum(abs(p-q) for p, q in zip(mu, nu))
    full = sum(abs(p*k-q*k) for p, q, row in zip(mu, nu, kernel) for k in row)
    short = sum(abs(sum((p-q)*row[j] for p, q, row in zip(mu, nu, kernel))) for j in range(6))
    assert short < full == source
    print('noncommuting time gauge', total, 'plaquettes,', n, 'two-step bridges, wrong order fails', fail)


def remote_slits():
    """条件交叉只换 E。分子仍依赖原来的 E 和四道缺口。"""
    gs = tuple(product(BITS, repeat=4))
    atoms = list(product(BITS, BITS, BITS, BITS, gs))
    states = tuple(product(BITS, repeat=3))
    for strength in (1, 3, 10, 37):
        def weight(i, u, c, e, j):
            # 给 e,c,j 后对 u 的条件核不含 i。其余相关性不作独立化。
            return ((1+i+c+strength*(i == e))*(3+sum(j)+e*(2+j[3]))
                    * (1+strength*(u == (sum(j)+c+e) % 2)))

        law = dict(zip(atoms, prob([weight(*a) for a in atoms])))
        k = {(u, c, e, j): F(weight(0, u, c, e, j),
                              sum(weight(0, v, c, e, j) for v in BITS))
             for u, c, e in states for j in gs}
        V = {(u, c, e, j): 1+strength*(u == (sum(j)+c+e) % 2)
             for u, c, e in states for j in gs}
        q = {(u, c, e): F(sum(V[u, c, e, j] for j in gs),
                           sum(V[v, c, e, j] for j in gs for v in BITS))
             for u, c, e in states}
        dp, ip, ep, ec = (defaultdict(F) for _ in range(4))
        for (i, u, c, e, j), v in law.items():
            dp[i, u, c] += v
            ip[i] += v
            ep[i, e] += v
            ec[i, u, c, e] += v
        tv = sum(abs(v-dp[i, u, c]*ep[i, e]/ip[i]) for (i, u, c, e), v in ec.items())/2
        cond = sum(dp[i, u, c]*abs(v/dp[i, u, c]-ep[i, e]/ip[i])
                   for (i, u, c, e), v in ec.items())/2
        assert 0 < tv == cond < 1
        for a in (F(1, 7), F(1, 2), F(3, 2)):
            true = cross = replaced = F(0)
            for (i, u, c, e, j), v in law.items():
                true += v*(k[u, c, e, j] < a*q[u, c, e])
                for h in BITS:
                    low = k[u, c, e, j] < a*q[u, c, h]
                    cross += v*ec[i, u, c, h]*low/dp[i, u, c]
                    replaced += v*ep[i, h]*low/ip[i]
            assert true**2 <= 2*cross
            assert abs(cross-replaced) <= tv
            assert true**2 <= 2*(replaced+tv)
    # 条外三个区域所需的变量在变换前也不共用时间直列。
    for L in (800, 1600):
        r, h = L//4, L//32
        missing = {x for x in range(-r, r+1) if abs(abs(x)-r//2) <= h}
        kept = [(x, x+1) for x in range(-r, r) if not missing.intersection((x, x+1))]
        inner = {x for e in kept if abs(e[0]) < r//2 for x in e}
        outer = {x for e in kept if abs(e[0]) > r//2 for x in e}
        assert 0 in inner and -r in outer and r in outer
        assert min(abs(x-y) for x in inner for y in outer) > 2*h
    print('four remote slots, 12 exact conditional swaps and unchanged numerator')


def main():
    flags = argparse.ArgumentParser(description=__doc__)
    flags.add_argument('--lean', action='store_true')
    opts = flags.parse_args()
    manuscript()
    swapped()
    frame_pair()
    reflection()
    bridge()
    strip_rank()
    transfer()
    posterior()
    exponents()
    gaussian()
    midpoint()
    slit_gaussian()
    physical()
    temporal_gauge()
    remote_slits()
    if opts.lean:
        lean()
    print('ESL checks pass')


if __name__ == '__main__':
    main()
