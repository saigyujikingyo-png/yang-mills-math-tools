"""ESI 的离线冷核。概率和代数使用分数，热核的矩阵范数、谱以及物理标尺另用浮点。"""
import argparse
from fractions import Fraction as F
from collections import defaultdict, deque
from itertools import combinations, permutations, product

import numpy as np
import math
import os
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
BITS = (0, 1)


def manuscript():
    src = (HERE / 'README.md').read_text()
    labels = re.findall(r'\\tag\{ESI([0-9]+)\}', src)
    assert labels == [str(i) for i in range(1, 96)], labels
    refs = re.findall(r'\]\(([^()]+)\)', src)
    for ref in refs:
        assert ref.startswith(('../', './')) and (HERE / ref).is_file(), ref
    assert src.count(r'\[') == src.count(r'\]') >= len(labels)
    assert src.count(r'\(') == src.count(r'\)')
    assert all(ord(c) >= 32 or c == '\n' for c in src)
    assert src.count(r'\begin{split}') == src.count(r'\end{split}')
    assert len(re.findall(r'^#print axioms ', (HERE / 'Audit.lean').read_text(), re.M)) == 133
    assert '133 条定理' in src
    print('ESI', len(labels), 'equations,', len(refs), 'local references')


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
    assert len(names) == len(set(names)) == 133
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    result = subprocess.run(['elan', 'run', release, 'lean', '-j1',
                             '-DwarningAsError=true', str(target)],
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    output = re.findall(r"'Sieve198\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    output += [(name, '') for name in re.findall(
        r"'Sieve198\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in output) == sorted(names)
    for name, deps in output:
        assert not deps or set(deps.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean', len(names), release, 'warnings fatal, single thread, standard axioms only')


def subsets(points):
    points = tuple(points)
    return tuple(frozenset(c) for k in range(1 + len(points)) for c in combinations(points, k))


def normalize(values):
    z = sum(values)
    assert z > 0
    return tuple(F(v, z) for v in values)


def collars():
    """逐原子检验两个不同的条件核。给 H 或再给 I 都算一遍。"""
    points = tuple(product(BITS, repeat=4))

    def left(i, h, l):
        return (1 + (i == h)) * (2 + i*sum(l) + (1-i)*(4-sum(l)) + 2*(l[0] == l[3]))

    def right(r, v):
        return 1 + sum(x == v for x in r) + (r[0] != r[2])

    def bridge(l, r, g):
        return math.prod(local(j, x, y, u) for j, (x, y, u) in enumerate(zip(l, r, g, strict=True)))

    def kernel(l, r, g):
        return math.prod(F(local(j, x, y, u), sum(local(j, x, y, t) for t in BITS))
                         for j, (x, y, u) in enumerate(zip(l, r, g, strict=True)))

    # 左右两侧分别耦合到 G，使固定号和共同预测的 k(V|G) 相同。
    def local(j, x, y, u):
        return (1+(j+1)*(x == u))*(1+3*(y == u))

    k0 = {}
    seen = 0
    for h, given in product(BITS, (BITS, (0,), (1,))):
        gmass, vmass, joint, circles = (defaultdict(int) for _ in range(4))
        weights = {}
        for l, r in product(points, repeat=2):
            a = sum(left(i, h, l) for i in given)
            for g, v in product(points, BITS):
                w = a * right(r, v) * bridge(l, r, g)
                gmass[g] += w
                vmass[v] += w
                joint[g, v] += w
                circles[l, r, v] += w
                weights[l, r, g, v] = w
        z = sum(vmass.values())
        terms = [F(0), F(0)]
        for (l, r, g, v), w in weights.items():
            k = F(joint[g, v], gmass[g])
            assert k0.setdefault((g, v), k) == k
            kk = kernel(l, r, g)
            assert kk == F(w, circles[l, r, v])
            q = math.prod(F(1+(u == h), 3) for u in g)
            s1 = F(joint[g, v], vmass[v])/kk
            s2 = q/F(gmass[g], z)
            assert k/F(vmass[v], z) == (kk/q)*s1*s2
            terms[0] += w*s1
            terms[1] += w*s2
            seen += 1
        assert terms == [z, z]
    # 四次重抽仅对给定 i,H 的新圈使用。
    a, b = F(1, 3), F(7, 8)
    for r in range(1, 11):
        t = F(r, 11)
        assert (t*a+(1-t)*b)**4 < t*a**4+(1-t)*b**4
    print('ESI4–9', seen, 'positive atoms with fixed and mixed labels, both residual moments')


def adaptive_lists():
    """表依赖训练值；每行均按当步的公开底点取预测。"""
    rows = {(i, d): normalize([1+i, 5-i+2*d]) for i, d in product(range(4), BITS)}
    count = 0
    for h, inputs, outcomes in product(BITS, product(BITS, repeat=4), product(BITS, repeat=4)):
        group = tuple(i for i in range(4) if i != h)
        w = {i: F(1, len(group)) for i in group}
        chain = F(1)
        for d, y in zip(inputs, outcomes, strict=True):
            q = sum(w[i]*rows[i, d][y] for i in group)
            chain *= q
            w = {i: w[i]*rows[i, d][y]/q for i in group}
            assert sum(w.values()) == 1
        products = [math.prod(rows[i, d][y] for d, y in zip(inputs, outcomes, strict=True))
                    for i in group]
        assert chain*len(group) == sum(products) >= max(products)
        count += 1
    print('ESI10–11', count, 'prefix predictions and training-selected lists')


def online():
    """三值输出。第三值为全表零，前两值上有行会给零预测。"""
    rows = [normalize(a) for a in ((0, 1, 0), (1, 0, 0), (1, 3, 0), (8, 1, 0))]
    n = 7
    m = len(rows)
    threshold = 3
    rare = 0
    for path in product(range(3), repeat=n):
        weights = [F(1, m)] * m
        hits = [0] * m
        for y in path:
            q = sum(w*r[y] for w, r in zip(weights, rows, strict=True))
            before = weights
            if q:
                weights = [w*(1+r[y]/q)/2 for w, r in zip(weights, rows, strict=True)]
                hits = [u+int(r[y] >= threshold*q) for u, r in zip(hits, rows, strict=True)]
            else:
                assert all(r[y] == 0 for r in rows)
            assert all(2*w >= b > 0 for w, b in zip(weights, before, strict=True))
            assert sum(weights) == 1
        for k, w in zip(hits, weights, strict=True):
            assert threshold**k <= m*2**n*w <= m*2**n
        rare += int(max(hits) > 1)
    assert rare > 0
    tails = 0
    for n in range(1, 25):
        for a, h in product(range(1, n+1), range(1, 14)):
            d = F(h, 13)
            tail = sum(math.comb(n, j)*d**j*(1-d)**(n-j) for j in range(a, n+1))
            q = n//a
            assert tail >= (1-(1-d)**q)**a >= (q*d/(1+q*d))**a
            assert q*d/(1+q*d) >= min(F(1, 2), n*d/(4*a))
            tails += 1
    print('ESI54–61', 3**7, 'online paths,', rare, 'with repeated hits,', tails, 'binomial tails')

def mprod(table, word):
    out = np.eye(table[0].shape[0], dtype=table[0].dtype)
    for z in word:
        out = out @ table[z]
    return out


def expansion(a, b, d, t, word):
    """内字精确展开。a,b 可以为任意矩形矩阵，彼此无需伴随。"""
    n = len(word)
    unit = np.eye(t[0].shape[0], dtype=t[0].dtype)
    out = a @ mprod(d, word) @ b
    count = 1
    for j, z in enumerate(word):
        left = a @ mprod(d, word[:j]) if j else unit
        err = b@t[z]-d[z]@b if j else t[z]-a@d[z]@b
        post = a @ mprod(d, word[j+1:]) @ b if j+1 < n else unit
        out += left @ err @ post
        count += 1
        for k in range(j+1, n):
            w = word[k]
            mid = mprod(t, word[j+1:k])
            err2 = t[w]@a-a@d[w] if k+1 < n else t[w]-a@d[w]@b
            right = mprod(d, word[k+1:]) @ b if k+1 < n else unit
            out += left @ err @ mid @ err2 @ right
            count += 1
    assert count == 1+n+n*(n-1)//2
    return out


def exact_words():
    rng = np.random.default_rng(198)
    signed = lambda n, m: rng.integers(-2, 4, size=(n, m)).astype(object)
    a = signed(3, 2)
    b = signed(2, 3)
    t = [signed(3, 3) for _ in range(3)]
    d = [signed(2, 2) for _ in range(3)]
    assert (t[0]@t[1] != t[1]@t[0]).any()
    assert (d[0]@d[1] != d[1]@d[0]).any()
    count = 0
    for r in range(1, 7):
        for word in product(range(3), repeat=r):
            assert np.array_equal(expansion(a, b, d, t, word), mprod(t, word))
            count += 1
    print('ESI25', count, 'signed noncommuting words over exact integer matrices')


def padding():
    """用指数钟次序的确切概率取平均，包含零质量字母。"""
    z = (0, 1, 3, 4, 5, 9, 12)
    mass = dict(zip(z, (8, 0, 3, 7, 0, 11, 2), strict=True))
    positive = tuple(a for a in z if mass[a])
    beta = F(1, 5**12)
    total = sum(mass.values())
    m = math.ceil(4 * math.log((1+total)/beta))
    ball = lambda a, u: [b for b in z if abs(a-b) <= u]
    measure = lambda a, u: sum(mass[b] for b in ball(a, u))
    weighted = []
    for order in permutations(positive):
        w = F(1)
        left = total
        for i in order:
            w *= F(mass[i], left)
            left -= mass[i]
        weighted.append((w, order))
    assert sum(w for w, _ in weighted) == 1
    # 越过直径后所有正钟都可见，失误为零。
    miss = defaultdict(F)
    for j in range(1, m+1):
        r = 2*j+2
        if r > max(z)-min(z)+1:
            continue
        for w, order in weighted:
            block = {a: next((b for b in order if abs(b-a) <= r), a) for a in z}
            assert all(abs(a-b) <= 2*r for a, b in product(z, repeat=2) if block[a] == block[b])
            for a in z:
                if any(block[a] != block[b] for b in ball(a, 1)):
                    miss[a] += w
    for a in z:
        values = [measure(a, 2*j+3) for j in range(m+1)]
        assert values[0] >= beta
        cost = sum(1-F(x, y) for x, y in zip(values, values[1:]))
        assert miss[a] <= cost <= F(m, 4)
        assert float(cost) <= math.log(values[-1]/values[0]) + 1e-13
    assert sum(miss.values()) > 0
    print('ESI23–24', len(weighted), 'weighted permutations,', m, 'radii')


def hs2(x):
    return np.sum(x*x)


def op(x):
    return np.linalg.norm(x, ord=2)


def lifted_check(t, xi, light, left, right=None):
    """双端条件概率扩展，直接按核值计算。"""
    z = tuple(range(len(t)))
    n = len(t[0])
    grid = np.arange(n)
    u = np.stack([a @ np.arange(1, n+1) for a in t])
    v = np.stack([a @ np.arange(n, 0, -1) for a in t])
    p, q = u/u.sum(axis=0), v/v.sum(axis=0)
    assert np.allclose(p.sum(axis=0), 1) and np.allclose(q.sum(axis=0), 1)
    pu = np.sqrt(p)*u.sum(axis=0)
    qv = np.sqrt(q)*v.sum(axis=0)
    assert math.isclose(hs2(pu), hs2(u.sum(axis=0)))
    assert math.isclose(hs2(qv), hs2(v.sum(axis=0)))
    k = np.zeros((n*n, n*n))
    direct = 0.0
    ell = math.e
    for a in light:
        ids = [b for b in z if abs(a-b) <= 1]
        part = sum(t[b] for b in ids)
        mid = np.linalg.matrix_power(part, 2)
        assert op(mid) <= ell
        l = sum(left[b] for b in ids)
        kernel = l
        if right is not None:
            r = sum(right[b] for b in ids)
            kernel = l @ mid @ r
            assert np.all(kernel**2 <= ell**2*(l*l).sum(axis=1)[:, None]*(r*r).sum(axis=0)[None, :])
        for b in ids:
            direct += u[a] @ kernel @ v[b]
            k[np.ix_(n*a+grid, n*b+grid)] = np.sqrt(p[a, :, None]*q[b, None, :])*kernel
    lifted = pu.ravel() @ k @ qv.ravel()
    assert direct > 0 and math.isclose(lifted, direct, rel_tol=1e-12, abs_tol=0)
    gram = k @ k.T
    power = 1 if right is None else 2
    common = 1.0 if right is None else ell**2
    assert hs2(k) <= common*sum(xi)**power*(1+1e-12)
    rows = (k*k).sum(axis=1).reshape(n, n).sum(axis=1)
    localmax = 0.
    for a in light:
        near = sum(rows[c] for c in z if abs(a-c) <= 2)
        localmax = max(localmax, near)
        cost = sum(xi[c] for c in z if abs(a-c) <= 3)
        assert near <= common*cost**power*(1+1e-12)
        for c in light:
            if abs(a-c) > 2:
                assert np.max(np.abs(gram[np.ix_(n*a+grid, n*c+grid)])) == 0
    assert op(k)**4 <= hs2(gram)*(1+1e-11)
    assert hs2(gram) <= hs2(k)*localmax*(1+1e-12)


def report_kernel():
    """同一个正半群的两只原袖和中段非负分割，实际同时产生轻、重字母。"""
    n, p = 9, 5
    z = tuple(range(n))
    col = np.array([1., 1.1]+[0.00003]*(n-2))
    col /= np.linalg.norm(col)
    proj = np.outer(col, col)
    a = np.eye(n)+0.016*proj
    f = np.eye(n)+0.005*proj
    c = [a*(np.add.outer((np.arange(n) == j)*0.5, (np.arange(n) == j)*0.5)) for j in z]
    t = [a@u@a for u in c]
    h = sum(t)
    assert np.allclose(h, np.linalg.matrix_power(a, 3))
    assert op(t[0] @ t[1] - t[1] @ t[0]) > 1e-5
    d = [np.diag(np.diag(f.T@x@f)/np.maximum(1., np.diag(f.T@a@f))) for x in c]
    assert np.max(np.diag(sum(d))) <= 1+1e-14
    e = [t[j]-f@d[j]@f.T for j in z]
    g = [f.T@t[j]-d[j]@f.T for j in z]
    assert all(np.allclose(g[j], f.T@e[j]+(f.T@f-np.eye(n))@d[j]@f.T) for j in z)
    fam = [np.abs(x) for x in (e, g, [x.T for x in e], [x.T for x in g])]
    xi = [sum(np.sum(family[j]*sum(family)) for family in fam) for j in z]
    assert math.isclose(sum(xi), sum(hs2(sum(family)) for family in fam))
    for ids in subsets(z):
        if not ids:
            continue
        for family in fam:
            assert hs2(sum(family[j] for j in ids)) <= sum(xi[j] for j in ids)*(1+1e-12)
    beta = p**(-12)
    light = [j for j in z if sum(xi[b] for b in z if abs(b-j) <= 3) < beta]
    assert 0 < len(light) < n and max(light)-min(light) > 2
    assert op(h)**p <= math.e
    for left in fam:
        lifted_check(t, xi, light, left)
        for right in fam:
            lifted_check(t, xi, light, left, right)
    kept = [word for word in product(z, repeat=p) if max(word)-min(word) <= 1]
    pieces = [sum(mprod(t, word) for word in kept if (word[0] in light) == branch)
              for branch in (True, False)]
    assert op(sum(pieces)) <= op(h)**p and all(op(x) > 0 for x in pieces)
    for cuts in subsets(range(1, n)):
        tags = [0]+sorted(cuts)+[n]
        cells = [sum(t[i:j]) for i, j in zip(tags, tags[1:])]
        assert op(sum(x@x for x in cells)) <= op(h)**2*(1+1e-12)
        assert op(sum(np.linalg.matrix_power(x, p) for x in cells)) <= math.e*op(h)**2
    print('ESI12–30', len(light), 'light,', n-len(light), 'heavy,', len(kept),
          'diameter words, 20 lifted kernels, 256 partitions')

def posterior(rows, p, repetitions=1):
    # 一种行可有 repetitions 个完全相同的副本。边权在这些副本上先求和。
    n = len(rows)
    z = range(len(rows[0]))
    gamma = [[F(0) for _ in rows] for _ in rows]
    records = []
    for word in product(z, repeat=p):
        likelihood = [repetitions*math.prod(row[a] for a in word) for row in rows]
        den = sum(likelihood)
        if not den:
            continue
        b = normalize(likelihood)
        assert sum(b) == 1
        records.append((word, b, den))
        for i, j in product(range(n), repeat=2):
            gamma[i][j] += b[i]*b[j]*den
    assert all(sum(r) == repetitions for r in gamma)
    assert all(gamma[i][j] == gamma[j][i] for i, j in product(range(n), repeat=2))
    return gamma, records


def cut(gamma, side):
    return sum(x for i in side for j, x in enumerate(gamma[i]) if j not in side)


def augment(gamma, source, loss, scale):
    """增广到汇点不可达，检查守恒、容量和剩余割。"""
    n = len(loss)
    s, t = n, n+1
    nodes = range(n+2)
    c = [[F(0) for _ in nodes] for _ in nodes]
    for i in range(n):
        c[s][i] = F(2 if i in source else 0)
        c[i][t] = loss[i]
        for j in range(n):
            if i != j:
                c[i][j] = gamma[i][j]/scale
    flow = [[F(0) for _ in nodes] for _ in nodes]
    while True:
        parent = {s: None}
        q = deque([s])
        while q:
            u = q.popleft()
            for v in nodes:
                if v not in parent and c[u][v] > flow[u][v]:
                    parent[v] = u
                    q.append(v)
        if t not in parent:
            break
        delta = F(2)
        v = t
        while v != s:
            u = parent[v]
            delta = min(delta, c[u][v]-flow[u][v])
            v = u
        assert delta > 0
        v = t
        while v != s:
            u = parent[v]
            flow[u][v] += delta
            flow[v][u] -= delta
            v = u
    value = sum(flow[s])
    assert value == -sum(flow[t]) <= sum(loss)
    assert all(sum(flow[i]) == 0 for i in range(n))
    assert all(flow[i][j] == -flow[j][i] and flow[i][j] <= c[i][j]
               for i, j in product(nodes, repeat=2))
    side = set(parent)-{s}
    assert source <= side
    assert value == cut(gamma, side)/scale+sum(loss[i] for i in side)
    return value


def verify_graph():
    centers = (0, 1, 2, 3, 4, 4)
    labels = range(len(centers))
    classes = subsets(labels)
    observations = range(5)
    rows = [normalize([100*(j == u)+2+(3*i+2*j) % 5 for j in observations])
            for i, u in enumerate(centers)]
    bad = sum(r[j] for r, u in zip(rows, centers, strict=True) for j in observations if abs(j-u) > F(1, 2))
    scale = F(9, 4)
    loss = tuple(F(x, 40) for x in (1, 2, 0, 0, 3, 6))
    tested = 0
    for p in (1, 2, 3):
        gamma, rec = posterior(rows, p)
        short = [[x if abs(centers[i]-centers[j]) <= 1 else F(0) for j, x in enumerate(row)]
                 for i, row in enumerate(gamma)]
        removed = sum(map(sum, gamma))-sum(map(sum, short))
        assert 0 < removed <= 2*bad
        for i, j in product(labels, repeat=2):
            affinity = sum(math.sqrt(x*y) for x, y in zip(rows[i], rows[j], strict=True))
            assert float(gamma[i][j]) <= affinity**p + 1e-13
        costs = {}
        for side in classes:
            wrong = raw = F(0)
            for _, b, den in rec:
                mass = sum(b[i] for i in side)
                raw += mass*(1-mass)*den
                wrong += min(mass, 1-mass)*den
            assert raw == cut(gamma, side) and raw <= wrong <= 2*raw
            costs[side] = raw/scale + sum(loss[i] for i in side)
        for source in classes:
            value = augment(gamma, source, loss, scale)
            actual = augment(short, source, loss, scale)
            assert value == min(costs[side] for side in classes if source <= side)
            assert actual == min(cut(short, side)/scale+sum(loss[i] for i in side)
                                 for side in classes if source <= side)
            assert value-removed/scale <= actual <= value
            tested += 1
    print('ESI34–41', tested, 'posterior cuts, full and truncated flows')


def small_shift_chain():
    n, scale = 6, 3
    rows = [normalize([int(j in (i, i+1)) for j in range(n+1)]) for i in range(n)]
    for p in range(1, 5):
        copies = 2**(p+1)*scale+1
        gamma, records = posterior(rows, p, copies)
        for i in range(n-1):
            assert gamma[i][i+1] == F(copies, 2**(p+1))
            assert all(word == (i+1,)*p for word, b, _ in records if b[i]*b[i+1])
        assert all(gamma[i][j] == 0 for i, j in product(range(n), repeat=2) if abs(i-j) > 1)
        assert augment(gamma, {0}, [F(0)]*(n-1)+[F(1)], scale) == 1
    print('ESI43,94', n, 'centers, adjacent capacity and unit flow for 4 lengths')


def trace_directions():
    # H 的一维正余量给出单报告反查。
    for n in (2, 4, 11):
        proj = np.ones((n, n))/n
        for a in (0.125, 0.5, 1.0, 2.):
            h = np.eye(n)+a*proj
            for p in range(1, 9):
                true = np.linalg.matrix_power(h, p)
                assert np.allclose(true, np.eye(n)+((1+a)**p-1)*proj)
                assert math.isclose(op(true), (1+a)**p, rel_tol=1e-12)
    # 检验带负根的限制核。H 是逐元非负正谱有限核。
    h = np.array([[4., 2.], [2., 4.]])
    t = np.array([[0., 2.], [2., 0.]])
    delta = 0.5
    eig, basis = np.linalg.eigh(h)
    d = np.maximum(eig-1-delta/2, 0)
    spectral = (basis*d)@basis.T
    s = op(t)
    u = np.ones(2)/math.sqrt(2)
    assert np.all(h >= t) and min(np.linalg.eigvalsh(t)) < 0
    assert math.isclose(np.trace(spectral @ t), 8.)
    assert math.isclose(s*(u@spectral@u), 9.5)
    assert s > 1+delta and u@spectral@u > delta/2
    assert np.trace(spectral @ t) < s*(u@spectral@u)
    weighted = np.trace(spectral @ t @ t)
    doubled = sum(w*hs2(t@v) for w, v in zip(d, basis.T, strict=True))
    positive = sum(w*hs2(t@np.abs(v)) for w, v in zip(d, basis.T, strict=True))
    assert weighted > delta*s*s/2 and math.isclose(weighted, doubled)
    assert math.isclose(weighted, 22.)
    assert doubled <= positive+1e-12
    print('ESI46–47,95', '96 powers, signed first moment insufficient, double hit', round(weighted, 3))


def packing():
    # 预测行由训练后的一张表选定。箭头采用真实中标事件约束，允许反向不对称。
    n = 11
    rows = [normalize([1+80*(j == i)+11*(j == (i+1) % n) for j in range(n)]) for i in range(n)]
    events = [((i-1) % n, i, (i+1) % n) for i in range(n)]
    e = [sum(row[j] for j in event) for row, event in zip(rows, events, strict=True)]
    arrows = []
    for i in range(n):
        near = set()
        for l in range(n):
            hit = sum(rows[i][j] for j in events[i] if rows[i][j] <= 9*rows[l][j])
            if 2*hit >= e[i]:
                near.add(l)
            else:
                tv = sum(abs(x-y) for x, y in zip(rows[i], rows[l], strict=True))/2
                assert tv >= (1-F(1, 9))*e[i]/2
        assert i in near
        arrows.append(near)
    assert any((i in arrows[j]) != (j in arrows[i]) for i, j in product(range(n), repeat=2))
    weights = normalize([1+j % 3 for j in range(n)])
    m = 3
    coverage = F(0)
    for sample in product(range(n), repeat=m):
        w = math.prod(weights[j] for j in sample)
        coverage += w*sum(weights[i] for i in range(n) if arrows[i].intersection(sample))
    u = [sum(weights[j] for j in near) for near in arrows]
    assert coverage == sum(w*(1-(1-a)**m) for w, a in zip(weights, u, strict=True))
    assert all(1-(1-a)**m >= m*a/(1+m*a) for a in u)
    assert all(1-(1-a)**m >= F(1, 2) for a in u if a >= F(1, m))
    # 另外检验抽样去冲突的量级，取一个有向圆环，正流标号等权。
    for m in (64, 144, 256, 400):
        n = 3*m
        count = math.isqrt(m)//4
        assert count*(count-1)*F(2, m) < 1
        selected = tuple(2*i for i in range(count))
        assert all(i != j and (j-i) % n != 1 for i, j in permutations(selected, 2))
    print('ESI48–53', 'asymmetric arrows, weighted coverage, sparse directed avoidance')



def tilt_checks():
    """ESI67–71。真实对称正核，有独立片与相关片两种情形。"""
    rng = np.random.default_rng(198)
    count = 0
    for n, base in product((3, 7), (0., 0.0625, 0.125)):
        f = rng.uniform(0.2, 1., n)
        f /= np.linalg.norm(f)
        pi = f*f
        proj = np.outer(f, f)
        w = proj + base*(np.eye(n)-proj)
        assert np.min(w) >= 0 and np.allclose(w@f, f)
        for _ in range(18):
            stat = rng.uniform(-1., 1., n)
            centered = stat-pi@stat
            var = pi@(centered**2)
            for u in (-1/16., -1/80., 1/32., 1/16.):
                z = abs(u)*math.sqrt(var)
                j = np.diag(np.exp(u*centered))
                assert f@j@f <= 1+2*z*z+1e-14
                assert np.linalg.norm((j-np.eye(n))@f) <= 2*z+1e-14
                major = np.array([[1+2*z*z, 2*z], [2*z, 0.25]])
                assert op(major) <= 1+10*z*z
                assert op(w@j) <= 1+10*z*z+1e-13
                # 两端各留一步。比较独立端片补桥与开核夹端列。
                for half in (1, 2, 5):
                    kernel = np.linalg.matrix_power(w@j@w, 2*half)
                    total = np.linalg.matrix_power(w, 4*half)
                    open_integral = f@kernel@f
                    bridge_integral = pi@(kernel/total)@pi
                    err = math.exp(4*half*abs(u))*float(f@np.abs(total-proj)@f)
                    assert abs(open_integral-bridge_integral) <= err+5e-14
                    assert open_integral <= math.exp(20*half*u*u*var)+1e-13
                    count += 1
    print('ESI67–71', count, 'open tilts and endpoint bridge moments')


def near_rows():
    """判别统计量、三角传递与联合律大似然比集。平方 Hellinger 取无 1/2 归一。"""
    rows = [np.array([i, 12-i, 0.], dtype=float)/12 for i in range(13)]
    rows += [np.array([0., 0., 1.]), np.array([1., 2., 3.])/6]
    count = 0
    for p, q in permutations(rows, 2):
        h2 = hs2(np.sqrt(p)-np.sqrt(q))
        stat = np.divide(p-q, p+q, out=np.zeros_like(p), where=p+q > 0)
        b = float((p-q)@stat)
        assert h2-1e-14 <= b <= 2*h2+1e-14
        for delta in (0., 1.e-5, 3.e-4):
            test = (1-delta)*p+delta*q
            r = np.linalg.norm(np.sqrt(p)-np.sqrt(test))
            if 16*r <= math.sqrt(b):
                assert abs((p-test)@stat) <= b/4+1e-14
                assert test@(stat**2) <= 2*b+1e-14
                assert (test-(p+q)/2)@stat >= b/4-1e-14
                count += 1
    ratios = 0
    for p, q in product((np.asarray(v, dtype=float).reshape(2, 2)
                         for v in product((1, 3, 60), repeat=4)), repeat=2):
        p = p/p.sum()
        q = q/q.sum()
        rp, rq = p.sum(axis=1, keepdims=True), q.sum(axis=1, keepdims=True)
        for a in (2, 5):
            exceed = float(p[p/rp > a*a*q/rq].sum())
            joint = float(p[p > a*q].sum())
            h2 = hs2(np.sqrt(p)-np.sqrt(q))
            assert exceed <= joint+1/a+1e-13
            assert joint*(1-1/math.sqrt(a))**2 <= h2+1e-13
            ratios += 1
    print('ESI72–83', count, 'nearby tests,', ratios, 'conditional to joint density comparisons')


def sequential_blocks():
    """联合混合的条件核先算。更新仅用之前完整块的薄片频数。"""
    nrows, alphabet, blocks = 5, 4, 3
    rows = [normalize([25*int(j == i)+1+(j+2*i) % 3 for j in range(alphabet)])
            for i in range(nrows)]
    scale = F(2)
    hist = 0
    hits = 0
    for path in product(range(alphabet), repeat=2*blocks):
        weights = [F(1, nrows)]*nrows
        for k in range(blocks):
            mixture = [sum(w*r[j] for w, r in zip(weights, rows, strict=True))
                       for j in range(alphabet)]
            assert sum(mixture) == 1
            groups = [normalize(mixture[j:j+2]) for j in (0, 2)]
            assert all(sum(g) == 1 for g in groups)
            for j in range(alphabet):
                assert sum(w for w, row in zip(weights, rows, strict=True)
                           if row[j] > scale*mixture[j]) <= 1/scale
            freq = [F(sum(row[j] > scale*mixture[j] for j in path[2*k:2*k+2]), 2)
                    for row in rows]
            hits += sum(v > 0 for v in freq)
            num = [w*(1+scale*v) for w, v in zip(weights, freq, strict=True)]
            assert 1 <= sum(num) <= 2
            nxt = normalize(num)
            assert all(w*(1+scale*v) <= 2*q for w, v, q in zip(weights, freq, nxt, strict=True))
            weights = nxt
            hist += 1
    assert hits
    for r in range(1, 50):
        n = 2*r
        upper = 2**n*F(1, 100)**r
        assert upper == F(1, 25)**r
        assert sum(math.comb(n, k)*F(1, 100)**k*F(99, 100)**(n-k)
                   for k in range(r, n+1)) <= upper
    # 各幂次按 U 的六次幂取整数进行交界核对。
    for j in range(2, 30):
        u = j**6
        high = j**27
        h = j**9
        assert high == h**3 and high == u*h*u**2
        assert F(1, u*h)**2 == F(1, u**5)
    print('ESI84–93', hist, 'block updates with', hits, 'positive frequencies, 49 block tails')


def physical_controls():
    coth = lambda x: 1/math.tanh(x)
    u, v = coth(math.pi/32), coth(3*math.pi/32)
    a = 4*u*v/(u+v)**2
    assert math.isclose(a, 0.759396, abs_tol=1e-6)
    assert math.isclose(a**3, 0.437930, abs_tol=1e-6)
    assert F(4, 3)**3 == F(64, 27) and 2-40*F(1, 20) == 0
    for p, q, x, y in product(range(1, 5), repeat=4):
        assert (p*x+q*y)*(p*x**3+q*y**3)-(p*x*x+q*y*y)**2 == p*q*x*y*(x-y)**2
    E = lambda n, N: 2*n*math.asinh(math.sin(math.pi/N))
    assert abs(E(100000, 100000)-2*math.pi) < 1e-7
    assert 2*E(100000, 100000) < 32 and E(1000, 100000000) < 1e-4
    assert 4*math.sin(math.pi/1000000)**2*math.log(1000000) < 1e-8
    for size in (16, 32, 100):
        j = np.arange(size)
        for f in (1, 2, 3, size//4):
            wave = 2*math.pi*f*j/size
            assert np.allclose(np.sin(wave)**2+np.cos(wave)**2, 1)
            assert math.isclose(np.sum((np.roll(np.sin(wave), 1)-np.sin(wave))**2)/(size/2),
                                4*math.sin(math.pi*f/size)**2, rel_tol=1e-12)
    assert math.isclose(8*math.sin(math.pi/4)**2, 4.)
    print('thermal checks', f'{a:.6f}', f'{a**3:.6f}', '64/27, two-level identities 256')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean', action='store_true')
    options = parser.parse_args()
    manuscript()
    collars()
    adaptive_lists()
    exact_words()
    padding()
    report_kernel()
    verify_graph()
    small_shift_chain()
    trace_directions()
    packing()
    online()
    tilt_checks()
    near_rows()
    sequential_blocks()
    physical_controls()
    if options.lean:
        lean()
    print('ESI checks pass')


if __name__ == '__main__':
    main()
