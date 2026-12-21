"""EPK201 离线交叉核算。有限例只核代数与组装，不采样生产史。"""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
import math
import os
from pathlib import Path
import re
import subprocess

os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent
THEOREMS = 132
EQUATIONS = 125


def manuscript():
    src = (HERE / 'README.md').read_text()
    nums = re.findall(r'\\tag\{EPK(\d+)\}', src)
    assert nums == [str(i) for i in range(1, EQUATIONS + 1)], nums
    refs = re.findall(r'\]\(([^()]+)\)', src)
    assert all(link.startswith(('../', './')) and (HERE / link).is_file() for link in refs)
    assert src.count(r'\[') == src.count(r'\]') >= len(nums)
    assert src.count(r'\(') == src.count(r'\)')
    for env in ('aligned', 'gathered', 'split', 'array', 'pmatrix'):
        assert src.count(r'\begin{'+env+'}') == src.count(r'\end{'+env+'}')
    assert not re.search(r'[\x00-\x09\x0b-\x1f]', src)
    assert f'{THEOREMS} 条定理' in src
    print('EPK', len(nums), 'ordered equations,', len(refs), 'local links')


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert any('mathlib' in path.parts for path in libs)
    target = HERE / 'Audit.lean'
    src = target.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    assert len(names) == len(set(names)) == THEOREMS
    result = subprocess.run(
        ['elan', 'run', release, 'lean', '-j1', '-DwarningAsError=true', str(target)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    out = re.findall(r"'Packet201\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    out += [(name, '') for name in re.findall(
        r"'Packet201\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in out) == sorted(names)
    for name, deps in out:
        assert not deps or set(deps.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean', len(names), release, 'single thread, warnings fatal, standard axioms')


def close(x, y, tol=3e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def normalize(x):
    z = sum(x.values())
    assert z > 0
    return {k: F(v, z) for k, v in x.items()}


def project(table, keys):
    dist = defaultdict(F)
    for atom, p in table.items():
        dist[tuple(atom[k] for k in keys)] += p
    return dict(dist)


def marginal(table):
    @lru_cache(maxsize=None)
    def entries(keys):
        return project(table, keys)

    def mass(atom, keys):
        idx = tuple(sorted(keys))
        return entries(idx)[tuple(atom[j] for j in idx)]
    return mass


def odds(mass, atom, a, b, c=()):
    return mass(atom, a+b+c)*mass(atom, c)/(mass(atom, a+c)*mass(atom, b+c))


def heat():
    """开弧读数可见于两侧。直接展开实谱中的有符号列。"""
    v = np.array([[11, 2, 5, 1], [2, 12, 3, 2], [5, 3, 14, 2], [1, 2, 2, 10]], float)/19
    eig, basis = np.linalg.eigh(v)
    assert np.all(eig > 0)
    gap, arc = 4, 3
    area = np.linalg.matrix_power(v, arc)
    free = np.linalg.matrix_power(v, gap)
    z = np.trace(np.linalg.matrix_power(v, 2*(gap+arc)))
    rng = np.random.default_rng(201)
    side = rng.uniform(.01, 1, (2, 2, 4, 4))
    side *= (area/side.sum(axis=(0, 1)))[None, None]
    q = np.einsum('ijxy,yz,klzw,wx->ijkl', side, free, side, free)/z
    close(q.sum(), 1)
    im = q*q.sum(axis=(1, 3), keepdims=True)/(q.sum(axis=1, keepdims=True)*q.sum(axis=3, keepdims=True))
    root_moment = (q*np.sqrt(im)).sum()
    bound, signed, negative = 0., np.zeros_like(q), 0
    for j, k in product(range(4), repeat=2):
        mat1 = np.einsum('a,ijab,b->ij', basis[:, j], side, basis[:, k])
        mat2 = np.einsum('a,ijab,b->ij', basis[:, k], side, basis[:, j])
        c = (eig[j]*eig[k])**gap/z
        term = c*mat1[:, :, None, None]*mat2[None, None]
        negative += np.sum(term < 0)
        signed += term
        norm = np.linalg.norm(area, 2)
        assert max(abs(mat1).sum(), abs(mat2).sum()) <= norm+1e-10
        bound += math.sqrt(c*abs(mat1).sum()*abs(mat2).sum())
    close(signed, q)
    assert negative > 0 and 1 <= root_moment <= bound
    assert bound <= z**(-.5)*norm*(eig**(gap/2)).sum()**2 + 1e-10
    for m in (1, 2, 11, 37, 101):
        assert (eig**m).sum() <= eig.max()**(m-1)*eig.sum()+1e-14
    for eigen in ([F(3, 2), F(2, 3), F(7, 10)], [F(1, 2), F(1), F(2)]):
        roots = [sum(x**j for x in eigen) for j in (2, 3, 4)]
        assert roots[0]-2*roots[1]+roots[2] == sum(x*x*(x-1)**2 for x in eigen)
    print('heat, conditioned signed sum,', negative, 'negative entries, moment', f'{root_moment:.8f}')


def alternate():
    """两块首尾共片，单块非对称读法，真实分母与相反顺序。"""
    states = range(2)
    transfer = ((F(7, 10), F(1, 5)), (F(1, 5), F(2, 5)))
    f = (F(3, 5), F(4, 5))
    assert sum(x*x for x in f) == 1

    def middle(a, b, c):
        t = (1+7*a+2*b+a*b, 10-4*a-b)
        return transfer[a][b]*F(t[c], sum(t))

    def block(x, a, b, c, y):
        return transfer[x][a]*middle(a, b, c)*transfer[b][y]

    def penalty(x, a, b, c, y):
        return max(1, transfer[x][a]/(f[x]*f[a]))*max(1, transfer[b][y]/(f[b]*f[y]))

    rows = list(product(states, repeat=5))
    joint = {w: block(*w)*f[w[0]]*f[w[-1]] for w in rows}
    n3 = sum(joint.values())
    gamma = normalize(joint)
    m1 = marginal(gamma)
    n1 = sum(f[a]*middle(a, b, c)*f[b] for a, b, c in product(states, repeat=3))
    rho = {(a, b, c): f[a]*middle(a, b, c)*f[b]/n1 for a, b, c in product(states, repeat=3)}
    raw, prior, hs, local = {}, {}, {}, {}
    for w in product(states, repeat=8):
        x, a, b, c, y, u, v, h = w
        first, second = (x, a, b, c, y), (x, u, v, h, y)
        raw[w] = block(*first)*block(*second)
        prior[w] = f[x]**2*f[y]**2*rho[a, b, c]*rho[u, v, h]
        hs[w] = penalty(*first)*penalty(*second)
        local[w] = odds(m1, first, (1,), (2,), (0, 3, 4))*odds(m1, second, (1,), (2,), (0, 3, 4))
        assert raw[w] <= n1*n1*prior[w]*hs[w]
    z = sum(raw.values())
    assert sum(prior.values()) == 1
    real = normalize(raw)
    mp, mq = marginal(real), marginal(prior)
    a, b, c, d = (1, 5), (2, 6), (3, 7), (0, 4)
    positive = (a+b+c+d, c+d, a+c, b+c)
    negative = (a+c+d, b+c+d, a+b+c, c)

    def ratio(w, keys):
        return mp(w, keys)/mq(w, keys)

    bare = {}
    for w in raw:
        bare[w] = odds(mp, w, a, b, c)
        assert odds(mp, w, a, b, c+d) == local[w]
        assert local[w]/bare[w] == math.prod(ratio(w, k) for k in positive)/math.prod(
            ratio(w, k) for k in negative)
    for k in positive+negative:
        assert sum(real[w]*ratio(w, k)/hs[w] for w in real) <= n1*n1/z
        assert sum(real[w]/ratio(w, k) for w in real) == 1
    mat = np.zeros((2, 2))
    for w in rows:
        value = float(odds(m1, w, (1,), (2,), (0, 3, 4))/penalty(*w)**4)**.1
        mat[w[0], w[4]] += float(block(*w))*value
    assert not np.allclose(mat, mat.T)
    base = float(n3)*sum(float(gamma[w])*
                         float(odds(m1, w, (1,), (2,), (0, 3, 4))/penalty(*w)**4)**.1 for w in rows)
    close(np.asarray(f, float)@mat@np.asarray(f, float), base)
    middle_value = sum(float(raw[w])*float(local[w]/hs[w]**4)**.1 for w in raw)
    close(middle_value, np.trace(mat@mat.T))
    pressure = sum(float(real[w])*math.sqrt(float(bare[w])) for w in raw)
    final = float(z)*float(n1*n1/z)**.4*pressure**.2
    assert base**2 <= middle_value <= final
    for n in (2, 4, 10, 26):
        assert np.trace(np.linalg.matrix_power(mat@mat.T, n//2)) >= base**n
    # 非对称核一般不能直接取其幂迹。
    sharp = np.array([[0., 1.], [.01, 0.]])
    h = np.ones(2)/math.sqrt(2)
    assert np.trace(sharp@sharp) < (h@sharp@h)**2 < np.trace(sharp@sharp.T)
    print('shared slices,', len(raw), 'rational atoms, alternate trace and all eight projections')


def support_and_masks():
    """含零集的上底与实测号分块。"""
    v = np.array([[8, 1, 2], [1, 7, 2], [2, 2, 6]], float)/12
    s = range(3)
    f = np.array([.6, .8, 0.])
    w = [(q, math.prod(v[x, y] for x, y in zip(q, q[1:]))) for q in product(s, repeat=4)]
    z = f@np.linalg.matrix_power(v, 3)@f
    n = f@v@f
    open_law = {q: p*f[q[0]]*f[q[-1]]/z for q, p in w}
    close(sum(open_law.values()), 1.)
    compared, outside = 0, 0.
    for (x, a, b, y), p in open_law.items():
        if not all(f[j] for j in (x, a, b, y)):
            outside += p
            continue
        prior = f[x]**2*f[y]**2*f[a]*v[a, b]*f[b]/n
        close(p/prior, n/z*v[x, a]*v[b, y]/(f[x]*f[y]*f[a]*f[b]))
        compared += 1
    assert outside > 0
    kernels = []
    for i in (0, 1):
        k = np.zeros_like(v)
        for (x, a, b, y), p in w:
            if (x+y) % 2 == i and (a != b or x == y):
                k[x, y] += p
        close(k, k.T)
        assert np.trace(np.linalg.matrix_power(k, 8)) >= (f@k@f)**8
        kernels.append(k)
    assert sum(np.trace(np.linalg.matrix_power(k, 8)) for k in kernels) <= np.trace(
        np.linalg.matrix_power(v, 24))
    print('zero support', compared, 'interior atoms, outside mass', f'{outside:.6g}', 'and two disjoint masks')


def rail_chain():
    """带噪偶校验给出任意缺一低而全给高，独立非均匀表另核对点态项。"""
    n = 7
    atoms = list(product(range(2), repeat=n))
    parity = normalize({x: (127 if sum(x) % 2 == 0 else 1) for x in atoms})
    pm = marginal(parity)
    general = normalize({x: 1+((sum((j+1)*(v+1) for j, v in enumerate(x))**2+
                                  7*x[0]*x[-1]+5*x[3]) % 19) for x in atoms})
    gm = marginal(general)
    allkeys = tuple(range(n))
    also = tuple(range(1, n-1))
    q = [(F(j+2, 17), F(15-j, 17)) for j in allkeys]
    candidate = {x: math.prod(q[j][x[j]] for j in allkeys) for x in atoms}
    dual = {}
    count = 0
    for x in atoms:
        for r, s in combinations(allkeys, 2):
            rest = tuple(j for j in allkeys if j not in (r, s))
            assert odds(pm, x, (r,), (s,), rest) == parity[x]*2**n
            for k in range(r+1, s):
                assert odds(pm, x, (r,), (s,), tuple(j for j in rest if j != k)) == 1
                count += 1
        for r in also:
            h = tuple(j for j in also if j != r)
            assert odds(gm, x, (0,), (n-1,), also) == (
                odds(gm, x, (0,), (n-1,), h)*odds(gm, x, (r,), (n-1,), h+(0,))/
                odds(gm, x, (r,), (n-1,), h))
        for mass in (gm, pm):
            dt = math.prod(mass(x, allkeys)/mass(x, allkeys[:j]+allkeys[j+1:]) for j in allkeys)/mass(x, allkeys)
            chain = math.prod(odds(mass, x, (j,), allkeys[j+1:], allkeys[:j]) for j in allkeys)
            assert dt == chain
        dual[x] = chain
        assert dual[x] == (parity[x]*2**n)**(n-1)
    for c in (F(1, 10000), F(1, 3), F(1), F(5), F(100)):
        for t in (F(1, 2), F(2), F(8), F(30), F(50)):
            mass = sum(min(parity[x], c*candidate[x]) for x in atoms if dual[x] >= t)
            assert mass**(n+1)*t <= (n+1)**(n+1)*c**n
    print('rail identities,', count, 'omissions, 25 product-overlap checks')


def six_tubes():
    """六条开带，两侧权均不可逐带分离。独立复算真条件与置换。"""
    words = np.asarray(list(product(range(2), repeat=6)), int)
    n = len(words)
    t = np.arange(n)
    u = (t**2+3*t+1) % 13 + 2
    v = (2*t**2+t+2) % 11 + 1
    weights = np.array([[[7+i, 1+i % 2], [2, 6+2*i]] for i in range(6)], dtype=float)
    factors = np.array([k[words[:, i, None], words[None, :, i]] for i, k in enumerate(weights)])
    joint = u[:, None]*v[None, :]*factors.prod(axis=0)
    joint /= joint.sum()
    independent = joint.sum(axis=0)[None, :]*joint.sum(axis=1)[:, None]
    info = np.log(joint/independent)
    root = np.sqrt(joint)
    sv = np.linalg.svd(root, compute_uv=False)
    purity = np.sum(sv**4)
    close(purity, np.trace((root@root.T)@(root@root.T)))
    entropy = 2*np.sum((joint-independent)*info)
    mean_log = affinity = bounded = 0.
    # 首端一行固定，另三端全取。64^4 个配对逐项计权。
    for i in range(n):
        original = joint[i, :, None, None]*joint[None, :, :]
        crossed = joint[i, None, None, :]*joint.T[:, :, None]
        metric = np.log(original/crossed)
        mean_log += np.sum(original*metric)
        affinity += np.sqrt(original*crossed).sum()
        bounded += np.sum(original/np.cosh(metric/2))
        if i % 8 == 0:
            total = np.zeros_like(original)
            for k in factors:
                total += np.log(k[i, :, None, None]*k[None, :, :]/(k[i, None, None, :]*k.T[:, :, None]))
            close(total, metric)
    close(mean_log, entropy)
    close(affinity, purity)
    close(bounded, purity)
    for d in (.2, .5, .7, 1., 1.5):
        bad = np.sum(joint[info < 4*d])
        for j in (1, 2, 3, 8):
            assert np.linalg.norm(sv[:j]) <= math.sqrt(bad)+math.sqrt(j)*math.exp(-2*d)
        assert mean_log >= 8*d*(1-bad)-2
    # 六张秩二表的逐元积可恰达秩 64。相位可改变，严格占优保留。
    dense = np.array([np.where(words[:, j, None] == words[None, :, j], 1., 1e-8) for j in range(6)])
    assert math.prod(np.linalg.matrix_rank(t) for t in dense) == np.linalg.matrix_rank(dense.prod(axis=0)) == n
    rng = np.random.default_rng(201)
    complex_factors = dense*np.exp(.1*np.cos(rng.normal(size=dense.shape))+1j*rng.normal(size=dense.shape))
    product_matrix = np.prod(complex_factors, axis=0)
    assert (2*abs(np.diag(product_matrix)) > abs(product_matrix).sum(axis=1)).all()
    assert np.linalg.matrix_rank(product_matrix) == n
    print('six coupled tubes,', n**4, 'crosses, fidelity', f'{purity:.8f}', 'joint rank', n)


def convolution():
    """枚举 S3 的有序积和不同单位积路径的第一处分歧。"""
    group = tuple(permutations(range(3)))
    def multiply(a, b):
        return group.index(tuple(group[a][j] for j in group[b]))
    table = [[multiply(a, b) for b in range(6)] for a in range(6)]
    assert table[1][2] != table[2][1]

    def endpoint(w):
        h = 0
        for a in w:
            h = table[a][h]
        return h

    weights = [[1+(j*j+2*j*i+3*i*i+5*i) % 7 for j in range(6)] for i in range(4)]
    weights[2][0] = 0
    path_weights = {}
    current, squares = [1]+[0]*5, [1]+[0]*5
    for i, row in enumerate(weights):
        p, q = [0]*6, [0]*6
        for a, b in product(range(6), repeat=2):
            p[table[a][b]] += row[a]*current[b]
            q[table[a][b]] += row[a]**2*squares[b]
        current, squares = p, q
        for h in range(6):
            assert current[h]**2-squares[h] <= (sum(current)-current[h])**2
    for w in product(range(6), repeat=len(weights)):
        path_weights[w] = math.prod(weights[j][a] for j, a in enumerate(w))
    unit = [w for w in path_weights if endpoint(w) == 0]
    seen = set()
    for a in unit:
        for b in unit:
            if a == b:
                continue
            k = next(i for i in range(len(a)) if a[i] != b[i])
            x = a[:k]+b[k:k+1]+a[k+1:]
            y = b[:k]+a[k:k+1]+b[k+1:]
            assert endpoint(x) and endpoint(y) and (x, y) not in seen
            assert path_weights[a]*path_weights[b] == path_weights[x]*path_weights[y]
            seen.add((x, y))
    z = sum(path_weights.values())
    e = sum(path_weights[w] for w in unit)
    assert e == current[0] and z == sum(current)
    assert squares[0] == sum(path_weights[w]**2 for w in unit)
    defect = sum(F(path_weights[w], e)*(1-F(path_weights[w], z)) for w in unit)
    assert defect <= F(z-e, e)
    print('S3 convolution,', len(seen), 'injections with zero allowed')


def permutations_on_bridges():
    """固定真实两端，按直配条件桥穷举内部标号，核对 EPK58–59。"""
    count = 0
    for n, q in ((2, 2), (2, 3), (2, 5), (3, 2), (3, 3)):
        states = range(n)
        group = tuple(permutations(states))
        mark = list(product(states, repeat=n))
        x, y = tuple(states), tuple(reversed(list(states)))
        matrices = [np.asarray([[1+3*(i == j)+(i*j+(r+1)*i+j+r) % 4
                         for j in states] for i in states], dtype=object) for r in range(q)]
        matrices[-1] = matrices[-1][:, ::-1]
        full = np.linalg.multi_dot(matrices) if q > 2 else matrices[0]@matrices[1]

        def terms(a, b, mat):
            val = [math.prod(int(mat[a[j], b[sigma[j]]]) for j in states) for sigma in group]
            return val[0], sum(val)

        @lru_cache(maxsize=None)
        def local(i, a, b):
            return terms(a, b, matrices[i])

        base, total = terms(x, y, full)
        sums, defect = 0, F(0)
        thresholds = {t: 0 for t in (F(1, 10), F(1), F(4), F(13))}
        for path in product(mark, repeat=q-1):
            path = (x,)+path+(y,)
            values = [local(i, path[i], path[i+1]) for i in range(q)]
            rho = math.prod(w for w, _ in values)
            prob = math.prod(F(w, z) for w, z in values)
            excess = sum(F(z-w, w) for w, z in values)
            sums += rho
            defect += rho*(1-prob)
            assert 1-prob >= excess/(1+excess)
            for t in thresholds:
                thresholds[t] += rho*(excess > t)
            count += 1
        assert sums == base and defect <= total-base
        for t, mass in thresholds.items():
            assert mass <= (1+1/t)*(total-base)
    print('permutation bridges,', count, 'exact intermediate tables, five schedules')


def raw_bonds():
    """原步上的积分与换配先后，保留未给连接键。"""
    states = range(3)
    def weight(a, b, k):
        return 1+(a+1)*(k+1)+(a*b+k*k*b+3*b) % 11
    def kernel(a, b):
        return sum(weight(a, b, k) for k in states)
    for a, b, c, d in product(states, repeat=4):
        z = kernel(a, b)*kernel(c, d)
        ratio = F(kernel(a, d)*kernel(c, b), z)
        mean = sum(F(weight(a, b, k)*weight(c, d, l), z)*
                   F(weight(a, d, k)*weight(c, b, l), weight(a, b, k)*weight(c, d, l))
                   for k, l in product(states, repeat=2))
        assert mean == ratio
    # 与单次直配读数相关的行列正因子应当完全约去。
    for a, b, c, d in product(states, repeat=4):
        scaled = lambda u, v: (u+3)*kernel(u, v)*(4-v)
        assert F(scaled(a, b)*scaled(c, d), scaled(a, d)*scaled(c, b)) == F(
            kernel(a, b)*kernel(c, d), kernel(a, d)*kernel(c, b))
    print('81 exact hidden-step averages, 81 pairs of scaling cancellations')


def anchored_chain():
    """直接解逐格 Schur 补，检验双曲端点公式和任意半正外端耦合。"""
    examples, records = [], 0
    for n, r, j, ky, kz in product((3, 6, 11), (1, 4, 15, 30), (1, 2), (0, 3), (0, 1)):
        length = 64
        m = 2*math.sin(math.pi*j/(2*n))
        kp = 4*(math.sin(math.pi*ky/length)**2+math.sin(math.pi*kz/length)**2)
        mu = m*m+kp
        gamma = 2*math.asinh(math.sqrt(mu)/2)
        theta = 1/math.cosh(r*gamma)
        for c in (1., m*m/mu):
            d = c*math.sinh(gamma)/math.tanh(r*gamma)
            lap = np.diag([1+mu/2]+[2+mu]*(r-1)+[1+mu/2])
            lap -= np.diag([1.]*r, -1)+np.diag([1.]*r, 1)
            lap *= c
            boundary = [0, r]
            interior = list(range(1, r))
            end = lap[np.ix_(boundary, boundary)]
            if interior:
                mix = lap[np.ix_(boundary, interior)]
                end -= mix@np.linalg.solve(lap[np.ix_(interior, interior)], mix.T)
            close(end, np.array([[d, -d*theta], [-d*theta, d]]))
            records += 1
            if r == 15 and j == 1:
                examples.append((d, theta))
    rng = np.random.default_rng(109)
    D = np.array([v[0] for v in examples])
    th = np.array([v[1] for v in examples])
    n = len(D)
    for _ in range(20):
        ext = [rng.normal(size=(n, n//2)) for _ in range(2)]
        a, b = [np.diag(D)+v@v.T for v in ext]
        joint = np.block([[a, -np.diag(D*th)], [-np.diag(D*th), b]])
        covariance = np.linalg.inv(joint)
        scale = np.sqrt(np.tile(D, 2))
        normalized = covariance*scale[None, :]*scale[:, None]
        assert np.linalg.eigvalsh(normalized)[-1] <= 1/(1-th.max())+1e-9
        # 高斯两份的平均换配比，按 EPK68 的两个 KL 或直接用差分。
        literal = 2*np.dot(th, np.diag(normalized[:n, n:]))
        product_cov = covariance.copy()
        product_cov[:n, n:] = product_cov[n:, :n] = 0
        different = np.trace(joint@product_cov+np.linalg.solve(product_cov, covariance))-4*n
        close(literal, different)
        assert literal <= 2*th.sum()/(1-th.max())
    print('anchored chain,', records, 'Schur complements and 20 coupled exteriors')


def one_tube():
    """真实条件桥先归一。六条外端耦合时，低秩表须共同代回同一联合。"""
    words = np.array(list(product(range(2), repeat=6)), int)
    rng = np.random.default_rng(5201)
    sides = [1+(words@np.arange(k, k+6))**2 for k in (1, 7)]
    parent = np.outer(*sides).astype(float)
    candidates = []
    for j in range(6):
        left = np.array([[5+j, 1], [2, 6.]])
        mid = np.array([[2*j+7, 2], [1, 5+j]])
        right = np.array([[4, 1], [1, 7.]])
        a = left@mid@right
        row = np.outer([1+j, 3], [2, 9-j])
        w = (left@row@right)/a
        for x, y in product(range(2), repeat=2):
            true = np.outer(left[x], right[:, y])*mid/a[x, y]
            close(true.sum(), 1.)
            close((true*(row/mid)).sum(), w[x, y])
        xs = words[:, j, None], words[None, :, j]
        parent *= a[xs]
        candidates.append(w[xs])
    p = parent/parent.sum()
    q = p.copy()
    for w in candidates:
        moment = np.sum(p*w**6)**(1/6)
        q *= w/moment
    assert q.sum() <= 1
    assert np.linalg.matrix_rank(q) == 1
    qprod = q.sum(axis=0)[None, :]*q.sum(axis=1)[:, None]
    close((q*q/qprod).sum(), 1)
    pprod = p.sum(axis=0)[None, :]*p.sum(axis=1)[:, None]
    for d in (.05, .12, .3, 1., 2.):
        region = p >= math.exp(4*d)*pprod
        assert np.sqrt(p*q)[region].sum() <= (1+math.sqrt(2))*math.exp(-d/2)
    # 对两端的不同外事件，逐个核对近极大凸组合给出的统一一阶约束。
    count = 0
    for seed in range(32):
        prob = rng.random(11)
        prob /= prob.sum()
        x, y = rng.random((2, 11))**4
        for arr in (x, y):
            arr /= np.dot(prob, arr**12)**(1/12)
        lam = math.exp(-(20+seed)/20)
        lo, hi = 0., 1.
        for _ in range(60):
            t = (lo+hi)/2
            if np.dot(prob, (x-y)/(lam+t*x+(1-t)*y)) > 0:
                lo = t
            else:
                hi = t
        g = lo*x+(1-lo)*y
        mask = g <= lam
        for b in (x, y):
            t = lam**2/4
            diff = np.dot(prob, np.log(lam+g+t*(b-g))-np.log(lam+g))
            slope = np.dot(prob, (b-g)/(lam+g))
            assert diff <= 1e-12 and diff + 1e-12 >= t*slope - 2*t*t/(lam*lam)
            assert np.dot(prob, b/(lam+g)) <= 1+1e-11
            assert np.dot(prob[mask], b[mask]) <= 4*lam
            assert np.dot(prob[mask], b[mask]**2) <= (4*lam)**(10/11)
            count += 1
    # 同一估计可在高信息参数下不枚举巨表，取六份独立的对角加正常数模型。
    # n 个状态。两类配对按等/异字汇总，预选秩一常数核。
    n = 10**60
    diff = F(1, n**2)
    z = 1+(n-1)*diff
    pd = F(1, z)
    d = 100.
    assert 6*math.log(n*float(pd)) > 4*d and pd**6 > F(999999, 10**6)
    n6 = (1+(n-1)*diff**(-5))/z
    assert (4**(10/11)*math.exp(-d/22)) < 1/20
    assert F(1, n6) < F(1, 100**6)
    print('one-tube normalized product,', count, 'potential tests, compressed large diagonal example')


def sixth_moment():
    """六份耦合的严格正表，先求有限表再核三种聚合配置的通式。"""
    def total(n, p):
        lam = F(1, n*n)
        eps = lam**6/F(n**13)
        free = (1+(n-1)*lam)**5*(1+(n-1)*lam**(1-p))
        fixed = 1+(n-1)*lam**(6-p)
        return (eps**2*n**6+2*eps*(1-eps)*n)*free+(1-eps)**2*n*fixed
    n = 2
    lam, eps = F(1, 4), F(1, 2**25)
    letters = list(product(range(n), repeat=6))
    for p in (0, 3, 5, 6):
        literal = F(0)
        for u, v in product(letters, repeat=2):
            k = sum(a != b for a, b in zip(u, v))-p*(u[0] != v[0])
            literal += lam**k*(1 if len(set(u)) == 1 else eps)*(1 if len(set(v)) == 1 else eps)
        assert literal == total(n, p)
    for n in (2, 10, 10**2, 10**6, 10**20):
        z = total(n, 0)
        for p in (1, 2, 3, 4, 5):
            lam, eps = F(1, n*n), F(1, n**25)
            moment = total(n, p)/z
            assert 1 <= moment <= 1+n*lam**(6-p)+n**11*eps*lam**(-p)
        assert total(n, 6)/z > F(n, 2)
    print('sixth-moment obstruction, 16384 exact summands and five alphabet sizes')


def expose():
    """任一小图上逐条展开两种单端给法。所有末项分别检验其余核被替换后的秩。"""
    n = 3
    u, v = tuple(range(n)), tuple(range(n, 2*n))
    atoms = list(product(range(2), repeat=2*n))
    sides = {}
    for w in atoms:
        l = 1+(3*w[0]+w[1]+2*w[2])**2
        r = 1+(2*w[3]+5*w[4]+7*w[5])**2
        sides[w] = l*r
    transition = [[[4+j, 1], [2, 9-j]] for j in u]

    def wt(w, active):
        return sides[w]*math.prod(transition[j][w[j]][w[n+j]] if j in active else
                           (1+w[j])*(7-w[n+j]) for j in u)
    p = normalize({w: wt(w, u) for w in atoms})
    mass = marginal(p)
    trees, leaves = 0, 0
    for k in range(n+1):
        for chosen in combinations(u, k):
            endings = set()

            def expand(w, x, y, h, remain):
                direct = odds(mass, w, x, y, h)
                if not remain:
                    endings.add((x, y, h))
                    return direct
                j = remain[0]
                a, b = (j,), (n+j,)
                i0, i1 = tuple(i for i in x if i != j), tuple(i for i in y if i != n+j)
                left = expand(w, i0, y, h+a, remain[1:])
                right = expand(w, x, i1, h+b, remain[1:])
                diag = odds(mass, w, a, b, h)
                both = odds(mass, w, i0, i1, h+a+b)
                assert direct == diag*left*right/both
                return direct

            for w in atoms:
                expand(w, u, v, (), chosen)
                trees += 1
            assert len(endings) == 2**k
            q = normalize({w: wt(w, chosen) for w in atoms})
            marg = marginal(q)
            for x, y, h in endings:
                for w in atoms:
                    assert odds(marg, w, x, y, h) == 1
                leaves += 1
    for k in range(6):
        assert F(15, 4*2**k) >= F(15*(6-k), 128)
    assert F(13, 3072)-F(1, 320) > F(1, 1024)
    assert 2*F(1, 4096)+F(1, 1024) < F(1, 352)
    assert sum(3**j for j in range(6)) == 364
    for n in (16, 32, 64):
        a = np.array([[.2, .1], [.3, .1]])
        f = np.array([.6, .8])
        v = np.linalg.matrix_power(a@a.T, n//16)
        assert f@v@f > (f@a@f)**(n//8)
        keep = np.diag(np.diag(v))
        assert f@keep@f >= f@v@f-np.linalg.norm(v-keep, 'fro')
    print('expose one end,', trees, 'trees,', leaves, 'rank-one terminal checks, masked powers')


def binary_example():
    """严格正的两通道反查。逐点保留小的非主权。"""
    for n in range(2, 6):
        marks = tuple(product(range(n), range(2)))
        words = tuple(product(range(2), repeat=n))
        scale = 2**(3*n)*n**6
        s = n**3
        total, success = 0, 0
        left, right = defaultdict(int), defaultdict(int)
        ap, bq = defaultdict(int), defaultdict(int)
        for a, b in product(words, repeat=2):
            changed = sum(x != y for x, y in zip(a, b)) == 1
            for p, q in product(marks, repeat=2):
                first, second = a[p[0]] == p[1], b[q[0]] != q[1]
                w = (scale if changed else 1)*(scale if p == q else 1)*(s if first else 1)*(s if second else 1)
                total += w
                if changed and p == q and first and second:
                    success += w
                ap[a, p] += w
                bq[b, q] += w
                left[a, b] += w
                right[p, q] += w
        assert success == len(words)*n*(s*scale)**2
        for table in (ap, bq):
            assert max(table.values())*len(words)*len(marks) < 2*total
            assert len(set(table.values())) == 2
            assert sum(table.values()) == total
        x, y = words[0], words[1]
        mark = (n-1, 0)
        ratio = F((s*scale)**2*total, left[x, y]*right[mark, mark])
        assert n < ratio < 2*n
        if n == 5:
            assert F(success, total) > F(9, 10)
    print('two-channel counterexample, exact tables for 2 to 5 bits, max local ratio < 2')


def shortened_walls():
    """在普通 Markov 链上把墙缩短到六种区间，每次重算条件律。"""
    n = 6
    atoms = list(product(range(2), repeat=2*n))
    weights = {}
    for w in atoms:
        trans = math.prod(1+j+3*(w[j] == w[j+1]) for j in range(n-1))
        obs = math.prod(1+2*(w[j] == w[n+j])+(j+1)*w[n+j] for j in range(n))
        weights[w] = trans*obs
    m = marginal(normalize(weights))
    count = 0
    for s, t in combinations(range(1, n-1), 2):
        a, b = (0,), (n-1,)
        x, y = (s,), (t,)
        c, e = tuple(range(n, n+s)), tuple(range(n+t+1, 2*n))
        h = tuple(range(n+s, n+t+1))
        for w in atoms:
            full = odds(m, w, a+c, b+e, h)
            assert full == (odds(m, w, c, e, h)*odds(m, w, a, e, h+c)*
                            odds(m, w, c, b, h+e)*odds(m, w, a, b, h+c+e))
            assert odds(m, w, x, y, h) == (
                full*odds(m, w, x, b+e, h+a+c)*odds(m, w, a+c, y, h+b+e)*
                odds(m, w, x, y, h+a+c+b+e))
            count += 1
    print('shortened walls,', count, 'two-sided decompositions with actual marginals')


def same_channel():
    """三通道的严格正表。前两条偏好相反，首次选择有真实换配而无高边缘信息。"""
    n = 3
    u, v = tuple(range(n)), tuple(range(n, 2*n))
    actions = (((20, 1), (1, 20)), ((1, 20), (20, 1)), ((100, 1), (1, 100)))
    atoms = list(product(range(2), repeat=6))
    def raw(w):
        left, right = (10**9 if w[t] == w[t+1] else 1 for t in (0, 3))
        return left*right*math.prod(a[w[j]][w[n+j]] for j, a in enumerate(actions))
    p = normalize({w: raw(w) for w in atoms})
    mass = marginal(p)

    def partial(j, w, z):
        a = actions[j]
        return F(a[w[j]][w[n+j]]*a[z[j]][z[n+j]], a[w[j]][z[n+j]]*a[z[j]][w[n+j]])

    def conditional(w, h):
        return {z: p[z]/mass(w, h) for z in atoms if all(z[j] == w[j] for j in h)}

    total_pairs = 0
    for choice in product((-1, 0, 1), repeat=n):
        surviving = tuple(j for j in u if choice[j] == -1)
        h = tuple(j+t*n for j, t in enumerate(choice) if t != -1)
        x, y = tuple(j for j in u if j not in h), tuple(j for j in v if j not in h)
        for w in atoms:
            law = conditional(w, h)
            assert sum(law.values()) == 1
            weights = {}
            for z in law:
                first, second = w[:n]+z[n:], z[:n]+w[n:]
                cross = p[w]*p[z]/(p[first]*p[second])
                assert cross == math.prod(partial(j, w, z) for j in surviving)
                weights[z] = odds(mass, first, x, y, h)
                total_pairs += 1
            assert sum(law[z]*weights[z] for z in law) == 1
            if len(surviving) == 1:
                j = surviving[0]
                assert odds(mass, w, x, y, h) == odds(mass, w, (j,), (j+n,), h)

    root, d = (0, 0, 0, 0, 0, 0), .1
    log_odds = lambda a, b, h: math.log(odds(mass, root, a, b, h))
    h = ()
    history = []
    for k in range(n):
        x = tuple(j for j in u if j not in h)
        y = tuple(j for j in v if j not in h)
        assert log_odds(x, y, h) > ((4+2/1024)*2**(-k)-2/1024)*d
        law = conditional(root, h)
        survival = {j: sum(value for z, value in law.items()
                            if math.log(partial(j, root, z)) >= d/10)
                    for j in u if j in x and j+n in y}
        j = next(j for j in survival if survival[j] >= F(1, 7))
        history.append(j)
        if log_odds((j,), (j+n,), h) >= d/1024:
            both = 0
            for z, value in law.items():
                x1, y1 = root[:n]+z[n:], z[:n]+root[n:]
                true_ratio = (mass(root, (j, j+n)+h)*mass(z, (j, j+n)+h)/
                              mass(x1, (j, j+n)+h)/mass(y1, (j, j+n)+h))
                if math.log(partial(j, root, z)) >= d/10 and math.log(true_ratio) >= d/4096:
                    both += value
            assert both > F(1, 10)
            break
        l = log_odds(tuple(t for t in x if t != j), y, h+(j,))
        r = log_odds(x, tuple(t for t in y if t != n+j), h+(n+j,))
        h += (j if l >= r else n+j,)
    else:
        raise AssertionError('must stop at a surviving channel')
    assert history == [0, 2], history
    assert all((4+F(2, 1024))/2**k-F(2, 1024) >= F(15*(6-k), 128) for k in range(6))
    print('same channel,', total_pairs, 'conditional crossed ratios, descent', history)


def insertion():
    """试验重复次数放在真第一根之后，核对一份非正半定差和共同系数上的压缩。"""
    n, m = 35, 18
    rng = np.random.default_rng(123)
    v = np.eye(n, m)+rng.random((n, m))*.0006
    v /= np.linalg.norm(v, axis=0)
    t = np.eye(n)*.995+np.full((n, n), .005/n)
    gram = v.T@v
    defect = (t-np.eye(n))@v
    likelihood = np.empty((2, 2, n, n))
    for k in (0, 1):
        a = rng.uniform(.005, .11, (n, n))
        np.fill_diagonal(a, np.where(np.arange(n) % 2 == k, .32, .09))
        likelihood[k] = [a, a.T]
    weights = np.array([.32, .68])
    single = t*np.tensordot(weights, likelihood[:, 0], axes=1)
    capped = t*np.tensordot(weights, np.minimum(1, 10*likelihood.sum(axis=1)), axes=1)
    repeats = 17
    combined = t*np.tensordot(weights, 1-(1-likelihood).prod(axis=1)**repeats, axes=1)
    averaged = np.tensordot(weights, likelihood, axes=1)
    wrong_order = t*(1-(1-averaged).prod(axis=0)**repeats)
    assert np.linalg.norm(combined-wrong_order) > .0001
    assert not np.allclose(single, single.T)
    close(combined, combined.T)
    close(capped, capped.T)
    assert np.linalg.eigvalsh(t-capped)[0] < 0
    def hs(a):
        return np.sum(a*a)
    for kernel in (single, combined, capped):
        assert np.min(kernel) >= 0 and np.max(kernel-t) <= 1e-14
        assert np.linalg.norm(kernel, 2) <= np.linalg.norm(t, 2)+1e-14
        bk = v.T@kernel@v
        diag = np.diag(bk)
        leakage = bk-np.diag(diag)
        assert hs(leakage) <= 2*hs(gram-np.eye(m))+2*np.linalg.norm(v, 2)**2*hs(defect)
        for eta in (.005, .01, .02):
            rows = []
            for a in (leakage, gram-np.eye(m)):
                _, s, vt = np.linalg.svd(a)
                rows.extend(vt[s > eta])
            if rows:
                _, s, vt = np.linalg.svd(np.asarray(rows), full_matrices=True)
                basis = vt[np.sum(s > 1e-10):].T
            else:
                basis = np.eye(m)
            k = basis.shape[1]
            if k == 0:
                continue
            assert k >= m-(hs(leakage)+hs(gram-np.eye(m)))/eta**2
            vals = np.linalg.eigvalsh(basis.T@gram@basis)
            assert vals[0] >= 1-eta-1e-12 and vals[-1] <= 1+eta+1e-12
            charge = basis.T@(bk+bk.T)@basis/2
            assert np.linalg.eigvalsh(charge)[0] >= diag.min()-eta-1e-12
            limit = (diag.min()-eta)/(1+eta)
            if kernel is single:
                assert np.linalg.svd(kernel, compute_uv=False)[k-1] >= limit-1e-12
                assert np.trace(np.linalg.matrix_power(kernel@kernel.T, 4)) >= k*limit**8
            else:
                assert np.linalg.eigvalsh(kernel)[-k] >= limit-1e-12
                assert np.trace(np.linalg.matrix_power(kernel, 8)) >= k*limit**8
    print('insertion, fixed, repeated and clipped kernels, common frame and trace powers')


def two_signs():
    """横片两个对合。插入核只同中心交换，先取实际零动量后再做等宽比较。"""
    n = 9
    ident = np.eye(4*n)
    flip = np.array([[0., 1.], [1., 0.]])
    h = np.kron(np.kron(np.eye(n), flip), np.eye(2))
    shift = np.kron(np.eye(2*n), flip)
    p0 = (ident+shift)/2
    diagonal = np.repeat([.999]*(n-1)+[.73], 4)
    t = p0@np.diag(diagonal)@p0+np.full_like(ident, 1e-5)
    assert np.linalg.norm(t@h-h@t) < 1e-12
    vals, vecs = np.linalg.eigh(t)
    mask = vals >= math.exp(-.02)
    window = vecs[:, mask]@vecs[:, mask].T
    close(abs(np.trace(window)-2*(n-1)), 0.)
    assert np.linalg.norm((ident-p0)@window) < 1e-12
    rng = np.random.default_rng(204)
    trials = []
    for _ in range(5):
        a = rng.uniform(.985, .998, t.shape)*t
        a = (a+a.T)/2
        b = (a+h@a@h)/2
        assert np.max(b-t) < 0 and np.linalg.norm(b@shift-shift@b) > .00001
        close(b@h, h@b)
        close(window@shift@b@shift@window, window@b@window)
        trials.append(b)
    # 两侧共用的是普通窗。并不把试验后的每一张表同时对角化。
    for sign in (+1, -1):
        e = (ident+sign*h)/2
        p = e@window
        roots, cols = np.linalg.eigh(p)
        basis = cols[:, roots > .5]
        assert basis.shape[1] == n-1
        for b in trials:
            assert np.linalg.norm((ident-p)@b@p) > 1e-7
            assert np.linalg.eigvalsh(basis.T@b@basis)[0] > .98
            for k in (2, 4, 18):
                power = np.linalg.matrix_power(b, k)
                rhs = (np.trace(power)+sign*np.trace(h@power))/2
                close(rhs, np.trace(e@power))
                assert rhs >= (n-1)*(.98)**k
    for f, g in zip(rng.random((20, 6)), rng.random((20, 6))):
        f /= np.linalg.norm(f)
        g /= np.linalg.norm(g)
        assert np.linalg.norm(f-g)**2 <= np.sum((np.outer(f, f)-np.outer(g, g))**2)+1e-12
    print('zero momentum and both signs, 5 noncommuting compressions and 30 twist checks')


def calibration():
    u, v = (1/math.tanh(math.pi*j/32) for j in (1, 3))
    affinity = 4*u*v/(u+v)**2
    assert .759395 < affinity < .759397 and .437929 < affinity**3 < .437931
    assert F(4, 3)**3 == F(64, 27)
    for m, n, a, b in product((1, 3), (2, 7), (F(1), F(2, 3)), (F(1), F(1, 8))):
        x, y, z = (m*a**j+n*b**j for j in range(1, 4))
        assert x*z-y*y == m*n*a*b*(a-b)**2
    energy = lambda n, k: 2*n*math.asinh(math.sin(math.pi/k))
    close(energy(10**6, 10**6), 2*math.pi)
    assert 2*energy(10**6, 10**6) < 32 and energy(10**3, 10**9) < 1e-5
    for l in (16, 32, 128):
        for k in (1, 2, l//4):
            t = 2*math.pi*k*np.arange(l)/l
            ss, cc = np.sin(t), np.cos(t)
            close(ss**2+cc**2, 1.)
            close(np.sum((np.roll(ss, 1)-ss)**2)/np.sum(ss**2), 4*math.sin(math.pi*k/l)**2)
    close(8*math.sin(math.pi/4)**2, 4)
    assert 4*math.sin(math.pi/10**6)**2*math.log(10**6) < 1e-8
    assert 2-40*F(1, 20) == 0
    assert F(2, 3)-F(5, 4)+F(1, 3) == -F(1, 4)
    assert F(2, 3)+F(8, 9)+2 == F(32, 9)
    assert 3*F(8, 9)-F(2, 3) == 2
    assert (F(1, 20)-4*F(1, 100000))/10-F(1, 1000) > F(1, 400)
    print('compact U(1), three colors', f'{affinity:.6f}', f'{affinity**3:.6f}',
          'Maxwell 64/27, frequencies, thresholds')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    manuscript()
    heat()
    alternate()
    support_and_masks()
    rail_chain()
    six_tubes()
    convolution()
    permutations_on_bridges()
    raw_bonds()
    anchored_chain()
    one_tube()
    sixth_moment()
    expose()
    binary_example()
    shortened_walls()
    same_channel()
    insertion()
    two_signs()
    calibration()
    if args.lean:
        lean()
    print('EPK checks pass')


if __name__ == '__main__':
    main()
