"""第 265 轮。离线复算条件分离秩、投影秩、普通迹与有限表。"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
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
        raise RuntimeError('Mathlib cache required for --lean')
    path = here / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Crossbar265\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Crossbar265\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert sorted(name for name, _ in results) == sorted(names)
    assert len(names) == len(set(names)) == 52
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('CBR Lean', len(names), 'OK')


TOL = 2e-9
WORST = 0.
COUNT = 0


def check(x, y, tol=TOL):
    global WORST, COUNT
    a, b = np.asarray(x), np.asarray(y)
    assert np.broadcast_shapes(a.shape, b.shape) in (a.shape, b.shape)
    scale = max(1., float(np.max(np.abs(a))), float(np.max(np.abs(b))))
    error = float(np.max(np.abs(a-b))) / scale
    assert error < tol, (error, a.shape, b.shape)
    WORST = max(WORST, error)
    COUNT += 1


def adj(x):
    return x.conj().T


def norm2(x):
    return np.vdot(x, x).real


def rank(x):
    return int(np.linalg.matrix_rank(x, tol=1e-8))


def support(*ops):
    u, s, _ = np.linalg.svd(np.hstack(ops), full_matrices=False)
    u = u[:, s > 1e-8]
    return u @ adj(u)


def join(*ops):
    return support(*ops)


def meet(*ops):
    eye = np.eye(len(ops[0]))
    return eye - join(*(eye-x for x in ops))


def comm(p, q):
    return p @ q - q @ p


def psd(x):
    check(x, adj(x))
    assert np.linalg.eigvalsh(x)[0] > -TOL


def rand_mat(rng, d):
    shape = (d, d)
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def sqrt_psd(x, inverse=False):
    s, u = np.linalg.eigh(x)
    assert min(s) > -TOL
    if inverse:
        assert min(s) > 1.e-6
        t = 1/np.sqrt(s)
    else:
        t = np.sqrt(np.where(s > 1.e-13, s, 0.))
    return (u*t) @ adj(u)


def random_effects(rng, d, n):
    blocks = [rand_mat(rng, d) for _ in range(n)]
    blocks = [x @ adj(x) for x in blocks]
    z = sqrt_psd(sum(blocks), inverse=True)
    return [z @ x @ z for x in blocks]


def block_diag(blocks):
    result = np.zeros((sum(len(x) for x in blocks),)*2, dtype=complex)
    i = 0
    for x in blocks:
        result[i:i+len(x), i:i+len(x)] = x
        i += len(x)
    return result


def angle_pair(p):
    u = np.sqrt([p, 1-p])
    return np.diag([1., 0.]), np.outer(u, u)


def test_compression():
    """两根混合，四种联合结果。全空间乘积与先压再乘分别计算。"""
    rng = np.random.default_rng(26501)
    samples = roots = mixed = strict = 0
    for _ in range(32):
        allpairs, labels, data = [], [], []
        for b in range(2):
            a, k = map(int, rng.integers([0, 1], [3, 4]))
            here = []
            start = len(labels)
            for name, xy in (('11', (1, 1)), ('10', (1, 0)),
                             ('01', (0, 1)), ('00', (0, 0))):
                count = a if name == '11' else int(rng.integers(1, 4))
                for _ in range(count):
                    here.append([np.array([[bit]]) for bit in xy])
                    labels.append(name)
            for u in rng.uniform(.01, .99, size=k):
                here.append(angle_pair(u))
                labels.extend(['gen']*2)
            allpairs += here
            data.append((slice(start, len(labels)), a, k))
        p, q = (block_diag(seq) for seq in zip(*allpairs))
        d = len(p)
        eye = np.eye(d)
        # 按 00、01、10、11 排列的四个正效应。允许跨热根。
        effects = np.zeros((4, d, d), dtype=complex)
        for name, allowed in (('00', [0, 1, 2, 3]), ('01', [1, 3]),
                              ('10', [2, 3]), ('11', [3]), ('gen', [3])):
            ids = [i for i, t in enumerate(labels) if t == name]
            if not ids:
                continue
            for i, block in zip(allowed, random_effects(rng, len(ids), len(allowed))):
                effects[i][np.ix_(ids, ids)] = block
        check(sum(effects), eye)
        for e in effects:
            check(comm(e, p), 0.)
            check(comm(e, q), 0.)
        # V 为热空间等距嵌入。Rx、Ry 先在四份直和上相乘。
        v = np.vstack([sqrt_psd(e) for e in effects])
        check(adj(v) @ v, eye)
        rx = np.kron(np.diag([0., 0., 1., 1.]), eye)
        ry = np.kron(np.diag([0., 1., 0., 1.]), eye)
        joint = rx @ ry
        check(joint, ry @ rx)
        check(joint @ joint, joint)
        ax = rx @ np.kron(np.eye(4), p)
        ay = ry @ np.kron(np.eye(4), q)
        for op, cut in ((ax, p), (ay, q)):
            check(op @ v, v @ cut)
            for r in (rx, ry, joint):
                check(comm(op, r), 0.)
        x, y, z = (adj(v) @ r @ v for r in (rx, ry, joint))
        check(z, effects[3])
        check(x-z, effects[2])
        check(y-z, effects[1])
        check(eye-x-y+z, effects[0])
        # 一般压缩不对易，联合效应也不能换成压缩乘积。
        assert norm2(comm(x, y)) > 1e-9
        assert norm2(z-x @ y) > 1e-9
        check(x @ p, p)
        check(y @ q, q)
        skew = comm(p, q)
        p0 = meet(p, q)
        w = support(p @ q, q @ p)
        check(w, p0 + support(skew))
        check(joint @ v @ w, v @ w)
        bx, by = support((eye-p) @ q @ p), support((eye-q) @ p @ q)
        check(rx @ v @ bx, v @ bx)
        check(ry @ v @ by, v @ by)
        for effect in (x-p-bx, y-q-by, z-w, x+y-z-join(p, q)):
            psd(effect)
        balance = (x-p)+(y-q)-(z-p0)-(x+y-z-join(p, q))
        check(balance, join(p, q)+p0-p-q)
        assert norm2(balance) > 1.e-9
        exponents = np.zeros(d)
        for (sl, a, k), rate in zip(data, (.1, -.7)):
            exponents[sl] = rate
            check(np.trace(balance[sl, sl]), 0.)
            assert rank(p0[sl, sl]) == a
            assert rank(skew[sl, sl]) == 2*k
            assert rank(w[sl, sl]) == a+2*k
            assert rank(bx[sl, sl]) == rank(by[sl, sl]) == k
            for op, lower in ((x-p, k), (y-q, k), (z, a+2*k)):
                tr = np.trace(op[sl, sl]).real
                assert tr >= lower-TOL
                strict += int(tr > lower+TOL)
            assert 2*norm2(skew[sl, sl]) <= k+TOL
            roots += 1
        for s in (.125, .75, 2.):
            t = np.diag(np.exp(s*exponents))
            assert norm2(comm(x, t)) > 1e-9
            cost = sum(k*t[sl.start, sl.start] for sl, _, k in data)
            assert 2*norm2(skew @ np.sqrt(t)) <= cost+TOL
            for gain in (x-p, y-q):
                assert np.trace(gain @ t).real >= cost-TOL
            mixed += 1
        samples += 1
    return samples, roots, mixed, strict


def cyclic_support(ops, i):
    x = ops[i]
    for _ in range(len(x)+1):
        u = support(x, *(q @ x for q in ops))
        if rank(u) == rank(x):
            for q in ops:
                check(comm(u, q), 0.)
            check(u @ ops[i], ops[i])
            return u
        x = u
    raise AssertionError('维数未稳定')


def test_three_axes():
    rng = np.random.default_rng(26503)
    cases = tested = 0
    # 三条正向量生成全部三维。每个两轴半秩为一，三轴单项新增为二。
    rows = (np.ones((3, 3))-np.eye(3))/math.sqrt(2)
    first = [np.outer(z, z) for z in rows]
    # 三个互不相交的二维块。每块只打开两轴。
    pair = angle_pair(.5)
    second = [block_diag([pair[0], pair[0], np.zeros((2, 2))]),
              block_diag([pair[1], np.zeros((2, 2)), pair[0]]),
              block_diag([np.zeros((2, 2)), pair[1], pair[1]])]
    examples = [first, second]
    for _ in range(60):
        blocks = []
        for size in rng.integers(2, 6, size=3):
            group = []
            for _ in range(3):
                u = np.linalg.qr(rand_mat(rng, size))[0][:, :rng.integers(0, size+1)]
                group.append(u @ adj(u))
            blocks.append(group)
        examples.append([block_diag(seq) for seq in zip(*blocks)])
    for n, ops in enumerate(examples):
        pc = [cyclic_support(ops, j) for j in range(3)]
        d = pc[0] @ pc[1] @ pc[2]
        check(d, meet(*pc))
        if n in (0, 1):
            assert rank(d) == (3 if n == 0 else 0)
        for i in range(3):
            for j in range(3):
                if j == i:
                    continue
                check(comm(pc[i], pc[j]), 0.)
                h = rank(comm(ops[i], ops[j]))
                assert h % 2 == 0 and rank(pc[i])-rank(ops[i]) >= h//2
                if n in (0, 1):
                    assert h == 2
                if n == 0:
                    assert rank(pc[i])-rank(ops[i]) == 2
            test = support(*[(np.eye(len(d))-ops[i]) @ t @ ops[i] for t in ops])
            assert rank(pc[i])-rank(ops[i]) >= rank(test)
        for word in product(range(3), repeat=4):
            if len(set(word)) < 3:
                continue
            x = np.linalg.multi_dot([ops[j] for j in word])
            check(d @ x, x)
            tested += 1
        cases += 1
    return cases, tested


def test_windows():
    """按键中点的双倍整坐标分组。切面上切向键已知，接入键仍在私空程。"""
    layouts = links = shifts = 0
    for n in (19, 20):
        keys = np.array(list(product(range(n), range(n), range(3))))

        def arms(axis, centers, width):
            # 法向键的中点为半步，另两向为整步。-1 表示控制键。
            t = 2*keys[:, axis] + (keys[:, 2] == axis)
            a = np.full(len(t), -1)
            for i, c in enumerate(centers):
                right = centers[(i+1) % len(centers)]
                length = (right-c) % n or n
                d = (t-2*c) % (2*n)
                private = (2*width < d) & (d < 2*(length-width))
                assert np.all(a[private] == -1)
                a[private] = i
            assert set(a) == {-1, *range(len(centers))}
            return a

        x = [arms(0, (0, n//2), a) for a in (1, 2, 3)]
        y = [arms(1, (0,), b) for b in (1, 2, 3)]
        yy2 = [arms(1, (0, n//2), b) for b in (1, 2, 3)]
        for a, b in product(range(3), repeat=2):
            xx, yy = x[a], y[b]
            cells = np.where(yy < 0, -1, xx)
            joint = np.where((xx < 0) | (yy2[b] < 0), -1, 2*xx + yy2[b])
            assert set(joint) == {-1, 0, 1, 2, 3}
            for i in (0, 1):
                assert np.array_equal(cells == i, (xx == i) & (yy == 0))
                col = (joint == 2*i) | (joint == 2*i+1)
                row = (joint == i) | (joint == i+2)
                assert np.array_equal(col, (xx == i) & (yy2[b] >= 0))
                assert np.array_equal(row, (xx >= 0) & (yy2[b] == i))
                assert np.all(~col | (cells == i))
            # 同时扩大两组给定量。原私键可以变为已知，其余列号不变。
            for aa, bb in product(range(a, 3), range(b, 3)):
                new = np.where(y[bb] < 0, -1, x[aa])
                assert np.all((new < 0) | (new == cells))
                links += 1
            for center in range(n):
                moved = np.where(arms(1, (center,), b+1) < 0, -1, xx)
                assert np.array_equal(moved.reshape(n, n, 3),
                                      np.roll(cells.reshape(n, n, 3), center, axis=1))
                shifts += 1
            layouts += 1
    # 两个递增投影的差未必单调。
    early, late = np.array([0, 1, 1]), np.array([0, 0, 1])
    assert np.array_equal(early-late, [0, 1, 0])
    return layouts, links, shifts


def test_lattice():
    """首根正基上的例子。先构造 PQ、QP 的像，再逐点取极小和正部。"""
    cases = atoms = 0
    for d in range(2, 10):
        t = np.linspace(-1., 1., d)
        h = np.sqrt(1+np.outer(t, t)/2)
        rows = (np.eye(d)[:, :, None]*h[None, :, :]).reshape(d, -1)/math.sqrt(d)
        cols = (np.eye(d)[:, None, :]*h[None, :, :]).reshape(d, -1)/math.sqrt(d)
        p = rows.T @ rows
        q = cols.T @ cols
        check(p @ p, p)
        check(q @ q, q)
        assert p.min() >= 0. and q.min() >= 0.
        assert rank(p) == rank(q) == d
        assert rank(comm(p, q)) == 2
        assert rank(meet(p, q)) == 1
        x, y = h*t[:, None], h*t[None, :]
        w = support(p @ q, q @ p)
        assert rank(w) == 3
        check(w, support(np.stack((h, x, y)).reshape(3, -1).T))
        cells = []
        for i, j in product(range(d), repeat=2):
            # 不从 P、Q 挪入更多生成元，仅用 W 内三个原向量。
            left = np.maximum(h-d*abs(x-t[i]*h), 0.)
            right = np.maximum(h-d*abs(y-t[j]*h), 0.)
            isolate = np.minimum(left, right)/h[i, j]
            target = np.zeros((d, d))
            target[i, j] = 1.
            check(isolate, target)
            cells.append(isolate.ravel())
            atoms += 1
        assert rank(np.array(cells)) == d*d
        cases += 1
    return cases, atoms


def generated_lattice(v, ops):
    """在非负坐标中按行的正比例类闭合，再加入投影像。"""
    n = len(v)
    for _ in range(n+1):
        u = support(v)
        norms = np.linalg.norm(u, axis=1)
        active = norms > 1.e-8
        rows = u.copy()
        rows[active] /= norms[active, None]
        blocks = []
        while active.any():
            i = np.flatnonzero(active)[0]
            group = active & (np.linalg.norm(rows-rows[i], axis=1) < 1.e-8)
            blocks.append(norms*group)
            active[group] = False
        lattice = support(np.column_stack(blocks)) if blocks else np.zeros_like(u)
        v = support(lattice, *(op @ lattice for op in ops))
        if rank(v) == rank(lattice):
            for op in ops:
                check(comm(op, lattice), 0.)
            return lattice
    raise AssertionError('绝对值闭包未稳定')


def test_intersection():
    """CBR38。同一对投影先分别闭合再取交，与先取交再闭合比较。"""
    cases = 0
    for z in range(2, 26):
        a, b = (z*z-1)/(z*z+1), 2*z/(z*z+1)
        p = support(np.array([[a, b, 0, 0], [0, 0, b, a]]).T)
        q = support(np.array([[b, 0, a, 0], [0, a, 0, b]]).T)
        assert rank(meet(p, q)) == 0 and rank(comm(p, q)) == 2
        w = support(p @ q, q @ p)
        x, y = (cyclic_support([p, q], i) for i in (0, 1))
        check(meet(x, y), w)
        before = generated_lattice(w, [p, q])
        after = meet(*(generated_lattice(u, [p, q]) for u in (x, y)))
        assert rank(before) == 2
        check(before, (np.eye(4)+np.fliplr(np.eye(4)))/2)
        check(after, np.eye(4))
        cases += 1
    return cases, rank(before), rank(after)


def test_information():
    """按首次过线掩膜分离多块信息，后一批私变量保留在大矩阵中。"""
    rng = np.random.default_rng(26504)
    masks = events = tests = 0
    for h in range(2, 6):
        for _ in range(12):
            dims = tuple(map(int, rng.integers(2, 5, size=h)))
            shape = (3, *dims)
            joint = np.exp(rng.normal(scale=2.3, size=shape))
            joint /= joint.sum()
            pw = joint.sum(axis=tuple(range(1, h+1)), keepdims=True)
            cond = joint/pw
            v = np.sqrt(joint)*rng.uniform(.3, 1., size=shape)
            v = v*np.exp(2j*np.pi*rng.random(shape))
            single = [cond.sum(axis=tuple(j for j in range(1, h+1) if j != i),
                               keepdims=True) for i in range(1, h+1)]
            multi = np.log(cond/math.prod(single))
            chain = []
            left = single[0]
            for i in range(1, h):
                block = cond.sum(axis=tuple(range(i+2, h+1)), keepdims=True)
                chain.append(np.log(block/(left*single[i])))
                left = block
            check(sum(chain), multi)
            for n in (1, 2, 3):
                approx = np.zeros(shape, dtype=complex)
                for _ in range(n):
                    parts = []
                    for j, size in enumerate(dims):
                        factors = rng.normal(size=(3, size))+1j*rng.normal(size=(3, size))
                        parts.append(factors.reshape((3,)+(1,)*j+(size,)+(1,)*(h-j-1)))
                    approx += math.prod(parts)
                for threshold in (.1, 1., 3., 6., 10.):
                    excess = multi > threshold
                    remaining = excess.copy()
                    factor = math.exp(-threshold/(2*(h-1)))
                    for j, part in enumerate(chain, start=1):
                        mask = remaining & (part > threshold/(h-1))
                        remaining &= ~mask
                        matrix = (v*mask).reshape(3, math.prod(dims[:j]), -1)
                        s = np.linalg.svd(matrix, compute_uv=False)[:, 0]
                        assert np.all(s <= factor*np.sqrt(pw.ravel())+TOL)
                        assert abs(np.vdot(v*mask, approx)) <= factor*math.sqrt(n*norm2(approx))+TOL
                        masks += 1
                    assert not remaining.any()
                    assert (abs(np.vdot(v*excess, approx))
                            <= factor*math.sqrt(n*norm2(approx))+TOL)
                    assert (np.sum(np.abs(v*excess*approx))
                            <= factor*math.sqrt(n*norm2(approx))+TOL)
                    events += int(excess.any())
                    tests += 1
    return tests, events, masks


def mode_vector(x, axis, h):
    return x.reshape((1,)*axis + (-1,) + (1,)*(h-1-axis))


def test_holder():
    """独立复算 CBR39。直接生成多模张量，既不用分离项数，也不展开信息链。"""
    rng = np.random.default_rng(26506)
    tests = hits = sharp = 0
    for h in range(2, 7):
        d = 2*(h-1)
        for trial in range(200):
            dims = tuple(rng.integers(2, 6, size=h))
            r = tuple(rng.integers(1, n+1) for n in dims)
            p = rng.random(dims)**5
            if trial % 3 == 0:
                # 含零边缘及联合密度为零的点。
                p[0] = 0.
                p[rng.random(dims) < .25] = 0.
                p.flat[-1] = 1.
            p /= p.sum()
            f = rng.normal(size=r)+1j*rng.normal(size=r)
            for n, m in zip(dims, r):
                basis = np.linalg.qr(rng.normal(size=(n, m))+1j*rng.normal(size=(n, m)))[0]
                f = np.tensordot(f, basis.T, axes=([0], [0]))
            f *= rng.uniform(.5, 2.)/np.linalg.norm(f)
            # 展平左像由最终张量重新求得。最大实际展平秩那块留到最后。
            left = []
            for i, n in enumerate(dims):
                u, s, _ = np.linalg.svd(np.moveaxis(f, i, 0).reshape(n, -1),
                                        full_matrices=False)
                left.append(u[:, s > 1.e-8])
            j = int(np.argmax([u.shape[1] for u in left]))
            p, f = np.moveaxis(p, j, -1), np.moveaxis(f, j, -1)
            left.pop(j)
            cost = math.prod(u.shape[1] for u in left)
            L = [np.sum(abs(u)**2, axis=1) for u in left]
            L.append(np.sum(abs(f)**2, axis=tuple(range(h-1))))
            check(L[-1].sum(), norm2(f))
            env = math.prod(mode_vector(x, i, h) for i, x in enumerate(L))
            assert np.all(abs(f)**2 <= env + TOL)
            denominator = np.ones_like(p)
            factors = np.ones_like(p)
            for i, x in enumerate(L):
                marginal = p.sum(axis=tuple(k for k in range(h) if k != i))
                denominator *= mode_vector(marginal, i, h)
                ratio = np.divide(x, marginal, out=np.zeros_like(x), where=marginal > 0.)
                term = p*mode_vector(ratio, i, h)
                check(term.sum(), x[marginal > 0.].sum())
                factors *= term
            info = np.full_like(p, -np.inf)
            pos = p > 0.
            info[pos] = np.log(p[pos]/denominator[pos])
            lhs = np.sqrt(p)*abs(f)
            rhs = (abs(f)**2)**((h-2)/d)*factors**(1/d)
            assert rhs.sum() <= cost**(1/d)*np.linalg.norm(f)+TOL
            for threshold in (0., .03, .23, .6, 1., 2.2, 5.1):
                mask = info > threshold
                gain = math.exp(-threshold/d)
                assert np.all(lhs[mask] <= gain*rhs[mask]+TOL)
                assert lhs[mask].sum() <= gain*cost**(1/d)*np.linalg.norm(f)+TOL
                hits += int(mask.any())
                tests += 1
        for q in (2, 3, 5):
            # 等权对角点。用低于共同信息值的门槛逼近等号。
            p = np.zeros((q,)*h)
            p[(np.arange(q),)*h] = 1/q
            f = np.sqrt(p)
            for i in range(h):
                assert rank(np.moveaxis(f, i, 0).reshape(q, -1)) == q
            threshold = (h-1)*math.log(q)-1.e-12
            mask = p > math.exp(threshold)/q**h
            value = np.sum(np.sqrt(p[mask])*abs(f[mask]))
            bound = math.exp(-threshold/d)*math.sqrt(q)*np.linalg.norm(f)
            assert value < bound
            check(bound/value, math.exp(1.e-12/d))
            sharp += 1
    return tests, hits, sharp


def test_ideal():
    """CBR40–41。热对角按两个字母求真边缘，分别读理想内外的高区质量。"""
    samples = 0
    H = np.ones((1, 1))
    for n in (2, 4, 8, 16, 32, 64):
        h0, f, g = np.zeros((3, 2*n, 2*n))
        h0[:n, :n] = 1/n
        f[:n, :n] = np.kron(H, [[1., -1.], [-1., 1.]])/n
        g[n:, n:] = np.eye(n)/math.sqrt(n)
        H = np.kron(H, [[1., 1.], [1., -1.]])
        frames = np.stack([h0, f, g])
        check(abs(f), h0)
        check(np.einsum('iab,jab->ij', frames, frames), np.eye(3))
        for x, r in ((h0, 1), (f, n//2), (g, n)):
            singular = np.linalg.svd(x, compute_uv=False)
            check(singular[:r], 1/math.sqrt(r))
            check(singular[r:], 0.)
        ideal = (h0 > 0)
        check((frames[:, ideal]**2).sum(axis=1), [1., 1., 0.])
        for s in (.125, .75, 2.):
            wt = np.exp(-s*np.arange(3))
            Z = wt.sum()
            p = np.einsum('i,iab->ab', wt, frames**2)/Z
            denom = np.outer(p.sum(axis=1), p.sum(axis=0))
            info = np.full_like(p, -np.inf)
            info[p > 0] = np.log(p[p > 0]/denom[p > 0])
            low, high = math.log(Z/(1+wt[1])), math.log(n*Z/wt[2])
            check(info[ideal], low)
            check(info[g > 0], high)
            # 固定 M=1 位于所有这些有限表的两层之间。
            mask = info > 1.
            check(Z*p[mask].sum(), wt[2])
            check((frames[:, mask]**2).sum(axis=1), [0., 0., 1.])
            assert Z*p[mask].sum() < wt[1]+wt[2]
            samples += 1
    return samples


def dot(g, values):
    """只需二元系数线性组合。整数异或即所选基下的加法。"""
    z = 0
    for j, x in enumerate(values):
        if (g >> j) & 1:
            z ^= x
    return z


def tables(q, m, b=None):
    assert q >= 2 and q & (q-1) == 0
    if b is None:
        hs = list(range(1 << m))
        gs = list(product(range(1, 1 << m), range(2)))
    else:
        # 在所有 b 元子集上取正则关联表。
        hs = [1 << j for j in range(m)]
        gs = [(sum(1 << j for j in g), 0) for g in combinations(range(m), b)]
    rows = len(hs)
    cols = len(gs)
    n = q**(m+1)
    matrix = np.array([[((h & g).bit_count() ^ t) & 1 for g, t in gs] for h in hs])
    p = F(1, 2) if b is None else F(b, m)
    assert F(int(matrix.sum()), rows*cols) == p
    assert np.all(matrix.sum(axis=0)*p.denominator == rows*p.numerator)
    assert np.all(matrix.sum(axis=1)*p.denominator == cols*p.numerator)
    xdict = defaultdict(list)
    ydict = defaultdict(dict)
    support_all = set()
    for u in range(q):
        for v in product(range(q), repeat=m):
            label = (u, v)
            for i, h in enumerate(hs):
                y = tuple(x ^ (u if (h >> j) & 1 else 0) for j, x in enumerate(v))
                r = (h, y)
                for j, (g, t) in enumerate(gs):
                    z = dot(g, v) ^ (u if t else 0)
                    s = (g, t, z)
                    delta = matrix[i, j]
                    assert (z ^ dot(g, y)) == (u if delta else 0)
                    xdict[r, s].append((label, label, delta))
                    ydict[label, label][r, s] = delta
                    support_all.add((label, label, r, s))
    total = n*rows*cols
    assert len(support_all) == total
    assert len(ydict) == n
    assert len(xdict) == int(p*total + (1-p)*total/q)
    bins = Counter()
    representatives = {}
    for ((h, y), (g, t, z)), entries in xdict.items():
        delta = ((h & g).bit_count() ^ t) & 1
        bins[delta] += 1
        assert len(entries) == (1 if delta else q)
        assert all(a == b_ and digit == delta for a, b_, digit in entries)
        assert len(set(a for a, _, _ in entries)) == len(entries)
        if delta not in representatives:
            left = {a: i for i, (a, _, _) in enumerate(entries)}
            right = {b_: i for i, (_, b_, _) in enumerate(reversed(entries))}
            block = np.zeros((len(left), len(right)))
            for a, b_, _ in entries:
                block[left[a], right[b_]] = 1/math.sqrt(len(entries))
            representatives[delta] = block
        if delta:
            assert entries[0][0][0] == z ^ dot(g, y)
        else:
            assert z == dot(g, y)
            assert {a[0] for a, _, _ in entries} == set(range(q))
    assert bins[1] == p*total and q*bins[0] == (1-p)*total
    rx = {h: i for i, h in enumerate(hs)}
    sx = {a: i for i, a in enumerate(gs)}
    for entries in ydict.values():
        assert len(entries) == rows*cols
        assert len({r for r, _ in entries}) == rows
        assert len({s for _, s in entries}) == cols
        recovered = np.zeros_like(matrix)
        for ((h, y), (g, t, z)), digit in entries.items():
            recovered[rx[h], sx[g, t]] = digit
        assert np.array_equal(matrix, recovered)
    return matrix, p, support_all, bins, n, representatives


def test_fibres():
    """枚举每个给定截面，核对一侧投影、Gram 表、捕获率及新增。"""
    cases = [(q, m, None) for q in (2, 4, 8) for m in (1, 2, 3) if q**(m+1) <= 512]
    cases += [(2, 4, None)] + [(2, m, b) for m in range(2, 7) for b in range(1, m)]
    cases += [(4, 3, b) for b in (1, 2)]
    rows_all = unique = flat = ys = wide = 0
    for q, m, b in cases:
        incidence, p, coords, bins, n, representatives = tables(q, m, b)
        d, l = incidence.shape
        rows_all += len(coords)
        unique += bins[1]
        flat += bins[0]
        ys += n
        # 两个 y 方向向量均按给定标签后的条件二范归一。
        f = np.ones_like(incidence)/math.sqrt(d*l)
        phi = (float(p)-incidence)*f/math.sqrt(float(p*(1-p)))
        if b is None:
            check(phi, (1-2*incidence)*f)
        xi = [(incidence == tag)*f/math.sqrt(float(prob))
              for tag, prob in ((1, p), (0, 1-p))]
        check(np.array([[np.vdot(x, y) for y in xi] for x in xi]), np.eye(2))
        check(np.vdot(f, phi), 0.)
        check(phi @ phi.T, (np.eye(d)-np.ones((d, d))/d)/(d-1))
        s = np.linalg.svd(phi, compute_uv=False)
        check(s[:d-1], 1/math.sqrt(d-1))
        check(s[d-1], 0.)
        assert rank(f) == 1
        pcut, qcut = angle_pair(float(p))
        rproj, sproj = f @ f.T, f.T @ f
        check(rproj @ phi, 0.)
        check(phi @ sproj, 0.)
        check(rproj @ f, f)
        check(f @ sproj, f)
        for j in range(2):
            expected = sum(qcut[i, j]*xi[i] for i in range(2))
            check(rproj @ xi[j], expected)
            check(xi[j] @ sproj, expected)
        # 从枚举时选出的两只截面恢复 x 核，左右基取相反顺序。
        check(representatives[1], np.ones((1, 1)))
        xs = np.linalg.svd(representatives[0], compute_uv=False)
        check(xs, 1/math.sqrt(q))
        for r in (1, 2, 3, 5):
            check(sum(xs[:r]**2), min(1., r/q))
            check(sum(s[:r]**2), min(1., r/(d-1)))
        skew = comm(pcut, qcut)
        assert rank(skew) == 2 and rank(meet(pcut, qcut)) == 0
        check(2*norm2(skew), float(4*p*(1-p)))
        check(np.trace(np.eye(2)-pcut), 1.)
        check(np.trace(np.eye(2)-qcut), 1.)
        wide += int(p != F(1, 2))
    return len(cases), rows_all, unique, flat, ys, wide


def test_permutations():
    """最小四字母表上真正求和，含相位叠加。每个方向有 24² 项。"""
    _, _, coords, _, _, _ = tables(2, 1)
    alph = [sorted({row[i] for row in coords}) for i in range(4)]
    assert list(map(len, alph)) == [4]*4
    basis = np.zeros((2, 4, 4, 4, 4))
    for word in coords:
        _, _, (h, _), (g, t, _) = word
        digit = ((h & g).bit_count() ^ t) & 1
        loc = tuple(reg.index(x) for reg, x in zip(alph, word))
        basis[(1-digit, *loc)] = math.sqrt(2/len(coords))
    check(basis.reshape(2, -1) @ basis.reshape(2, -1).T, np.eye(2))
    loc = np.arange(16).reshape(4, 4)
    inds = [loc[np.ix_(s, t)].ravel() for s in permutations(range(4))
            for t in permutations(range(4))]
    e = np.ones((4, 4))/4
    proj = [e, np.eye(4)-e]
    states = [e, proj[1]/3]
    sigma = (.5*states[0]+states[1])/1.5
    bound = (9/4)*np.kron(sigma, sigma)
    rng = np.random.default_rng(26505)
    vectors = [[1., 0.], [0., 1.], [1., 1.], [1., -1.], [1., 1j]]
    vectors += [rng.normal(size=2)+1j*rng.normal(size=2) for _ in range(7)]
    tested = 0
    for coef in vectors:
        vector = np.einsum('i,ijklm->jklm', coef, basis).reshape(16, 16)
        vector /= np.linalg.norm(vector)
        for mat in (vector, vector.T):
            rho = mat @ adj(mat)
            check(np.trace(rho), 1.)
            twirl = sum(rho[np.ix_(idx, idx)] for idx in inds)/len(inds)
            closed = np.zeros_like(twirl)
            for i, j in product((0, 1), repeat=2):
                mass = np.trace(rho @ np.kron(proj[i], proj[j]))
                assert -TOL <= mass.real <= .5**((1-i)+(1-j))+TOL
                closed += mass*np.kron(states[i], states[j])
            check(twirl, closed)
            psd(bound-twirl)
            tested += 1
    return tested, len(inds), tested*len(inds)


def test_rational():
    """有理恒等式。包括任意夹角构造的负协方差与置换常数。"""
    angles = balanced = dominated = 0
    for d in range(2, 121):
        for b in range(1, d):
            p = F(b, d)
            pair = F(b*(b-1), d*(d-1))
            assert pair-p*p == -p*(1-p)/(d-1)
            assert 1-4*p*(1-p) == (1-2*p)**2 >= 0
            angles += 1
            balanced += int(4*p*(1-p) == 1)
    for n, m in product(range(1, 17), range(1, 21)):
        q = 2**n
        a, b = F(1, q**m), F(1, q)
        assert 0 < a <= b <= F(1, 2)
        assert (1+a)**2 <= (1+a)*(1+b) <= F(9, 4)
        # 逐纤维给出的边缘和联合常向量质量上端。
        assert F(1, q**(m+1)) <= a
        assert F(q, q**(2*(m+1))) <= a*a
        assert a*b == F(1, q**(m+1))
        dominated += 1
    return angles, balanced, dominated


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('复算需要启用断言')
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('用法 python3 -IB check.py [--lean]')
    for test in (test_compression, test_three_axes, test_windows, test_lattice,
                 test_intersection, test_information, test_holder, test_ideal,
                 test_fibres, test_permutations, test_rational):
        print('CBR', test.__name__, test(), flush=True)
    print('CBR 比较次数', COUNT, '最大相对标度误差', f'{WORST:.3g}', flush=True)
    if '--lean' in sys.argv:
        lean()
