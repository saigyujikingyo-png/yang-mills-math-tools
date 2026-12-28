"""CV 的有限核、真实条件分母及跳点算例。只读本地 Lean 缓存。"""
import itertools as it
import math
import os
from pathlib import Path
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
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)], text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Curve247\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Curve247\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 20
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def close(a, b, tol=2.e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def markov():
    # 一步随机矩阵对均匀概率底，矩阵元已含末点质量。
    count = 0
    for n, cut, delta in [(3, 2, .4), (5, 1, .13), (6, 5, .06)]:
        pi = np.full((n, n), 1 / n)
        unit = np.eye(n)
        one = np.ones(n)
        mask = np.diag((np.arange(n) < cut).astype(float))
        a = cut / n

        def k(t):
            return pi + math.exp(-delta * t) * (unit - pi)

        def u(t):
            return np.linalg.matrix_power(mask @ k(1) @ mask, t)

        def mass(m):
            return m.sum()/n

        for s, inc, gap in it.product(range(1, 10), [1, 2, 3], [1, 3, 7]):
            width = s + 4*inc
            circle = width + 1
            z = np.trace(k(circle))
            high = mass(u(s))
            q = u(s) @ one
            t = math.exp(-delta*gap)
            cov = q @ k(gap) @ q / n
            c = (1-t)*high*(1-high)
            assert high-cov >= c-1.e-12
            steps = (s+gap)//inc + 1
            assert steps * (high-mass(u(s+inc))) >= c-1.e-12
            # CV9 包含 s 大于半周的情形。
            width = s+4*inc
            rho = .8 * np.min(n*k(circle-width))
            tail = (k(width)*(n*k(circle-width) < rho)).sum()/n
            pieces = 1+math.ceil((s+gap)/inc)
            drop = np.trace((u(s) @ k(circle-s) -
                             u(s+inc) @ k(circle-s-inc)))/z
            assert pieces*tail+z/rho*steps*drop >= c-1.e-12
            op = k(gap/2) @ u(s) @ k(gap/2)
            lam = t+(1-t)*high
            assert np.linalg.norm(op, 2) <= lam + 1.e-12
            for num in (1, 2, 3, 7):
                long = num*(s+gap)-gap
                x = np.linalg.matrix_power(op, num)
                assert mass(u(long)) <= mass(x)+1.e-12
                assert mass(x) <= high*lam**(num-1)+1.e-12
                assert np.trace(u(long)@k(gap+2)) <= np.trace(x@k(2))+1.e-12
                assert np.trace(x@k(2)) <= lam**num*np.trace(k(2))+1.e-12
            # 细分步长趋零的极限，不能倒用到固定网格。
            for parts in (2, 8, 128):
                nd = np.linalg.matrix_power(mask @ k(s/parts) @ mask, parts)
                value = a*(1-(1-a)*(1-math.exp(-s*delta/parts)))**parts
                close(mass(nd), value)
                assert value >= a*math.exp(-(1-a)*delta*s)-1.e-12
            count += 1

    # CV21 先在分量间混合，后做远处副本差。
    levels = np.array([.3, .3, .65, .8])
    pair = levels**2 + np.array([-.02, .03, .08, .05])
    assert np.all(pair <= levels) and np.all(1-2*levels+pair >= 0)
    assert pair[0] < levels[0]**2
    for level in np.unique(levels):
        keep = levels == level
        assert (pair[keep]-levels[keep]**2).sum() >= 0
    print('CV7–21 finite Markov and reflection inequalities', count)


def germ():
    # CV22a–c 有限相位。保持一组状态的连续时间均匀跳链，
    # 各行的集合沿一个循环置换相移，计算所有行对的同处差异。
    phases = (3, 4)
    for n in phases:
        pi = np.ones((n, n))/n
        one = np.ones(n)
        e = np.arange(n) < n-1
        vecs = [np.roll(e, j).astype(float) for j in range(n)]

        def k(t):
            return pi + math.exp(-t)*(np.eye(n)-pi)

        for g in (.01, .1, 1.):
            for vec in vecs:
                assert np.linalg.norm(vec-k(g)@vec)**2 <= vec@(vec-k(g)@vec)+1.e-12
        for e1, e2 in it.product(vecs, repeat=2):
            exact = np.mean((e1-e2)**2)
            for s in (.3, .01, 1.e-6):
                def prob(vec):
                    m = np.diag(vec)
                    return one @ m @ k(s) @ m @ one/n

                direct = prob(e1)+prob(e2)-2*prob(e1*e2)
                assert abs(direct-exact) <= 4*s
    period = math.prod(phases)
    for stride in range(1, period+1):
        def level(t):
            return tuple((stride*t) % n for n in phases)
        values = [level(t) for t in range(period+1)]
        first = next((j-i) for i, j in it.combinations(range(period+1), 2)
                     if values[i] == values[j])
        for mult in range(5):
            assert level(first*mult) == level(0)
    print('CV22a–c common shifts', period)


def tables(n, law):
    base = []
    for size, rate in law.items():
        all_tables = []
        for left in it.combinations(range(n), size):
            for right in it.permutations(range(n), size):
                v = np.zeros((n, n))
                v[left, right] = 1
                all_tables.append(v)
        base.extend((v, size, rate/len(all_tables)) for v in all_tables)
    modes, sizes, weights = map(np.asarray, zip(*base))
    close(weights.sum(), 1)
    return modes, sizes, weights


def marginals():
    n = 4
    match, sizes, weights = tables(n, {1: 1/3, 2: 2/3})
    assert len(match) == 88
    L = n*match/np.sqrt(sizes)[:, None, None]
    posterior = weights[:, None, None]*L**2
    close(posterior.sum(0), 1)
    wall_pair = np.einsum('h,hac,hbd->abcd', weights, L, L).reshape(n*n, n*n)
    gamma = weights@((sizes-1)/(n-1))
    eigen = np.linalg.eigvalsh(wall_pair/n**2)
    close(eigen, [0]*(n**2-2)+[gamma/n, 1/n])
    # 两步真行给端点的联合概率表。各张表的长度也保留。
    wjoint = np.einsum('hij,gjk->hgik', posterior, posterior)/n**3
    paths = np.einsum('hij,gjk->hgik', match, match)
    count = paths.sum((2, 3))
    pfg = wjoint.sum((2, 3))
    close(pfg.sum(), 1)
    close(wjoint * pfg[:, :, None, None],
          count[:, :, None, None]*wjoint.sum(2, keepdims=True)*wjoint.sum(3, keepdims=True)
          * (paths > 0))
    fact = np.outer(weights, weights)
    close(pfg, fact*count/(np.outer(sizes, sizes)/n))
    for m1, m2 in it.product([1, 2], repeat=2):
        sel = (sizes[:, None] == m1) & (sizes[None, :] == m2)
        p = pfg[sel]
        p /= p.sum()
        c = count[sel]
        bar = m1*m2/n
        close((c-1)@p, (m1-1)*(m2-1)/(n-1))
        for cap in (0., .5, 1., 1.5, 2.):
            assert p[c <= cap].sum() <= cap/bar+1.e-12
    # 两口各一步，中隙一步。对给定两外字母和隙表，直接枚举两口联合。
    tests = 0
    for left, right in it.product(range(n), repeat=2):
        a = posterior[:, left, :]
        b = posterior[:, :, right]
        joint = np.einsum('ai,gij,bj->gab', a, match, b, optimize=True)
        prob = joint.sum((1, 2))
        close(prob, sizes)
        positive = joint > 0
        pair_base = joint.sum(1, keepdims=True)*joint.sum(2, keepdims=True)
        close((joint*prob[:, None, None])[positive],
              (sizes[:, None, None]*pair_base)[positive])
        tests += int(positive.sum())
    print('CV25–29 tables', len(match), 'W support', int((wjoint > 0).sum()),
          'D support', tests)


def positive_transfer():
    # 全空间两步圆。面表和原始转移核均未删零模。
    n = 2
    mats, sizes, ph = tables(n, {1: 1.})
    letters = list(it.product(range(n), repeat=2))
    pv = np.full(len(letters), 1/n**2)
    invh = [next(j for j, w in enumerate(mats) if np.array_equal(w, v.T)) for v in mats]
    invv = [letters.index((b, a)) for a, b in letters]
    L = n*mats/np.sqrt(sizes)[:, None, None]
    for eps in (0., .12, .37):
        shape = (len(mats),)*2 + (len(letters),)*2
        wt = np.empty(shape)
        for h, g, v, w in np.ndindex(shape):
            a, b = letters[v]
            c, d = letters[w]
            wt[h, g, v, w] = ((L[h, a, c]+eps)*(L[g, b, d]+eps)
                               *(1+eps*(v == w))*(1+eps*(h == g)))
        close(wt, wt.transpose(0, 1, 3, 2)[invh][:, invh])
        close(wt, wt.transpose(1, 0, 2, 3)[:, :, invv][:, :, :, invv])
        x = np.einsum('h,g,hgac,ghbd->abcd', ph, ph, wt, wt).reshape(16, 16)
        t = np.einsum('v,w,acvw,bdwv->abcd', pv, pv, wt, wt).reshape(16, 16)
        xv = np.sqrt(np.kron(pv, pv))
        th = np.sqrt(np.kron(ph, ph))
        x *= np.outer(xv, xv)
        t *= np.outer(th, th)
        close(x, x.T)
        close(t, t.T)
        ex, et = np.linalg.eigvalsh(x), np.linalg.eigvalsh(t)
        close(ex@ex, et@et)
        if eps == 0:
            close(ex@ex, n**-4)
            close(ex[:-1], 0)
            close(et[:-1], 0)
        else:
            assert min(wt.min(), x.min(), t.min(), ex[0], et[0]) > 1.e-9
        print('CV27 ε', eps, 'min eig(x, t)', *(f'{v:.7g}' for v in (ex[0], et[0])))
        if eps == .37:
            # 两个完整二步切线，跨平面联结法向字母，重算 256 维耦合核。
            sx = np.einsum('hgac,ghbd->hgabcd', wt, wt).reshape(16, 16, 16)
            st = np.einsum('acvw,bdwv->vwabcd', wt, wt).reshape(16, 16, 16)
            smallest = []
            for terms, normal, tang, matrix in ((sx, ph, xv, x), (st, pv, th, t)):
                mult = np.kron(normal, normal)
                same = 1+eps*np.eye(4)
                coeff = np.outer(mult, mult)*np.kron(same, same)
                local = terms*np.outer(tang, tang)
                pair = np.einsum('ij,iac,jbd->abcd', coeff, local, local,
                                 optimize=True).reshape(256, 256)
                close(pair, pair.T)
                assert np.linalg.eigvalsh(pair-np.kron(matrix, matrix))[0] > -1.e-11
                smallest.append(np.linalg.eigvalsh(pair)[0])
            assert min(smallest) > 1.e-9
            print('CV31 coupled planes min eig', *(f'{v:.7g}' for v in smallest))


def limit_checks():
    # CV30 比较精确二项概率和 Poisson 极限。
    for r, s, rate in it.product([1, 3, 5], [.5, 1., 3.], [.8, 3.]):
        k = 200000
        width = int(k*s)
        p = -math.expm1(-rate/k)
        exact = sum(math.comb(width, j)*p**j*math.exp(-(width-j)*rate/k)
                    for j in range(r))
        val = math.exp(-rate*s)*sum((rate*s)**j/math.factorial(j) for j in range(r))
        assert abs(exact-val) < 2.e-5
    # CV32 取 ζ 使跳点的目标质量为 1/2。
    zeta = math.log(256/math.log(2))
    k = 1000000
    vals = []
    for s in (.5, 1., 1.5):
        f = k*s
        zero = math.exp(-(2*math.log(k)+zeta)*f/k)
        vals.append(-math.expm1(256*k*k*math.log1p(-zero)))
    close(vals, [1, .5, 0], 1.e-6)
    print('CV30–32 finite jump probabilities', *(f'{v:.8g}' for v in vals))


def central():
    # S3 的类函数。用实际群乘法累加所有圆柱面权。
    group = list(it.permutations(range(3)))
    prod = np.array([[group.index(tuple(g[i] for i in h)) for h in group] for g in group])
    inv = np.argmin(prod, axis=1)
    fixed = np.array([sum(i == x for i, x in enumerate(g)) for g in group])
    chars = np.stack([np.ones(6), np.where(fixed == 1, -1, 1), fixed-1])
    dim = np.array([1., 1., 2.])
    close(chars@chars.T/6, np.eye(3))
    a, b, v = np.indices((6, 6, 6))
    loop = prod[prod[prod[a, v], inv[b]], inv[v]]
    seen = 0
    for sign, std in ((.2, .35), (.64, .7), (.43, .31)):
        eigen = np.array([1., sign, std])

        def heat(j):
            return (dim * eigen**j) @ chars

        def cyl(j):
            return (chars.T * eigen**j) @ chars

        def rem(j):
            return (eigen**j/dim) @ chars

        def trace(j):
            return np.sum(eigen**j)

        assert heat(1).min() > 0
        for area, gap in it.product((1, 2, 6), (2, 5, 10)):
            total = area + gap
            disk = heat(area)*rem(gap)/trace(total)
            close(disk.mean(), 1)
            tv = .5*np.abs(disk-heat(area)).mean()
            cost = (trace(gap)-trace(total))/trace(total)
            assert tv <= cost + 1.e-13
            assert cost <= (2*area/gap)*trace(gap//2)/trace(total)+1.e-13
            direct = heat(area)[loop]
            close(direct.mean(2), cyl(area))
            back = cyl(gap).T[:, :, None]
            full = direct*back/trace(total)
            edge = np.diag(cyl(total))/trace(total)
            close(full.mean(), 1)
            close(full.mean((0, 1)), np.ones(6))
            close(full.mean(1), np.tile(edge[:, None], (1, 6)))
            close(full.mean(0), np.tile(edge[:, None], (1, 6)))
            score = np.log(full*full.mean((0, 1))/(full.mean(1)[:, None, :]*
                                                             full.mean(0)[None, :, :]))
            rhs = (np.log(direct)+np.log(back)-math.log(trace(total))
                   -np.log(edge)[:, None, None]-np.log(edge)[None, :, None])
            close(score, rhs)
            seen += direct.size
    print('CV33–37 S3 cylinder entries', seen)


if __name__ == '__main__':
    assert sys.flags.optimize == 0, "checks require assertions"
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    markov()
    germ()
    marginals()
    positive_transfer()
    limit_checks()
    central()
    if '--lean' in sys.argv:
        lean()
    print('Curve247 finite checks passed.')
