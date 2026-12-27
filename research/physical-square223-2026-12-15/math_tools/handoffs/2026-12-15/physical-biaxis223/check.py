"""EXB 独立有限复算。无原场、无下载、无需外部数据。"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def check_lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    toolchain = (core / 'lean-toolchain').read_text().strip()
    assert toolchain == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert libs and any((p / 'Mathlib').is_dir() for p in libs)
    source = here / 'Audit.lean'
    result = subprocess.run(
        ['elan', 'run', toolchain, 'lean', '-j2', '-DwarningAsError=true', str(source)],
        env={**os.environ, 'LEAN_PATH': os.pathsep.join(str(p) for p in libs)},
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    wanted = re.findall(r'^theorem (\w+)', source.read_text(), re.MULTILINE)
    actual = re.findall(r"'Biaxis223\.(\w+)' depends on axioms: \[([^\]]+)\]",
                        result.stdout)
    actual += [(name, '') for name in re.findall(
        r"'Biaxis223\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(wanted) == sorted(name for name, _ in actual)
    assert len(wanted) == 47
    assert all(set(axioms.split(', ')) <= {'propext', 'Quot.sound', 'Classical.choice'}
               for _, axioms in actual if axioms)
    print('Lean 只读核验通过，%d 条引理，逐条核公理。' % len(wanted))


def close(x, y, tol=1e-10):
    assert np.allclose(x, y, atol=tol, rtol=tol), np.max(np.abs(np.array(x)-np.array(y)))


def quaternion_tests():
    def unit(q):
        return q/np.linalg.norm(q)

    def mul(a, b):
        return np.r_[a[0]*b[0]-a[1:]@b[1:],
                     a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]

    def xy(u):
        s = u[0]@u[1]
        return np.array([s*s, np.linalg.det(u)*s*(u[2]@u[3])])

    count = 0
    for t in range(1, 19):
        u = np.array([unit(np.array(p, dtype=float)) for p in
                      [[t, 2, 4, 1], [3, -t, 5, 3], [-2, 1, 3*t, 5], [4, -3, 2, t]]])
        a, b = unit(np.array([2., 1, t, -5])), unit(np.array([t, -4., 3, 2]))
        target = xy(u)
        assert target[1] != 0
        for signs in product((-1, 1), repeat=4):
            r = np.array([mul(mul(a, row), b)*sign for row, sign in zip(u, signs)])
            close(xy(r), target)
            close(xy(r*np.array([1, -1, -1, -1])), target*np.array([1, -1]))
            count += 1
    print('EXB9–10  四元数左右点规、反向和逐边符号共 %d 组。' % count)


def group_tables():
    g = list(permutations(range(3)))
    mul = np.array([[g.index(tuple(a[j] for j in b)) for b in g] for a in g])
    inv = np.argmin(mul, axis=1)
    std = np.array([sum(i == j for i, j in enumerate(p))-1 for p in g])
    sign = np.array([(-1)**sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3))
                     for p in g])
    return mul, inv, std, sign


mul, inv, std, sign = group_tables()


def perimeter(a, d, f, g):
    return mul[mul[f, d], inv[mul[a, g]]]


def tile():
    boundary = perimeter(*np.ix_(*([np.arange(6)]*4)))
    # 未重置的标准乘子 1/2，符号乘子 1/4。重置概率 1/8。
    raw = 32+28*std[boundary]+7*sign[boundary]
    assert raw.min() > 0
    return raw


def exact_rectangles():
    raw = tile()
    emission = 18*np.eye(6, dtype=np.int64)+1
    # 每条边单独作概率平均，避免预置中心卷积的答案。
    e = raw.copy()
    for j in range(4):
        e = np.moveaxis(np.tensordot(emission, e, axes=(1, j)), 0, j)
    d = 8192
    scale = (32*24**4)//d
    assert (e % scale == 0).all()
    e //= scale
    lam, sig = 1134, 567

    def target(area, chains):
        p = perimeter(*np.ix_(*([chains]*4)))
        return d**area + (2*lam**area)*std[p] + sig**area*sign[p]

    assert np.array_equal(e, target(1, np.arange(6)))
    assert np.array_equal(e, e.transpose(2, 3, 0, 1))
    # 左右反射、上下反射分别伴随两条正交边取逆。
    assert np.array_equal(e, e.swapaxes(0, 1)[:, :, inv, :][:, :, :, inv])
    assert np.array_equal(e, e.swapaxes(2, 3)[inv, :, :, :][:, inv, :, :])
    h2 = np.einsum('auip,ubjq->abijpq', e, e)
    assert (h2 % 6 == 0).all()
    h2 //= 6
    a, b, i, j, p, q = np.ix_(*([np.arange(6)]*6))
    z = perimeter(a, b, mul[i, j], mul[p, q])
    assert np.array_equal(h2, d**2 + 2*lam**2*std[z] + sig**2*sign[z])
    assert int(h2.max())**2*36 < 2**63
    # 先沿 x 合并，再沿 t 合并。交换分组对应另一种次序。
    block = h2.reshape(6**4, 36) @ h2.transpose(2, 3, 0, 1, 4, 5).reshape(36, 6**4)
    assert (block % 36 == 0).all()
    block //= 36
    square = block.reshape((6,)*8).transpose(0, 4, 1, 5, 2, 3, 6, 7).reshape((36,)*4)
    assert np.array_equal(square, square.transpose(2, 3, 0, 1))
    assert np.array_equal(square, target(4, mul.ravel()))
    print('EXB1–6  S3 整数单面、两面和四面，四面全部 %s 张周界通过。' %
          format(square.size, ','))
    return e/d


def transfer_tests(e):
    # 原墙积分以首端私墙为轴，逐点积掉每条桥边。
    for d in [1, 2, 3]:
        words = np.array(list(product(range(6), repeat=d)))
        size = len(words)
        hol = np.zeros(size, dtype=int)
        t = np.broadcast_to(np.eye(6), (size, size, 6, 6))
        for col in words.T:
            hol = mul[hol, col]
            t = t @ (e[col[:, None], col[None, :]]/6)
        s = np.trace(t, axis1=-2, axis2=-1)/size
        u = np.column_stack([np.ones(size), std[hol], sign[hol]])/math.sqrt(size)
        lam = np.array([1., 1134/8192, 567/8192])**d
        close(u.T@u, np.eye(3))
        close(s, (u*lam)@u.T)
        for power in (1, 2, 3, 7):
            m = np.linalg.matrix_power(s, power)
            close(m, (u*(lam**power))@u.T)
            close(np.trace(m), (lam**power).sum())
        for p in (.5, .81, 1.3, 2.57):
            m = (u*(lam**p))@u.T
            assert m.min() > 0
            close(np.trace(m), (lam**p).sum())
    print('EXB6–8   三种完整墙，两向整数步和正实长度谱。')


def soft_observation():
    # 非常数的边观测，极性相反的两个原值块共享一套换位标签。
    a = np.array([.43, .81])
    q = np.vstack([x*np.eye(6)+(1-x)/6 for x in a])
    c = np.mean(a*a)
    close(q.sum(1), 1)
    close(q.mean(0), 1/6)
    close(q.T@q/2, c*np.eye(6)+(1-c)/6)
    # 模拟有小误差的近似列。EXB11 用同一个线性映射恢复两矩。
    p = np.roll(q, 1, 1)
    p = (p+p[np.r_[inv, inv+6]][:, inv])/2
    p = .993*q+.007*p
    v = p-p.mean(0)
    d, u = np.linalg.eigh(v.T@v/2)
    assert abs(d[0]) < 1e-12
    r = u[:, 1:]
    w = 1/6+math.sqrt(c)*((v@r)/np.sqrt(d[1:]))@r.T
    close(w.T@w/2, c*np.eye(6)+(1-c)/6)
    close(w[np.r_[inv, inv+6]][:, inv], w)
    close(w.sum(1), 1)
    close(w.mean(0), 1/6)
    assert w.min() > 0
    return w, c


def soften(emission):
    e = tile().astype(float)/32
    for i in range(4):
        e = np.moveaxis(np.tensordot(emission, e, axes=(1, i)), 0, i)
    return e


def circle_tests():
    w, c = soft_observation()
    soft = soften(w)
    hard = soften(np.eye(6))
    # 验任意内边收缩，观测列的非平凡部分不与群卷积对易。
    h2 = np.einsum('auip,ubjq->abijpq', soft, soft)/12
    k2 = np.einsum('auip,ubjq->abijpq', hard, hard)/6
    for i in range(6):
        k2 = np.moveaxis(np.tensordot(w, k2, axes=(1, i)), 0, i)
    close(h2, 1+c*(k2-1))
    del h2, k2
    count = 0
    for q, theta, e in ((np.eye(6), 1., hard), (w, c, soft)):
        n = len(q)
        cut = e.transpose(2, 3, 0, 1).reshape(n*n, n, n)
        s = np.einsum('jab,jcd->acbd', cut, cut).reshape(n*n, n*n)/(n**4)
        phi = np.column_stack([np.ones(n*n),
                (q@std[mul[:, inv]]@q.T).ravel()/theta,
                (q@sign[mul[:, inv]]@q.T).ravel()/theta])/n
        lambdas = np.array([1., (7/16)**2*theta**4, (7/32)**2*theta**4])
        close(phi.T@phi, np.eye(3))
        close(s, (phi*lambdas)@phi.T)
        diag = np.sqrt(np.diag(s))
        upper = np.outer(diag, diag)
        assert (s <= upper+1e-12).all()
        # 本弧两步，补弧严格取一步。逐给定行核两个内部子段与整段。
        for j in range(n*n):
            b1, b2 = cut[j], cut[(11*j+5) % (n*n)]
            whole = b1 @ b2 / n
            h1, h2 = np.kron(b1, b1)/(n*n), np.kron(b2, b2)/(n*n)
            h = h1 @ h2
            norm = (h*s.T).sum()
            if n == 6:
                close(norm, np.trace(s@s@s))
            hc = (h*upper).sum()/norm
            for m, local, back in [(b1, h1, h2@s), (b2, h2, s@h1), (whole, h, s)]:
                pfull = local*back.T/norm
                close(pfull.sum(), 1)
                p = pfull.reshape(n, n, n, n).sum(axis=(1, 3))
                if n == 6:
                    close(p.sum(axis=0), 1/n)
                    close(p.sum(axis=1), 1/n)
                def swapped_mean(table, kernel):
                    t = (table/kernel)@kernel.T
                    return np.trace(t@t)
                er = swapped_mean(p, m)
                err = swapped_mean(pfull, local)
                assert er**2 <= err+1e-10 and err <= hc**2+1e-10
                close(m.mean(0), 1)
                close(m.mean(1), 1)
                close(swapped_mean(m/n**2, m), 1)
                # 首根开段的错配重合，实测低密度事件及其独立底误报。
                t = m[:, :, None, None] * m[None, None, :, :]
                eta = np.minimum(t, t.swapaxes(1, 3)).mean()
                for z in (1., 1.2, 2.):
                    assert eta <= (m*(m <= z)).mean()+(m > z).mean()+1e-12
                count += 1
    print('EXB11、15、19  非均匀观测矩校准及真回程 %d 个条件区间。' % count)


def partitions(n, cap=None):
    if n == 0:
        yield ()
        return
    for i in range(min(cap or n, n), 0, -1):
        for q in partitions(n-i, i):
            yield (i,)+q


def cycle_type(p):
    seen = set()
    shape = []
    for a in range(len(p)):
        m = 0
        while a not in seen:
            seen.add(a)
            m, a = m+1, p[a]
        if m:
            shape.append(m)
    return tuple(sorted(shape, reverse=True))


def cycle_generator(n):
    types = list(partitions(n))
    transition = np.zeros((len(types), len(types)))
    for row, shape in enumerate(types):
        representative = []
        for d in shape:
            i = len(representative)
            representative.extend(list(range(i+1, i+d))+[i])
        for i, j in combinations(range(n), 2):
            p = representative[:]
            p[i], p[j] = p[j], p[i]
            transition[row, types.index(cycle_type(p))] += 1
    g = np.array([1/math.prod(j**shape.count(j)*math.factorial(shape.count(j))
                              for j in set(shape)) for shape in types])
    close(g.sum(), 1)
    close(g[:, None]*transition, transition.T*g)
    a = np.sqrt(g[:, None]/g) * transition
    b = math.comb(n, 2)
    spectrum, vec = np.linalg.eigh(b*np.eye(len(a))-a)
    wanted = []
    for shape in types:
        transposed = [sum(v >= j for v in shape) for j in range(1, shape[0]+1)]
        gap = b-sum(math.comb(j, 2) for j in shape)+sum(math.comb(j, 2) for j in transposed)
        assert 2*gap >= n*(n-shape[0])
        wanted.append(gap)
    close(spectrum, sorted(wanted))
    return types, g, spectrum, vec, transition/b


def poisson_tests():
    shapes = 0
    queries = 0
    for n in range(3, 12):
        types, prob, spectrum, vec, t = cycle_generator(n)
        shapes += len(types)
        fixed = np.array([s.count(1) for s in types])
        for l in range(1, n+1):
            close(prob@np.array([math.factorial(l)*math.comb(x, l) for x in fixed]), 1)
            assert prob[fixed >= l].sum() <= 1/math.factorial(l)+1e-12
        h = np.eye(len(types))[-1]
        b = math.sqrt(math.log(n))
        lam = b*(n-1)/2
        for s in (.01, .09, .29, .83, 1.5, 2.):
            spectral = (vec*np.exp(-s*b/n*spectrum))@vec.T
            exact = spectral[-1]*np.sqrt(prob/prob[-1])
            step, w = h, math.exp(-lam*s)
            mixture = w*step
            for j in range(1, 120):
                step = step@t
                w *= lam*s/j
                mixture += w*step
                if j <= 15:
                    low = step/prob < math.exp(n**.25)
                    for l in range(1, n+1):
                        assert step[low & (fixed >= l)].sum() <= math.exp(n**.25)/math.factorial(l)+1e-10
                        queries += 1
            close(mixture, exact, 5e-10)
            f = mixture/prob
            close(prob@f, 1)
            assert np.abs(t@f-f)@prob <= 2+1e-10
            m, l = int(n**.75), int(n**(2/3))
            mu = m*math.exp(-s*b*(n-m)/n)
            e = s*b*math.comb(m, 2)/n
            assert mixture[fixed < l].sum() <= 2**(2*l)*math.exp(-mu/2)+math.exp(e)*2**(-l/2)+1e-10
            assert np.trace(spectral)-1 <= sum(2**(i-1)*math.exp(-s*b*i/2)
                                               for i in range(1, n))+1e-10
    # 向外取整的 Poisson 质量比较，直接用对数避免下溢。
    for n in range(4, 62):
        rate = (n-1)*math.sqrt(math.log(n))/2
        for s in (n**-8, 2*n**-8, n**-5, .13, .5, 2.):
            u, diff = rate*s, rate*2*n**-16
            for j, extra in product((0, 1, n, n*n), range(3)):
                logratio = (diff-j*math.log1p(diff/u)-extra*math.log(u+diff)+
                            sum(math.log(j+i+1) for i in range(extra)))
                assert logratio >= -5*math.log(n)
    print('EXB5、7、13–14、22–24  %d 个循环型，%d 项固定点低密度检验。' %
          (shapes, queries))


def matrix_evaluation(h, func):
    x, basis = np.linalg.eigh(h)
    return (basis*func(x))@basis.T


def scalar_field(k, p, full=False):
    mu = .001
    h = 2*k
    i = np.eye(2*h)
    lap = (2+(mu/k)**2)*i-np.roll(i, 1, axis=0)-np.roll(i, -1, axis=0)
    omega = matrix_evaluation(lap, lambda x: np.sqrt(x+x*x/4))
    wall = lap[1:h, 1:h]
    left = omega[1:h, 1:h]
    j = -omega[1:h, :h:-1]
    w = left+j
    close(w, matrix_evaluation(wall, lambda x: np.sqrt(x+x*x/4)))
    assert np.linalg.eigvalsh(j)[0] > -1e-11
    assert np.linalg.eigvalsh(left-j)[0] > 0
    # 逐步积分内部墙，和模分解的 p 步结果独立比较。
    n = h-1
    one = np.eye(n)
    g = one+.5*wall
    a, cross = g.copy(), one.copy()
    for _ in range(p-1):
        inv0 = np.linalg.inv(a+g)
        a = g-inv0
        cross = cross@inv0
    evals, modes = np.linalg.eigh(wall)
    angles = 2*np.arcsinh(np.sqrt(evals)/2)
    q = np.exp(-p*angles)
    frequency = np.sinh(angles)
    gdiag = frequency*(1+q*q)/(1-q*q)
    kdiag = frequency*2*q/(1-q*q)
    close(a, (modes*gdiag)@modes.T)
    close(cross, (modes*kdiag)@modes.T)
    crossroot = (modes*np.sqrt(kdiag))@modes.T
    cp = crossroot@np.linalg.solve(left+a-j, crossroot)
    cm = crossroot@np.linalg.solve(left+a+j, crossroot)
    close(cm, (modes*q)@modes.T)
    assert np.linalg.eigvalsh(cp-cm)[0] > -1e-11
    assert np.linalg.eigvalsh((modes*(2*q/(1+q*q)))@modes.T-cp)[0] > -1e-11

    def logdet(x):
        s, logd = np.linalg.slogdet(x)
        assert s > 0
        return logd

    loggamma = (logdet(one-cp@cp)+logdet(one-cm@cm))/2-logdet(one-cp@cm)
    gam = math.exp(loggamma)
    r, s = 2*np.linalg.inv(one-cp)-one, 2*np.linalg.inv(one-cm)-one
    mid = matrix_evaluation(s, lambda v: v**(-.5))
    roots = np.linalg.eigvalsh(mid@r@mid)
    close(np.prod(2*np.sqrt(roots)/(1+roots)), gam)
    assert roots.min() >= 1-1e-10
    assert -loggamma >= .5*np.linalg.norm(cp-cm)**2 - 1e-10
    assert -loggamma <= -np.log1p(-(2*q/(1+q*q))**2).sum()+1e-10
    if full:
        orig = np.block([[left+a, -j], [-j, left+a]])
        zero = np.zeros_like(cross)
        pos = np.block([[cross, zero], [zero, cross]])
        neg = np.block([[-cross, zero], [zero, cross]])
        direct = np.block([[orig, -pos], [-pos, orig]])
        exchanged = np.block([[orig, -neg], [-neg, orig]])
        close(.5*(logdet(direct)-logdet(exchanged)), loggamma, 1.e-9)
        # 不先消掉相同记录下的线性项，从两份原四端直接拼一次交换。
        zero4 = np.zeros_like(direct)
        wall0 = np.block([[direct, zero4], [zero4, direct]])
        wall1 = wall0.copy()
        for b in (0, 4*n):
            leftslice = slice(b, b+n)
            rightslice = slice(b+2*n, b+3*n)
            target = slice(6*n-b, 7*n-b)
            wall1[leftslice, rightslice] = 0.
            wall1[rightslice, leftslice] = 0.
            wall1[leftslice, target] = -cross
            wall1[target, leftslice] = -cross
        drive = np.tile(np.sin(1+np.arange(4*n)*.39), 2)
        def logz(prec):
            return (drive@np.linalg.solve(prec, drive)-logdet(prec))/2
        close(logz(wall1)-logz(wall0), loggamma, 2.e-9)
    v = np.sqrt(2/h)*np.sin(np.pi*np.arange(1, h)/h)
    z = v@(left-j)@v/frequency[0]
    assert math.sqrt(np.prod(1-q*q)) <= gam+1e-10
    assert gam <= math.sqrt(1-(q[0]*(1-z)/(1+z))**2)+1e-10
    u = np.abs(np.sin(np.pi*np.arange(2*h)/h))/math.sqrt(h)
    close(u@lap@u, evals[0])
    close(u@omega@u/frequency[0], z)
    # 直接积分任意固定两步半热核的对角与正谱几何和的单模核对。
    ar = 2*np.arcsinh(.5*np.sqrt((mu/k)**2+4*np.sin(np.pi*np.arange(2*h)/(2*h))**2))
    for ell in (.4, 1.3):
        t = np.exp(-ell*k*ar)
        diagonal = np.sqrt(1/(1-t*t)*(1+t)/(1-t))
        close(diagonal, 1/(1-t), 1e-9)
    return gam


def gaussian_tests():
    count = 0
    for k in (2, 3, 4, 8, 16, 24, 32):
        vals = []
        for p in sorted(set((1, 2, 3, max(1, k//8), max(1, k//4), max(1, k//2), k))):
            vals.append(scalar_field(k, p, full=(k <= 8)))
            count += 1
        assert min(np.diff(vals)) >= -1.e-10
        if k >= 8:
            assert scalar_field(k, k)-scalar_field(k, k//8) > .036
    print('EXB26–36  %d 组高斯墙。最近一组 k=32 的两端纯度为 %.8f 与 %.8f。' %
          (count, scalar_field(32, 4), scalar_field(32, 32)))


def constants():
    # Machin 恒等式与交错余项给出有理圆周率区间。
    def atan_bounds(z):
        s = sum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(12))
        return s, s+z**25/25
    a, b = atan_bounds(F(1, 5))
    c, d = atan_bounds(F(1, 239))
    lo, hi = 16*a-4*d, 16*b-4*c
    assert F(314159, 100000) < lo < hi < F(31416, 10000)
    assert 8/hi**2 > F('0.8105')
    assert F('0.1801') < 16/(9*hi**2) < 16/(9*lo**2) < F('0.1802')
    mu = F(1, 1000)
    assert 1-F('0.1801')*(mu**2+lo**2)/(mu**2+hi**2/4) < F('0.28')
    assert (F('0.413')-F(1, 1500)-2*F('0.1802'))**2 > F('0.0094')*F('0.28')
    assert mu**2+hi**2/4 < F('1.571')**2
    x = F('1.571')/8
    upper = sum(x**i/math.factorial(i) for i in range(11))+x**11/math.factorial(11)/(1-x/12)
    assert 1/upper > F('0.82')
    assert F('0.82')*(1-F('0.413'))/(1+F('0.413')) > F('0.34')
    assert 1-F('0.34')**2 < F('0.941')**2
    assert sum(lo**i/math.factorial(i) for i in range(17)) > F('23.1')
    assert 1-1/F('22.1') > F('0.977')**2
    # EXB25 允许新旧两种密度之和不一致。
    tests = 0
    for p, q, a, b in product(range(1, 9), repeat=4):
        assert p*abs(min(1, F(a, p))-min(1, F(b, q))) <= 2*abs(p-q)+abs(a-b)
        tests += 1
    print('EXB25、35–36  %d 组有理裁剪，纯度差下界 0.036 的常数全部通过。' % tests)


def deletion_tests():
    # 未抹的两步普通墙，逐一删去左右之一或整个区间的行。
    hard = tile().transpose(2, 3, 0, 1).reshape(36, 6, 6)/32
    mixed = hard[:, None, :, :]@hard[None, :, :, :]/6
    full = np.einsum('ijab,ijcd->ijacbd', mixed, mixed).reshape(36, 36, 36, 36)
    s = np.einsum('iab,icd->acbd', hard, hard).reshape(36, 36)/36**2
    answer = 36*(s@s)
    close(full.mean(axis=0), answer)
    close(full.mean(axis=1), answer)
    close(full.mean(axis=(0, 1)), answer)
    close(np.mean((answer-1)**2), np.trace(np.linalg.matrix_power(s, 4))-1)
    close(full.mean(axis=3), 1)
    close(full.mean(axis=2), 1)
    # 用非交换小群独立检查“纵键已给、内框架抹去”的卷积恒等式。
    obs = .2*np.eye(6)+.8/6
    pair = np.einsum('ig,ih->ghi', obs, obs).reshape(36, 6)
    pair /= pair.mean(1)[:, None]
    ker = pair[:, mul[inv[:, None], np.arange(6)[None, :]]]/6
    norm = np.linalg.svd(ker-1/6, compute_uv=False)[:, 0].max()
    size = np.sqrt(np.mean((pair-1)**2, axis=1)).max()
    assert norm < .9 and size <= 2*math.sqrt(6)
    links = (1, 2, 3)
    x, y = 4, 3
    raw = np.empty((3, 36), dtype=int)
    for j, (a, b) in enumerate(product(range(6), repeat=2)):
        route = (x, a, b, y)
        for i in range(3):
            raw[i, j] = mul[mul[route[i], links[i]], inv[route[i+1]]]
    goal = mul[mul[mul[mul[x, links[0]], links[1]], links[2]], inv[y]]
    assert (mul[mul[raw[0], raw[1]], raw[2]] == goal).all()
    direct = np.einsum('iv,jv,kv->ijk', *(pair[:, j] for j in raw))/36
    conv = np.einsum('ia,jab,kb->ijk', ker[:, 0], ker, ker[:, :, goal])*6
    close(direct, conv)
    assert np.max(np.abs(direct-1)) <= size*size*norm+1e-11
    # SU(2) 的中心条件密度。检查字符界和固定 z 的反号变换。
    theta = np.linspace(math.pi/6, 5*math.pi/6, 521)
    for d in range(3, 64, 2):
        assert np.max(np.abs(np.sin(d*theta)/(d*np.sin(theta)))) <= 2/3+1e-12
    identity = np.array([1., 0, 0, 0])
    for j in range(1, 51):
        z = np.array([1., 2., j, -3.])
        z /= np.linalg.norm(z)
        axis = np.cross(z[1:], np.array([2., 1., 3.]))
        axis /= np.linalg.norm(axis)
        reflection = np.eye(4)
        reflection[1:, 1:] -= 2*np.outer(axis, axis)
        close(reflection@z, z)
        close(np.linalg.det(reflection), -1)
        a, b = np.array([2., -3., j, 1.]), np.array([j, 2., 3., 4.])
        def score(u, v):
            return np.linalg.det([identity, z, u, v]) * (u@v) * z[0]
        close(score(a, b), -score(reflection@a, reflection@b), 1.e-8)
    print('EXB37–43 两步双墙共 %s 个端表项，%s 组双标签路径卷积及反号变换。' %
          (format(full.size, ','), format(conv.size, ',')))


def compact_tests():
    # 二乘三周期标量场的全部删边。保留真实方向重数，含长度二的平行边。
    edges = []
    for x, y in product(range(2), range(3)):
        for u, v in [((x+1) % 2, y), (x, (y+1) % 3)]:
            z = np.eye(6)[3*x+y]-np.eye(6)[3*u+v]
            edges.append(np.outer(z, z))
    masks = np.array(list(product((0, 1), repeat=len(edges))))
    prec = .073*np.eye(6)+np.tensordot(masks, np.array(edges), axes=(1, 0))
    signs, d = np.linalg.slogdet(prec)
    assert signs.min() > 0
    assert np.max(d[-1]-d-(12-masks.sum(1))*math.log1p(2/.073)) < 1e-10
    # 公共下端与整圆二次型，离散紧化比较保持小于等于号。
    configs = np.array(list(product(range(-3, 4), repeat=2)), dtype=float)
    inside = (np.max(np.abs(configs), axis=1) <= 2)
    def transfer(shift, reset, trim):
        q = configs + shift*configs**3
        site = np.exp(-.5*.073*(q*q).sum(1))
        intra = (np.exp(-.5*(q[:, 0]-q[:, 1])**2)+reset)**2
        edge = np.sqrt(intra*site)
        if trim:
            edge *= inside
        between = np.prod(np.exp(-.5*(q[None, :, :]-q[:, None, :])**2)+reset, axis=-1)
        return between*np.outer(edge, edge)
    t, cut, updated = (transfer(0, 0, False), transfer(0, 0, True),
                       transfer(1e-7, 1e-5, True))
    scale = np.linalg.eigvalsh(t)[-1]
    t, cut, updated = (a/scale for a in (t, cut, updated))
    assert np.linalg.eigvalsh(updated).min() >= -1e-12
    for power in range(1, 6):
        lower = np.linalg.matrix_power(cut, power)*math.exp(-.005)
        for high in (t, updated):
            upper = np.linalg.matrix_power(high, power)
            assert np.min(upper-lower) > -1e-12
            assert np.linalg.norm(upper-lower)**2 <= np.trace(upper@upper-lower@lower)+1e-10
    # 按两套非对易正 Kraus 核，核首向量平方根、纯度及交叉扰动的预算。
    checks = 0
    for n in range(2, 7):
        for shift in (.1, .42, 1., 1.7):
            seq = np.arange(n*n).reshape(n, n)
            def maps(step):
                out = []
                for i in range(3):
                    z = .7+.45*np.sin((.3+.1*i)*seq+step+i)
                    out.append((z@z.T+(.03+i*.1)*np.eye(n))/n)
                return np.array(out)
            def family(ms):
                return sum(np.kron(m, m) for m in ms)/len(ms)
            old, new = maps(0.), maps(shift)
            z = math.sqrt(np.linalg.eigvalsh(family(old))[-1])
            old /= z
            new /= z
            low = np.minimum(old, new)
            def pf(ms):
                t, v = np.linalg.eigh(family(ms))
                phi = v[:, -1].reshape(n, n)
                if phi.sum() < 0:
                    phi *= -1
                close(phi, phi.T)
                assert np.linalg.eigvalsh(phi).min() >= -1e-10
                return t[-1], phi, matrix_evaluation(phi, lambda x: np.sqrt(np.maximum(0, x)))
            l0, a, aa = pf(old)
            l1, b, bb = pf(new)
            close(l0, 1)
            diff = bb-aa
            assert np.linalg.norm(diff@diff) <= np.linalg.norm(b-a)+1e-10
            def mass(ms):
                return np.vdot(a.ravel(), family(ms)@a.ravel())
            for high in (old, new):
                assert mass(high-low) <= mass(high)-mass(low)+1e-10
            def phi_obs(r):
                x = r@r.T
                return np.trace(x@x)/np.trace(x)
            for u, v in zip(old, new):
                r, s = aa@u@aa, bb@v@bb
                assert abs(phi_obs(r)-phi_obs(s)) <= 3*(np.linalg.norm(r)+np.linalg.norm(s))*np.linalg.norm(r-s)+1e-12
            def mixed(us, vs):
                lhs = 0.
                for m, u, v in zip(old, us, vs):
                    h = a@m@a
                    z = np.vdot(m, h)
                    p = m*h/z
                    pm = p/m
                    ratio = np.einsum('ij,rs,is,rj->', pm, pm, u, v)
                    close(ratio, np.trace((h@u.T)@(h@v.T))/z**2)
                    lhs += z*ratio/len(old)
                assert lhs <= math.sqrt(mass(us)*mass(vs))+1e-10
            for u in (old, new, new-low):
                for v in (old, new, old-low):
                    mixed(u, v)
                    checks += 1
            close(mass(old), 1)
            close(np.vdot(b.ravel(), family(new)@b.ravel()), l1)
    # 周期两端的和差模方差比，从两段精度直接求逆。
    count = 0
    for a, m, b in product((.0003, .04, .2, 1., 4.), (1, 4, 13), (2, 6, 21)):
        u, v = math.exp(-m*a), math.exp(-b*a)
        op = np.array([[1., u], [u, 1.]])
        ratio = np.array([[v*v, -v], [-v, v*v]])/(1-v*v)
        cl = np.linalg.inv(np.linalg.inv(op)+ratio)
        for signum in (1, -1):
            w = np.array([1., signum])
            close((w@cl@w)/(w@op@w), (1+signum*v)/(1-u*v), 5e-8)
            count += 1
    print('EXB44–54 %d 个删边子集，%d 个交叉扰动及 %d 个回程方差比。' %
          (len(masks), checks, count))


if __name__ == '__main__':
    quaternion_tests()
    transfer_tests(exact_rectangles())
    circle_tests()
    poisson_tests()
    gaussian_tests()
    constants()
    deletion_tests()
    compact_tests()
    if '--lean' in sys.argv:
        check_lean()
    print('EXB 复算完成。')

