#!/usr/bin/env python3
"""第 162 轮 CE 的有限复算，完全离线，标准库。"""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, exp, expm1, fsum, gcd, isclose, log1p, pi, sin, sqrt, tanh
from cmath import exp as cexp
from pathlib import Path
import re


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def transpose(a):
    return tuple(zip(*a))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def mat(a, b):
    return tuple(tuple(dot(r, c) for c in transpose(b)) for r in a)


def scale(t, a):
    return tuple(tuple(t*s for s in row) for row in a)


def mod2(a):
    return tuple(tuple(s % 2 for s in row) for row in a)


def gf(a, b):
    return mod2(mat(a, b))


def act(a, v):
    return tuple(dot(r, v) % 2 for r in a)


def congruence(a, p):
    return gf(gf(transpose(p), a), p)


def rank2(a):
    rows = [list(row) for row in a]
    r = 0
    for j in range(len(rows[0])):
        pivot = next((k for k in range(r, len(rows)) if rows[k][j]), None)
        if pivot is not None:
            rows[pivot], rows[r] = rows[r], rows[pivot]
            for i in range(r + 1, len(rows)):
                if rows[i][j]:
                    rows[i] = [b ^ c for b, c in zip(rows[i], rows[r])]
            r += 1
    return r


def swapbit(i, j, n=3):
    return tuple(tuple(int(u == v or (u, v) == (i, j))
                       for v in range(n)) for u in range(n))


def det2(a):
    return a[0][0]*a[1][1] - a[0][1]*a[1][0]


def inv2(a):
    return scale(Q(1, det2(a)), ((a[1][1], -a[0][1]), (-a[1][0], a[0][0])))


def graph(m, e):
    x, y, z = m
    a, b, c = e
    return ((0, a, b, c), (a, 0, z, y), (b, z, 0, x), (c, y, x, 0))


def static(m):
    return tuple(row[1:] for row in graph(m, ZERO)[1:])


def kernel(mu):
    return mu[1][2], mu[2][0], mu[0][1]


def sign(e, alpha):
    return (-1)**dot(e, alpha)


ZERO = (0, 0, 0)
BITS = tuple(product(range(2), repeat=3))


def charge(m, alpha, a, plus, minus):
    if m == ZERO:
        return a + (plus + minus if alpha == ZERO else 0)
    return plus if alpha == ZERO else minus if alpha == m else 0


def check_fourier():
    # 三个磁位和三个电位覆盖全部四圈图。
    ranks = Counter()
    checks = 0
    for m, e in product(BITS, repeat=2):
        eta = graph(m, e)
        r = rank2(eta)
        ranks[r] += 1
        assert r == (0 if m == e == ZERO else 4 if dot(m, e) % 2 else 2)
        for a, plus, minus in product(range(3), repeat=3):
            values = 8*a + plus + minus, plus + minus, plus - minus
            direct = sum(sign(e, alpha)*charge(m, alpha, a, plus, minus)
                         for alpha in BITS)
            assert direct == values[r//2]
            reverse = sum(sign(e, f)*values[rank2(graph(m, f))//2] for f in BITS)
            assert reverse == 8*charge(m, e, a, plus, minus)
            checks += 1
    assert ranks == {0: 1, 2: 35, 4: 28}
    # 单有七份非零电荷时秩二系数为负，满秩系数可以为负。
    assert all(sum(sign(e, alpha) for alpha in BITS[1:]) == -1 for e in BITS[1:])
    assert charge((0, 0, 1), (0, 0, 1), 0, 0, 1) == 1
    print(f"CE1/20/31  rank counts {dict(sorted(ranks.items()))}, Fourier cases {checks}")


def check_changes_of_basis():
    gen = tuple(swapbit(i, j) for i, j in permutations(range(3), 2))
    seen = {eye(3): eye(3)}
    queue = list(seen)
    for p in queue:
        for t in gen:
            v = gf(t, p)
            if v not in seen:
                seen[v] = gf(seen[p], t)
                queue.append(v)
    assert len(seen) == 168
    marks = 0
    for p, inverse in seen.items():
        assert gf(inverse, p) == eye(3)
        assert {act(p, m) for m in BITS[1:]} == set(BITS[1:])
        for m in BITS:
            mu = static(m)
            mc = act(p, m)
            muc = congruence(mu, inverse)
            assert kernel(muc) == mc
            assert {alpha for alpha in BITS if act(mu, alpha) == ZERO} == (
                set(BITS) if m == ZERO else {ZERO, m})
            for alpha in BITS:
                ac = act(p, alpha)
                assert charge(m, alpha, 5, 3, 1) == charge(mc, ac, 5, 3, 1)
                for e in BITS:
                    assert sign(e, alpha) == sign(act(transpose(inverse), e), ac)
                    marks += 1
    # CE8 删整圈，三角形先变成不超过两条边的图。
    tri = 0
    for m in BITS:
        mu = static(m)
        for i, j, k in permutations(range(3)):
            shear = swapbit(j, i) if mu[j][k] and mu[i][k] else eye(3)
            out = congruence(mu, shear)
            assert sum(kernel(out)) <= 2
            assert out[j][k] == mu[j][k]
            assert out[i][k] == (mu[i][k] ^ (shear[j][i] & mu[j][k]))
            tri += 1
    transitions = {(sum(m), sum(act(t, m))) for m, t in product(BITS, gen)}
    assert {(1, 2), (2, 3)} <= transitions
    # CE17 两道普通角，CE16a 公因子与任意角的整消元。
    hb = 0
    for i, j, e in product(range(2), range(2), BITS):
        p = ((1, 2, 0, 0), (0, -1, 0, 0), (0, -i, 1, 0), (0, -j, 0, 1))
        ep = (e[0] ^ i*e[1] ^ j*e[2], e[1], e[2])
        assert congruence(graph(ZERO, e), p) == graph(ZERO, ep)
        geometry = ((1, 0, 0, 0), (Q(1, 2), 1, 0, 0),
                    (Q(i, 2), 0, 1, 0), (Q(j, 2), 0, 0, 1))
        lifted = mat(geometry, p)
        assert transpose(lifted)[1] == (2, 0, 0, 0)
        assert transpose(lifted)[0] == (1, Q(1, 2), Q(i, 2), Q(j, 2))
        hb += 1
    reductions = 0
    for q in range(1, 13):
        for a in range(2*q):
            g = gcd(a, q)
            d, u = q//g, a//g
            l = pow(u, -1, d) if d > 1 else 0
            j = (l*u - 1)//d
            assert det2(((l, d), (-j, -u))) == -1
            assert Q(l*a, q) - j == Q(1, d)
            for b, c in product(range(q), repeat=2):
                assert (Q(d*b, q), Q(d*c, q)) == (Q(b, g), Q(c, g))
                reductions += 1
    print(f"CE8/16a/17/30  GL(3,2) {len(seen)}, pairings {marks}, "
          f"unbendings {tri}, half shifts {hb}, reductions {reductions}")


def check_positive_stretch():
    def diag(x, y):
        return ((x, 0), (0, y))

    def oblique(s, direction):
        return scale(Q(1, 2), ((1+s, direction*(s-1)), (direction*(s-1), 1+s)))

    word = [oblique(Q(3, 4), 1), oblique(Q(5, 4), -1), diag(Q(1, 2), 1),
            oblique(Q(3, 2), 1), oblique(Q(1, 2), -1),
            diag(1, Q(16, 15)), diag(Q(8, 3), 1)]
    inverse = [inv2(t) for t in reversed(word)]
    shear = ((1, 1), (0, 1))
    k = Q(16, 3)
    path = eye(2)
    for source, expected in ((word, shear), (inverse, inv2(shear))):
        original = expanded = eye(2)
        for t in source:
            assert det2(t) > 0
            original = mat(t, original)
            new = t if det2(t) >= 1 else scale(Q(1, det2(t)), t)
            assert new == transpose(new)
            assert det2(new) >= 1 and new[0][0]+new[1][1] == 1+det2(new)
            expanded = mat(new, expanded)
            path = mat(new, path)
        assert original == expected
        assert expanded == scale(k, expected)
    assert path == scale(k*k, eye(2))
    for m0, big in [(Q(1, 2), 2), (Q(1, 10), 7), (1, 1)]:
        for j in range(8, 24):
            delta = Q(1, 2**j)
            lo, hi = delta*m0/2, 2*delta*big
            assert max(lo, lo**2) <= delta*m0 <= delta*big <= hi <= 1
            assert max(k*lo/k, lo/k) <= delta*m0 <= delta*big <= min(k*hi, hi)
            w = Q(7, 3)
            r, length = delta**2, 1/delta
            x, t = r*length, w/(r**3*length)
            assert x*t*r*r == (2*x)*(t/2)*r*r == w
            assert t/r == w/delta**7
    print(f"CE19/23/29  14 expanding steps, midpoint scale {k}, final scale {k*k}")


def convolve(p, q):
    out = [Q(0)]*(len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def value(p, x):
    out = Q(0)
    for c in reversed(p):
        out = out*x + c
    return out


def check_moments():
    def delta(f, k, n=4):
        return sum((-1)**j*comb(n, j)*f(k+j) for j in range(n+1))

    spectra = [(Q(1, 9), 3), (Q(2, 5), 1), (Q(4, 7), 2), (Q(9, 10), 5)]
    signal = lambda t: sum(y**t*n for y, n in spectra)
    base = lambda t: 713 + 9*t - 13*t*t
    trace = lambda t: base(t) + signal(t)
    for k in range(1, 10):
        assert delta(base, k) == 0
        assert delta(trace, k) == sum(y**k*(1-y)**4*n for y, n in spectra)
        for n in range(1, 5):
            assert delta(trace, k*n, 4*n) == sum(
                (y**k*(1-y)**4)**n*d for y, d in spectra)
    for y, count in spectra:
        assert 3*y-3*y**2+y**3 == 1-(1-y)**3
        # 在有限支撑上用插值，独立恢复 CE19 的原始整数。
        p = [Q(1)]
        for x, _ in spectra:
            if x != y:
                p = convolve(p, [-x/(y-x), 1/(y-x)])
        weighted = sum(c*delta(trace, k+1) for k, c in enumerate(p))
        assert weighted == count*y*(1-y)**4
        square = [y*y, -2*y, 1]
        damping = [1-y*y, 2*y, -1]
        detector = square
        for n in range(19):
            assert sum(abs(c) for c in detector) <= 4*5**n
            for x in [Q(0), Q(1), y, Q(1, 2)]:
                assert value(detector, x) == (x-y)**2*(1-(x-y)**2)**n >= 0
            detector = convolve(detector, damping)
    # CE9 模型，非投影的迹差可由两端热弧观测。
    for vals in product([Q(0), Q(1, 3), Q(1, 2), Q(1)], repeat=4):
        defect = sum(v-v*v for v in vals)
        assert defect >= 0
        assert (defect == 0) == all(v in (0, 1) for v in vals)
    assert 0 < 2*exp(-pi) < 0.087
    for x in [Q(1, 3), Q(1), Q(4), Q(15)]:
        for n in [2, 10, 40]:
            t = (4*x/(1+x)**2)**n
            assert 0 < t <= 1 and (t == 1) == (x == 1)
    print(f"CE3/7/9/15/16/22/28  moment recoveries {len(spectra)}, "
          f"projection tests 256, contraction {2*exp(-pi):.10f}")


def check_counts():
    # 只作有限密度窗，测试时避开人工截断的两端。
    data = [(Q(16)**j*s, (j % 3, (j+1) % 4, (2*j+1) % 5))
            for j, s in product(range(-19, 7), [Q(1), Q(3, 2)])]
    settings = [(ZERO, ZERO), (ZERO, (0, 0, 1)),
                ((1, 0, 1), ZERO), ((1, 0, 1), (1, 0, 1))]
    tests = 0
    for e in [Q(1, 5), Q(1, 11), Q(7, 16)]:
        for k in range(1, 12):
            t = 2**k
            drops = []
            for m, alpha in settings:
                def below(s, cutoff):
                    return sum(charge(m, alpha, *row) for nu, row in data
                               if nu*s**3 < cutoff)
                loss = below(1, e) - below(t, e/t)
                window = sum(charge(m, alpha, *row) for nu, row in data
                             if e/16**k <= nu < e)
                assert loss == window
                drops.append(loss)
                tests += 1
            trivial, electric, plus, minus = drops
            assert trivial == electric + plus + minus
            assert trivial + 7*electric == 8*electric + plus + minus
    # CE35 仅为体积表的移位核对。expm1 消掉小密度处的常数。
    def tower(v):
        return fsum(expm1(-v*16.0**j) if j < 0 else exp(-v*16.0**j)
                    for j in range(-30, 12))
    for v in [1/73, 1/2, 1.0, 7.125, 8192.0]:
        assert abs(tower(v) - 1 - tower(16*v)) < 2e-14
    print(f"CE32/35  sector annuli {tests}, telescoping tests 5")


def theta_direct(t):
    return 1 + 2*fsum(exp(-pi*t*j*j) for j in range(1, 501))


def flux(x, y, z, j, rho, g):
    total = 1.0
    for length in (x, y, z):
        t = j*rho*length*length/(y*z)
        total *= (theta_direct(t*g*g)*theta_direct(t/(g*g)))**3
    return total


def oscillator_log(lengths, t, cutoff=10):
    # 只比较有限振子截断。两端每个活跃方向用同样的截断。
    qs = [tuple(k*r for k in range(-cutoff, cutoff+1)) for r in lengths]
    return -6*fsum(log1p(-exp(-2*pi*t*sqrt(dot(v, v))))
                   for v in product(*qs) if any(v))


def check_controls():
    v1, v3 = [1/tanh(pi*j/32) for j in (1, 3)]
    u = 2*sqrt(v1*v3)/(v1+v3)
    assert 0 < u**6 < u**2 < 1
    x, y, z = 128.0, 2.0, 1.0
    rho, g = 0.8, 1.125
    square = []
    for j in (1, 2, 3):
        s = j*rho
        flux2 = flux(x, x, z, j, rho, g)
        assert isclose(flux2, (x/(s*z))**3, rel_tol=2e-13)
        fixed = flux(x, y, z, j, rho, g)
        expected = 1.
        for r in (y/z, z/y):
            expected *= (theta_direct(s*g*g*r)*theta_direct(s*r/(g*g)))**3
        assert isclose(fixed, expected, rel_tol=2e-13)
        square.append(flux2)
        assert abs(oscillator_log((1., 1., x/z), s)
                   - oscillator_log((1., 1.), s)) < 2e-13
        assert abs(oscillator_log((1., x/y, x/z), s)
                   - oscillator_log((1.,), s)) < 2e-13
    ratio = square[0]*square[2]/square[1]**2
    assert abs(ratio - 64/27) < 2e-13
    # 纵模与零模是不同测试。共形有限热表取退化度不等的四根。
    assert 2*pi*y/x < 0.1 < 2*pi*x/x
    ks = [fsum(n*exp(-j*e) for n, e in [(1, 0), (2, .4), (7, 1.5), (1, 8.)])
          for j in (1, 2, 3)]
    assert ks[0]*ks[2] > ks[1]**2 and ks[0] > ks[1] > 1
    assert Q(3, 2)/2**30 < Q(1, 10**8)  # 固定 Zc 在连续层移后退出任何正紧段。
    print(f"CE36/37  compact U(1) bounds {u**2:.8f}, {u**6:.8f}, "
          f"Maxwell square flux ratio {ratio:.10f}, fixed YZ finite")


def check_high_frequency():
    # CE38 的正权由电 Fourier 反演得到，交换两列保持图权。
    rho = Q(2, 5)
    order = (1, 0, 2, 3)
    for m, alpha in product(BITS, repeat=2):
        w = sum(rho**(sum(m) + sum(e))*sign(e, alpha) for e in BITS)
        expected = rho**sum(m)*(1+rho)**(3-sum(alpha))*(1-rho)**sum(alpha)
        assert w == expected > 0
        eta = graph(m, alpha)
        mapped = tuple(tuple(eta[i][j] for i in order) for j in order)
        assert sum(map(sum, mapped)) == sum(map(sum, eta))
    # 比较相邻角。两斜空间边长、反射换列后的净位移保持不变。
    planes = 0
    for d in range(1, 12):
        for n in range(4*d, 150):
            theta = Q(d, n)
            other = theta / (1 + 2*theta)
            assert other == Q(d, n+2*d)
            x = Q(17, 11)
            left = x / (1+theta)
            right = x / (1-other)
            assert left + right == 2*x
            def uv(a, b):
                return a+b, b-a
            s0, x0 = uv(x, -theta*left), uv(0, left)
            s1, x1 = uv(x, other*right), uv(0, right)
            assert s0[0] == x0[0] == left and s1[0] == x1[0] == right
            assert (s0[1], x0[1]) == (-x1[1], -s1[1])
            assert x0[1] - s0[1] == x1[1] - s1[1] == 2*x
            planes += 1
    # 精确复核 CE43 的逆变元、Jacobian 与相位。
    ratios = 0
    for r in (8, 12, 21, 42, 96, 173):
        for i in range(1, 65):
            z = Q(i, 256)
            y = z/(1+2*z/r)
            assert y/(1-2*y/r) == z
            assert (1+2*z/r)**(-2) * (1-2*y/r)**(-2) == 1
            assert r*(y-z) == -2*y*y/(1-2*y/r)
            ratios += 1
    # 密集半整数频率，直接复合 Simpson 积分核对 CE44。
    h = .25
    quadratures = 0
    for r in [8., 16., 48., 96.]:
        marks = [(r*r + j*r/2, a) for j, a in [(-4, .25), (-2, 1.),
                                                (-1, .5), (0, 3.5),
                                                (1, 2.), (3, 1.)]]
        marks += [(1.5, .2), (27., .35)]
        marks += [(-v, a) for v, a in marks]
        def f(t):
            return sum(a*cexp(2j*pi*n*t) for n, a in marks)
        def u(z):
            return cexp(-2j*pi*r*z)*f(z/r)
        def sinc(q):
            return 1. if not q else sin(pi*q)/(pi*q)
        count = 16384
        area = 2*h/(3*count) * fsum(
            (1 if k in (0, count) else 4 if k % 2 else 2) *
            (1-k/count)*u(h*k/count).real for k in range(count+1))
        rhs = h*sum(a*sinc(h*(n-r*r)/r)**2 for n, a in marks)
        assert isclose(area, rhs, abs_tol=1e-10)
        assert rhs >= .99*h*sinc(h)**2*sum(a for n, a in marks if abs(n-r*r) <= r)
        for z in [.01, .08, .15, .2, .249]:
            y = z/(1+2*z/r)
            lhs = u(z) - cexp(2j*pi*r*(y-z))*u(y)
            expected = cexp(-2j*pi*r*z)*(f(z/r) - f(y/r))
            assert abs(lhs-expected) < 1e-10
        quadratures += 1
    print(f"CE38–44  angle pairs {planes}, substitutions {ratios}, "
          f"Fourier test integrals {quadratures}")


def check_corollaries():
    # 长轴四差消去磁、普通两边相同的全部体积项。
    stars = 0
    for y, z in product(range(2), repeat=2):
        if y == z == 0:
            continue
        m, e = (0, z, y), (0, y, z)
        assert static(m)[1][2] == 0
        for k in range(1, 7):
            roots = [(Q(1, 3), 2, 1, 4), (Q(3, 7), 1, 2, 0), (Q(8, 9), 3, 0, 2)]
            for w, a, plus, minus in roots:
                electric = sum(sign(e, j)*charge(ZERO, j, a, plus, minus) for j in BITS)
                magnetic = sum(charge(m, j, a, plus, minus) for j in BITS)
                assert electric == magnetic == plus+minus
                assert sum((-1)**j*comb(4, j)*w**(k+j) for j in range(5)) == (
                    w**k*(1-w)**4)
                stars += 1
    # 验 CE49 中均值开平方的一次概率。只测独立参考律。
    tests = 0
    for p in [0., .025, .125, .2, .5, .85, 1.]:
        previous = 0.
        for n in [1, 2, 4, 8, 16, 32, 64, 128]:
            avg = fsum(comb(n, j)*p**j*(1-p)**(n-j)*sqrt(j/n)
                       for j in range(n+1))
            assert previous - 1e-12 <= avg**2 <= p + 1e-12
            assert abs(avg - sqrt(p)) <= (p*(1-p)/n)**.25 + 1e-12
            previous = avg**2
            tests += 1
    print(f"CE45–49  star cancellations {stars}, square-root averages {tests}")


def check_long_box():
    # CE52 的有限四差还原，包含所有尾节点。
    for n in range(1, 97):
        coeff = convolve([1, -4, 6, -4, 1], [comb(j+3, 3) for j in range(n)])
        assert coeff[0] == 1 and not any(coeff[1:n])
        assert len(coeff[n:]) == 4
        assert max(map(abs, coeff[n:])) <= 16*(n+3)**3
    angles = 0
    for q in range(2, 18, 2):
        units = [l for l in range(q) if gcd(l, q) == 1]
        for l in units:
            for n in range(q):
                for a, g in product(range(2), repeat=2):
                    phases = [(l*s*n + a*s*g*(q//2)) % q for s in range(q)]
                    allowed = n == a*g*(q//2)
                    assert (len(set(phases)) == 1) == allowed
                    mean = sum(cexp(2j*pi*r/q) for r in phases)/q
                    assert abs(mean - int(allowed)) < 1e-12
                    angles += 1
        for n in range(2*q):
            ram = sum(cexp(2j*pi*l*n/q) for l in units)/len(units)
            assert abs(ram.imag) < 1e-12 and abs(ram.real) <= 1+1e-12
    changes = 0
    for d in (3, 5, 7, 9, 11, 13, 15, 17):
        for k in range(1, d):
            if gcd(k, d) != 1:
                continue
            l = pow(2*k, -1, d)
            j = (2*k*l-1)//d
            assert j % 2 == 1
            m = ((-j, -2*k, 0, 0), (l, d, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
            for e in BITS:
                eta = graph(ZERO, e)
                assert congruence(eta, m) == eta
            gamma = (Q(2, 3), Q(4, 7))
            geom = ((1, Q(2*k, d), 0, 0), (0, 1, 0, 0),
                    (0, gamma[0], 1, 0), (0, gamma[1], 0, 1))
            a, c, _, _ = transpose(mat(geom, m))
            assert a[0] == Q(1, d) and c == (0, d, d*gamma[0], d*gamma[1])
            assert a[1:] == tuple(Q(l, d)*x for x in c[1:])
            changes += 1
    for d in (3, 5, 7, 11, 13, 17):
        for n in range(-12, 13):
            for r in range(d):
                heat = sum(cexp(2j*pi*k*(n-r)/d) for k in range(d))/d
                assert abs(heat - int(n % d == r)) < 1e-12
    for g in BITS[1:4]:
        gy, gz = g[1:]
        for hy, hz in product(range(-3, 4), repeat=2):
            ly, lz = 2*hy+gy, 2*hz+gz
            assert Q(ly*ly, 4) + Q(lz*lz, 9) >= Q(gy, 4) + Q(gz, 9)
    print(f"CE50–60  truncations 96, phase tests {angles}, odd basis changes {changes}")


def check_document():
    text = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{(CE\d+[a-z]?)\}", text)
    expected = [f"CE{i}" for i in range(1, 61)]
    expected.insert(16, "CE16a")
    assert tags == expected, (tags, expected)
    assert text.count(r"\(") == text.count(r"\)")
    assert text.count(r"\[") == text.count(r"\]")
    assert text.count(r"\begin{") == text.count(r"\end{")
    print(f"README   {len(tags)} equation identifiers, paired math delimiters")


if __name__ == "__main__":
    check_document()
    check_fourier()
    check_changes_of_basis()
    check_positive_stretch()
    check_moments()
    check_counts()
    check_controls()
    check_high_frequency()
    check_corollaries()
    check_long_box()
    print("CE checks passed. Finite identities and numerical controls only.")
