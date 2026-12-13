"""第 85 轮。Python 3.11 及以上标准库，有限恒等式和例子的复算。"""
from collections import defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, prod

getcontext().prec = 64
ZERO = D(0)
TOL = D("1e-51")


def dec(x):
    if isinstance(x, D):
        return x
    return D(x.numerator) / D(x.denominator)


@cache
def log(x):
    return dec(x).ln()


def same(x, y):
    assert abs(x - y) < TOL, (x, y)


def normalized(p):
    s = sum(p.values())
    return {x: v / s for x, v in p.items()}


def sub(x, a):
    return tuple(x[i] for i in a)


def marginal(p, a):
    out = defaultdict(F)
    for x, v in p.items():
        out[sub(x, a)] += v
    return dict(out)


def tensor(p, groups):
    marginals = [(a, marginal(p, a)) for a in groups]
    out = {x: prod(q[sub(x, a)] for a, q in marginals) for x in p}
    assert sum(out.values()) == 1
    return out


def mean_log(p, q):
    return sum(dec(v) * log(q[x]) for x, v in p.items())


def kl(p, q):
    return mean_log(p, p) - mean_log(p, q)


def entropy(p, a=None):
    q = p if a is None else marginal(p, a)
    return -mean_log(q, q)


def mi(p, a, b, c=()):
    return entropy(p, a+c) + entropy(p, b+c) - entropy(p, c) - entropy(p, a+b+c)


def tc(p, groups):
    return sum(entropy(p, a) for a in groups) - entropy(p)


def partition_test():
    # 两空间列，每列四个二值读数，每列两时位组成一只四维盒。
    states = tuple(product((0, 1), repeat=8))
    raw = normalized({x: F(2 ** sum(x[i] == x[i-1] for i in range(8)))
                      for x in states})
    tilt = normalized({x: p*(1+4*(x[0] == x[2] == x[4] == x[6]) + x[5])
                       for x, p in raw.items()})
    groups = [(i, i+1) for i in range(0, 8, 2)]
    independent = tensor(tilt, groups)
    raw_blocks = tensor(raw, groups)
    for a in groups:
        assert marginal(tilt, a) == marginal(independent, a)
    same(kl(raw, raw_blocks) + kl(raw_blocks, raw),
         mean_log(raw, raw)-mean_log(raw_blocks, raw))
    same(kl(independent, raw)+kl(tilt, independent),
         kl(tilt, raw)+mean_log(tilt, raw)-mean_log(independent, raw))
    cells = [(i,) for i in range(8)]
    times = [(i, i+4) for i in range(4)]
    same(tc(tilt, cells), kl(tilt, independent)+tc(independent, cells))
    same(tc(independent, times), tc(independent, cells))
    same(tc(independent, times),
         sum(mi(tilt, (i,), (j,)) for i, j in groups))
    assert sum(mi(tilt, (i,), (j,)) for i, j in times) <= tc(tilt, cells) + TOL

    # 以两次单独条件抽样替换 A，直接核对熵增和最近邻密度乘积。
    indices = ((0, (1, 7), (2,)), (4, (3, 5), (6,)))
    base = (1, 2, 3, 5, 6, 7)
    q = marginal(tilt, base)
    resampled = {x: q[sub(x, base)] for x in states}
    for i, c, _ in indices:
        num, den = marginal(tilt, (i,) + c), marginal(tilt, c)
        for x in states:
            resampled[x] *= num[sub(x, (i,)+c)] / den[sub(x, c)]
    assert sum(resampled.values()) == 1
    gain = entropy(resampled)-entropy(tilt)
    assert gain + TOL >= sum(mi(tilt, (i,), d, c) for i, c, d in indices)
    same(gain, kl(tilt, raw)-kl(resampled, raw))
    for i, c, _ in indices:
        for x in states:
            y = list(x)
            y[i] = 1-x[i]
            y[(i+3) % 8] = 1-x[(i+3) % 8]
            y = tuple(y)
            xx = x[:i]+(y[i],)+x[i+1:]
            yy = y[:i]+(x[i],)+y[i+1:]
            assert raw[x]*raw[y] == raw[xx]*raw[yy]
    print("T2, T6–T7, T32, T38–T39    256 states, entropy gain %.12f" % gain)


I = range(3)
M = ((8, 2, 1), (2, 7, 2), (1, 2, 8))
K = tuple(tuple(F(sum(M[i][j]*M[l][j] for j in I), 121)
                for l in I) for i in I)
assert all(sum(r) == 1 for r in K)


@cache
def power(t):
    if t == 0:
        return tuple(tuple(F(i == j) for j in I) for i in I)
    prev = power(t-1)
    return tuple(tuple(sum(prev[i][k]*K[k][j] for k in I)
                       for j in I) for i in I)


def trace(t):
    return sum(power(t)[i][i] for i in I)


def pi(t, i):
    return power(t)[i][i] / trace(t)


def h(u, r):
    return sum(dec(power(u)[x][y]*power(r-u)[x][y]/trace(r))
               * (log(power(u)[x][y]) - log(pi(r, x)*pi(r, y))/2)
               for x, y in product(I, repeat=2))


def arcs(v, g):
    l, r = len(v), sum(v)+sum(g)
    idx = range(l)
    p, q1, q2 = {}, {}, {}
    for endpoints in product(I, repeat=2*l):
        x, y = endpoints[::2], endpoints[1::2]
        inside = prod(power(v[i])[x[i]][y[i]] for i in idx)
        if not inside:
            continue
        connect = prod(power(g[i])[y[i]][x[(i+1) % l]] for i in idx)
        p[endpoints] = inside * connect / trace(r)
        for q, t in [(q1, g), (q2, tuple(2*u for u in g[:-1])+g[-1:])]:
            ref = prod(pi(t[i-1], x[i])*pi(t[i], y[i]) for i in idx)
            q[endpoints] = dec(inside)*dec(ref).sqrt()
    assert sum(p.values()) == 1
    assert max(sum(q1.values()), sum(q2.values())) <= 1+TOL
    a = prod(trace(u) for u in g)/trace(r)
    b = prod(trace(2*u) for u in g[:-1])*trace(g[-1])**2/trace(r)**2
    assert max(dec(p[x])/q1[x] for x in p) <= dec(a)+TOL
    assert sum(dec(p[x])**2/q2[x] for x in p) <= dec(b)+TOL
    # 非平凡整体倾斜，保留零宽弧的重复端点。
    t = normalized({x: p[x]*(1+5*(x[0] == x[-1]) + x[1]) for x in p})
    total = tc(t, [(2*i, 2*i+1) for i in idx])
    assert total <= min(kl(t, p)+log(a), 2*kl(t, p)+log(b))+TOL
    if l == 2:
        lhs = mi(p, (0, 1), (2, 3))
        rhs = log(trace(r))+h(g[0], r)+h(g[1], r)-h(r-v[0], r)-h(r-v[1], r)
        same(lhs, rhs)
        i0 = h(g[0], r)+h(r-g[0], r)-log(trace(r))
        assert lhs <= i0+log(trace(g[1]))-log(trace(r))+TOL
    return len(p)


def transfer_test():
    for u, x, y in product(range(1, 16), I, I):
        assert power(u)[x][y]**2 <= power(u)[x][x]*power(u)[y][y]
        assert sum(a*a for a in power(u)[x]) == power(2*u)[x][x]
    cases = [((0, 0), (2, 3)), ((0, 2), (3, 1)), ((3, 1), (1, 4)),
             ((1, 2, 0), (2, 1, 3)), ((1, 1, 3), (1, 1, 1)),
             ((0, 1, 0, 1), (2, 3, 1, 2))]
    count = sum(arcs(v, g) for v, g in cases)
    # 相邻步的凸性，外挪半格后的两种下端与上端。
    r = 28
    i = {t: h(t, r)+h(r-t, r)-log(trace(r)) for t in range(1, r)}
    d = {t: i[t]-i[t+2] for t in range(1, r-2)}
    for t in range(3, 11):
        assert i[t+1]-i[t+2]+TOL >= max(d[t+2]/2, d[t]-d[t-2]/2)
        assert i[t]-i[t+3] <= 3*d[t]/2+TOL
    print("T5, T23, T25, T30            %d arc configurations" % count)


def collar_test():
    # 外向逐坐标投影。非内部单位面投到同一皮面上，或退化。
    def point(x):
        return tuple(min(2, max(i, 0)) for i in x)

    def depth(x):
        return max(max(-v, v-2) for v in x)

    steps = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))

    def add(x, u):
        return tuple(a+b for a, b in zip(x, u))

    count = 0
    for x in product(range(-2, 5), repeat=4):
        for u, v in combinations(steps, 2):
            face = (x, add(x, u), add(add(x, u), v), add(x, v))
            if max(map(depth, face)) <= 0:
                continue
            images = tuple(map(point, face))
            assert len(set(images)) in (1, 2, 4)
            assert any(len(set(c)) == 1 and c[0] in (0, 2) for c in zip(*images))
            levels = tuple(max(0, depth(y)) for y in face)
            assert max(levels)-min(levels) <= 1
            if max(levels) > 2:
                assert min(levels) >= 2
            count += 1
    print("T1, T36                       %d projected exterior faces" % count)


def convolution(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def hidden_test():
    p = F(1, 5)
    c = log((1-p)/p)/2
    binary = -dec(p)*log(p)-dec(1-p)*log(1-p)
    target = dec(1-2*p)*c

    def prob(n, k):
        return (p**k*(1-p)**(n-k) + (1-p)**k*p**(n-k))/2

    def block(n):
        return [comb(n, k)*prob(n, k) for k in range(n+1)]

    for h, q in ((2, 3), (5, 6), (7, 15), (12, 32)):
        counts = block(h)
        e = -sum(dec(x)*log(prob(h, k)) for k, x in enumerate(counts))
        assert dec(h)*binary-TOL <= e <= dec(h)*binary+log(2)+TOL
        hist = [F(1)]
        for _ in range(q):
            hist = convolution(hist, counts)
        assert sum(hist) == 1
        n = h*q
        cross = -sum(dec(x)*log(prob(n, k)) for k, x in enumerate(hist))
        reverse = (cross-q*e)/n
        full = -sum(dec(x)*log(prob(n, k)) for k, x in enumerate(block(n)))
        forward = (q*e-full)/n
        assert -TOL <= forward <= log(2)/h+TOL
        assert target-log(2)/h-c/dec(q).sqrt()-TOL <= reverse <= target+TOL
        assert reverse >= -TOL
    print("T42   static hidden line     H=%d blocks=%d forward %.8f reverse %.8f" %
          (h, q, forward, reverse))
    print("T42   limiting reverse KL    one line %.12f, four species %.12f" %
          (target, 4*target))


def local_window_test():
    states = tuple(product((0, 1), repeat=8))
    raw = normalized({x: F(2 ** sum(x[i] == x[i-1] for i in range(8))
                             * 3 ** sum(x[i] == x[i+4] for i in range(4)))
                      for x in states})
    w, y = (0, 2, 4, 6), (1, 3, 5, 7)
    near_w, near_y = (0, 2, 6), (1, 3, 7)

    @cache
    def ent(a):
        return entropy(raw, a)

    def h0(c):
        c = tuple(sorted(c))
        return ent((0,)+c)-ent(c)

    full, local = ZERO, ZERO
    for k in range(4):
        for prefix in combinations(w[1:], k):
            weight = 4*comb(3, k)
            full += h0(prefix+y)/weight
            near = tuple(t for t in prefix if t in near_w)
            local += h0(near+near_y)/weight
    same(full, (ent(w+y)-ent(y))/4)
    upper = (ent(w[:2]+y[:2])-ent(y[:2]))/2
    assert full < local <= upper+TOL
    assert upper-full <= ent(w[:2]+y[:2])/2-ent(w+y)/4+TOL
    print("T27, T29, T45                 random prefix error %.12f" % (local-full))


def pin_test():
    count = 0
    for s, h0, r in ((3, 4, 24), (4, 6, 32), (6, 8, 42)):
        p = {(a, x, y, b): power(h0)[a][x]*power(s)[x][y]*K[y][b]
             * power(r-s-h0-1)[b][a]/trace(r)
             for a, x, y, b in product(I, repeat=4)}
        assert sum(p.values()) == 1
        old = mi(p, (1,), (2,), (3,))
        pinned = mi(p, (1,), (2,), (0, 3))
        b1 = mi(p, (0,), (2, 3))-mi(p, (0,), (3,))
        b2 = mi(p, (0,), (1, 2, 3))-mi(p, (0,), (1, 3))
        same(old-pinned, b1-b2)
        same(pinned, h(s, r)-h(s+1, r)-h(s+h0, r)+h(s+h0+1, r))
        count += 1
    for s in range(3, 15):
        for d in (lambda j: F(1, j*j), lambda j: F(1, 2**j)):
            start = d(s+1)
            remainder = d(64*s+1)
            tower = [d((2**j)*s+1)-d((2**(j+1))*s+1) for j in range(6)]
            assert min(tower) >= 0 and start == sum(tower)+remainder
    print("T43–T44, T48–T49              %d four-slice laws, 24 towers" % count)


def noisy_circles():
    p = F(1, 5)
    b = log(p*(1-p))/2
    c = log((1-p)/p)/2
    for r, width in ((6, 2), (8, 4), (10, 2)):
        states = tuple(product((0, 1), repeat=r))
        law = normalized({x: F(1, r**(2*sum(x[i] != x[i-1] for i in range(r))))
                          for x in states})
        for i in range(r):
            law = {x: (1-p)*law[x]+p*law[x[:i]+(1-x[i],)+x[i+1:]]
                   for x in states}
        assert sum(law.values()) == 1
        q = tensor(law, [tuple(range(i, i+width)) for i in range(0, r, width)])
        assert 0 < kl(law, q) <= 2*log(2)*r/width + TOL
        assert kl(q, law) > 0
        excess = mean_log(q, law)/r-b
        for a in (D("0.125"), D("0.5"), D("0.75")):
            bound = a*c*c*width/2 + log(2)/(a*r) + (1+D(r)**(-2*a)).ln()/a
            assert -TOL <= excess <= bound+TOL
    print("T42   finite hidden circles   R=6,8,10 with independent output noise")


if __name__ == "__main__":
    partition_test()
    transfer_test()
    collar_test()
    hidden_test()
    noisy_circles()
    local_window_test()
    pin_test()
    print("PASS")

