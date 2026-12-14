"""第 107 轮。短时带权比较与向右外推的离线有理数核验。"""
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, comb, factorial, prod


def dyadic(j):
    return F(2) ** j


def mul(a, b):
    data = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            data[j + k] += x * y
    return data


def at(poly, x):
    result = 0
    for term in reversed(poly):
        result = result * x + term
    return result


def norm(poly, a=1):
    return at(list(map(abs, poly)), a)


def geometry():
    """(8) 到 (10)。同时支付两种半移空间上的全部倍率。"""
    zeta, gamma, A = F(1, 100), dyadic(-10), 64
    total = 0
    for b, c, f in product((1, 2), (1, 2), (F(1), F(1, 2))):
        target = [F(1), F(b), F(c)]
        start = [f, F(b), F(c)]
        for k0 in (16, 28):
            omega = dyadic(4 * k0)
            W = omega / f
            for j0 in (0, 2, 4):
                r = dyadic(-j0)
                q = omega * r**4
                T0 = A * dyadic(-k0) * r**3
                small = r
                while (small / 2) ** 4 >= 4 * T0:
                    small /= 2
                q1 = omega * small**4
                assert 4*T0 <= small**4 < 64*T0
                assert small <= r / 2
                assert (4*A)**4 * q**3 <= q1**4 < (64*A)**4 * q**3
                for factor in (gamma, F(1), F(2)):
                    T = factor * T0
                    s = r
                    while s > small:
                        for order in permutations(range(3)):
                            v = [s*x for x in start]
                            for j, axis in enumerate(order):
                                ell, t = v[axis], 2**j * T / s**3
                                assert 2*t <= s/4
                                swapped = v.copy()
                                swapped[axis] = 2*t
                                for d, u in ((t, v), (ell/2, swapped)):
                                    V, m = prod(u), min(u)
                                    assert all(x <= y for x, y in zip(u, target))
                                    assert d*V == T*prod(start)
                                    assert d*V*W / prod(target) == T*omega
                                    assert m >= T/s**3
                                    assert d*V/m**4 <= prod(start)*(s**4/T)**3
                                    assert (s**4/T)**3/(omega*T) <= (gamma*A)**-4
                                    # 取每步 (3) 的最大允许值，逐步核对除体积后的上界。
                                    z, w = list(u), F(5, 7)
                                    bound = w/V
                                    for i in (1, 0, 2):
                                        before = prod(z)
                                        left = zeta*z[i]
                                        R = (target[i]-left)/(z[i]-left)
                                        true_cost = zeta*before/(zeta*m)**4
                                        z[i] = target[i]
                                        w = R*(w+true_cost)
                                        bound = (bound+zeta/(zeta*m)**4)/(1-zeta)
                                        assert w/prod(z) <= bound
                                    total += 1
                                v[axis] /= 2
                            assert v == [x*s/2 for x in start]
                        s /= 2
    return total


def binomial():
    """(13) 到 (16)。有限参数只检验多项式，不代替渐近选参。"""
    N, p, pp, a = 160, F(1, 5), F(1, 16), F(1, 512)
    k = ceil(N*(p+pp)/2)
    assert k == 21 and k-1 < N*(p+pp)/2 <= k
    assert a/pp == F(1, 32)
    G = [0] * (N+1)
    for j in range(k, N):
        for h in range(N-j+1):
            G[j+h] += comb(N, j)*comb(N-j, h)*(-1)**h
    P = mul(G, G)
    assert all(x == 0 for x in P[:2*k])
    assert P[2*k] == comb(N, k)**2 and len(P) == 2*N+1
    assert norm(P, a) <= norm(G, a)**2 < F(1, 4**k)
    # 仅保留最短时刻的精度会丢掉小量。
    assert norm(P)*a**(2*k) > 1
    assert at(G, 1) == 0 and sum(j*g for j, g in enumerate(G)) == -N
    assert at(P, 1) == 0 and sum(j*g for j, g in enumerate(P)) == 0
    G_bad = G.copy()
    G_bad[N] += 1
    assert at(G_bad, 1) == 1
    for y in (0, pp/2, pp, p, F(1, 2), F(15, 16), 1, 1+F(1, 2*N)):
        direct = sum(comb(N, j)*y**j*(1-y)**(N-j) for j in range(k, N))
        assert at(G, y) == direct and at(P, y) == direct**2
        if y <= pp:
            assert direct**2 < F(1, 10000)
        if p <= y <= F(15, 16):
            assert F(9, 10) < direct**2 <= 1
        if y > 1:
            assert abs(direct) <= N*abs(1-y)*(1+2*abs(1-y))**(N-1)
    # 原迹线性组合，正原指数、零指数、负原指数及重复根。
    roots = [(1+F(1, 2*N), 3), (F(1), 10**20), (p, 2), (pp, 5), (pp/2, 1)]
    moments = [sum(count*y**j for y, count in roots) for j in range(2*N+1)]
    assert sum(c*v for c, v in zip(P, moments)) == sum(
        count*at(P, y) for y, count in roots
    )
    errors = [a**j * (1 if P[j] >= 0 else -1) for j in range(2*N+1)]
    assert sum(c*e for c, e in zip(P, errors)) == norm(P, a)
    # 成长与衰减幂次，q' 与 q^(3/4) 同阶。
    assert F(3, 4) - F(3, 4)*F(1, 6) > 0
    assert F(1, 4) > F(1, 6)
    assert F(10, 9)*F(4, 5) < 1
    return N, k


def near_zero():
    """只支付二阶和。真实低段的个数和一阶和都可很大。"""
    for n in (2, 10, 1000, 10**12):
        w, count = F(1, n), n**2
        assert count*w**2 == 1 and count*w == n
        # t=2，m 阶以后用几何级数上端核查有限泰勒余项。
        m = 10
        first = count*(2*w)**(m+1)/factorial(m+1)
        upper = first/(1-2*w/(m+2))
        partial = sum(count*(2*w)**k/factorial(k) for k in range(m+1, m+23))
        assert partial < upper <= 2*2**(m+1)*count*w**2/factorial(m+1)


def recurrence():
    """(20)、(21)。直接等距取值，独立用前 d 项与分母恢复终点。"""
    eps, m = F(1, 40), 3
    roots = [F(2, 3), F(2, 3), F(2, 3)+F(1, 10**8), dyadic(-60)]
    coeffs = [2, -1, -1, 1]
    d = m+1+len(roots)
    last = ceil((1+eps)*d/eps)
    delta = (1+eps)/last
    nodes = [1-eps+j*delta for j in range(last+1)]
    assert nodes[d-1] <= 1 and nodes[-1] == 2
    poly = [F(1, 7), -F(11, 17), 3, -2]
    f = [at(poly, t)+sum(c*y**j for c, y in zip(coeffs, roots))
         for j, t in enumerate(nodes)]
    Q = [1]
    for y in [F(1)]*(m+1)+roots:
        Q = mul(Q, [1, -y])
    A = mul(Q, f)
    assert all(x == 0 for x in A[d:last+1])
    A = A[:d]
    peak = max(map(abs, f[:d]))
    assert norm(A) <= d*2**d*peak
    # 逐因子乘 (1-r z)^(-1) 形成系数，独立于上面的有限差分。
    inv = [F(1)] + [F(0)]*last
    for y in [F(1)]*(m+1)+roots:
        for j in range(1, last+1):
            inv[j] += y*inv[j-1]
    assert all(0 <= x <= comb(j+d-1, d-1) for j, x in enumerate(inv))
    assert sum(A[j]*inv[last-j] for j in range(d)) == f[last]
    assert abs(f[last]) <= d*2**d*comb(last+d-1, d-1)*peak
    # 左推的单根反例，选同一根在两个相邻时刻。
    assert 1/roots[-1] > 2**50
    return d, last


def seams():
    """同一周期格的两组基。依次取旧时间、第一轴和一根旁观轴。"""
    for v, t, s, parity in product((F(1, 2), F(5, 3)), (F(2), F(7, 4)),
                                    (1, 2), (0, 1)):
        e = (v, t/2, parity*F(s, 2))
        x = (0, t, 0)
        y = (0, 0, s)
        spatial = tuple(2*a-b-parity*c for a, b, c in zip(e, x, y))
        assert spatial == (2*v, 0, 0)
        assert tuple(2*a-b-parity*c for a, b, c in zip(e, spatial, y)) == x
        assert v*t*s == (t/2)*(2*v)*s
    for a, b in product((0, 1), repeat=2):
        h1, hj, h1j = 2*a, 2*b, 2*(a ^ b)
        assert hj <= h1j+h1 and h1j <= hj+h1
    for v, t in product((F(1, 2), F(3, 7)), (F(1), F(9, 5))):
        # (25) 之后的逆向只在普通总和上使用换轴。
        source, target = (t, v), (t/2, 2*v)
        new_time, new_space = reversed(target)
        assert (new_time/2, 2*new_space) == tuple(reversed(source))
        for tau in (v/3, v/10, v/1000):
            R = (2*v-tau)/(v-tau)
            assert 0 < R/2 - 1 == tau/(2*(v-tau)) < tau/v
    for j in range(1, 10):
        t, edges = F(16**j, 2), [1, 1, 1]
        for _ in range(j):
            for axis in range(3):
                t /= 2
                edges[axis] *= 2
                assert t*prod(edges) == F(16**j, 2)
        assert t == F(2**j, 2) and edges == [2**j]*3
    keep, eps = F(9, 10), F(1, 40)
    assert (1-eps)**3 >= 1-3*eps > keep
    assert (1-2*eps)*(1-eps) >= 1-3*eps
    assert all(keep**j/keep**2 >= 1 for j in range(3))
    factor = 2*keep**3
    assert factor == F(729, 500) > 1
    return factor


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("请不要用 -O 关闭断言")
    print("缩盒两种半移及直接改回基准盒", geometry())
    print("带权多项式 (N, k)", binomial())
    near_zero()
    print("近零根二阶余项通过")
    print("右推恒等式 (d, L)", recurrence())
    print("尺度增长因子", seams())
    print("全部有限有理数核验通过")
