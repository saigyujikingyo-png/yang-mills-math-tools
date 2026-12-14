"""第 107 轮独立复核。所有例子均为局部精确算术，不写文件。"""
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, comb, prod


def value(poly, y):
    result = 0
    for c in reversed(poly):
        result = result * y + c
    return result


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def norm(poly, a=1):
    return value(list(map(abs, poly)), a)


def compact_boxes():
    """每一步均保持原坐标标签，显式比较两种半移和两种短端。"""
    zeta = F(1, 128)
    gamma = F(1, 256)
    A = 2**17
    n = 37
    count = 0
    for target in [(1, 1, 1), (1, 2, 1), (1, 2, 2), (F(1, 3), 5, F(7, 6))]:
        C0 = max(F(4), F(4, min(target)))
        for kappa, r in product((F(1), F(1, 2)), (F(1), F(1, 4))):
            S = (target[0]*kappa, *target[1:])
            U = F(16**n, kappa)
            omega = U * kappa
            q = omega * r**4
            T0 = A * r**3 / 2**n
            small = r
            while (small/2)**4 >= C0*T0:
                small /= 2
            assert small <= r/2 and C0*T0 <= small**4 < 16*C0*T0
            q1 = omega*small**4
            assert (C0*A)**4*q**3 <= q1**4 < (16*C0*A)**4*q**3
            for order, factor in product(permutations(range(3)), (gamma, F(3, 5), F(2))):
                T = T0*factor
                s = r
                while s > small:
                    current = [u*s for u in S]
                    for j, axis in enumerate(order):
                        t = T*2**j/s**3
                        ell = current[axis]
                        assert 2*t/s <= 1/C0
                        changed = current.copy()
                        changed[axis] = 2*t
                        for d, space, short in ((t, current, zeta*t), (ell/2, changed, 2*t)):
                            V, m = prod(space), min(space)
                            assert d*V == T*prod(S)
                            assert d*V*U/prod(target) == T*omega
                            assert all(x <= y for x, y in zip(space, target))
                            assert m >= T/s**3 and min(zeta*m, short)*2**n >= 1
                            assert d*V/m**4 <= prod(S)*(s**4/T)**3
                            assert (s**4/T)**3/(omega*T) <= 1/(gamma*A)**4
                            # 将倍率和加项全取到上端，按体积逐次归一。
                            point = space.copy()
                            w = F(11, 5)
                            cap = w/V
                            for i in reversed(order):
                                left = zeta*point[i]
                                R = (target[i]-left)/(point[i]-left)
                                cost = zeta*prod(point)/(zeta*m)**4
                                w = R*(w+cost)
                                point[i] = target[i]
                                cap = (cap+1/(zeta**3*m**4))/(1-zeta)
                                assert w/prod(point) <= cap
                            count += 1
                        current[axis] /= 2
                    s /= 2
                    assert current == [x*s for x in S]
    return count


def weighted():
    """从二项尾导数算系数，用原和逐点独立校验。"""
    N, p, pp = 144, F(1, 6), F(1, 24)
    k = ceil(N*(p+pp)/2)
    a = pp/32
    assert k == 15 and k-1 < N*(p+pp)/2 <= k
    G = [0]*k + [(-1)**(j-k)*comb(N, j)*comb(j-1, k-1) for j in range(k, N+1)]
    G[-1] -= 1
    P = multiply(G, G)
    assert all(x == 0 for x in P[:2*k])
    assert value(G, 1) == value(P, 1) == 0
    assert sum(j*c for j, c in enumerate(P)) == 0
    assert norm(P, a) <= norm(G, a)**2 < F(1, 5**(2*k))
    assert norm(P)*a**(2*k) > 1
    assert sum(abs(c)*a**j for j, c in enumerate(P)) == norm(P, a)
    for y in (F(0), pp, p, F(1, 2), 1-F(4, N), F(1), 1+F(1, N)):
        direct = sum(comb(N, j)*y**j*(1-y)**(N-j) for j in range(k, N))
        assert direct == value(G, y) and direct**2 == value(P, y)
        if y <= pp:
            assert direct**2 < F(1, 10000)
        if p <= y <= 1-F(4, N):
            assert F(9, 10) < direct**2 <= 1
        if y > 1:
            assert abs(direct) <= N*abs(1-y)*(1+2*abs(1-y))**(N-1)
    # 用两组无限几何尾的矩核对逐幂求和，精确保留所有 i>=1。
    b = F(1, 8)
    tail = sum(P[j]*b**j/(1-b**j) for j in range(2*k, 2*N+1))
    partial = sum(value(P, b**i) for i in range(1, 11))
    assert 0 < tail-partial <= sum(abs(P[j])*b**(11*j)/(1-b**j)
                                     for j in range(2*k, 2*N+1))
    # 二重零点和总重数。把 y^N 添回，零频根全会进入。
    for M in (2, 10**6, 10**30):
        weights = (F(1, M), F(-1, M))
        assert sum(M**2*x*x for x in weights) == 2
        assert sum(M**2*x for x in weights) == 0
        assert sum(M**2*abs(x) for x in weights) == 2*M
        assert M**2*(value(G, 1)+1)**2 == M**2
    assert F(1, 6) < F(1, 4)
    assert F(10, 9)*F(4, 5) == F(8, 9)
    return N, k


def parity_and_scales():
    for X, s, phase in product((F(1), F(2), F(71, 6)), (F(1), F(13, 5)), (0, 1)):
        e = (F(1, 2), X/2, phase*s/2)
        x = (0, X, 0)
        y = (0, 0, s)
        xp = tuple(2*u-v-phase*w for u, v, w in zip(e, x, y))
        assert xp == (1, 0, 0)
        assert tuple(2*u-v-phase*w for u, v, w in zip(e, xp, y)) == x
    for a, b in product(range(-2, 3), repeat=2):
        h, hj, hh = 2*(a % 2), 2*(b % 2), 2*((a+b) % 2)
        assert hj-h <= hh <= hj+h
    # 两表总迹一般不等，扭迹相等时两种亏量差相同。
    # 按 (0,0),(0,1),(1,0),(1,1) 给各扇区热权。
    def Hs(w):
        return 2*(w[2]+w[3]), 2*(w[1]+w[3]), 2*(w[1]+w[2])
    left, right = (10, 6, 7, 4), (6, 4, 3, 2)
    h, hj, hh = Hs(left)
    g, gj, gg = Hs(right)
    assert sum(left) != sum(right)
    assert sum(left)-h == sum(right)-g and sum(left)-hh == sum(right)-gg
    assert hj <= 2*h + gj and hh-h == gg-g
    eps, keep = F(1, 40), F(9, 10)
    assert (1-2*eps)*(1-eps) >= 1-3*eps > keep
    assert (1-eps)**3 >= 1-3*eps
    assert min(keep**j/keep**2 for j in range(3)) == 1
    assert 2*keep**3 == F(729, 500) > 1
    return 2*keep**3


def head_and_small():
    # 首根测试。所有数都是 e^(原指数/d) 的有理取值。
    alpha = 1+F(1, 1024)
    near = 1+F(1, 4096)
    assert near**4 < alpha**3
    roots = (near, near, 1, F(3, 4), F(2, 3), F(1, 4))
    d = 1+len(roots)
    P = [F(1)]
    for r in roots:
        P = multiply(P, [-r/(alpha-r), 1/(alpha-r)])
    P = [F(0)]*d + multiply(P, P)
    assert value(P, alpha) == alpha**d >= 1
    assert all(value(P, r) == 0 for r in roots)
    assert d <= len(P)-1 <= 3*d
    assert norm(P) == prod(((1+r)/(alpha-r))**2 for r in roots)
    for z in (F(1, 5), F(1, 10**8)):
        assert 0 <= value(P, z) <= norm(P)*z**d
    # 两表中段同时消去。每一层可有重根。
    mid = [2**j for j in range(6) for _ in range(2)]
    d = len(mid)+1
    # beta=(1-1/d)^r 对应真实频率 -rd log(1-1/d)>=r。
    bad = [(1-F(1, d))**r for r in mid]
    Q = [F(1)]
    for beta in bad:
        Q = multiply(Q, [-beta/(1-beta), 1/(1-beta)])
    Q = [F(0)]*d + multiply([d, -d], multiply(Q, Q))
    assert all(value(Q, beta) == 0 for beta in bad)
    assert value(Q, 1) == 0 and len(Q)-1 <= 3*d
    for x in (F(1, 128), F(1, 10**12)):
        y = 1-x/d
        z = [(1-y)/(1-beta) for beta in bad]
        assert all(0 < a <= x*(F(1, d)+F(1, r)) for a, r in zip(z, mid))
        assert 1-sum(z) <= prod(1-a for a in z)
        # x <= -d log y <= x/y，故此界也控制对实际频率的倍率。
        assert F(3, 4)*x/y <= value(Q, y) <= F(5, 4)*x
    assert F(5, 3)/16 < F(1, 8)
    return len(P)-1, len(Q)-1


def consecutive_steps():
    """(K) 与 (L) 合用时，小比值段的乘积下端不随段长消失。"""
    v, w = F(2**12), F(2**40)
    ratio = v/w
    lower = F(1)
    for j in range(50):
        # 用可求和的有理上端模拟两类相对误差，逐步取最坏方向。
        correction = F(12+4*j, 2**(12+3*j))
        excess = F(1, 2**(10+j))
        assert 0 < correction+excess < F(1, 2)
        previous = v
        v *= 16*(1-correction)
        w *= 16*(1+excess)
        lower *= 1-correction-excess
        assert v >= 8*previous
        assert v/w >= ratio*lower
    # 对所有 j>=0，sum (12+4j) 8^(-j)/4096 + sum 2^(-10-j)
    total = (12*F(8, 7)+4*F(8, 49))/4096 + F(1, 512)
    assert lower >= 1-total > F(99, 100)
    return 1-total


def extrapolate():
    """对所有节点统一乘 B^j 后使用整数卷积，含正原指数和重根。"""
    B = 2**24
    low = [B+1, B, B, B-1]
    fast = [B//64, B//64+1, B//64, 1]
    roots = low+fast
    d, J = len(roots), len(low)
    L = 1200
    c = [1, 2, -1, -2, 5, -3, 1, -4]
    Q = [1]
    for r in roots:
        Q = multiply(Q, [1, -r])
    samples = [sum(a*r**j for a, r in zip(c, roots)) for j in range(d)]
    A = multiply(Q, samples)[:d]
    inv = [1]+[0]*L
    for r in roots:
        for j in range(1, L+1):
            inv[j] += r*inv[j-1]
    assert sum(A[j]*inv[L-j] for j in range(d)) == sum(a*r**L for a, r in zip(c, roots))
    high_sum = prod(F(B, B-r) for r in fast)
    assert high_sum < 2
    for j in (0, d, L//2, L):
        assert inv[j] <= 2*comb(j+J-1, J-1)*max(low)**j
    # 向左推一根的逆放大，不能由向右推上端替代。
    assert 1/F(1, 2**80) == 2**80
    for X in (F(1), F(2), F(193, 4), F(10**20)):
        eps = F(1, 40)
        length = ceil((X-1+eps)*d/eps)
        step = (X-1+eps)/length
        assert eps/(d+1) <= step <= eps/d
        assert 1-eps+(d-1)*step <= 1 and 1-eps+length*step == X
    return d, L


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("不能关闭精确算术断言")
    print("逐轴两份亏量核算", compact_boxes())
    print("二项式与无限尾 (N, k)", weighted())
    print("同缝、旁观奇偶、增长因子", parity_and_scales())
    print("首根与低根多项式次数", head_and_small())
    print("连续段乘积的有理下端", consecutive_steps())
    print("重根和远节点 (d, L)", extrapolate())
    print("有限精确核验通过")
