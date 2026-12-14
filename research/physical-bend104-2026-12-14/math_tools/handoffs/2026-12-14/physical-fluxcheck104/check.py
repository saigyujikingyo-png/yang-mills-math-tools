"""第 104 轮短轴通量审稿的有限复算。仅依赖标准库，不读外部数据，不写文件。"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod


def verify_open_tube(modulus, twist):
    """穷举 C_3 × I_2 × I_2。第一轴周期，后两轴开口。"""
    points = list(product(range(3), range(2), range(2)))
    names = {p: i for i, p in enumerate(points)}
    n = len(points)

    def plus(p, k):
        if k and p[k] == 1:
            return None
        result = list(p)
        result[k] = (result[k] + 1) % 3
        return tuple(result)

    edge = {}
    graph = [[] for _ in points]
    for v, p in enumerate(points):
        for k in range(3):
            q = plus(p, k)
            if q is None:
                continue
            w = names[q]
            val = twist if k == 0 and p[0] == 2 else 0
            edge[v, k] = (w, val)
            graph[v].append((w, val))
            graph[w].append((v, -val))

    squares = []
    for v in range(n):
        for i, j in combinations(range(3), 2):
            if (v, i) in edge and (v, j) in edge:
                vi, vj = edge[v, i][0], edge[v, j][0]
                squares.append(((v, i), (vi, j), (vj, i), (v, j)))
    rings = [[(names[x, y, z], 0) for x in range(3)]
             for y, z in product(range(2), repeat=2)]
    assert (n, len(edge), len(squares), len(rings)) == (12, 24, 15, 4)

    def potential(bad):
        value = [0 if i in bad else None for i in range(n)]
        for s in range(n):
            if value[s] is not None:
                continue
            value[s] = 0
            stack = [s]
            while stack:
                v = stack.pop()
                for w, a in graph[v]:
                    if w in bad:
                        continue
                    proposed = (value[v] + a) % modulus
                    if value[w] is None:
                        value[w] = proposed
                        stack.append(w)
                    elif value[w] != proposed:
                        return None
        return value

    def verify_closed(form):
        for e, f, g, h in squares:
            assert (form[e] + form[f] - form[g] - form[h]) % modulus == 0
        a = [sum(form[e] for e in line) % modulus for line in rings]
        assert len(set(a)) == 1
        return a[0]

    def check_connected(vertices):
        start = min(vertices)
        seen, stack = {start}, [start]
        while stack:
            x, y, z = points[stack.pop()]
            for v in vertices - seen:
                a, b, c = points[v]
                if max(min(abs(x-a), 3-abs(x-a)), abs(y-b), abs(z-c)) <= 1:
                    seen.add(v)
                    stack.append(v)
        assert seen == vertices

    passing, least = 0, n
    for mask in range(1 << n):
        bad = {i for i in range(n) if (mask >> i) & 1}
        v = potential(bad)
        if v is None:
            continue
        passing += 1
        least = min(least, len(bad))
        form = {e: (a + v[e[0]] - v[w]) % modulus
                for e, (w, a) in edge.items()}
        assert verify_closed(form) == twist
        remaining = {e for e in edge if form[e]}
        assert all(e[0] in bad or edge[e][0] in bad for e in remaining)
        joins = {e: set() for e in remaining}
        for square in squares:
            inside = remaining.intersection(square)
            for e in inside:
                joins[e].update(inside)
        periods = []
        while remaining:
            start = remaining.pop()
            component, stack = {start}, [start]
            while stack:
                more = remaining.intersection(joins[stack.pop()])
                remaining.difference_update(more)
                component.update(more)
                stack.extend(more)
            period = verify_closed({e: form[e] if e in component else 0
                                    for e in edge})
            periods.append(period)
            if period:
                assert all(component.intersection(line) for line in rings)
                selected = {e[0] if e[0] in bad else edge[e][0]
                            for e in component}
                assert selected.issubset(bad)
                assert len(selected) >= len(rings)
                check_connected(selected)
        assert sum(periods) % modulus == twist
    assert least == 4 and 0 < passing < (1 << n)
    return passing, least


def transpose(a):
    return tuple(zip(*a))


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in transpose(b)) for row in a)


def power(a, exponent):
    p = ((1, 0), (0, 1))
    for _ in range(exponent):
        p = multiply(p, a)
    return p


def trace(a):
    return a[0][0] + a[1][1]


def verify_reflection():
    """正原核，非对称插入。按整次幂比较，无浮点开方。"""
    count = 0
    for T in [((3, 1), (1, 2)), ((4, 2), (2, 1)), ((4, 1), (1, 5))]:
        for x in [2, 4, 6]:
            kernel = power(T, x//2)
            a = tuple(tuple(v * Q(1 + 2*i + j, 5) for j, v in enumerate(row))
                      for i, row in enumerate(kernel))
            h = multiply(transpose(a), a)
            assert a != transpose(a)
            z = lambda t: trace(power(T, t))
            ins = lambda t: trace(multiply(a, power(T, t-x//2)))
            assert trace(h) <= ins(x)
            for y in range(x, 3*x+1):
                assert ins(2*y)**2 <= trace(h)*z(4*y-x)
                assert ins(2*y)**2 <= ins(x)*z(4*y-x)
                count += 1
            for copies in (1, 2, 3, 5):
                reflected = trace(power(h, 2*copies))
                assert reflected <= ins(2*copies*x)
                assert trace(power(h, copies)) <= trace(h)**copies
                # Schatten Hölder applied to alternating nonidentical segments.
                blocks = [a, kernel, transpose(a), a][:copies] if copies < 4 else [a]*copies
                blocks += [kernel]*copies
                p = ((1, 0), (0, 1))
                for block in blocks:
                    p = multiply(p, block)
                rhs = prod(trace(power(multiply(transpose(B), B), copies))
                           for B in blocks)
                assert trace(p)**(2*copies) <= rhs
                count += 1
    # 三轴只切带插入的那份，普通部分保留其当前宽度。
    for widths in product(range(4, 13), repeat=3):
        volume = 0
        for i, y in enumerate(widths):
            volume += Q(4**i * (4*y-4) * prod(2*w for w in widths[i+1:]),
                        2**(i+1))
        volume += Q(4**3, 8)
        assert volume == prod(2*y for y in widths)
        count += 1
    return count


def verify_interpolation():
    """取 x=r^q，故 x^(p/q) 也可精确复算。"""
    count = 0
    for q in range(2, 10):
        for p in range(q):
            t = Q(p, q)
            for d in (0, 1, 3, 6, 10):
                coef = [Q(0)]*(d+1)
                h = Q(1)
                for j in range(d+1):
                    if j:
                        h *= (j-1-t) / j
                        assert h <= 0
                    for i in range(j+1):
                        coef[i] += (-1)**i * comb(j, i) * h
                assert sum(map(abs, coef)) <= 2**(d+1)
                for r in (Q(0), Q(1, 8), Q(1, 2), Q(7, 8), Q(63, 64), Q(1)):
                    x = r**q
                    diff = sum(c*x**i for i, c in enumerate(coef)) - r**p
                    assert 0 <= diff <= (1-x)**(d+1)
                    M = 8*(d+1)
                    assert x**M * diff <= x**(M//2)*Q(2*(d+1), M)**(d+1)
                    count += 1
    # 一轴反例。负相位在很长时间上不再给统一小量。
    r = Q(1023, 1024)
    assert (1-r)/(1+r) == Q(1, 2047)
    assert (1-r**8192)/(1+r**8192) > Q(999, 1000)
    return count


def verify_packing():
    count = 0
    for n in (64, 192, 320):
        for a in range(8*n, 13*n, 4):
            steps = (16*a+n-1)//n
            positions = [i*a//steps for i in range(steps+1)]
            lengths = [v-u for u, v in zip(positions, positions[1:])]
            assert min(lengths) >= n//32 and max(lengths) <= n//16
            p = 1
            while 6*p*n <= a:
                p *= 3
            assert 2*p*n <= a < 6*p*n
            assert (a*p) % (2*p) == 0
            count += 1
    for theta in (Q(1, 4), Q(1, 2), Q(33, 50), Q(665, 1000)):
        span = 2-3*theta
        nu, gamma0, gamma = (3*theta + span*Q(j, 4) for j in (1, 2, 3))
        assert 3*theta < nu < gamma0 < gamma < 2
        assert 2-2*theta > 0
        count += 1
    return count


def verify_anisotropic():
    """多轴体积、逐次热迹损失与稀疏见证的有理数上界。"""
    count = 0
    for p in (3, 5):
        D = p**2
        for k in (D, D*p, D*p*p):
            factors = (k, k//D, k//D)
            replicas = prod(factors)
            volume = k*D*D
            assert replicas*volume == k**4
            for order in (factors, factors[::-1], (k//D, k, k//D)):
                weight, cost, prior = Q(1), Q(0), 1
                for ratio in order:
                    cost += weight*prior*volume*(1+Q(ratio, 4*ratio))
                    weight /= 4*ratio
                    prior *= ratio
                assert cost <= 4*volume
                assert weight * replicas * 4**3 == 1
                count += 1
    # n=8D Q+4l, r=4l. Use binom(n,r) <= (3n/r)^r and Q<=lR.
    for size in (9, 64, 211, 997):
        for radius in (1, 7, 113):
            for copies in (1, 5, 43, 171, 2048):
                length = (size+copies-1)//copies
                assert length*copies >= size
                ways = 2**(4*length)*comb(8*radius*size+4*length, 4*length)
                assert ways <= (18*radius*copies)**(4*length)
                count += 1
    # Exact count of anisotropic spatial shells, avoiding the zero frequency.
    for k, D in product((7, 31, 109), (3, 5, 7)):
        vol = k*D*D
        for radius in (Q(1, 32), Q(1, 8), Q(1, 2), Q(1), Q(2)):
            actual = prod(1+2*(side*radius//1) for side in (k, D, D))-1
            bound = 8*radius**3 + 12*radius**2/D + 6*radius/D**2
            assert Q(actual, vol) <= bound
            count += 1
        annulus = prod(1+4*s for s in (k, D, D))-prod(1+2*s for s in (k, D, D))
        assert annulus >= 56*vol
    for theta in (Q(1, 4), Q(1), Q(5, 3), Q(1999, 1000)):
        nu = (theta+2)/2
        gamma0 = (nu+2)/4
        gamma = (gamma0+1)/2
        assert theta < nu < 2*gamma0 < 2*gamma < 2
        # The sparse encoding works even in the case 3 theta > nu.
        assert 3*theta < 8
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the exact checks are active")
    for q, a in ((2, 1), (3, 1), (4, 2)):
        good, minimum = verify_open_tube(q, a)
        print(f"Z/{q}, twist {a}    {good}/4096 assignments, minimum {minimum} bad vertices")
    print("reflection and volume identities  ", verify_reflection())
    print("rational interpolation cases      ", verify_interpolation())
    print("mesh and exponent checks           ", verify_packing())
    print("anisotropic and sparse counts      ", verify_anisotropic())
    print("All finite checks passed.")
