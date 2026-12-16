"""AL 稿的小规模独立核查。标准库，不读取外部输入，不产生文件。"""

from cmath import exp as cexp
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import ceil, comb, factorial, gcd, lcm, pi, prod


def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]


def mobius(n):
    value = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            value = -value
        p += 1
    return value if n == 1 else -value


def angle_order(q, vector):
    return q // gcd(q, *vector)


def rotate(bits, length, k):
    mask = (1 << length) - 1
    k %= length
    return ((bits << k) | (bits >> (length - k))) & mask


@cache
def transfer(n):
    # 周期二态链。单边相等权 3，相异权 1。异向权 2 破坏翻转对称。
    # 这是正对角矩阵乘 [[3,1],[1,3]] 的张量幂，正对角相似到正定阵。
    states = range(1 << n)
    rows = []
    for a in states:
        sites = 2 ** a.bit_count()
        bonds = 3 ** (n - (a ^ rotate(a, n, 1)).bit_count())
        rows.append([sites * bonds * 3 ** (n - (a ^ b).bit_count()) for b in states])
    return rows


@cache
def power(n, h):
    if h == 1:
        return transfer(n)
    cols = list(zip(*transfer(n)))
    return [[sum(a * b for a, b in zip(row, col)) for col in cols]
            for row in power(n, h - 1)]


def report(h, n, shift):
    # 在原点指定一个自旋，投影不与平移交换。
    matrix = power(n, h)
    return tuple(sum(matrix[a][rotate(a, n, shift)]
                     for a in range(spin, 1 << n, 2)) for spin in (0, 1))


def test_real_tori():
    cuts = 0
    for q in range(1, 7):
        for h in range(1, 6 // q + 1):
            for m in range(1, 6 // q + 1):
                for a in range(1, q + 1):
                    if gcd(a, q) != 1:
                        continue
                    inv = pow(a, -1, q) if q > 1 else 0
                    before = report(h, q * m, a * m)
                    after = report(m, q * h, inv * h)
                    assert before == after
                    assert before[0] != before[1]
                    cuts += 1
    # 仅此处与后面的有限 Fourier 和使用浮点，以原始迹归一后比较。
    for h, n in ((2, 5), (3, 4), (2, 6)):
        rows = [report(h, n, k) for k in range(n)]
        for spin in (0, 1):
            vals = [F(row[spin], rows[0][spin]) for row in rows]
            assert vals[0] == 1 and max(vals) <= 1 and min(vals) > 0
            coefs = [sum(float(x) * cexp(-2j*pi*r*k/n)
                         for k, x in enumerate(vals))/n for r in range(n)]
            assert min(x.real for x in coefs) > -1e-12
            assert max(abs(x.imag) for x in coefs) < 1e-12
            assert abs(sum(coefs) - 1) < 1e-12
    print(f"AL6、AL7、AL10、AL13  二态正核整格换轴 {cuts} 例，带报告的角色投影通过")


def det3(a):
    return sum(a[0][i] * (a[1][(i+1)%3] * a[2][(i+2)%3]
                         - a[1][(i+2)%3] * a[2][(i+1)%3]) for i in range(3))


def test_algebra():
    for s in range(41):
        r = F(s, 20)
        assert 2 * ((1-r)**2 + r**2) - 1 == (2*r-1)**2 >= 0
        if r <= 1:
            assert r <= 2*r-r*r <= 2*r
            assert (2*r-r*r) - (2*r*r-r**4) == r*(1-r)**2*(2+r)
    mat = [[F(1, q**2), F(1, q), F(1)] for q in (1, 2, 3)]
    denom = det3(mat)
    assert denom == F(1, 18)
    for a, b, c in product(range(-2, 3), repeat=3):
        values = [sum(x*y for x, y in zip(row, (a, b, c))) for row in mat]
        for j, target in enumerate((a, b, c)):
            replacement = [row[:j]+[v]+row[j+1:] for row, v in zip(mat, values)]
            assert det3(replacement) == target * denom
        assert sum((-1)**k * comb(4, k) * (a*(k+1)**2 + b*(k+1) + c)
                   for k in range(5)) == 0
    # 连同两份体积项一起检验 AL6 的二次符号。
    for x in (2, 4, 10):
        def obs(s, length, heat):
            a = 3*length**2 + F(1, length**2)
            return F(1, 1+s*length) + 123 + a*s*s + length**3*s + heat
        f = lambda w: 2*w-w*w
        w1, w2 = F(2, 3), F(4, 5)
        d1 = 2*obs(3, x, w1)-obs(6, x, w1**2)
        d2 = 2*obs(6, x//2, w2)-obs(12, x//2, w2**2)
        assert d1 - d2 - f(w1) + f(w2) == F(270, x**2)
    print("AL6、AL10、AL13  一次消去、二次符号、三节点解系数、移长弧不等式通过")


def distance(z):
    return abs(z - round(z))


def is_outside(theta, limit, radius):
    return all(distance(d * theta) > radius for d in range(1, limit + 1))


def nearest(theta, maximum):
    num, den = theta.numerator, theta.denominator
    for d in range(1, maximum + 1):
        residue = (num*d) % den
        if (maximum+1)*min(residue, den-residue) <= den:
            return F(round(theta*d), d)
    raise AssertionError("Dirichlet 节点不存在")


def far_nodes(theta, maximum, limit, count, promote):
    spacing = F(1, maximum*limit)
    assert is_outside(theta, limit, (16*count+1)*spacing*limit)
    found = []
    raised = 0
    for i in range(1, count+1):
        target = theta + i*16*spacing
        first = nearest(target, maximum)
        p, d = first.numerator, first.denominator
        assert d > limit
        if promote and 2*d < maximum:
            a = maximum - (maximum - pow(p, -1, d)) % d
            assert 2*a >= maximum and a <= maximum
            node = F((p*a-1)//d, a)
            assert node.denominator == a
            assert first-node == F(1, a*d)
            raised += 1
        else:
            node = first
        assert abs(node-target) <= 4*spacing
        if found:
            assert node-found[-1] >= 8*spacing
        found.append(node)
    coeffs = [prod((theta-y)/(x-y) for y in found if y != x) for x in found]
    for j in range(count):
        assert sum(c*x**j for c, x in zip(coeffs, found)) == theta**j
    return found, raised


def grid_members(q, a, dmax, radius):
    return {i for i in range(q)
            if not is_outside(F(a*i, q), dmax, radius)}


def test_nodes():
    total, raised = 0, 0
    for maximum, limit, n, promote in ((2**16, 64, 8, True),
                                       (2**13, 8, 4, False)):
        radius = F(16*n+1, maximum)
        for i in range(33, 55):
            theta = F(1009*i, 104729)
            if not is_outside(theta, limit, radius):
                continue
            nodes, gain = far_nodes(theta, maximum, limit, n, promote)
            total += len(nodes)
            raised += gain
            if promote:
                assert all(2*z.denominator >= maximum for z in nodes)
            else:
                for z in nodes:
                    b = z.denominator
                    for h in (1, 17, 80):
                        assert (b*F(h, b*maximum)).denominator <= maximum
    assert total > 20 and raised > 0
    pairs = 0
    # 精确计数，包括与 Q 存在大公因子的乘法。
    for q, a in product((36, 60, 97, 192), (1, 2, 15, 24, 48, 96)):
        u, power_factor = 1024, 2
        levels = {}
        for t in (2, 4, 8):
            dmax = t*power_factor
            radius = F(t, u)
            row = grid_members(q, a, dmax, radius)
            g = gcd(a, q)
            assert len(row) <= sum(d*g + 2*q*radius for d in range(1, dmax+1))
            if t > 2:
                assert levels[t//2] <= row
            levels[t] = row
        measured = Counter()
        first_bad = [next((t for t in (2, 4, 8) if h in levels[t]), 16)
                     for h in range(q)]
        for h in first_bad:
            for r in first_bad:
                measured[max(h, r)//2] += 1
        for t in (1, 2, 4):
            assert measured[t] <= len(levels[t*2])**2
        assert sum(measured.values()) == q*q
        pairs += q*q
    print(f"AL17–AL20  有理插值 {total} 点，提升分母 {raised} 次，余角组合 {pairs} 对")


def test_exponents():
    for alpha, eps in product((F(0), F(1, 6), F(1, 2)),
                              (F(1, 10), F(1, 100), F(1, 100000))):
        eta, gamma, delta = eps/100, eps/1000, eps/400
        assert (1-gamma)*(6-alpha)/2 > 2
        assert alpha+eta*(1+gamma)*(18-6*alpha) < 4-delta
        assert 3-3*eps < 6*(F(1, 2)-eta)-3*eta/2
        for r in (eta, F(1, 2)-eta):
            assert (1+gamma)*r+eta/8 < 2*r-eta/2
            assert (2+gamma)*r-eps < 2*r-eta/2
            assert 3+alpha-eps+(2-2*alpha+4*gamma)*r < 4-delta
            assert 3+2*r-3*eta/2 < 4-delta
            for s in (F(0), r/2):
                assert 4*r-6*s <= alpha+(4-2*alpha)*r+(alpha-6)*s
                assert (-2*r-alpha*(r-1)+(alpha-6)*(s-r)
                        == alpha+(4-2*alpha)*r+(alpha-6)*s)
    print("AL16–AL20  端点幂次及对数余量通过")


def ramanujan(d, vector):
    j = len(vector)
    return sum(r**j * mobius(d//r) for r in divisors(d) if not any(x % r for x in vector))


def test_projection():
    count = 0
    for q, j in product(range(1, 12), range(1, 4)):
        grid = list(product(range(q), repeat=j))
        angles = set()
        for vector in grid:
            x, y, z = vector+(0,)*(3-j)
            image = tuple(a % q for a in (x, 2*x+y, -3*x+4*y+z))
            assert angle_order(q, vector) == angle_order(q, image)
            angles.add(image)
        assert len(angles) == q**j
        for r in ((0,)*j, (1,)*j, tuple(range(2, j+2))):
            c = {d: ramanujan(d, r) for d in divisors(q)}
            angular = Counter()
            for h in grid:
                phase = sum(x*y for x, y in zip(h, r))
                angular[angle_order(q, h)] += cexp(-2j*pi*phase/q)
            assert all(abs(angular[d]-v) < 2e-10 for d, v in c.items())
            for n in range(1, 4*q+1):
                g = gcd(q, n)
                positive = g**j if not any(x % g for x in r) else 0
                signed = sum(F(value, d**6) * F(1, (n//d)**6)
                             for d, value in c.items() if n % d == 0)
                assert signed == F(positive, n**6) and signed >= 0
                if n == 1:
                    assert signed == 1
                count += 1
            assert F(1, 2) < sum(F(v, d**6) for d, v in c.items()) < F(3, 2)
    print(f"AL21、AL22、AL24  有限角色反演及原始质量系数 {count} 组通过")


def bernstein(n):
    p = [0]*(n+1)
    for i in range(n//4, 3*n//4+1):
        for j in range(n-i+1):
            p[i+j] += comb(n, i) * comb(n-i, j) * (-1)**j
    return p


def test_filter():
    for n in (4, 12, 36, 80, 180):
        p = bernstein(n)
        assert not any(p[:n//4]) and sum(abs(x) for x in p) <= 3**n
        for w in (F(1, 100), F(1, 3), F(1, 2), F(2, 3), F(99, 100)):
            a = sum(c*w**k for k, c in enumerate(p))
            b = sum(comb(n, i)*w**i*(1-w)**(n-i)
                    for i in range(n//4, 3*n//4+1))
            assert 0 <= a == b <= 1 and a <= 2**n * min(w, 1-w)**(n//4)
            if F(1, 3) <= w <= F(2, 3):
                assert a >= F(1, 2)
    assert F(8, 3)*F(2, 5)*factorial(6) == 768
    assert F(768, 3072) == F(1, 4)
    assert F(8, 3)*factorial(4) == 64
    for t, dt in product((F(5, 4), F(3, 2), F(2), F(5)),
                         (F(1, 8), F(1, 3), F(4))):
        tau = (1+t)/2
        r = (t+dt-tau)/(t-tau)
        assert 3*(t-tau)*t**-4 <= 4*tau**-3-t**-3
        for sign in (-1, 1):
            start = 4*tau**-3 - sign*t**-3
            end = 4*tau**-3 - sign*(t+dt)**-3
            assert start/r <= end <= r*start
    print("AL23–AL26  二项滤波、质量平方归一、两分位曲线通过")


def profinite(l):
    # 随机倍数与 L 的公因数分布，完全使用有理数。
    probs = {}
    for d in divisors(l):
        probs[d] = sum(F(mobius(k), (d*k)**8) for k in divisors(l//d))
    assert sum(probs.values()) == 1 and min(probs.values()) > 0
    cells = {}
    for v in product(range(l), repeat=3):
        cells[v] = sum(p*F(d, l)**3 for d, p in probs.items() if not any(x % d for x in v))
    assert sum(cells.values()) == 1
    return cells


class DeficitRouter:
    """各子格用共同整数分母，逐个编号按最大欠分量分配。"""

    def __init__(self, probabilities):
        self.cells = list(probabilities)
        self.den = lcm(*(p.denominator for p in probabilities.values()))
        self.steps = [int(p*self.den) for p in probabilities.values()]
        assert sum(self.steps) == self.den
        self.deficits = [0]*len(self.steps)

    def take(self):
        self.deficits = [x+y for x, y in zip(self.deficits, self.steps)]
        i = self.deficits.index(max(self.deficits))
        self.deficits[i] -= self.den
        assert min(self.deficits) > -self.den
        assert max(self.deficits) < len(self.steps)*self.den
        return self.cells[i]


def test_profinite():
    root, leaves = profinite(2), profinite(6)
    for h in product(range(6), repeat=3):
        expected = F(1, angle_order(6, h)**8)
        got = sum(float(p)*cexp(2j*pi*sum(a*b for a, b in zip(h, m))/6)
                  for m, p in leaves.items())
        assert abs(got - float(expected)) < 2e-12
    first = DeficitRouter(root)
    second = {v: DeficitRouter({m: p/root[v] for m, p in leaves.items()
                                if tuple(x % 2 for x in m) == v}) for v in root}
    counts = Counter()
    n = 25000
    for _ in range(n):
        cell = first.take()
        counts[second[cell].take()] += 1
    assert max(abs(counts[v]-n*p) for v, p in leaves.items()) <= 8+27
    print(f"AL26  阶乘格的有理分配与 Fourier 系数通过，累计 {n} 组")


def test_moving_hole():
    # 使用稿中的实际 H_n 与组重数 96，最大阶乘 L(n) 在 n=256 时从 1 升到 2。
    # 这里 Q>2*n/16，故一组是否被删只须看 m=0。最高层远超一千万组。
    top = 264
    q = next(r for r in range(1, top) if r**4 >= top**3)
    assert q > 2*(top//16)
    router = DeficitRouter(profinite(2))
    # 一整个共同分母后，各欠分量为严格大于 -1 的整数且和为零。
    period = [router.take() for _ in range(router.den)]
    assert not any(router.deficits)
    total_period = Counter(period)

    def count_prefix(n, cell):
        return n//len(period)*total_period[cell]+period[:n % len(period)].count(cell)

    groups, mass, bad, changed, phase_error = 0, 0, 0, 0, F(0)
    for n in range(17, top+1):
        mass += n**5
        new_groups = mass//(240*96)
        size = new_groups-groups
        l = 2 if n >= 256 else 1
        assert l**8 <= n < factorial(l+1)**8
        zero = (0, 0, 0)
        count = size if l == 1 else count_prefix(new_groups, zero)-count_prefix(groups, zero)
        radius = n//16
        representatives = (2*(radius//l)+1)**3
        # 平分余数时把原点排在第一，原点收到 ceil(count/representatives)。
        forbidden = (count+representatives-1)//representatives
        assert 0 < 2*forbidden <= count
        assert (count-2*forbidden)*48 + forbidden*96 == count*48
        assert (count-2*forbidden)*48 + forbidden*96 + (size-count)*48 == size*48
        bad += forbidden*48
        changed += forbidden*96
        if l == 2:
            for h in product(range(2), repeat=3):
                # 可选宿主全部坐标为偶数，故角 0 及所有半周角均逐组不变。
                for host in ((l, 0, 0), (l, -l, 2*l), (0, -l, 0)):
                    assert sum(x*y for x, y in zip(h, host)) % l == 0
            phase_error += F(count) - size*profinite(2)[zero]
        groups = new_groups
    assert 0 <= F(mass, 240)-96*groups < 96
    assert abs(phase_error) <= 16 and changed == 2*bad
    print(f"AL26  能窗 [17,{top}]、模 {q}，整数副本 {96*groups} 份，"
          f"字母一的零余格由 {bad} 份变为 0")



def test_log_ranges():
    # AL27 的 R、对数档数、末档及 AL30 的严格幂余量。
    for nu in (F(1), F(1, 2), F(1, 1000)):
        r = 1+nu/12
        assert 1+6*r-7-nu == -nu/2
        assert 1+4*r-7-nu < -nu/2
        assert 1-3*(7+nu)+6 < -nu/2
        assert r < 2
        eta, gamma = nu/100, nu/1000
        assert 3-(F(1, 2)-eta)*(6+nu) < 0
        assert 5*gamma+4*eta < nu
    # 把等距整数节点轻微扰动，按积式直接重算 AL27 的插值。
    for k in (2, 6, 12):
        nodes = [F(i)+F((-1)**abs(i), 64) for i in range(-k, k+1)]
        coeffs = [prod(y/(y-x) for y in nodes if y != x) for x in nodes]
        assert sum(abs(c) for c in coeffs) <= 2
        for power_id in range(2*k+1):
            assert sum(c*x**power_id for c, x in zip(coeffs, nodes)) == int(power_id == 0)
    print("AL27–AL30  对数幂、线性模数附加条件及中心插值通过")


def matrix_product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def transpose(a):
    return [list(row) for row in zip(*a)]


def inner(a, b):
    return sum(x*y for row, other in zip(a, b) for x, y in zip(row, other))


def test_report_matrix():
    # D=V V^t/16 是正收缩，计算含非零标记差的一整份 AL33。
    v = [[1, 1], [2, -1], [-1, 1], [0, 2]]
    d = [[F(x, 16) for x in row] for row in matrix_product(v, transpose(v))]
    assert sum(d[i][i] for i in range(4)) < 1
    d2 = matrix_product(d, d)
    energies = (0, 1, 2, 3)
    phase = (1, -1, 1, -1)
    g = [F(1, 2**x)*(1-F(1, 2**x))**2 for x in energies]
    left = sum(d[i][i]*g[i]**2 for i in range(4))
    defect = sum((d[i][i]-d2[i][i])*g[i]**2 for i in range(4))
    comm = 0
    for i, j in product(range(4), repeat=2):
        left -= d[i][j]**2 * g[i]*g[j]*phase[i]*phase[j]
        comm += d[i][j]**2*(phase[i]*g[i]-phase[j]*g[j])**2/2
    assert left == defect+comm and min(defect, comm) > 0
    # 前一段的参考值只依赖 q，逐列精确消去。
    coeff = (1, -2, 1)
    for i in range(4):
        mixed = sum(coeff[p]*coeff[q] *
                    (F(1, 2**((p+q+2)*energies[i])) + 123*(q+1)**3)
                    for p, q in product(range(3), repeat=2))
        assert mixed == g[i]**2
    print("AL31–AL36  非对角正收缩的混合差分、投影误差和相位平方恒等式通过")


def test_ladders():
    # 半无限链 D = I/2 + (U+U*)/8。每个正初能的上下两份相同。
    # 只读链内有限位置，不将上端截断当成新谱。
    for n in range(1, 20):
        row = [(n-1, F(1, 64)), (n, F(1, 4)), (n+1, F(1, 64))]
        for l in range(9):
            assert sum(w*(end-n)**(2*l+1) for end, w in row) == 0
        for m in (2, 4, 6, 10):
            z = F(2, 3)
            diff = sum((-1)**s*comb(m, s)*sum(w*z**(s*(end-n))
                       for end, w in row) for s in range(m+1))
            assert diff == sum(w*(1-z**(end-n))**m for end, w in row) >= 0
    # D^2 在 1 -> 3 处打开了非整除的边，故一条裸链不能通过收缩乘积检验。
    a = F(1, 8)
    assert a*a == F(1, 64) and 1 % (3-1) != 0
    for step in range(1, 8):
        for lower in range(1, 25):
            state = lower
            while state > 0:
                state -= step
            assert (state == 0) == (lower % step == 0)
    # 逐项检查 AL48 的正负时间指数匹配及所用的矩阵乘积。
    for start, end, middle in product(range(1, 7), range(1, 7), range(13)):
        reflected = start+end-middle
        assert end-middle == reflected-start
        if (start, end) == (1, 3) and middle < 2:
            assert reflected > 2*start
    x = [[F(1, 4), F(1, 8)], [F(-1, 8), F(3, 16)]]
    rotation = [[F(0), F(1)], [F(-1), F(0)]]
    y = matrix_product(x, rotation)
    r = matrix_product(x, transpose(x))
    s = matrix_product(y, transpose(y))
    assert r == s
    middle = matrix_product(transpose(x), y)
    assert inner(middle, middle) == inner(r, s) > 0
    print("AL37–AL49  奇矩、零端、半无限链、跨序指数和 1→2→3 矩阵矛盾通过")


def test_exact_projectors():
    rows = [(F(1), F(0)), (F(0), F(1)), (F(1, 2), F(1, 3)),
            (F(99, 100), F(1, 100)), (F(0), F(0))]
    for row in rows:
        chosen = row.index(max(row))
        err = sum(abs(x-int(i == chosen)) for i, x in enumerate(row))
        assert err <= 2*(1-sum(x*x for x in row))
        exact = sum(int(x == 1) for x in row)
        assert exact <= 1
        for n in range(6):
            assert sum(x**(2**n) for x in row) >= exact
            assert all((x**(2**n))**2 == x**(2**(n+1)) for x in row)
        assert sum(x**1024 for x in row)-exact < F(1, 1000)
    print("AL50、AL51  同一副本的舍入误差与逐次平方的谱投影通过")


def test_modulus_overlap():
    # 三个核均逐点非负，W 的各行和为一。只使用 W-D1 的逐点符号。
    wmat = [[F(9, 10), F(1, 10)], [F(1, 10), F(9, 10)]]
    d1 = [[F(9, 10), F(0)], [F(0), F(0)]]
    d2 = [[F(0), F(0)], [F(0), F(9, 10)]]
    def bilinear(x, kernel, y):
        return sum(x[i]*kernel[i][j]*y[j] for i, j in product(range(2), repeat=2))
    count = 0
    for p, q in product(range(-12, 13), repeat=2):
        psi = [F(p*p-1, p*p+1), F(2*p, p*p+1)]
        phi = [F(2*q, q*q+1), F(q*q-1, q*q+1)]
        r, s = [list(map(abs, vector)) for vector in (psi, phi)]
        low = list(map(min, r, s))
        high = list(map(max, r, s))
        err = 2-bilinear(psi, d1, psi)-bilinear(phi, d2, phi)
        assert bilinear(low, wmat, low) <= err
        assert (bilinear(low, wmat, low)+bilinear(high, wmat, high)
                >= bilinear(r, wmat, r)+bilinear(s, wmat, s))
        assert sum(x*x for x in low) <= 2*err
        assert sum(x*y for x, y in zip(r, s))**2 <= 4*err
        count += 1
    print(f"AL52  模长重排与短带上端 {count} 对通过")

    # AL53 的压缩仅需一次与二次迹之差。以低端阈值 eta 直接检验。
    for n in (8, 32, 128):
        eta = F(1, n)
        roots = ([eta**2]*(3*n-1) + [1-eta**2]*(2*n)
                 + [F(1, 2)])
        low_rank = sum(x <= eta for x in roots)
        defect = sum(x*(1-x) for x in roots)
        assert abs(low_rank-len(roots)+sum(roots)) <= defect/eta
        assert low_rank == 3*n-1
    print("AL53  近零补空间的压缩计数通过")



def main():
    test_real_tori()
    test_algebra()
    test_nodes()
    test_exponents()
    test_projection()
    test_filter()
    test_log_ranges()
    test_report_matrix()
    test_ladders()
    test_exact_projectors()
    test_modulus_overlap()
    test_profinite()
    test_moving_hole()
    print("AL 有限核查全部通过。未验证 Wilson 历史输入及无限极限。")


if __name__ == "__main__":
    main()
