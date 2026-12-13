"""原格几何、软覆盖和临界对照的有理验算。仅用标准库。"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


def need(cond, msg):
    if not cond:
        raise AssertionError(msg)


def scalar_bounds():
    checks = 0
    for k in (F(0), F(1, 100), F(2, 9), F(1), F(2), F(10)**8):
        h, a = k/(1+k), 1/(1+k)
        for t in (F(1, 128), F(3, 10), F(2, 3), F(999, 1000)):
            d = t*a+t*t*a*a/(1+t*h)
            need((1+t*h)*(1-k*d) == 1-t*t*h > 0, "Gaussian quotient")
            checks += 1
    h, y = F(3, 16), F(19, 16)**2
    K = h*y*F(2, 3)**5
    gamma = 1-F(18, 28)
    need(2*K/y**4 < F(1, 50), "root oscillation")
    need(12/(8*50**2*gamma**2) < F(1, 200), "entropy prefactor")
    for n in range(1, 61):
        haar = F(factorial(2*n), factorial(n)*factorial(n+1))
        gauss = F(factorial(2*n), 2**n*factorial(n))
        need(haar <= gauss, ("Haar moment", n))
    print(f"行列式逐模态消去 {checks} 组，原格互信息系数 < 1/200，Haar 偶矩 60 阶")


def geometry():
    size = 5
    sites = list(product(range(size), repeat=4))
    def shift(x, i):
        y = list(x)
        y[i] = (y[i]+1) % size
        return tuple(y)
    def square(x, i, j):
        return frozenset([(x, i), (x, j), (shift(x, i), j), (shift(x, j), i)])
    stars = defaultdict(set)
    incidence = defaultdict(int)
    for x in sites:
        for i, j in combinations(range(4), 2):
            face = square(x, i, j)
            need(len(face) == 4, "repeated edge")
            for e in face:
                incidence[e] += 1
                stars[e].update(face-{e})
    need(len(stars) == 4*size**4, "edges")
    need(set(incidence.values()) == {6}, "plaquettes per edge")
    need({len(star) for star in stars.values()} == {18}, "other edges")
    seen, marked = set(), set()
    counts = defaultdict(int)
    for a, b, c in product(range(size), repeat=3):
        if a == size-1:
            continue
        x = (a, b, c, 0)
        for j in (1, 2):
            face = square(x, 0, j)
            e = (shift(x, 0), j)
            need(e in face-seen, "fresh transverse edge")
            seen.update(face)
            marked.add(e)
            for f in stars[e]:
                counts[f] += 1
    need(max(counts.values()) <= 18, "column sum")
    need(len(marked) == 2*(size-1)*size**2, "selected squares")
    support = []
    for a, b, c in product(range(size), repeat=3):
        for i, j in combinations(range(3), 2):
            x, y = (a, b, c, 0), (a, b, c, 2)
            support.append(square(x, i, j) | square(y, i, j))
    loads = defaultdict(int)
    for term in support:
        need(len(term) == 8, "two plaquettes")
        for edge in term:
            loads[edge] += 1
    need(len(loads) == 6*size**3 and set(loads.values()) == {4}, "pair incidence")
    # 每张标记管的逐层面数及时间边出现次数。
    for i, j in combinations(range(3), 2):
        x = (0, 0, 0, 0)
        faces = [square(x, i, j), square(shift(shift(x, 3), 3), i, j)]
        for _ in range(2):
            for edge in square(x, i, j):
                u, axis = edge
                faces.append(square(u, axis, 3))
            x = shift(x, 3)
        count = defaultdict(int)
        for face in faces:
            for edge in face:
                count[edge] += 1
        need(len(set(faces)) == 10 and set(count.values()) == {2}, "closed tube")
    print(f"五格四维周期，边 {len(stars)} 根，双端方格 {len(support)} 个，顺序揭露 {len(marked)} 个")


def transport():
    # 参考链 P(x1,x2,x3) 有相邻相关 t。替代律取左端偏斜和最后一位偏斜。
    # 依次替换条件概率。每个步骤都用同一均匀数阈值作两 Bernoulli 条件的最大耦合。
    t = F(1, 8)
    points = list(product([-1, 1], repeat=3))
    def p0(x):
        return (1+t*x[0]*x[1])*(1+t*x[1]*x[2])/8
    law = {x: p0(x) for x in points}
    alt = {x: p0(x)*(1+F(x[0], 3))*(1+F(x[2], 4)) for x in points}
    norm = sum(alt.values())
    alt = {x: p/norm for x, p in alt.items()}
    def prob(dist, prefix):
        return sum(p for x, p in dist.items() if x[:len(prefix)] == prefix)
    def plus(dist, prefix):
        return prob(dist, prefix+(1,))/prob(dist, prefix)
    mismatches = [F(0)]*3
    pivots = []
    for i in range(3):
        joint = {(p, p): prob(alt, p) for p in product([-1, 1], repeat=i)}
        for j in range(i, 3):
            out = defaultdict(F)
            for (a, b), w in joint.items():
                left = plus(law, a)
                right = plus(alt if i == j else law, b)
                for (s, u), q in {(-1, -1): 1-max(left, right), (1, 1): min(left, right),
                                  (-1, 1): max(right-left, 0), (1, -1): max(left-right, 0)}.items():
                    out[(a+(s,), b+(u,))] += w*q
            joint = out
        need(sum(joint.values()) == 1, "coupling")
        for j in range(i, 3):
            d = sum(w for (a, b), w in joint.items() if a[j] != b[j])
            mismatches[j] += d
            if i == j:
                pivots.append(d)
            need(d <= pivots[i]*t**(j-i), "future")
    need(sum(p*p for p in mismatches) <= sum(d*d for d in pivots)/(1-2*t)**2, "transport")
    print("三边非独立参考链，逐次失配上界 " + "  ".join(map(str, mismatches)))


def runs():
    # 面数只区分是否超出四张。用下限 k=D+B 枚举最不利的长度方案。
    from math import comb
    cases = 0
    valid = 0
    for tau in range(2, 8):
        count = defaultdict(int)
        for marked in product([0, 1], repeat=tau):
            for cuts in product([0, 1], repeat=tau-1):
                # 遇多面层或中间磁面则分隔。段内两侧全部为普通层。
                lengths, kinds, gaps = [1], [marked[0]], []
                for i in range(1, tau):
                    if marked[i] or marked[i-1] or cuts[i-1]:
                        lengths.append(1)
                        kinds.append(marked[i])
                        gaps.append(cuts[i-1])
                    else:
                        lengths[-1] += 1
                D, B = sum(marked), sum(cuts)
                k = D+B
                J = len(kinds)-D
                need(J <= k+1 and len(kinds) <= 2*k+1, "run count")
                need((len(kinds) == 1) == (k == 0), "one layer")
                need(sum(lengths) == tau and sum(gaps) == B, "recovery")
                need(sum(n*m for n, m in zip(lengths, kinds)) == D, "dirty layers")
                count[tuple(kinds), tuple(gaps)] += 1
                # 普通和多面层的交界处若没有磁面，不满足边的匹配条件。
                if all(gaps[i] or kinds[i] == kinds[i+1] for i in range(len(gaps))):
                    valid += 1
                    isolated = sum(a and not kinds[i] and not kinds[i+1]
                                   for i, a in enumerate(gaps))
                    # 这里层间磁面按零或一张枚举。把一张换为多张不会减小 k+l。
                    degree = k+isolated
                    need(2*(J-1) <= degree, "two costs per gap")
                    need(k == 0 or degree >= 2, "no linear correction")
                cases += 1
        for (kinds, gaps), n in count.items():
            D = sum(kinds)
            J = len(kinds)-D
            k = sum(kinds)+sum(gaps)
            need(n == (comb(tau-D-1, J-1) if J else 1), "multiplicity")
            need(n <= sum(comb(tau, j) for j in range(min(tau, k)+1)), "binomial")
    C0, C3 = 10**5, 25*8**4*2
    C1 = 3*28**9*C3
    beta = F(1, 2*C1)
    need(C0 >= 320*4**4 and beta <= F(1, C0) and beta <= F(1, 64), "one layer")
    need((beta/4)**4*(1+C0*beta)*(1+C1*beta) < 1, "rate")
    # 从 n=2*tau 起内和恒为 2**tau，几何尾可精确相加。
    for tau in range(2, 17):
        for x in (F(1, 7), F(1, 2)):
            value = sum(x**n*sum(comb(tau, j) for j in range(n//2+1))
                        for n in range(2, 2*tau))
            value += 2**tau*x**(2*tau)/(1-x)
            need(value == ((1+x*x)**tau-1+x*x)/(1-x), "even series")
    print(f"压缩直管 {cases} 种层标记，匹配必要条件 {valid} 种，长度重数和偶性界一致")


def crossover():
    # 独立二元对，相关 1/sqrt(M)。只对照临界误差曲线，未采样 Wilson 场。
    # 以下整数式为 TV 的精确值。极限 2 Phi(1/2)-1 用高斯积分交错级数夹逼。
    low_pi, high_pi = F(314159, 100000), F(314160, 100000)
    series = [F((-1)**k, 2**(3*k+1)*factorial(k)*(2*k+1)) for k in range(10)]
    lo, hi = sum(series), sum(series[:-1])
    need(F(38292, 100000)**2 < 2*lo**2/high_pi <= 2*hi**2/low_pi
         < F(38294, 100000)**2, "Gaussian integral bounds")
    outputs = []
    for d in (8, 16, 32, 64):
        M = d*d
        den = d**M
        num = 0
        # 从 k=0 起递推二项系数及分子幂，保持整数。
        binomial = 1
        tilted = (d-1)**M
        for k in range(M+1):
            num += binomial*abs(tilted-den)
            if k != M:
                binomial = binomial*(M-k)//(k+1)
                tilted = (tilted//(d-1))*(d+1)
        tv = F(num, den*2**(M+1))
        need(F(38, 100) < tv < F(39, 100), ("binary TV", M))
        outputs.append((M, float(tv)))
    need(F(3828, 10000) < tv < F(3831, 10000), "binary crossover")
    print("独立二元临界对照，M 与精确 TV 的小数显示 " +
          "  ".join(f"{m}/{p:.7f}" for m, p in outputs))


def more():
    scalar_bounds()
    geometry()
    transport()
    runs()
    crossover()
