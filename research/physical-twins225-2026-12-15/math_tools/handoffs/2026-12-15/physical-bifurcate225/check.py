"""第 225 轮 DBC 离线复算。除末尾色散外只用整数与有理数。"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import asinh, log, pi, prod, sin
from pathlib import Path
from random import Random
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
C = Counter()
B = range(2)
D = range(4)
D2 = tuple(product(D, repeat=2))
MASKS = tuple(product(B, repeat=2))
RNG = Random(22520261227)


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((p / "Mathlib").is_dir() for p in libs)
    src = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(sorry|admit|unsafe|partial|axiom)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    tags = re.findall(r"^#print axioms Bifurcate225\.(\w+)", src, re.M)
    assert names and len(names) == len(set(names)) and sorted(tags) == sorted(names)
    result = subprocess.run(
        ["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
        cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(result.stdout, end="")
    result.check_returncode()
    found = re.findall(r"'Bifurcate225\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    found += [(name, "") for name in re.findall(
        r"'Bifurcate225\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in found) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in found)
    print(version, "已核引理", len(names))


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def det(m):
    return m[0][0]*m[1][1]-m[1][0]*m[0][1]


def odds(m):
    return F(m[0][1]*m[1][0], m[0][0]*m[1][1])


def cuts():
    rng = Random(1225)

    def table(z):
        return [[rng.randrange(1, 25) + z*(i == j) for i in D] for j in D]

    p = [[int(i % 2 == j % 2) for j in D] for i in D]
    patterns = set()
    for trial in range(1600):
        a, b, c = table(17), table(0), table(17)
        ab, bc = mm(a, b), mm(b, c)
        m = mm(a, bc)
        ma, mc = mm(p, a), mm(c, p)
        k = {(0, 0): m, (1, 0): mm(p, m), (0, 1): mm(m, p), (1, 1): mm(p, mm(m, p))}
        for i, j in MASKS:
            assert k[i, j] == mm(ma if i else a, mm(b, mc if j else c))
            C["抹后合成"] += 1
        # 逐行、逐列分别计算 exp(2 G)，不直接调用整表差。
        gains = []
        for i in B:
            left = prod(F(k[1, j][i][1-i] * k[0, j][i][i],
                          k[0, j][i][1-i] * k[1, j][i][i]) for j in B)
            right = prod(F(k[j, 1][1-i][i] * k[j, 0][i][i],
                           k[j, 0][1-i][i] * k[j, 1][i][i]) for j in B)
            gains.extend((left, right))
        assert prod(gains) == (odds(k[1, 1])/odds(m))**2
        C["两处单抹相消"] += 1
        for x in (F(1), F(5, 4), F(3)):
            if odds(k[1, 1]) > 1 and max(gains) <= x*x:
                assert odds(m)*x**4 > 1
            C["带号逆向"] += 1
        if not all(det(q) > 0 for q in (a, b, c, ab, bc, m, ma, mc)):
            continue
        l, r, d = (det(k[t]) for t in ((1, 0), (0, 1), (1, 1)))
        x, y = det(mm(bc, p)), det(mm(p, ab))
        if d >= 0 or 0 in (l, r, x, y):
            continue
        flags = (l < 0, r*x < 0, d*x < 0)
        patterns.add(flags)
        mirror = (r < 0, l*y < 0, d*y < 0)
        assert flags[1] or flags[2] or mirror[0]
        assert mirror[1] or mirror[2] or flags[0]
        assert sum(flags)+sum(mirror) >= 2
        C["整段反号时左右反射"] += 1
        if not any(flags):
            C["同一方向三表全漏"] += 1
        if trial == 25:
            assert not any(flags) and mirror[0]
            assert (det(m), l, r, d, x) == (78404336, 642162695, -395547824,
                                           -2922571410, -849430)
            C["第25号反查"] += 1
    assert C["第25号反查"] == 1 and len(patterns) == 8
    for x, y, z in product([F(i, 8) for i in range(9)], repeat=3):
        q = sum(prod(p if d else 1-p for p, d in zip((x, y, z), v))
                for v in product(B, repeat=3) if sum(v) % 2)
        assert 2*q == 1-(1-2*x)*(1-2*y)*(1-2*z)
        C["独立三币"] += 1


def information():
    # 坐标顺序依次是左留、左漏、右留、右漏。用似然倍率相乘核对逐样本链。
    cube = tuple(product(B, repeat=4))
    for _ in range(40):
        w = {t: RNG.randrange(1, 35) for t in cube}
        m = sum(w.values())
        marg = defaultdict(int)
        for t in cube:
            for mask in range(16):
                z = tuple(t[i] for i in D if (mask >> i) & 1)
                marg[mask, z] += w[t]
        for t in cube:
            def mass(mask):
                return marg[mask, tuple(t[i] for i in D if (mask >> i) & 1)]

            def ratio(i, j, base=0):
                return F(mass(i | j | base)*mass(base), mass(i | base)*mass(j | base))

            a, b = ratio(3, 12), ratio(1, 4)
            yl, yr = ratio(2, 12, 1), ratio(8, 3, 4)
            ul, ur = ratio(2, 4, 1), ratio(8, 1, 4)
            cross = ratio(2, 8, 5)
            assert yl == ul*cross and yr == ur*cross
            assert a == b*yl*ur == b*yr*ul == b*yl*yr/cross
            assert ratio(1, 12) == b*ur and ratio(3, 4) == b*ul
            C["逐点信息分解"] += 1
        # 另给与真密度无关的正打分表。平局在此按有利方向计。
        mat = [[RNG.randrange(1, 37) for _ in D] for _ in D]
        for cap in (F(1), F(3, 2), F(2), F(5)):
            weights = {}
            for x, y in D2:
                t = (x % 2, x // 2, y % 2, y // 2)
                i = F(w[t]*m, marg[3, t[:2]]*marg[12, t[2:]])
                weights[x, y] = F(w[t], m)*F(RNG.randrange(9), 8)*int(i <= cap)
            low = sum(weights.values())
            anti = sum(weights[x, y]*weights[u, v] for (x, y), (u, v) in product(D2, repeat=2)
                       if mat[x][v]*mat[u][y] >= mat[x][y]*mat[u][v])
            assert 2*cap**2*anti >= low**4
            C["加权四格"] += 1
    for n in (2, 3, 5, 7, 13, 19, 31):
        good = (1-F(1, n))/n+F(1, n**3)
        bad = F(1, n**3)
        assert good+(n-1)*bad == F(1, n)
        assert n*n*good == n-1+F(1, n)
        # 定向公平位的两个方向各自用严格正表，给中央后漏字仍独立。
        for mirror in B:
            for u, v in product(range(n), repeat=2):
                r = n*n*(good if u == v else bad)
                left, right = (r, 1) if mirror == 0 else (1, r)
                assert left*right == r and min(left, right) <= 1
                C["单向字母表"] += 1


# 八元四元数群。用正负 1、2、3、4 表示正负单位、i、j、k。
Q = (-4, -3, -2, -1, 1, 2, 3, 4)


def mul(a, b):
    tab = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    return (-1 if a*b < 0 else 1)*tab[abs(a)-1][abs(b)-1]


def inv(a):
    return a if abs(a) == 1 else -a


def scalar(a, b):
    return int(a == b)-int(a == -b)


def forest():
    for mask in product(B, repeat=4):
        slots = [i for i in D if mask[i]]
        base = [RNG.choice(Q) for _ in range(5)]
        start, end = ([RNG.choice(Q) for _ in D] for _ in B)
        found = set()
        total = 0
        for u in product(Q, repeat=len(slots)):
            vals = base[:]
            for pos, x in zip(slots, u):
                vals[pos+1] = x
            faces = tuple(mul(mul(mul(vals[i], end[i]), inv(vals[i+1])), inv(start[i]))
                          for i in slots)
            found.add(faces)
            total += prod(2**(1+scalar(1, f)) for f in faces)
            C["横键三角换元"] += 1
        assert len(found) == 8**len(slots) and total == 17**len(slots)
        C["锚面归一"] += 1
    for z, d, old in product((2, 3, 5, 11), (2, 4), range(1, 8)):
        g = [F(z)**(scalar(1, q)-1) for q in Q]
        h = [F((q-old)**2+1, d) for q in Q]
        g2 = sum(x*x for x in g)/8
        h2 = sum(x*x for x in h)/8
        assert (sum(x*y for x, y in zip(g, h))/8)**2 <= g2*h2
        assert sum(x*x*h2/g2 for x in g)/8 == h2
        C["旧新帽二阶"] += 1


def signed_faces():
    # 两根横键共用非乘积墙权，beta=log(3)。把 r=exp(s) 视为有理变量。
    wall = tuple(product(Q, repeat=2))
    for _ in range(12):
        u = RNG.choice(wall)
        weight = {w: RNG.randrange(1, 9) for w in wall}
        paths = [RNG.choice(wall) for _ in range(7)]
        columns = [[RNG.randrange(1, 14) for _ in paths] for _ in D]

        def logface(t, p):
            return scalar(t[0], p[0])+scalar(t[1], p[1])

        for col in columns:
            poly = defaultdict(F)
            slots = [defaultdict(F), defaultdict(F)]
            old = sum(c*F(3)**logface(u, p) for c, p in zip(col, paths))
            new = sum(weight[w]*sum(c*F(3)**logface(w, p) for c, p in zip(col, paths))
                      for w in wall)
            for p, coef in zip(paths, col):
                f0 = logface(u, p)
                for w in wall:
                    diff = [scalar(w[i], p[i])-scalar(u[i], p[i]) for i in B]
                    j = logface(w, p)-f0
                    amount = coef*weight[w]*F(3)**f0
                    poly[j] += amount
                    for i in B:
                        slots[i][j] += diff[i]*amount
            assert sum(poly.values()) == old*sum(weight.values())
            assert sum(c*F(3)**j for j, c in poly.items()) == new
            C["共墙权起终点"] += 1
            for r in (F(1), F(4, 3), F(3, 2), F(2), F(7, 3), F(3)):
                value = sum(c*r**j for j, c in poly.items())
                diff = sum(j*c*r**j for j, c in poly.items())/value
                mu = [sum(c*r**j for j, c in row.items())/value for row in slots]
                assert diff == sum(mu) and all(abs(t) <= 2 for t in mu)
                C["两槽开积分导数"] += 1


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def plus(x, y, k=1):
    return tuple(a+k*b for a, b in zip(x, y))


def gaussian():
    # 取 beta=4 log(2)，报告位置也按相应单位缩放。终端似然因此全为有理数。
    vec = {q: tuple(scalar(q, i+1) for i in D) for q in Q}
    samples = []
    for u, pos, neg in product(Q, repeat=3):
        t = vec[u]
        b = plus(vec[pos], vec[neg])
        x = plus(b, t, 2)
        assert 4*dot(t, b)-dot(x, x) == -4-dot(b, b)
        for z in (vec[2], vec[4], (1, 2, -1, 1)):
            joint = F(2)**(4*dot(t, b)+dot(z, x)-dot(x, x))
            split = F(2)**(2*dot(z, t))*F(2)**(dot(z, b)-4-dot(b, b))
            assert joint == split
            C["观测终点条件分离"] += 1
        samples.append((x, 4*dot(t, b)))

    def moment(data):
        mass = sum(weight for _, weight in data)
        mu = tuple(sum(x[j]*weight for x, weight in data)/mass for j in D)
        second = sum(dot(x, x)*weight for x, weight in data)/mass
        # 对观测似然逐项微分得到时间导数、空间梯度和拉普拉斯。
        lap = sum(dot(plus(x, mu, -1), plus(x, mu, -1))*weight for x, weight in data)/mass
        assert lap == second-dot(mu, mu)
        return mu, -second/2, lap

    for trial in range(80):
        z = tuple(RNG.randrange(-2, 3) for _ in D)
        fixed = []
        other = []
        for j in range(20):
            x, a = RNG.choice(samples)
            base = F(2)**(a+dot(z, x))*F(1, 1+j)
            if trial % 2:
                base /= 2**dot(x, x)
            (fixed if j % 2 else other).append((x, base))
        mx, tx, lx = moment(fixed)
        my, ty, ly = moment(fixed+other)
        delta = plus(mx, my, -1)
        drift = tx-ty+(lx-ly)/2+dot(mx, delta)
        assert 2*drift == dot(delta, delta)
        C["创新鞅漂移"] += 1
        # 从两个不同的后验各抽两次，先取独立差，再取内积。
        scalar1 = [RNG.randrange(-5, 6) for _ in D]
        scalar2 = [RNG.randrange(-5, 6) for _ in D]
        p = [RNG.randrange(1, 10) for _ in D]
        q = [RNG.randrange(1, 10) for _ in D]
        d = F(dot(p, scalar1), sum(p))-F(dot(q, scalar2), sum(q))
        val = sum(p[i]*q[j]*p[k]*q[l]*(scalar1[i]-scalar2[j])*(scalar1[k]-scalar2[l])
                  for (i, j), (k, l) in product(D2, repeat=2))
        assert d*d == F(val, (sum(p)*sum(q))**2)
        C["独立后验差"] += 1


def budgets():
    for _ in range(300):
        w = [RNG.randrange(1, 40) for _ in D]
        x = [RNG.randrange(0, 50) for _ in D]
        y = [RNG.randrange(0, 50) for _ in D]
        for cap in (1, 3, 12, 21, 47):
            seen = sum(w)
            one = sum(a*((u <= cap)+(v <= cap)) for a, u, v in zip(w, x, y))
            both = sum(a for a, u, v in zip(w, x, y) if max(u, v) <= cap)
            trunc = sum(a*(min(cap, u)+min(cap, v)) for a, u, v in zip(w, x, y))
            small = sum(a for a, u, v in zip(w, x, y) if u+v <= cap)
            assert (seen-small)*cap <= trunc and one-seen <= both
            C["可见质量截断"] += 1


def terminal_predictor():
    # 固定 D 后，减去前层的带噪值或已给原横键。逐项验残差恒等式和重复次数。
    for mask in product(B, repeat=5):
        u = [RNG.randrange(-5, 6) for _ in range(6)]
        p = [RNG.randrange(-6, 7) for _ in range(6)]
        q = [RNG.randrange(-6, 7) for _ in range(6)]
        noise = [RNG.randrange(-6, 7) for _ in range(6)]
        obs = [2*a+b+c+d for a, b, c, d in zip(u, p, q, noise)]
        indicator = [0]+list(mask)
        raw, paid = 0, 0
        for i in range(1, 6):
            if not indicator[i]:
                continue
            sign = RNG.choice((-1, 1))
            pred = sign*(obs[i-1] if indicator[i-1] else 4*u[i-1])
            a = p[i]-u[i]+q[i]-u[i]+noise[i]
            b = sign*indicator[i-1]*(p[i-1]-u[i-1]+q[i-1]-u[i-1]+noise[i-1])
            c = 4*(u[i]-sign*u[i-1])
            assert obs[i]-pred == a-b+c
            raw += (obs[i]-pred)**2
            paid += 18*((p[i]-u[i])**2+(q[i]-u[i])**2+noise[i]**2)+3*c*c
        assert raw <= paid
        C["终点三角预测"] += 1


def controls():
    for k in (8, 16, 32, 128, 1024, 4096):
        area = 8*32*k*k
        for h in (1, 2, 3, k//2):
            missing = [t for t in range(1, 2*k) if not h <= t <= 2*k-h]
            assert len(missing)*2*area == 4*area*(h-1)
            assert 4*area*(h-1)+2*h*area == 2*area*(3*h-2)
            C["横键数"] += 1
        for x in (1, 13, 256, 4096):
            energy = 2*k*asinh(sin(pi/(x*k)))
            assert 0 < energy*x <= 2*pi+1e-12 and abs(energy*x-2*pi) < 25/(x*k)**2
            C["麦克斯韦色散"] += 1
        assert abs(8*sin(pi/4)**2-4) < 1e-12
        if k >= 16:
            assert 4*sin(pi/k)**2*log(k) < 1


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--lean"])
    assert re.findall(r"\\tag\{DBC(\d+)\}", (HERE/"README.md").read_text()) == [
        str(i) for i in range(1, 37)]
    cuts()
    information()
    forest()
    signed_faces()
    gaussian()
    budgets()
    terminal_predictor()
    controls()
    print(dict(C), flush=True)
    if "--lean" in sys.argv:
        lean()
