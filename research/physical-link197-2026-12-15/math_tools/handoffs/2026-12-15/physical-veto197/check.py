"""EVT 的离线冷核。有限表使用整数、分数，末尾物理标尺另用浮点。"""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
BITS = (0, 1)


def manuscript():
    src = (HERE / 'README.md').read_text()
    labels = re.findall(r'\\tag\{EVT([0-9]+)\}', src)
    assert labels == [str(i) for i in range(1, 76)], labels
    refs = re.findall(r'\]\(([^()]+)\)', src)
    for ref in refs:
        assert ref.startswith(('../', './')) and (HERE / ref).is_file(), ref
    assert src.count(r'\[') == src.count(r'\]') >= len(labels)
    assert src.count(r'\(') == src.count(r'\)')
    print('EVT', len(labels), 'equations,', len(refs), 'local references')


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert any('mathlib' in p.parts for p in libs), 'Read-only Mathlib cache needed'
    target = HERE / 'Audit.lean'
    src = target.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) == 112
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    result = subprocess.run(['elan', 'run', release, 'lean', '-j1',
                             '-DwarningAsError=true', str(target)],
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    output = re.findall(r"'Veto197\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    output += [(name, '') for name in re.findall(
        r"'Veto197\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in output) == sorted(names)
    for name, deps in output:
        assert not deps or set(deps.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean', len(names), release, 'warnings fatal, single thread, standard axioms only')


def mat(n, f):
    return tuple(tuple(f(i, j) for j in range(n)) for i in range(n))


def eye(n):
    return mat(n, lambda i, j: int(i == j))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def trans(a):
    return tuple(zip(*a, strict=True))


def mul(*items):
    a = items[0]
    for b in items[1:]:
        bt = trans(b)
        a = tuple(tuple(dot(r, c) for c in bt) for r in a)
    return a


def scale(x, a):
    return tuple(tuple(x*y for y in row) for row in a)


def add(*items):
    return mat(len(items[0]), lambda i, j: sum(a[i][j] for a in items))


def sub(a, b):
    return add(a, scale(-1, b))


def power(a, n):
    p = eye(len(a))
    while n:
        if n & 1:
            p = mul(p, a)
        n //= 2
        if n:
            a = mul(a, a)
    return p


def vec(a, v):
    return tuple(dot(row, v) for row in a)


def proj(v):
    return mat(len(v), lambda i, j: F(v[i]*v[j], dot(v, v)))


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*x*det(tuple(r[:j]+r[j+1:] for r in a[1:]))
               for j, x in enumerate(a[0]))


def psd(a):
    assert trans(a) == a
    for k in range(1, len(a)+1):
        for s in combinations(range(len(a)), k):
            if det(tuple(tuple(a[i][j] for j in s) for i in s)) < 0:
                return False
    return True


def norm_le(a, z):
    assert z >= 0
    return psd(sub(scale(z*z, eye(len(a))), mul(trans(a), a)))


def solve(rows):
    """解仿射超平面交点，奇异时跳过。"""
    a = [list(map(F, r)) for r in rows]
    n = len(a)
    for j in range(n):
        pivot = next((i for i in range(j, n) if a[i][j]), None)
        if pivot is None:
            return None
        a[j], a[pivot] = a[pivot], a[j]
        v = a[j][j]
        a[j] = [x/v for x in a[j]]
        for i in range(n):
            if i == j or not a[i][j]:
                continue
            c = a[i][j]
            a[i] = [x-c*y for x, y in zip(a[i], a[j], strict=True)]
    return tuple(row[-1] for row in a)


def vertices(d, rows):
    for planes in combinations(rows, d):
        x = solve(planes)
        if x is not None and min(x) >= 0:
            yield x


def cone(a, b, c, d, e, f, k):
    # 单端点。普通对角两格权 d,e，交叉两格合计 f。
    # 令 x=2 f(0), y=2 f(1), z=平方差，则三成本为 x,y,(x+y)/2+z。
    primal = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
              (1, 0, 0, 1), (0, 1, 0, 1), (1, 1, 2, 2),
              (2*d+f, 2*e+f, 2*f, 2*k))
    p = a+b+c
    for x, y, z in vertices(3, primal):
        w = (x+y)/2+z
        if d*x+e*y+f*w <= k:
            p = min(p, a*max(0, 1-x)+b*max(0, 1-y)+c*max(0, 1-w))
    dual = ((1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0),
            (1, 0, 0, 0, a), (0, 1, 0, 0, b), (0, 0, 1, 0, c),
            (2, 0, 1, -2*d-f, 0), (0, 2, 1, -2*e-f, 0), (0, 0, 1, -f, 0))
    q = 0
    for x, y, z, u in vertices(4, dual):
        if x > a or y > b or z > c:
            continue
        if 2*x+z <= u*(2*d+f) and 2*y+z <= u*(2*e+f) and z <= u*f:
            q = max(q, x+y+z-u*k)
    assert p == q, (a, b, c, d, e, f, k, p, q)
    return p


def cone_tests():
    count = proper = 0
    targets = [(0, 0, 3), (2, 3, 0), (4, 2, 6), (3, 1, 4)]
    tables = [(5, 5, 2), (3, 9, 1), (0, 7, 0), (5, 5, 0)]
    for a, d, k in product(targets, tables, [F(1, 2), 2, 11]):
        p = cone(*a, *d, k)
        proper += int(0 < p < sum(a))
        count += 1
    assert proper > 10
    assert cone(0, 0, 3, 5, 5, 2, 2) == 0
    assert cone(0, 0, 3, 5, 5, 0, 1) == 0
    print('hinge/dual optima', count+2, 'strictly intermediate', proper)


def screens():
    count = 0
    for k in range(17):
        # 固定一次共同规变 g，其余两次规变独立。先取条件平方差，再指数化。
        def v(i, g, b):
            return (i*i+(i+3)*(b+k)+g*(i+k)+k*b*g) % 5 - 2

        def cost(i, j):
            s = 0
            for g in BITS:
                a, b = (v(i, g, h) for h in BITS)
                c, d = (v(j, g, h) for h in BITS)
                w = sum((x-y)**2 for x in (a, b) for y in (c, d))
                assert w == (a-b)**2+(c-d)**2+(a+b-c-d)**2
                s += w
            return s+8*((i+k) % 2+(j+k) % 2)

        q = mat(4, lambda i, j: F(1, 2**cost(i, j)))
        assert psd(q)
        # 与另一正半定格权逐点乘，再沿边缘积分。
        schur = mat(4, lambda i, j: q[i][j]*(1+i*j))
        b = mat(4, lambda i, j: (3*i+j+k) % 5+1)
        assert psd(schur) and psd(mul(trans(b), schur, b))
        count += 1
    print('shared-gauge Gram tests', count)


def exact_posterior():
    count = 0
    for a, b, c in product((2, 4), (3, 5), (1, 2)):
        base = ((a, c), (c, b))
        assert psd(base)
        # 第三位是只在补全片才读到的事件。普通表有两臂反射对称。
        nu = {(x, y, g): F(base[x][y]*(1 if g else 17+3*x*y))
              for x, y, g in product(BITS, repeat=3)}
        for t in range(1, 6):
            raw = {(x, y, g): g*(1+x+t*y) for x, y, g in nu}
            xi = {w: F(raw[w], sum(raw.values())) for w in nu}
            # 成本按两臂的和，以及两取值间的平方差。
            def charge(law, j):
                return sum(w*((x == j)+(y == j)) for (x, y, _), w in law.items())

            def mismatch(law):
                return sum(w for (x, y, _), w in law.items() if x != y)

            K = min([charge(nu, j)/charge(xi, j) for j in BITS] +
                    [mismatch(nu)/mismatch(xi)])
            miss = sum(w for (_, _, g), w in nu.items() if g)
            chi = sum(xi[w]**2/nu[w] for w in nu)
            assert chi*miss >= 1
            for j, s in product(BITS, (1, 2, 8, 16, 32)):
                def branch(m, w):
                    return sum(z for v, z in m.items() if w[j] == v[j])

                bad = thin = F()
                for w in nu:
                    if not w[-1]:
                        continue
                    post = sum(z for v, z in nu.items() if w[j] == v[j] and v[-1])/branch(nu, w)
                    ratio = (xi[w]/branch(xi, w))/(nu[w]/branch(nu, w))
                    if ratio < s:
                        bad += xi[w]
                    if post*s < 1:
                        thin += nu[w]
                assert bad <= 2*s*miss/K
                assert max(0, 1-2*s*miss/K)**2 <= chi*thin
                count += 1
    print('posterior likelihood tails', count)


def class_tails():
    count = nonself = heavy = 0
    for x, y in ((F(5, 4), F(7, 8)), (F(3, 2), F(3, 4)), (2, 1)):
        h = add(scale(x, proj((1, 1))), scale(y, proj((1, -1))))
        h2, h3, h4 = (power(h, j) for j in (2, 3, 4))
        for digits in product(range(3), repeat=4):
            # 每条端片对给一个值。保留非对称颜色核。
            bands = [mat(2, lambda i, j: h[i][j]*int(digits[2*i+j] == l)) for l in range(3)]
            assert add(*bands) == h
            for z in (bands, list(map(trans, bands))):
                assert psd(sub(scale(x*x, eye(2)), add(*(mul(trans(a), a) for a in z))))
            change = sub(h2, add(*(power(a, 2) for a in bands)))
            R = tr(mul(change, h2))
            assert R >= 0
            weights = [tr(mul(a, h3)) for a in bands]
            assert sum(weights) == tr(h4)
            for p, tau in ((2, F(1, 4)), (3, F(1, 2)), (4, F(3, 2))):
                thresh = 1+tau/p
                hi = [i for i, t in enumerate(bands) if not norm_le(t, thresh)]
                assert len(hi)*tau**2 <= (x*(x-1)*p)**2
                # 补集仅保留全段同值且低奇异值的那一类。
                same = add(scale(0, eye(2)), *(power(a, 4*p) for i, a in enumerate(bands)
                                               if i not in hi))
                assert norm_le(same, x**2*thresh**(4*p-2))
                left = mul(h4, same, h4)
                assert norm_le(left, x**10*thresh**(4*p-2))
                long = power(h, 8*p)
                cost = tr(long)-tr(mul(same, power(h, 4*p)))
                first = sum(tr(mul(bands[i], power(h, 8*p-1))) for i in hi)
                adjacent = tr(mul(change, power(h, 8*p-2)))
                assert 0 <= cost <= first+(4*p-1)*adjacent
                # 延长时仅付固定隙的 HS 差和一次短时质量。
                for a, short, new in ((change, h2, power(h, 8*p-2)),
                                      (add(scale(0, h), *(bands[i] for i in hi)),
                                       h3, power(h, 8*p-1))):
                    hs2 = lambda b: tr(mul(trans(b), b))
                    assert (tr(mul(a, new))-tr(mul(a, short)))**2 <= hs2(a)*hs2(sub(new, short))
                count += 1
                heavy += bool(hi)
                nonself += any(a != trans(a) for a in bands)
    assert min(nonself, heavy) > 0
    print('quarter kernels', count, 'non-symmetric', nonself, 'nonempty high set', heavy)


def signed_gram():
    basis = ((1, 1, 1), (1, -1, 0), (1, 1, -2))
    h = add(*(scale(a, proj(v)) for a, v in zip((3, F(3, 2), F(1, 2)), basis, strict=True)))
    assert psd(h) and min(map(min, h)) > 0
    count = unequal = 0
    for p in (1, 2, 3, 4):
        b = 2*p+4
        step = power(h, p)
        for k in range(30):
            z = mat(3, lambda i, j: step[i][j]*F((7*i+3*j+k*i*j+k) % 5, 4))
            c = mul(h, z, h)
            m = mul(trans(c), c)
            assert min(map(min, sub(power(h, b), m))) >= 0 and psd(m)
            w = power(m, 2*p)
            g = [dot(v, vec(w, v))/dot(v, v) for v in basis[:2]]
            signed = basis[1]
            unsigned = tuple(map(abs, signed))
            d = dot(unsigned, vec(w, unsigned))/dot(unsigned, unsigned)
            unequal += int(g[1] != d)
            assert max(g) <= max(map(sum, m))**(2*p)
            for v in basis+tuple(eye(3)):
                mu = dot(v, vec(m, v))/dot(v, v)
                assert mu**(2*p)*max(0, mu-1) <= 3**b*sum(g)
            assert dot(basis[0], vec(w, signed))**2 <= \
                g[0]*g[1]*dot(basis[0], basis[0])*dot(signed, signed)
            count += 1
    assert unequal > 0
    print('signed high-mode tables', count, 'changed by absolute values', unequal)


def gap_switch():
    count = noncommuting = ident = 0
    for m, n in product(range(1, 6), repeat=2):
        a = ((m+2, 1), (1, 3))
        b = ((4, n), (n, 2+n*n))
        comm = lambda x, y: sub(mul(x, y), mul(y, x))
        assert psd(a) and psd(b)
        for j, k in product(range(2, 7), repeat=2):
            a1, a2, b2 = power(a, j), power(a, k), power(b, 2)
            cx, cy = comm(a1, b), comm(a2, b2)
            lhs = tr(mul(a1, b, a2, b2))-tr(mul(a1, a2, b, b2))
            assert 2*lhs == tr(mul(cx, cy))
            assert 4*lhs*lhs <= tr(mul(trans(cx), cx))*tr(mul(trans(cy), cy))
            noncommuting += int(cx != scale(0, eye(2)))
            count += 1
        x, y = power(a, 2), power(a, 3)
        for j in range(2, 13):
            err = sub(sub(power(a, j), x), scale(j-2, sub(y, x)))
            poly = add(scale(0, eye(2)), *(scale(j-3-z, power(a, z)) for z in range(j-3)))
            assert err == mul(power(sub(x, a), 2), poly)
            ident += 1
    assert noncommuting > 0
    # 逐号两隙差。只对真实的末端置换乘一次翻动。
    for a, b, c, d in product(range(1, 5), repeat=4):
        delta = ((a, b), (b, a))
        center = ((0, 1), (1, 0))
        left, right = ((c, 0), (0, d)), ((a, 0), (0, c))
        raw = tr(mul(left, delta, right, center))-tr(mul(left, right, delta, center))
        assert raw == b*(c*(c-a)+d*(a-c))
    print('mixed words', count, 'noncommuting', noncommuting, 'residues', ident, 'gap signs', 256)


def torus():
    count = 0
    for p, ell, r, l in product((2, 3, 9), (8, 16), (6, 8), (12, 24)):
        w = 3*ell+2
        aa = w+1
        height, width = 48*aa, 1
        assert (2*p+4) % 2 == 0 and p*ell <= 2*p*(ell-2)
        assert (height//l)*l == height and r % 2 == 0
        # 在整排、整格坐标检查两个基本周期以及所有正向邻接。
        q = height//l
        for sign in (-1, 1):
            def left(t, x):
                b, d = divmod(x, width)
                return ((t-sign*b*q) % height, d)

            def right(t, x):
                b, d = divmod(t, q)
                return (d, (x-sign*b*width) % (l*width))

            seen = set()
            for t in range(height):
                y = right(t, 0)
                seen.add(y)
                assert left(*y) == (t, 0)
                for u, v in ((1, 0), (0, 1)):
                    assert right(*left(t+u, v)) == right(y[0]+u, y[1]+v)
                    count += 1
            assert len(seen) == height
        for s, t in product((0, 2*aa), repeat=2):
            Q = sorted((12*aa+s, 8*aa, height-4*aa-t, height-8*aa))
            assert min((Q[(k+1) % 4]-Q[k]) % height for k in range(4)) > w
    print('folded adjacency', count)


class Law:
    """在有限正表上直接求和得到真条件概率。"""
    def __init__(self, name, weights):
        self.name = name
        self.p = {z: F(w, sum(weights.values())) for z, w in weights.items()}
        self.parts = {}

    def marginal(self, fields, z):
        idx = tuple(i for i, ch in enumerate(self.name) if ch in fields)
        if idx not in self.parts:
            m = {}
            for v, prob in self.p.items():
                key = tuple(v[i] for i in idx)
                m[key] = m.get(key, F())+prob
            self.parts[idx] = m
        return self.parts[idx][tuple(z[i] for i in idx)]

    def given(self, x, y, z):
        return self.marginal(x+y, z)/self.marginal(y, z)

    def info(self, x, y, c, z):
        return self.given(x, y+c, z)/self.given(x, c, z)


def chains():
    count1 = count2 = 0
    for seed in range(5):
        # S 公开，B 竖墙，D、E 内外中片，F 活动端，Y 室，T 外围。
        weights = {(s, b, d, e, f, y, t):
                   (1+2*s+b)*(1+s+d+3*b*d)*(2+d+seed*e+2*b*e)*
                   (1+e+f+seed*f*d)*(2+t+b+e*t)*(1+y+s*y+2*d*y+b*y)
                   for s, b, d, e, f, y, t in product(BITS, repeat=7)}
        law = Law('SBDEFYT', weights)
        mean = F()
        for z, mass in law.p.items():
            r = lambda x, c: law.given(x, c, z)
            info = lambda x, y, c: law.info(x, y, c, z)
            assert r('Y', 'SBDE') == r('Y', 'SBD')
            assert r('Y', 'SBET') == r('Y', 'SBE')
            mean += mass*r('Y', 'T')/r('Y', 'SBE')
            h2 = r('Y', 'SBE')/r('Y', '')
            b0 = r('Y', 'SB')/r('Y', '')
            J = info('DE', 'B', 'S')
            assert info('D', 'E', 'SBY') == J*info('D', 'E', 'S')*b0 / \
                (info('D', 'B', 'S')*info('E', 'B', 'S')*h2)
            assert info('DE', 'B', 'SF') == J*info('DE', 'F', 'SB')/info('DE', 'F', 'S')
            count1 += 1
        assert mean == 1
        # R 是横片公开量，V 是中截面，M 为中片活动量。H 可与 V 有关。
        weights = {(r, v, m, b, a, h):
                   (1+r+v+3*v*r)*(1+seed*r+m+v*m)*(2+b+3*b*v)*
                   (1+r*m+a+v*a)*(2+a+h+2*h*v)
                   for r, v, m, b, a, h in product(BITS, repeat=6)}
        law = Law('RVMBAH', weights)
        means = [F(), F(), F()]
        for z, mass in law.p.items():
            r = lambda x, c: law.given(x, c, z)
            assert r('M', 'RBV') == r('M', 'RV')
            J = law.info('M', 'B', 'R', z)
            a = r('M', 'RB')/r('M', 'RBV')
            b = r('V', 'RM')/r('V', 'RMA')
            q = F((1+z[0]+2*z[-1]) if z[1] else (5-z[0]-2*z[-1]), 6)
            c = q/r('V', 'RH')
            d = r('V', 'RH')/r('V', 'R')
            assert r('V', 'RMA')/q == J/(a*b*c*d)
            for j, value in enumerate((a, b, c)):
                means[j] += mass*value
            count2 += 1
        assert means == [1, 1, 1]
    print('nested boundary and auxiliary posteriors', count1, count2)


def packed_list():
    count = 0
    for k in range(1, 5):
        dfields, vfields = 'abcd'[:k], 'wxyz'[:k]
        C = 'H'+dfields
        weights = {}
        for z in product(BITS, repeat=2+2*k):
            i, h = z[:2]
            D, V = z[2:2+k], z[2+k:]
            weights[z] = (1+2*i)*(1+2*(h == i))*math.prod(
                (2+(d == i))*(1+(v == (i ^ d))) for d, v in zip(D, V, strict=True))
        law = Law('I'+C+vfields, weights)
        neg = post = bayes = F()
        for z, mass in law.p.items():
            r = lambda x, c: law.given(x, c, z)
            ratio = loss = F(1)
            for j, (d, v) in enumerate(zip(dfields, vfields, strict=True)):
                old = C+vfields[:j]
                assert r(v, 'I'+old) == r(v, 'I'+d)
                step = r(v, 'I'+d)/r(v, old)
                ratio *= step
                loss *= max(1, 1/step)
            assert ratio == r('I', C+vfields)/r('I', C) <= 1/r('I', C)
            neg += mass*loss
            post += mass*r('I', 'H')/r('I', C)
            bayes += mass/ratio
            count += 1
        assert neg <= 2**k and post == bayes == 1
    print('conditional-list atoms', count)


def partitions(n):
    """按首次出现的顺序给分组编号，避免重复枚举相同划分。"""
    if n == 1:
        yield (0,)
        return
    for colors in partitions(n-1):
        for d in range(max(colors)+2):
            yield colors+(d,)


def posterior_graph():
    # 根概率有理，亲和度也能作精确运算。
    roots = ((F(3, 5), F(4, 5)), (F(4, 5), F(3, 5)), (F(5, 13), F(12, 13)),
             (F(12, 13), F(5, 13)), (F(3, 5), F(4, 5)))
    n = len(roots)
    assert all(dot(row, row) == 1 for row in roots)
    count = 0
    for j in range(1, 6):
        raw = [tuple(math.prod(v[x] for x in w)**2 for v in roots) for w in product(BITS, repeat=j)]
        assert all(sum(row) == 1 for row in trans(raw))
        g = mat(n, lambda i, k: sum(v[i]*v[k]/sum(v) for v in raw))
        assert psd(g) and all(sum(row) == 1 for row in g)
        aff = mat(n, lambda i, k: dot(roots[i], roots[k])**j)
        assert all(g[i][k] <= aff[i][k] for i, k in product(range(n), repeat=2))
        for colors in partitions(n):
            cut = bound = error = refresh = F()
            for i, k in product(range(n), repeat=2):
                if colors[i] != colors[k]:
                    cut += g[i][k]
                    bound += aff[i][k]
            score = [F() for _ in roots]
            for v in raw:
                total = sum(v)
                a = [sum(w for i, w in enumerate(v) if colors[i] == d)
                     for d in range(1+max(colors))]
                winner = a.index(max(a))
                highest = max(a)
                error += total-highest
                refresh += total-sum(z*z for z in a)/total
                for i, w in enumerate(v):
                    if colors[i] != winner:
                        score[i] += w
            assert cut == refresh and error <= cut <= min(bound, 2*error)
            assert sum(score) == error
            if len(set(colors)) == n:
                assert cut == n-tr(g)
            # q 组独立报告。先在原混合表上只按可见报告求并。
            q = 4
            by_label = [[F() for _ in range(1+max(colors))] for _ in roots]
            for v in raw:
                a = [sum(w for i, w in enumerate(v) if colors[i] == d)
                     for d in range(1+max(colors))]
                winner = a.index(max(a))
                for i, w in enumerate(v):
                    by_label[i][winner] += w
            for high in ({0}, {max(colors)}, set()):
                kept = sum(w**q for row in by_label for d, w in enumerate(row) if d not in high)
                assert n-kept <= q*error+sum(d in high for d in colors)
            count += 1
    print('true posterior cuts', count)


def selected_rows():
    count = shifted = 0
    hs = lambda a: tr(mul(trans(a), a))
    w = add(scale(F(7, 6), proj((1, 1))), scale(F(5, 6), proj((1, -1))))
    swap = ((0, 1), (1, 0))
    for p in (1, 2, 4):
        b = 2*p+4
        base, raw = power(w, p), power(w, b)
        for pattern in product((F(1, 4), F(1, 2), F(1)), repeat=4):
            x = mat(2, lambda i, j: base[i][j]*pattern[2*i+j])
            t = mul(w, x, w)
            a = mul(trans(t), t)
            loss = sub(raw, a)
            assert psd(a) and min(map(min, loss)) >= 0
            # 去掉最左原袖，前排通过、后排拒绝。
            r = mul(trans(x), w, t, loss)
            m = tr(mul(a, loss))
            assert tr(mul(r, w)) == m >= 0
            assert mul(w, r) == mul(a, loss)
            long = power(w, 2*b-1)
            assert min(map(min, sub(long, r))) >= 0
            assert hs(r) <= tr(mul(r, long))
            assert hs(r) <= 2*m+hs(sub(long, w))
            assert sub(power(a, 2), a) == sub(mul(a, sub(raw, eye(2))), mul(a, loss))
            for u in ((1, 0), (0, 1), (F(3, 5), F(4, 5))):
                l = vec(loss, u)
                d = dot(u, l)
                err = vec(sub(raw, eye(2)), u)
                assert dot(l, l) <= d+dot(l, err)
                assert dot(l, l) <= 2*d+dot(err, err)
            # 留袖后直接比较平移的正迹。
            inner = mul(trans(x), power(w, 2), x)
            D = sub(scale(2, eye(2)), scale(2, swap))
            assert 0 <= tr(mul(a, D)) <= max(map(sum, inner))*tr(mul(w, w, D))
            count += 1
    for l, a, b, c, d in product((12, 24), range(4), range(4), range(4), range(4)):
        h = 3*a-2*b-(3*c-2*d)
        diff = F(b-a)-F(d-c, l)
        def extrapolate(x, y, n):
            return x+(n-2)*(y-x)
        m = max(abs(extrapolate(a, b, j*l)-extrapolate(c, d, j)) for j in (2, 3))
        assert abs(h) <= 5*m and abs(diff*l) <= 2*m
        assert abs(extrapolate(a, b, 100*l)-extrapolate(c, d, 100)) <= 205*m
        shifted += 1
    # 全表拒绝量大、相邻两排不合量小。此处只检验数值区分。
    for n in range(4, 20):
        mass = 2**n
        pad = F(1, mass**2)
        kept = mass//4
        rejected = (mass-kept)*(1-pad)
        change = (mass-kept)*pad*(1-pad)
        assert rejected > mass/2 and change < F(1, mass)
    print('pass/reject sleeves', count, 'slope shifts', shifted, 'large discarded tables', 16)


def visible_rows():
    count = 0
    for n, j, u in product((4, 5, 7, 11), (2, 3, 4), (2, 3, 5, 7)):
        p = [F(2*i+1, n*n) for i in range(n)]
        assert sum(p) == 1
        rows = []
        for i in range(n):
            a = [(i+l+u) % 3+1+u**3*int(i % j == l) for l in range(j)]
            rows.append(tuple(F(x, sum(a)) for x in a))
        chi = dot(p, p)
        R = [sum(x*(1-x) for x in row) for row in rows]
        assert dot(p, R)**2 <= chi*sum(R)
        for l in range(j):
            x = [row[l] for row in rows]
            support = [i for i, w in enumerate(x) if w > 1-F(1, u)]
            pinned = sum(p[i] for i in support)
            assert dot(x, p) <= pinned+u*dot(p, R)
            assert pinned*pinned <= chi*len(support)
            assert sum(x) >= (1-F(1, u))*len(support)
            count += 1
    print('visible-row concentration', count)


def binary_counterexample():
    count = 0
    for p, a in product(range(2, 14), (F(1, 2), F(1), F(2))):
        n = 2**(10*p)
        K = 2**(5*p)
        b = (1+a)**p-1
        assert b > 2*a and 1+b/n <= 2*(1+a/n)
        nu = n+(1+a)**(2*p)-1
        change = b*b*(1-F(1, n))
        theta = (1+a)**2*b*(1-F(1, n))
        assert change < K < nu
        assert theta*(1-K/nu) >= theta/2
        assert change <= 4*(b-a)**2
        # 同一条正热半群。两份报告各有公平位，共同比特时拒绝只能用单臂费用。
        for f, g in product((0, F(1, 4), F(1, 2), 1), repeat=2):
            cost = nu*(f+g)
            kept = theta*(max(0, 1-2*f)+max(0, 1-2*g))/2
            if cost <= K:
                assert kept >= theta*(1-K/nu)
        # 非对角事件恰好翻位。每臂仍公平，差的平方精确拒绝。
        assert sum((j-(j ^ 1))**2 for j in BITS) == 2
        count += 1
    print('strict semigroup examples', count)


def physical_controls():
    coth = lambda x: 1/math.tanh(x)
    u, v = coth(math.pi/32), coth(3*math.pi/32)
    a = 4*u*v/(u+v)**2
    assert math.isclose(a, 0.759396, abs_tol=1e-6)
    assert math.isclose(a**3, 0.437930, abs_tol=1e-6)
    assert F(4, 3)**3 == F(64, 27) and 2-40*F(1, 20) == 0
    for p, q, x, y in product(range(1, 5), repeat=4):
        assert (p*x+q*y)*(p*x**3+q*y**3)-(p*x*x+q*y*y)**2 == p*q*x*y*(x-y)**2
    E = lambda n, N: 2*n*math.asinh(math.sin(math.pi/N))
    assert abs(E(100000, 100000)-2*math.pi) < 1e-7
    assert 2*E(100000, 100000) < 32 and E(1000, 100000000) < 1e-4
    assert 4*math.sin(math.pi/1000000)**2*math.log(1000000) < 1e-8
    print('thermal checks', f'{a:.6f}', f'{a**3:.6f}', '64/27, two-level identities 256')


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument('--lean', action='store_true')
    opts = cli.parse_args()
    manuscript()
    cone_tests()
    screens()
    exact_posterior()
    class_tails()
    signed_gram()
    gap_switch()
    torus()
    chains()
    packed_list()
    posterior_graph()
    selected_rows()
    visible_rows()
    binary_counterexample()
    physical_controls()
    if opts.lean:
        lean()
    print('EVT checks pass')


if __name__ == '__main__':
    main()

