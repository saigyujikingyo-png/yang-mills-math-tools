#!/usr/bin/env python3
"""第 96 轮独立稿的有限复算。只依赖 Python 标准库，不写文件。"""
from fractions import Fraction as F
from itertools import product
from math import (acos, acosh, atan2, cos, exp, factorial, floor,
                  fsum, log, pi, prod, sin, sinh, sqrt, tau)
from pathlib import Path
from random import Random
import re


def check_links():
    here = Path(__file__).resolve().parent
    tags = []
    for filename in ("TRANSPORT.md", "LOCAL.md", "MOTION.md", "ADVANCE.md", "STAR.md", "ORBIT.md"):
        data = (here / filename).read_text()
        tags += list(map(int, re.findall(r"\\tag\{(\d+)\}", data)))
        assert data.count(r"\[") == data.count(r"\]")
        assert data.count(r"\(") == data.count(r"\)")
    assert tags == list(range(1, len(tags) + 1)) and len(tags) == 70
    for file in here.glob("*.md"):
        for path in re.findall(r"\]\(([^)\s]+)\)", file.read_text()):
            if ".md" in path and not path.startswith(("https://", "http://", "#")):
                assert (here / path.split("#")[0]).is_file(), (file.name, path)
    print("Local links and equation numbers checked", len(tags))


def check_cost():
    # 共享连续种子 z，每个二值门内另保留均匀的区间位置。
    # 两票读到的前缀不同，条件概率同时依赖符号和前缀。
    def kernel(side, prefix):
        i = len(prefix)
        word = sum((j+3)*(v+1) for j, v in enumerate(prefix))
        p = F(4 + ((word + 3*side + i) % 9), 16)
        q = p + F(1 if (word + side + i*i) % 3 else -1, 20+2*i)
        return p, q

    leaves = []

    def visit(a=(), b=(), mass_p=F(1), mass_q=F(1), penalty=F(1)):
        if len(a) == 5:
            leaves.append((mass_p, mass_q, penalty))
            return
        p, q = kernel(0, a)
        s, r = kernel(1, b)
        cuts = sorted({F(0), q, r, F(1)})
        children = []
        for u, v in zip(cuts, cuts[1:]):
            i, j = int(u >= q), int(u >= r)
            alpha = (1-p)/(1-q) if i else p/q
            eta = (1-s)/(1-r) if j else s/r
            children.append((i, j, (v-u)*alpha, (v-u)*eta))
        assert sum(c for _, _, c, _ in children) == 1
        assert sum(d for _, _, _, d in children) == 1
        excess = sum(c*c/d for _, _, c, d in children)
        ratios = [c/d for _, _, c, d in children]
        lo, hi = min(ratios), max(ratios)
        assert 1 <= excess <= (lo + hi)**2/(4*lo*hi)
        for i, j, c, d in children:
            visit(a+(i,), b+(j,), mass_p*c, mass_q*d, penalty*excess)

    visit()
    assert sum(p for p, q, a in leaves) == sum(q for p, q, a in leaves) == 1
    assert sum(p*p/(q*a) for p, q, a in leaves) == 1
    lam, ratio = F(5, 2), F(7, 11)
    y = lam*ratio
    actual = sum(y*p*q/(p + y*q) for p, q, a in leaves)
    ideal = y/(1+y)
    assert ideal-actual == y*y/(1+y)**2 * sum(
        (p-q)**2/(p+y*q) for p, q, a in leaves)
    assert y/(y+max(a for p, q, a in leaves)) <= actual < ideal
    order = sorted(a for p, q, a in leaves)
    for upper in order[::13] + order[-1:]:
        loss = sum(p for p, q, a in leaves if a > upper)
        assert actual >= y/(y+upper) - loss
    kl = fsum(float(p) * log(float(p/q)) for p, q, a in leaves)
    affinity = fsum(sqrt(float(p*q)) for p, q, a in leaves)
    assert float(actual/ideal) >= affinity**2 >= exp(-kl)
    print("Adaptive two-way transport, atoms, t and t_star",
          len(leaves), "%.9f" % float(actual), "%.9f" % float(ideal))


# 四元数约定为 1,i,j,k。整群例和连续门共用。
ONE = (1, 0, 0, 0)
ZERO = (0, 0, 0, 0)


def mul(a, b):
    s, i, j, k = a
    t, x, y, z = b
    return (s*t-i*x-j*y-k*z, s*x+i*t+j*z-k*y,
            s*y-i*z+j*t+k*x, s*z+i*y-j*x+k*t)


def adj(a):
    return (a[0], -a[1], -a[2], -a[3])


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def diff(a, b):
    return tuple(x-y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c*x for x in a)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def norm(a):
    return sqrt(dot(a, a))


def norm2(a):
    return dot(a, a)


def check_group():
    # 两个空间绕圈，同一个顶点。Q8 的正规概率 Haar。
    # 取 beta=log(2)，每面共同常数及每层共同 Haar 分母消去。
    basis = [tuple(int(a == b) for a in range(4)) for b in range(4)]
    group = basis + [scale(-1, b) for b in basis]
    assert len(set(group)) == 8 and all(mul(u, v) in group for u in group for v in group)
    conj = {(g, u): mul(g, mul(u, adj(g))) for g in group for u in group}
    chars = {g: [dot(u, conj[g, u]) for u in basis] for g in group}
    states = list(product(group, repeat=2))
    mag = [2**(1+mul(mul(x, y), mul(adj(x), adj(y)))[0]) for x, y in states]
    mat = [[] for _ in range(4)]
    for i, x in enumerate(states):
        rows = [[] for _ in range(4)]
        for y in states:
            electric = [2**(2+dot(x[0], conj[g, y[0]])+dot(x[1], conj[g, y[1]]))
                        for g in group]
            for a in range(4):
                rows[a].append(mag[i]*sum(w*chars[g][a] for w, g in zip(electric, group)))
        for a in range(4):
            mat[a].append(rows[a])

    def powers(m, n):
        cols = list(zip(*m))
        out = [[[int(i == j) for j in range(64)] for i in range(64)]]
        for _ in range(n):
            out.append([[dot(row, col) for col in cols] for row in out[-1]])
        return out

    m = 16
    t = powers(mat[0], m+1)
    tr = [sum(w[i][i] for i in range(64)) for w in t]
    atlas = list(product(range(64), repeat=2))
    # Perron 比值的有理包围，无浮点特征值。
    quot = [F(sum(row), sum(prev)) for row, prev in zip(t[m], t[m-1])]
    k_lower, k_upper = tr[1]/max(quot), tr[1]/min(quot)
    results = []
    lam = F(128)
    for k in [4, 7]:
        histogram = {}
        for x, y in atlas:
            a = t[k][x][y]*tr[1]
            b = t[k+1][x][y]
            weight = t[m-k][y][x]
            histogram[a, b] = histogram.get((a, b), 0) + weight
        assert sum(a*w for (a, b), w in histogram.items()) == tr[m]*tr[1]
        assert sum(b*w for (a, b), w in histogram.items()) == tr[m+1]
        accept = sum(F(a*w, tr[m]*tr[1])*lam*b/(a+lam*b)
                     for (a, b), w in histogram.items())
        inherited_cost = lam*(1-accept)/accept
        assert k_lower <= inherited_cost
        assert inherited_cost**(2*k-1) <= k_upper**(2*k)
        results.append("%.9f" % float(accept))

    n = 8
    raw = [0]*(n+1)
    for a in range(4):
        b = [x[0][a] for x in states]
        active = [(i, j) for i, j in atlas if b[i] and b[j]]
        charged = powers(mat[a], n) if a else t
        for l in range(n+1):
            raw[l] += sum(t[n-l][j][i]*charged[l][i][j]*b[i]*b[j] for i, j in active)
    assert raw[0] == tr[n]
    assert all(0 < x <= raw[0] for x in raw)
    assert all(raw[l]**2 <= raw[l-1]*raw[l+1] for l in range(1, n))
    assert all(raw[0]-raw[l] <= l*(raw[0]-raw[1]) for l in range(n+1))
    print("Q8, 64 states, t_star for k=4,7 and first charged rectangle",
          *results, "%.9f" % (raw[1]/raw[0]))


def check_constants():
    assert 6*F(161, 192)-5 == F(1, 32)
    z = F(3, 10)
    # 余项比从第二个非恒定项起受 z²/12 控制。
    bound = 1 + (z*z/2)/(1-z*z/12)
    assert (bound-1)**2*16*28 < 1
    assert 1+z+z*z/2 > F(4, 3)
    n = 10240
    v = n**3
    count = (8*320-4)*v
    p = F(22, 7)
    tail = 2*F(3, 4)**312
    bd = 72*p*p*v*32*tail/4
    dr = 24*p*6*643**4*tail/4
    total = bd + 2*count*dr
    assert total < F(1, 10**6)
    accept = 128/(128 + 1/(1-total-F(1, 1000)))
    assert accept > F(992, 1000)
    print("Exact local upper cost and rounded-down acceptance",
          "%.7g" % float(total), "%.9f" % (float(accept)-1e-9))

    def sphere(js):
        i = sum(js)
        return F(prod(prod(range(1, 2*j, 2)) for j in js),
                 prod(range(4, 4+2*i, 2)))

    for i in range(9):
        ans = F(0)
        for a in range(i+1):
            for b in range(i-a+1):
                for c in range(i-a-b+1):
                    js = [a, b, c, i-a-b-c]
                    ans += sphere(js)*factorial(i)/prod(factorial(x) for x in js)
        assert ans == 1
    assert sphere([1, 0, 0, 0]) == F(1, 4)
    assert sphere([1, 1, 0, 0]) == F(1, 24)
    # (29) 的谱式和单步 Green 恒等式。
    for r in range(5, 40):
        k = 1.5/r
        w = acosh(1+2*sin(k/2)**2)
        q = 4*sin(k/2)**2
        g = lambda t: exp(-abs(t)*w)/(2*sinh(w))
        assert exp(-r*w) >= exp(-2)
        for j in range(-r-1, r+2):
            assert abs((2+q)*g(j)-g(j-1)-g(j+1)-int(j == 0)) < 1e-12
    print("Haar even moments through order 16 and 35 lattice Green recurrences passed")

def hopf(vxy):
    v, x, y = vxy
    return (sqrt(1-v)*cos(tau*x), sqrt(1-v)*sin(tau*x),
            sqrt(v)*cos(tau*y), sqrt(v)*sin(tau*y))


def coordinates(q):
    s, x, y, z = q
    return (y*y+z*z, (atan2(x, s)/tau) % 1, (atan2(z, y)/tau) % 1)


def convex(a, b, t):
    if isinstance(a, (int, float)):
        return a+t*(b-a)
    return [convex(x, y, t) for x, y in zip(a, b)]


def cdf(c, s, reverse):
    # 正的分片线性密度，梯形积分，逆使用稳定的二次根。
    n = len(c)-1
    weights = [(a+b)/2 for a, b in zip(c, c[1:])]
    total = fsum(weights)
    if not reverse:
        j = min(floor(n*s), n-1)
        v = n*s-j
        u = (fsum(weights[:j])+v*(c[j]+v*(c[j+1]-c[j])/2))/total
    else:
        target = s*total
        j = 0
        while j < n-1 and target > weights[j]:
            target -= weights[j]
            j += 1
        v = 2*target/(c[j]+sqrt(c[j]**2+2*(c[j+1]-c[j])*target))
        u = (j+v)/n
    return u, j, v, n*convex(c[j], c[j+1], v)/total


def chart(fun, u, reverse, q=5):
    # 两个圆端点复制第零项，保证提升后的圆映射连续。
    vals = []
    for i in range(q*q+1):
        layer = []
        for j in range(q):
            line = [fun(hopf((i/q**2, j/q, k/q))) for k in range(q)]
            layer.append(line + line[:1])
        vals.append(layer + layer[:1])
    cv = [fsum(fsum(row[:-1]) for row in layer[:-1]) for layer in vals]
    v, i, t, jv = cdf(cv, u[0], reverse)
    layer = convex(vals[i], vals[i+1], t)
    cx = [fsum(row[:-1]) for row in layer]
    x, j, t, jx = cdf(cx, u[1], reverse)
    line = convex(layer[j], layer[j+1], t)
    y, k, t, jy = cdf(line, u[2], reverse)
    return (v, x, y), jv*jx*jy


def tilted_z(norm_sq):
    out, term = 1., 1.
    for j in range(1, 35):
        term *= norm_sq/(4*j*(j+1))
        out += term
    return out


def det(matrix):
    m = [list(row) for row in matrix]
    value = 1.
    for i in range(len(m)):
        j = max(range(i, len(m)), key=lambda r: abs(m[r][i]))
        if j != i:
            m[i], m[j] = m[j], m[i]
            value *= -1
        value *= m[i][i]
        for j in range(i+1, len(m)):
            f = m[j][i]/m[i][i]
            m[j] = [x-f*y for x, y in zip(m[j], m[i])]
    return value


def check_hopf():
    # 四个顶点上的两根动态边，外场给两个非对易钉。
    # q_0,q_1 使用实 Wilson 读数的三线性插值。
    rng = Random(33087)
    unit = lambda: hopf(tuple(rng.random() for _ in range(3)))
    frames = [unit() for _ in range(4)]
    gauge = [unit() for _ in range(4)]
    terms = [[[unit(), unit(), beta] for beta in (1.3, 1.7)] for _ in range(2)]

    def rotate(g, e, z, w):
        return mul(g[z], mul(e, adj(g[w])))

    def fixed(h, background):
        inv_h = [adj(q) for q in h]
        return [(rotate(inv_h, a, 1, 2), rotate(inv_h, b, 3, 0), beta)
                for a, b, beta in background]

    def encode(c, edges, reverse):
        def staple(u):
            value = ZERO
            for a, b, beta in edges:
                value = add(value, scale(beta, mul(b, mul(u, a))))
            return value
        u, ju = chart(lambda w: tilted_z(norm2(staple(w))), c[:3], reverse)
        field = staple(hopf(u if reverse else c[:3]))
        v, jv = chart(lambda w: exp(dot(w, field)), c[3:], reverse)
        return u+v, ju*jv

    def transform(c, h=frames, eta=terms, flip=0):
        z, jp = encode(c, fixed(h, eta[flip]), False)
        y, jm = encode(z, fixed(h, eta[1-flip]), True)
        return y, jp/jm

    c = (.271, .313, .717, .583, .841, .149)
    y, jac = transform(c)
    back, inv_jac = transform(y, flip=1)
    assert norm(diff(c, back)) < 2e-13
    assert abs(jac*inv_jac-1) < 2e-12
    true_raw = [rotate(frames, hopf(c[:3]), 0, 1), rotate(frames, hopf(c[3:]), 3, 2)]
    out_raw = [rotate(frames, hopf(y[:3]), 0, 1), rotate(frames, hopf(y[3:]), 3, 2)]
    transformed_terms = [[(rotate(gauge, a, 1, 2), rotate(gauge, b, 3, 0), beta)
                          for a, b, beta in row] for row in terms]
    h = [mul(g, f) for g, f in zip(gauge, frames)]
    origin = []
    for a, z, w in zip(true_raw, [0, 3], [1, 2]):
        u = rotate([adj(x) for x in h], rotate(gauge, a, z, w), z, w)
        origin.extend(coordinates(u))
    y1, jac1 = transform(origin, h, transformed_terms)
    assert abs(jac-jac1) < 1e-11
    for a, raw, z, w in zip([y1[:3], y1[3:]], out_raw, [0, 3], [1, 2]):
        assert norm(diff(rotate(h, hopf(a), z, w), rotate(gauge, raw, z, w))) < 4e-13

    eps = 2e-6
    matrix = []
    for i in range(6):
        f, g = list(c), list(c)
        f[i] += eps
        g[i] -= eps
        matrix.append(scale(1/(2*eps), diff(transform(f)[0], transform(g)[0])))
    num = det(matrix)
    assert abs(num-jac) < 5e-7*jac
    assert abs(log(jac)) > .01  # 漏掉体积因子会改变费用。
    print("Continuous SU2 gates, Jacobian and numerical determinant",
          "%.9f" % jac, "%.9f" % num)

def check_motion():
    rng = Random(241011)
    side = 4
    root = (1, 2, 2, 2)
    vertices = list(product(range(side), repeat=4))

    def step(z, a, length=1):
        return tuple(x+length*int(i == a) for i, x in enumerate(z))

    edges = [(z, d) for z in vertices for d in range(4) if z[d]+1 < side]

    def boundary(z, i, j):
        return (((z, i), 1), ((step(z, i), j), 1),
                ((step(z, j), i), -1), ((z, j), -1))

    faces = [boundary(z, i, j) for z in vertices for i in range(4)
             for j in range(i+1, 4) if max(z[i], z[j])+1 < side]

    def dstar(values):
        out = dict.fromkeys(edges, 0)
        for value, cycle in zip(values, faces):
            for e, sign in cycle:
                out[e] += sign*value
        return out

    def divergence(field):
        out = dict.fromkeys(vertices, 0)
        for (z, d), value in field.items():
            out[z] -= value
            out[step(z, d)] += value
        return out

    h = [int(c == boundary((1, 1, 2, 2), 1, 2)) -
         2*int(c == boundary((2, 1, 1, 1), 1, 2)) for c in faces]
    v = dstar(h)
    dv = [sum(v[e]*sign for e, sign in face) for face in faces]
    w = dstar(dv)
    assert not any(divergence(v).values()) and not any(divergence(w).values())
    energy = sum(x*x for x in dv)
    assert energy == sum(v[e]*w[e] for e in edges) > 0

    def tree(z):
        a = root
        for d in range(4):
            while a[d] < z[d]:
                yield (a, d), 1
                a = step(a, d)
            while a[d] > z[d]:
                a = step(a, d, -1)
                yield (a, d), -1

    paths = {z: tuple(tree(z)) for z in vertices}
    assert any(v[e] and (e, -1) in paths[e[0]] for e in edges)

    def walk(u, path):
        y = ONE
        for e, sign in path:
            y = mul(y, u[e] if sign == 1 else adj(u[e]))
        return y

    def prepare(u):
        return {z: walk(u, paths[z]) for z in vertices}

    def action(u, beta):
        return .5*beta*fsum(norm2(diff(walk(u, face), ONE)) for face in faces)

    def readout(u, beta, weights=w):
        t = prepare(u)
        y = ZERO
        for e, coef in weights.items():
            if coef:
                z, d = e
                p = mul(t[z], mul(u[e], adj(t[step(z, d)])))
                y = add(y, scale(coef*sqrt(beta), p))
        return (0., *y[1:])

    def quaternion(a):
        l = norm(a)
        return (cos(l), *scale(sin(l)/l, a)) if l else ONE

    field = {e: tuple(rng.uniform(-.5, .5) for _ in range(3)) for e in edges}
    gauge = {z: hopf(tuple(rng.random() for _ in range(3))) for z in vertices}
    errors = []
    for beta in (1e3, 1e5, 1e7):
        u = {e: quaternion(scale(1/sqrt(beta), field[e])) for e in edges}
        u1 = {e: mul(gauge[z], mul(u[e], adj(gauge[step(z, d)])))
              for e in edges for z, d in [e]}
        t = prepare(u)

        def perturb(eps):
            out = u.copy()
            for e, weight in v.items():
                if not weight:
                    continue
                z, d = e
                small = quaternion((eps*weight/sqrt(beta), 0, 0))
                out[e] = mul(adj(t[z]), mul(small, mul(t[z], u[e])))
                if (e, -1) in paths[z]:
                    b = t[step(z, d)]
                    right = mul(u[e], mul(adj(b), mul(small, b)))
                    assert norm(diff(right, out[e])) < 5e-14
            return out

        y = readout(u, beta)
        y1 = readout(u1, beta)
        assert norm(diff(y1, mul(gauge[root], mul(y, adj(gauge[root]))))) < 2e-9
        assert abs(action(u1, beta)-action(u, beta)) < 1e-7
        eps = 1.e-4
        hi, lo = perturb(eps), perturb(-eps)
        ds = (action(hi, beta)-action(lo, beta))/(2*eps)
        dy = scale(1/(2*eps), diff(readout(hi, beta), readout(lo, beta)))
        errors.append((abs(ds-y[1]), norm(diff(dy, (0, energy, 0, 0)))))
    for before, after in zip(errors, errors[1:]):
        assert all(b > 4*a for b, a in zip(before, after)), errors
    print("SU2 motion on", len(edges), "links and", len(faces),
          "faces, derivative errors at beta=1e3,1e5,1e7",
          [(float("%.6g" % s), float("%.6g" % v)) for s, v in errors])



    # 复核 (51) 的确切散度。这里取一个短的线性 phi 来单测该恒等式。
    # (45) 中具体的 K_r 由 check_dyadic 独立作整数复算。
    beta = 13.
    u = {e: quaternion(scale(1/sqrt(beta), field[e])) for e in edges}
    t = prepare(u)
    alpha = (0., 1., 0., 0.)

    def comm(a, b):
        return diff(mul(a, b), mul(b, a))

    def phi(links, z):
        out = ZERO
        a = walk(links, paths[z])
        for d in range(4):
            if z[d]+1 == side:
                continue
            b = walk(links, paths[step(z, d)])
            link = mul(a, mul(links[z, d], adj(b)))
            out = add(out, (0., *link[1:]))
        return scale(sqrt(beta), out)

    def component(links, e):
        a = walk(links, paths[e[0]])
        q = diff(alpha, scale(1/sqrt(beta), comm(phi(links, e[0]), alpha)))
        return scale(v[e]/sqrt(beta), mul(adj(a), mul(q, a)))

    divergence_full = 0.
    divergence_formula = 0.
    eps = 2e-6
    for e in edges:
        if not v[e]:
            continue
        z, d = e
        for i in range(3):
            unit = tuple(float(i == j) for j in range(3))
            for sign in [-1, 1]:
                k = sign*eps
                left = quaternion(scale(k, unit))
                a = u.copy()
                a[e] = mul(left, u[e])
                divergence_full += sign*component(a, e)[i+1]/(2*eps)
                marker = quaternion(scale(k/sqrt(beta), unit))
                b = u.copy()
                b[e] = mul(adj(t[z]), mul(marker, mul(t[z], u[e])))
                q = comm(phi(b, z), alpha)
                divergence_formula -= sign*v[e]*q[i+1]/(2*eps*sqrt(beta))
    assert abs(divergence_full) > 1e-4
    assert abs(divergence_full-divergence_formula) < 1e-7
    print("Haar divergence, direct and tree formula",
          "%.9f" % divergence_full, "%.9f" % divergence_formula)

def check_dyadic():
    # 在 5^4 周期格上用整数逐坐标复核 (45) 的所有符号。
    length = 5
    pts = list(product(range(length), repeat=4))
    rng = Random(640019)
    raw = {z: [rng.randint(-7, 9) for i in range(4)] for z in pts}

    def at(z, shift):
        return tuple((a+b) % length for a, b in zip(z, shift))

    def up(z, mu):
        return tuple((x+int(i == mu)) % length for i, x in enumerate(z))

    def box(r):
        offsets = list(product(range(r), repeat=4))
        out = {}
        for z in pts:
            values = [raw[at(z, t)] for t in offsets]
            out[z] = [sum(column) for column in zip(*values)]
        return out

    a = box(1)
    checks = 0
    for r in (1, 2):
        coarse = box(2*r)
        kernel = []
        for nu in range(4):
            for bits in product((0, r), repeat=nu):
                for k in range(r):
                    kernel.append((nu, bits + (k,) + (0,)*(3-nu), -2**(3-nu)))
        phi = {}
        remainder = {}
        for z in pts:
            phi[z] = 0
            remainder[z] = [0]*4
            for nu, delta, c in kernel:
                x = at(z, delta)
                phi[z] += c*a[x][nu]
                for mu in range(4):
                    curl = a[up(x, nu)][mu]-a[x][mu]-a[up(x, mu)][nu]+a[x][nu]
                    remainder[z][mu] += c*curl
        for z in pts:
            for mu in range(4):
                lhs = 16*a[z][mu]-coarse[z][mu]
                rhs = phi[up(z, mu)]-phi[z]+remainder[z][mu]
                assert lhs == rhs
                checks += 1
        a = coarse
    f = [rng.randrange(-11, 19) for _ in range(27)]
    g = [rng.randrange(-9, 14) for _ in range(27)]
    for r in range(1, 19):
        x = f+f
        first = [sum(x[i:i+r]) for i in range(len(f))]
        second = [sum(sum(x[i:i+k]) for k in range(1, r)) for i in range(len(f))]
        assert r*dot(f, g) == dot(first, g)+dot(second, diff(g, g[-1:] + g[:-1]))
    print("Integer cochain and partial summation identities checked", checks, 18)



def check_star():
    rng = Random(99741)
    pick = lambda: hopf([rng.random() for _ in range(3)])
    beta = 1.25

    def polar_cdf(t, ang):
        def simpson(n):
            d = ang/n
            return (d/3)*fsum((1 if j == 0 or j == n else 2 if j % 2 == 0 else 4) *
                              exp(t*cos(j*d))*sin(j*d)**2 for j in range(n+1))
        return (2/(pi*tilted_z(t*t)))*(16*simpson(128)-simpson(64))/15

    def polar_move(t, target, ang):
        y = polar_cdf(t, ang)
        left, right = 0., pi
        for _ in range(53):
            mid = .5*(left+right)
            if polar_cdf(target, mid) < y:
                left = mid
            else:
                right = mid
        return .5*(left+right)

    def transport(field, inp, inverse):
        t = norm(field)
        if not t:
            return inp, 0.
        axis = scale(1/t, field)
        x = min(1., max(-1., dot(axis, inp)))
        if abs(x) > 1-1e-14:
            return inp, (-1 if inverse else 1)*(t*x-log(tilted_z(t*t)))
        angle = acos(x)
        tilted, plain = (0., t) if inverse else (t, 0.)
        result = polar_move(tilted, plain, angle)
        ans = add(scale(cos(result), axis),
                  scale(sin(result)/sin(angle), diff(inp, scale(x, axis))))
        eps = 2e-5
        deriv = (polar_move(tilted, plain, angle+eps)
                 - polar_move(tilted, plain, angle-eps))/(2*eps)
        numerical = log(deriv*(sin(result)/sin(angle))**2)
        theory = (dot(field, inp)-log(tilted_z(t*t)) if not inverse else
                  log(tilted_z(t*t))-dot(field, ans))
        assert abs(numerical-theory) < 5e-7
        return ans, theory

    def staple(x, y, odd):
        h = ZERO
        for a, b, g in zip(x, y, odd):
            h = add(h, mul(a, mul(g, adj(b))))
        return scale(beta, h)

    def price(e, x, y, odd):
        return beta*sum(mul(mul(e, b), mul(adj(g), adj(a)))[0]
                        for a, b, g in zip(x, y, odd))

    before = [[pick() for _ in range(6)] for _ in range(2)]
    after = [[pick() for _ in range(6)] for _ in range(2)]
    # A,B 各一处偶点，两个连接方案各自含六个真实邻键。
    start = log_jac = end = predicted = 0.
    for flip in (0, 1):
        for index in (0, 1):
            x, y = before[index], after[index ^ flip]
            odd = [pick() for _ in range(6)]
            raw = pick()
            h = staple(x, y, odd)
            dest, logj = transport(h, raw, flip)
            back, logji = transport(h, dest, 1-flip)
            assert norm(diff(raw, back)) < 1e-10
            assert abs(logj+logji) < 1e-10
            g0, g1 = pick(), pick()
            rotate = lambda q: mul(g0, mul(q, adj(g1)))
            rotated, same_jac = transport(rotate(h), rotate(raw), flip)
            assert norm(diff(rotated, rotate(dest))) < 1e-10
            assert abs(logj-same_jac) < 1e-10
            axis = scale(1/norm(h), h)
            for pole in [axis, scale(-1, axis)]:
                assert transport(h, pole, flip)[0] == pole
            assert abs(dot(h, raw)-price(raw, x, y, odd)) < 1.e-12
            log_jac += logj
            predicted += (-1 if flip else 1)*log(tilted_z(norm2(h)))
            if not flip:
                start += price(raw, x, y, odd)
            else:
                end += price(dest, x, y, odd)
    assert abs(start-end-log_jac-predicted) < 1e-10
    print("Four time links and 24 SU2 plaquettes, cost and log Jacobian",
          "%.9f" % predicted, "%.9f" % log_jac)

    # 又在 Q8 的六邻单偶点星形图上精确积掉两份奇点和两份偶点。
    group = [tuple(s if i == j else 0 for i in range(4))
             for s in [-1, 1] for j in range(4)]
    hist = {ZERO: 1}
    for _ in range(6):
        new = {}
        for a, k in hist.items():
            for b in group:
                z = add(a, b)
                new[z] = new.get(z, 0)+k
        hist = new
    classes = {}
    assert sum(k*norm2(a)**2 for a, k in hist.items()) == 51*8**6
    for z, multiplicity in hist.items():
        weights = tuple(sorted(F(2)**dot(z, e) for e in group))
        classes[weights] = classes.get(weights, 0)+multiplicity
    lam = F(2)
    raw = reduced = normalizer = F(0)
    masses = {}
    prior = {}
    for a, count in classes.items():
        xa = sum(a)/8
        prior[xa] = prior.get(xa, 0)+count
        for b, times in classes.items():
            xb = sum(b)/8
            factor = count*times
            z = factor*xa*lam*xb/(xa+lam*xb)
            s = factor*sum(u*lam*v/(u+lam*v) for u in a for v in b)/64
            assert s <= z
            normalizer += factor*xa
            raw += s
            reduced += z
            masses[xa] = masses.get(xa, 0)+z
    for threshold in prior:
        low = sum(z for a, z in masses.items() if a <= threshold)
        original = sum(z for a, z in prior.items() if a <= threshold)
        assert low*8**6 <= original*reduced
    assert raw < reduced < normalizer
    print("Exact Q8 six-neighbor star, t0 and t1",
          "%.9f" % (raw/normalizer), "%.9f" % (reduced/normalizer))



def check_orbit():
    # 空间 4^3，8 个 2^3 子块。四个空间层、每点四根时间键。
    rng = Random(57921)
    random_link = lambda: hopf([rng.random() for _ in range(3)])
    points = list(product(range(4), repeat=3))
    root = lambda z: tuple(2*(v//2) for v in z)
    roots = {root(z) for z in points}
    step = lambda z, d: tuple((v+int(d == i)) % 4 for i, v in enumerate(z))
    edges = list(product(points, range(3)))
    links = lambda: {e: random_link() for e in edges}
    field = lambda: {z: random_link() for z in points}
    via = lambda q, a, b: mul(a, mul(q, adj(b)))
    regauge = lambda x, g: {e: via(x[e], g[e[0]], g[step(*e)]) for e in edges}
    small = lambda e: (cos(e), sin(e), 0., 0.)

    def paths(x):
        t = {}
        for z in points:
            a = root(z)
            link = ONE
            for d in range(3):
                if z[d] != a[d]:
                    link = mul(link, x[a, d])
                    a = step(a, d)
            t[z] = link
        return t

    def exchange(x, y, keys, seed):
        s, t = paths(x), paths(y)
        out = [{} for _ in range(4)]
        for z in points:
            g = mul(adj(s[z]), mul(seed[root(z)], t[z]))
            for i, h in enumerate([adj(g), g, g, adj(g)]):
                out[i][z] = mul(keys[i ^ 2][z], h)
        return out

    def score(before, after, keys, crossed):
        total = 0.
        for i in range(2):
            k = keys[i+2*crossed]
            for e in edges:
                p = mul(mul(k[e[0]], after[i ^ crossed][e]),
                        mul(adj(k[step(*e)]), adj(before[i][e])))
                total += .5*norm2(diff(p, ONE))
        return total

    def error(u, v):
        return max(norm(diff(a[z], b[z])) for a, b in zip(u, v) for z in points)

    before = [links(), links()]
    x = links()
    g = field()
    seeds = {z: g[z] for z in roots}
    keys = [field() for _ in range(4)]
    for eps in (0., .001):
        p = {e: mul(x[e], small(rng.uniform(-eps, eps))) for e in edges}
        y = regauge(p, {z: adj(g[z]) for z in points})
        after = [x, y]
        shifted = exchange(x, y, keys, seeds)
        assert error(keys, exchange(x, y, shifted, seeds)) < 1e-13
        old = score(before, after, keys, 0)
        new = score(before, after, shifted, 1)
        if not eps:
            assert abs(new-old) < 1e-10
        else:
            assert new <= 2*old + 6*len(points)*(7*eps)**2
        gauge = [field() for _ in range(4)]

        def gauge_keys(fields):
            return [{z: via(a[z], gauge[i % 2][z], gauge[2+((i % 2) ^ (i//2))][z])
                     for z in points} for i, a in enumerate(fields)]
        seed1 = {z: via(seeds[z], gauge[2][z], gauge[3][z]) for z in roots}
        test = exchange(regauge(x, gauge[2]), regauge(y, gauge[3]),
                        gauge_keys(keys), seed1)
        assert error(gauge_keys(shifted), test) < 1e-13

    for n in (4, 6, 8, 17, 32, 500):
        v = n**3
        assert v-1+3*v+2*(n-1)*n*n == 6*v-2*n*n-1
    for odd_only in [False, True]:
        allowed = [z for z in points if not odd_only or sum(z) % 2]
        dist = 2 if odd_only else 1
        visited = {allowed[0]}
        pending = [allowed[0]]
        tree = []
        while pending:
            x = pending.pop()
            for y in allowed:
                delta = sum(min(abs(i-j), 4-abs(i-j)) for i, j in zip(x, y))
                if y not in visited and delta == dist:
                    tree.append((x, y))
                    visited.add(y)
                    pending.append(y)
        assert len(tree) == len(allowed)-1
        assert 2*len(tree) == (62 if odd_only else 126)
        # 给定根和每条树边矩形，逐步恢复叶键。
        link = field()
        recovered = {allowed[0]: link[allowed[0]]}
        for z, w in tree:
            a, b = random_link(), random_link()
            p = mul(mul(link[z], a), mul(adj(link[w]), adj(b)))
            recovered[w] = adj(mul(adj(a), mul(adj(recovered[z]), mul(p, b))))
        assert max(norm(diff(x, link[z])) for z, x in recovered.items()) < 2e-13
    print("Two seam forests, 126 and 62 independent rectangle coordinates checked")
    print("Tree-frame involution, 8 blocks, 256 temporal links, 384 electric faces passed")


if __name__ == "__main__":
    check_links()
    check_cost()
    check_group()
    check_constants()
    check_hopf()
    check_motion()
    check_dyadic()
    check_star()
    check_orbit()
    print("All finite checks passed.")






