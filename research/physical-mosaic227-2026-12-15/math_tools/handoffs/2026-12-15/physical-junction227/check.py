"""第 227 轮。双向方框的有向面、有限正核与谱截断。"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import asinh, atanh, exp, log, pi, prod, sin, sqrt
from functools import lru_cache
from pathlib import Path
from random import Random
import os
import re
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
C = Counter()
RNG = Random(22720261227)


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((p / "Mathlib").is_dir() for p in libs)
    src = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(sorry|admit|unsafe|partial|axiom)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    tags = re.findall(r"^#print axioms Junction227\.(\w+)", src, re.M)
    assert names and len(names) == len(set(names)) and sorted(tags) == sorted(names)
    result = subprocess.run(
        ["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
        cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(result.stdout, end="")
    result.check_returncode()
    found = re.findall(r"'Junction227\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    found += [(name, "") for name in re.findall(
        r"'Junction227\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in found) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in found)
    print(version, "已核引理", len(names))



def pos(radius, side, s):
    return ((s, -radius), (radius, s), (-s, radius), (-radius, -s))[side]


def slot(length, radius, side, s):
    # 半径 radius 的非负半边在前半周，负半边在后半周。另一份相反。
    assert -radius <= s <= radius < length
    return (side + 4*(s < 0))*length + s % length


def label(ax, time, i, dy=0, dz=0, pin=False):
    # 横面只取每个平移类的一个代表，保留横向偏移。
    if pin:
        # 真钉值按射线方向、原始半径和键向确定。反向法键取逆。
        direction, radius, reverse = pin
        return (-1 if reverse else 1)*(10**7 + 1000*radius+100*direction+10*ax+dy+2*dz)
    return 1 + 8*i + ax + 4*time + 10**5*(dy+2*dz)


def face(a, b, c, d):
    x = (a, b, c, d)
    y = (-d, -c, -b, -a)
    return min(z[i:]+z[:i] for z in (x, y) for i in range(4))


def transverse(table, time, i, pin):
    table[1, face(label(1, time, i, pin=pin), label(2, time, i, 1, 0, pin),
                  -label(1, time, i, 0, 1, pin), -label(2, time, i, pin=pin))] += 1


def electric(table, ax, t, i, j, pin, pin_i, pin_j, tangential=None):
    # ax=0 的两张角向-横面分半权，ax=3 的两张法向-横面取全权。
    for v in [1, 2]:
        table[1 if ax == 0 else 2, face(
            label(ax, t, i, pin=pin), label(v, t+int(ax == 3), j, pin=pin_j),
            -label(ax, t, i, int(v == 1), int(v == 2), pin), -label(v, t, i if tangential is None else tangential, pin=pin_i))] += 1


@lru_cache(maxsize=3)
def lattice(j, l):
    L = j + l
    M = 8*L
    flat = Counter()
    actual = Counter()
    for i in range(M):
        u = (i+1) % M
        for t in [0, 1]:
            transverse(flat, t, i, False)
            electric(flat, 0, t, i, u, False, False, False)
        electric(flat, 3, 0, i, i, False, False, False)
        flat[2, face(label(3, 0, i), label(0, 1, i), -label(3, 0, u), -label(0, 0, i))] += 1

    def ray(x):
        return (int(x[0] > 0), max(x), False) if min(x) == 0 else None

    wall = [set(), set()]
    normals = set()
    for branch, r in enumerate([j, l-1]):
        edge = {}
        vs = {}

        def add(x, y, z):
            assert (x, y) not in edge
            assert sum(abs(a-b) for a, b in zip(x, y)) == 1
            edge[x, y], edge[y, x] = z, -z

        for t in [0, 1]:
            radius = r + int(t != branch)
            for side, s in product(range(4), range(-radius, radius)):
                x = pos(radius, side, s)
                i = (slot(L, radius, side, s) + 4*L*branch) % M
                assert i not in wall[t] and x not in vs
                vs[x] = i
                wall[t].add(i)
                transverse(actual, t, i, ray(x))
            for side, s in product(range(4), range(-radius, radius)):
                x, y = pos(radius, side, s), pos(radius, side, s+1)
                add(x, y, label(0, t, vs[x]))
                electric(actual, 0, t, vs[x], vs[y], False, ray(x), ray(y))
        for side, s in product(range(4), range(-r, r+1)):
            x, y = pos(r, side, s), pos(r+1, side, s)
            if branch:
                x, y = y, x
            i = (slot(L, r, side, s) + 4*L*branch) % M
            assert i not in normals and bool(ray(x)) == bool(ray(y))
            normals.add(i)
            pin = (int(x[0] > 0), r, bool(branch)) if ray(x) else None
            add(x, y, label(3, 0, i, pin=pin))
            electric(actual, 3, 0, i, vs[y], pin, ray(x), ray(y), vs[x])
            if s != r:
                assert i == vs[x] == vs[y]
            else:
                assert i in (vs[x], vs[y])
        faces = 0
        for x, y in product(range(-r-1, r+1), repeat=2):
            if -r <= x < r and -r <= y < r:
                continue
            p = ((x, y), (x+1, y), (x+1, y+1), (x, y+1), (x, y))
            actual[2, face(*(edge[a, b] for a, b in zip(p, p[1:])))] += 1
            faces += 1
        assert faces == 8*r + 4

    assert wall[0] == wall[1] == normals == set(range(M))
    assert sum(flat.values()) == sum(actual.values()) == 9*M
    bad = sum((flat-actual).values())
    assert bad == sum((actual-flat).values()) and bad <= 192
    C["径步"] += 1
    C["逐面"] += 9*M
    C["最大差额"] = max(bad, C["最大差额"])
    return actual


def moved(L, row, cut0, cut1, rev=False):
    def act(z):
        if abs(z) >= 10**7:
            return z
        tag, m = divmod(abs(z)-1, 100000)
        i, q = divmod(m, 8)
        cut = cut1 if q >= 4 else cut0
        if i % L < cut:
            i = (i+4*L) % (8*L)
        sign = -1 if z < 0 else 1
        if rev:
            if q == 3:
                sign *= -1
            else:
                q ^= 4
        return sign*(1+8*i+q+100000*tag)
    return Counter({(weight, face(*map(act, loop))): v for (weight, loop), v in row.items()})


def pal_geometry():
    for k in (24, 36, 47, 96):
        L = 2*(k//4)
        a, b = k//8, L-k//8
        N = b-a
        m = N//4
        c = [min(L, max(0, (L*(i-m))//(N-2*m))) for i in range(N+1)]
        assert N % 2 == 0 and c[0] == 0 and c[N] == L
        assert all(0 <= y-x <= 6 for x,y in zip(c,c[1:]))
        for i in range(N):
            j, l = a+i, b-i
            orig = lattice(j,l)
            reflected = lattice(l-1,j+1)
            assert moved(L, reflected, L, L, True) == orig
            A = moved(L, orig, c[i], c[i+1])
            B = moved(L, reflected, c[N-i-1], c[N-i], True)
            assert sum(A.values()) == sum(B.values()) == 72*L
            loss = sum((A-B).values())
            if i < m or i >= N-m:
                assert loss == 0
                C["端部实消"] += 1
            assert loss <= 1024
            C["反序面差"] = max(C["反序面差"], loss)
            C["对称化"] += 1


def geometry():
    for j, l in product([2, 3, 5, 11, 43, 97], [2, 4, 6, 11, 19, 63]):
        lattice(j, l)
        L = j+l
        def table(r, t):
            ans = []
            for side in range(4):
                ans += [(r, side, q) if q < r else (t, side, q-L) for q in range(L)]
            for side in range(4):
                ans += [(t, side, q) if q < t else (r, side, q-L) for q in range(L)]
            return ans
        start_wall, end_wall = table(j, l), table(l, j)
        assert len(start_wall) == len(set(start_wall)) * (2 if j == l else 1) == 8*L
        for i, pos0 in enumerate(start_wall):
            assert end_wall[(i+4*L) % (8*L)] == pos0
            C["半周"] += 1


def start(n):
    return [F(RNG.randrange(1, 20)) for _ in range(n)]


def norm(a):
    return [x/sum(a) for x in a]


def shell():
    for k in range(72):
        m, n = 2+k%2, 2 + (k//2)%2
        a, b = start(m), start(n)
        H = [start(n) for _ in range(m)]
        x = [(u, d) for u in range(m) for d in range(n)]
        r = [sum(H[u][d]*b[d] for d in range(n)) for u in range(m)]
        t = [sum(H[u][d]*a[u] for u in range(m)) for d in range(n)]
        z = sum(a[u]*r[u] for u in range(m))
        p = [a[u]*H[u][d]*b[d]/z for u, d in x]
        mu, nu = [[s*h/z for s, h in zip(A, B)] for A, B in [(a, r), (b, t)]]
        assert sum(mu) == sum(nu) == sum(p) == 1
        mn = [mu[u]*nu[d] for u, d in x]
        L = [e/f for e, f in zip(p, mn)]
        N = len(x)
        U = [start(N) for _ in x]
        flat = [[sum(v*w for v, w in zip(row, col)) for row in U] for col in U]
        pi = [(i + N//2) % N for i in range(N)]
        base = sum(flat[i][i] for i in range(N))
        q = [flat[i][pi[i]]/base for i in range(N)]
        assert 2*base*(1-sum(q)) == sum((U[i][j]-U[pi[i]][j])**2
                                          for i, j in product(range(N), repeat=2))
        assert 0 < sum(q) < 1
        c = []
        for i, (u, d) in enumerate(x):
            cap = sum(H[u][d1]*H[u2][d]*a[u2]*b[d1] for u2, d1 in x)
            assert cap == r[u]*t[d]
            c.append(H[u][d]**2 / flat[i][pi[i]] * a[u]*b[d]*base/cap)
            assert p[i]*L[i]/c[i] == q[i]
            C["双闭合"] += 1
        for key in [lambda u, d: u, lambda u, d: d, lambda u, d: (u+d)%2]:
            pp, qq = defaultdict(F), defaultdict(F)
            for i, s in enumerate(x):
                pp[key(*s)] += p[i]
                qq[key(*s)] += q[i]
            corrected = [h*qq[key(*s)]/pp[key(*s)] for h, s in zip(c, x)]
            assert sum(g*l/h for g, l, h in zip(p, L, corrected)) == 1
            assert sum(float(g)*log(h/k) for g, h, k in zip(p, c, corrected)) >= -1e-13
            C["投影"] += 1
        for i,(u,d) in enumerate(x):
            E = F(0)
            for j,(u1,d1) in enumerate(x):
                cross = H[u][d]*H[u1][d1]/(H[u][d1]*H[u1][d])
                E += p[j]/cross
                C["交叉换根"] += 1
            assert E*L[i] == 1
        M = [norm(start(2)) for _ in range(m)]
        D = [norm(start(3)) for _ in range(n)]
        tot = F(0)
        moment = F(0)
        ch = 0.
        bit = 0.
        for i, j in product(range(2), range(3)):
            A = [M[u][i]*D[d][j] for u, d in x]
            joint = sum(v*w for v, w in zip(A, p))
            prod = sum(v*w for v, w in zip(A, mn))
            assert prod == (sum(mu[u]*M[u][i] for u in range(m)) *
                            sum(nu[d]*D[d][j] for d in range(n)))
            ell = joint / prod
            tot += sum(g*v*ell/l for g, v, l in zip(p, A, L))
            ch += sum(float(g*v)*sqrt(ell/zeta) for g, v, zeta in zip(p, A, c))
            moment += joint*ell
            C["真信道"] += 1
            # 二元读法在本项披露整个 G。
            tau = (2*float((joint-prod)/sum(nu[d]*D[d][j] for d in range(n))))**2
            bit += float(joint)*exp(tau/8)/sqrt(ell)
        assert tot == 1 and ch**2 <= float(sum(q))+1e-13 and bit <= 1+1e-13
        assert moment <= sum(g*l for g, l in zip(p, L))
        C["指数"] += 1


def sv(a):
    return np.linalg.svd(a, compute_uv=False)


def variance_chain(gates, h):
    n = gates[0].shape[0]
    r, m, v = np.eye(n), np.zeros((n, n)), np.zeros((n, n))
    for i, A in enumerate(gates):
        B = gates[-1-i].T
        d = (np.log(A)-np.log(B))/2
        if i in (0, len(gates)-1):
            assert np.max(np.abs(d)) < 2e-14
        e = np.sqrt(A*B)*np.exp(h*d)
        v, m, r = v@e + 2*m@(d*e)+r@(d*d*e), m@e+r@(d*e), r@e
    return r, v/r-(m/r)**2


def half_moment(U, s):
    P = np.eye(U[0].shape[0])
    Q = np.zeros_like(P)
    for i in range(len(U)//2):
        a, b = np.log(U[i]), np.log(U[-1-i].T)
        c = (a-b)/2
        h = np.exp((a+b)/2+s*c)
        P, Q = P @ h, Q @ h+P @ (c*h)
    return P, Q/P


def first_moment(U, E, G, score, charge):
    plus, _ = half_moment(U, 1)
    minus, _ = half_moment(U, -1)
    mid, _ = half_moment(U, 0)
    assert np.max(abs(plus@minus.T-E)) < 1e-13
    assert np.max(abs(mid@mid.T-G)) < 1e-13
    assert np.max(np.exp(score)*G/E) <= 1+1e-11
    x, w = np.polynomial.legendre.leggauss(20)
    A = sum(v*half_moment(U, h)[1]/2 for v,h in zip(w,x))
    assert np.max(abs(A-0.5*np.log(plus/minus))) < 2e-10
    eta = (plus*minus)/np.diag(E)[:, None]
    # 每对端值先合并全部中墙，再查亲和度。
    tilted = (plus*np.exp(-A))@(minus*np.exp(A)).T/E*np.exp(score)
    aff = np.sqrt(eta)@np.sqrt(eta).T
    assert np.max(abs(tilted-aff)) < 1e-9 and np.max(aff) <= 1+1e-12
    rho = mid**2/np.diag(G)[:, None]
    affinity = np.sqrt(rho)@np.sqrt(rho).T
    assert np.max(abs(score-charge-np.log(affinity))) < 2e-10
    coarsened = np.sqrt(rho.reshape(64, 8, 8).sum(axis=2))
    assert np.min(coarsened@coarsened.T-affinity) > -1e-12
    C["半桥一阶"] += A.size
    C["亲和度"] += tilted.size


def variance_test(U):
    E, _ = variance_chain(U, 1.)
    G, _ = variance_chain(U, 0.)
    assert np.max(abs(E-E.T)) < 1e-13 and np.max(abs(G-G.T)) < 1e-13
    assert min(np.linalg.eigvalsh(G)) > -1e-12
    assert min(np.linalg.eigvalsh(E)) < -1e-8
    dd = np.zeros_like(E)
    x, w = np.polynomial.legendre.leggauss(12)
    for h, weight in zip((1+x)/2, w/2):
        H, A = variance_chain(U, h)
        K, B = variance_chain(U, -h)
        assert np.max(abs(H-K.T)) < 1e-12
        dd += weight*(1-h)*(A+B)/2
    assert np.max(abs(np.log(E/G)-dd)) < 1e-10
    assert np.min(dd) > -1e-12

    def center(d):
        return d-(np.diag(d)[:, None]+np.diag(d)[None, :])/2
    score = center(np.log(E))
    charge = center(dd)
    assert np.max(score-charge) < 1e-10
    first_moment(U, E, G, score, charge)
    C["正交叉"] += int(np.sum(score > 1e-9))
    C["方差检验"] += E.size


def spectral():
    rng = np.random.default_rng(227)
    # 变宽壳配对后积空间大小恒定为 64。
    for _ in range(20):
        widths = [2, 4, 8, 8, 8, 16, 32]
        ss = len(widths)-1
        Y = rng.uniform(.25, 2, (64, 64))
        T = Y@Y.T
        T /= sv(T)[0]
        H, U, gates = [], [], []
        for d, e in zip(widths, widths[1:]):
            B = rng.uniform(.2, 1.8, (d, e))/sqrt(d*e)
            H.append(B)
        # 轭切口任意置换，逐步变动
        order = [rng.permutation(64) for _ in widths]
        for i in (0, 1):
            n = widths[ss-i]
            order[ss-i] = order[i] % n * widths[i] + order[i] // n
        for i in range(ss):
            p = np.kron(H[i], H[-1-i].T)[np.ix_(order[i], order[i+1])]
            eps = np.max(np.abs(np.log(p/T)))
            U.append(p)
            gates.append(eps)
            for h in (2, 4, 6):
                assert sum(sv(p)**h) <= exp(h*eps)*np.trace(np.linalg.matrix_power(T, h)) + 1e-12
                C["逐步偶幂"] += 1
        variance_test(U)
        mid = np.linalg.multi_dot(H[1:-1])
        actual = np.linalg.multi_dot(U[1:-1])
        expected = np.kron(mid, mid.T)[np.ix_(order[1], order[-2])]
        assert np.max(np.abs(actual-expected)) < 1e-13
        for h in (2, 4, 6):
            q = h/(ss-2)
            pair = sum(sv(mid)**q)**2
            rhs = np.prod([sum(sv(p)**h) for p in U[1:-1]])**(1/(ss-2))
            assert abs(sum(sv(actual)**q)-pair) < 1e-5
            assert pair <= rhs+1e-10
            assert log(pair) <= np.mean(gates[1:-1])*h + log(np.trace(np.linalg.matrix_power(T, h))) + 1e-11
            C["变宽有序积"] += 1
        G = H[0]@mid@H[-1]
        V, d, W = np.linalg.svd(mid, full_matrices=False)
        for j in range(len(d)):
            approx = H[0]@((V[:, :j]*d[:j])@W[:j, :])@H[-1]
            bound = np.max(np.linalg.norm(H[0], axis=1))*np.max(np.linalg.norm(H[-1], axis=0))*d[j]
            assert np.max(abs(G-approx)) <= bound+1e-13
            C["截断"] += 1


def filtration():
    for m in range(2, 8):
        paths = list(product((0, 1), repeat=m))
        p, q = norm(start(len(paths))), norm(start(len(paths)))
        total, tilted = defaultdict(F), defaultdict(F)
        for path, a, b in zip(paths, p, q):
            for i in range(m+1):
                total[path[:i]] += a
                tilted[path[:i]] += b
        M = {key: tilted[key]/v for key, v in total.items()}
        for t in [F(4,3), F(5,3), F(2), F(3), F(4)]:
            first, fixed, last = F(0), F(0), F(0)
            for path, a, b in zip(paths, p, q):
                for i in range(m+1):
                    if M[path[:i]] >= t:
                        first += a
                        fixed += a*M[path[:i]]
                        last += b
                        break
            assert t*first <= fixed == last <= 1
            C["披露"] += 1


def parity_test():
    for m in range(1, 10):
        for run in range(5):
            t = [F(RNG.randrange(1, 9), RNG.randrange(12, 40)) for _ in range(m)]
            for i in range(min(m, run)):
                t[i] = 1/t[i]
            opts = list(product((0, 1), repeat=m))
            weights = {u: prod(x for x,y in zip(t,u) if y) for u in opts}
            E = sum(weights[u] for u in opts if sum(u)%2==0)
            O = sum(weights[u] for u in opts if sum(u)%2==1)
            assert (E-O)/(E+O) == prod((1-x)/(1+x) for x in t)
            for i in range(m):
                avg = sum(weights[u]*(1/t[i] if u[i] else t[i]) for u in opts if sum(u)%2==0)
                assert avg == O
                C["奇偶翻转"] += 1
            if O < E:
                d = [min(x,1/x) for x in t]
                assert float(sum(d)) <= atanh(float(O/E))+1e-11
                best = max(weights[u] for u in opts if sum(u)%2==0)
                assert (E-O)/best == prod(1-x for x in d)
                assert 1-best/E <= O/E
                C["整行顺向"] += 1


def tree_test():
    def mul(A, B):
        return [[sum(v*w for v,w in zip(row,col)) for col in zip(*B)] for row in A]

    def ratio(H, x, y):
        return H[x[0]][y[1]]*H[x[1]][y[0]]/(H[x[0]][y[0]]*H[x[1]][y[1]])

    def odd(r):
        a, b = F(1), F(0)
        for x in r:
            a, b = a+x*b, b+x*a
        return b/a

    for _ in range(10):
        A, B, D = [[start(3) for _ in range(3)] for _ in range(3)]
        AD, BD = mul(A, B), mul(B, D)
        x, y = (0,1), (1,2)
        table = defaultdict(lambda: [F(0), F(0)])
        for i,j,u,v in product(range(3), repeat=4):
            w = A[0][i]*A[1][j]*B[i][u]*B[j][v]*D[u][1]*D[v][2]
            label1 = tuple(sorted((i,j)))
            label2 = tuple(sorted((u,v)))
            leaf = ratio(A,x,(i,j))
            for key in [(), (label1,), (label1,label2), (label2, 'right')]:
                table[key][0] += w
                table[key][1] += w*leaf
        for k,(a,b) in table.items():
            if not k:
                ratios = [ratio(mul(A, BD), x, y)]
            elif len(k) == 1:
                ratios = [ratio(A,x,k[0]), ratio(BD,k[0],y)]
            elif k[1] == 'right':
                ratios = [ratio(AD,x,k[0]), ratio(D,k[0],y)]
            else:
                ratios = [ratio(A,x,k[0]), ratio(B,k[0],k[1]), ratio(D,k[1],y)]
            assert odd(ratios) == b/a
            C["径向树"] += 1


def sharp_trees():
    # 两份真三步链，G=内端，K=外端，端帽不均匀。连同标签重复一起枚举。
    def odds(values):
        ev, od = F(1), F(0)
        for t in values:
            ev, od = ev+t*od, od+t*ev
        return od/ev

    inside = list(product(range(2), repeat=4))
    wrong = first = 0
    for run in range(4):
        gates = [[[F(RNG.randrange(6, 15) if i==j else RNG.randrange(1, 4))
                   for j in range(2)] for i in range(2)] for _ in range(3)]
        A, B = start(2), start(2)
        seg = {(i, i+1): h for i,h in enumerate(gates)}
        for i,j in [(0,2),(1,3),(0,3)]:
            seg[i,j] = [[sum(x*y for x,y in zip(row,col)) for col in zip(*gates[j-1])]
                        for row in seg[i,j-1]]
        raw = [A[a]*gates[0][a][i]*gates[1][i][j]*gates[2][j][b]*B[b]
               for a,i,j,b in inside]
        normalizer = sum(raw)
        pair = [[A[i]*seg[0,3][i][j]*B[j]/normalizer for j in range(2)] for i in range(2)]
        assert sum(map(sum, pair)) == 1
        for first_cut in (1,2):
            levels = [[(0,3)], [(0,first_cut),(first_cut,3)], [(0,1),(1,2),(2,3)]]
            data = []
            for (x, wx),(y, wy) in product(zip(inside,raw), repeat=2):
                w = wx*wy/normalizer**2
                z = pair[x[0]][x[3]]/(sum(pair[x[0]])*sum(row[x[3]] for row in pair))
                T = {key: h[x[i]][y[j]]*h[y[i]][x[j]]/(h[x[i]][x[j]]*h[y[i]][y[j]])
                     for key,h in seg.items() for i,j in [key]}
                vals = [[T[key] for key in level] for level in levels]
                R = [odds(ts) for ts in vals]
                atom = (x[0],y[0],x[3],y[3],tuple(sorted((x[1],y[1]))),tuple(sorted((x[2],y[2]))))
                data.append((w,z,R,vals,atom))
            for delta in (F(1,7), F(1,3), F(2,3), F(9,10)):
                cost = fail = F(0)
                block = defaultdict(lambda: [F(0), F(0)])
                tails = {v: F(0) for v in (F(1,2), F(1), F(5,4), F(3,2), F(3))}
                for w,z,R,vals,atom in data:
                    j = next((j for j,r in enumerate(R) if r > delta), 2)
                    # 更强的有理事件。所有赔率不过线且末层全顺时，每一级都全顺。
                    hit = max(R) > delta
                    reversed_leaf = max(vals[-1]) >= 1
                    bad = hit or reversed_leaf
                    first += int(hit and j<2)
                    wrong += int(not hit and reversed_leaf)
                    if not bad:
                        assert all(max(ts)<1 for ts in vals)
                        assert max(float(sum(ts)) for ts in vals) <= atanh(float(delta))+1e-13
                    cost += w*z*R[j]
                    fail += w*z*bad
                    block[atom][0] += w*bad
                    block[atom][1] += w*R[j]
                    for v in tails:
                        tails[v] += w*int(bad and z>v)
                    C["两根停时"] += 1
                assert cost == 1 and delta*fail <= cost
                for mass, paid in block.values():
                    assert delta*mass <= paid
                    C["末级条件界"] += 1
                for v,mass in tails.items():
                    assert v*delta*mass <= 1
                    C["加权尾界"] += 1
    assert wrong > 0 and first > 0
    C["未越线错向"] = wrong


def checks():
    for x in (2, 4, 16, 64, 256, 1024, 16384):
        for k in (128, 4096, 8192):
            E = 2*k*asinh(sin(pi/(k*x)))
            assert abs(x*E-2*pi) <= 22/(k*x)**2+2e-15
            assert exp(-E)+1e-15 >= exp(-2*pi/x)
            C["色散"] += 1
    # J 恒为零，闭合参考选成平坦表，未校正费用仍可大。
    for n in range(2, 18):
        eta = F(1, 2**n)
        assert (1-eta)**2 * (2**n)**2 == (2**n-1)**2
        C["秩一反查"] += 1


if __name__ == "__main__":
    assert __debug__
    geometry()
    pal_geometry()
    shell()
    spectral()
    filtration()
    parity_test()
    tree_test()
    sharp_trees()
    checks()
    print(dict(C))
    if "--lean" in sys.argv:
        lean()
