"""第 228 轮 NIL。只用本地有限表，未作原 Wilson 采样。"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, exp, factorial, log, log1p, sqrt
import os
from pathlib import Path
import re
import subprocess

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def verify_lean():
    here = Path(__file__).resolve().parent
    release = "leanprover/lean4:v4.32.0"
    paths = [Path(os.environ.get("VERIFIED_CORE", "."))]
    paths.extend(p / "VerifiedCore" for p in (*here.parents, Path.cwd(), *Path.cwd().parents))
    libs = []
    for core in paths:
        t = core / "lean-toolchain"
        if t.is_file() and t.read_text().strip() == release:
            libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib/Tactic/Ring.olean").is_file() for p in libs):
                break
    else:
        raise RuntimeError("未找到 Lean 4.32.0 的 Mathlib 缓存，请配置 VERIFIED_CORE")
    path = here / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(axiom|unsafe|native_decide|admit|sorry|opaque|set_option)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names == re.findall(r"^#print axioms Interlock228\.(\w+)", src, re.M)
    assert len(names) == len(set(names)) == 49
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
                          cwd=here, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    report = re.findall(r"'Interlock228\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    report += [(name, "") for name in re.findall(
        r"'Interlock228\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in report) == sorted(names)
    assert all(not deps or set(deps.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, deps in report)
    print("Lean 4.32 逐名公理与警告核查", len(names))


def near(a, b, tol=1.e-9):
    x, y = np.asarray(a), np.asarray(b)
    delta = np.max(abs(x-y)/(1.e-200+np.maximum(abs(x), abs(y))))
    assert delta < tol, (delta, x.shape, y.shape)


def le(a, b, tol=1.e-9):
    x, y = np.asarray(a), np.asarray(b)
    delta = np.max((x-y)/(1+np.maximum(abs(x), abs(y))))
    assert delta < tol, (delta, x.shape, y.shape)


def params(d, r, rho):
    s = 1+(d-1)*rho**2
    row = d/s-1
    cross = d*(d-2)/s+1
    p = r*r/cross
    q = 2*(r-p*row)/(d-1)
    assert 0 < p and 0 < q and p+q < 1
    return s, p, q


def records(d, r, rho, exact=False):
    # 分数版把各记录的平方归一移入求和权，只用于二次矩。
    one = Q(1) if exact else 1.
    eye = [[one*int(i == j) for j in range(d)] for i in range(d)]
    s, p, q = params(d, r, rho)
    for order in permutations(range(d)):
        yield [[rho*eye[i][order[j]]+(one-rho)/d for j in range(d)]
               for i in range(d)], p/factorial(d), s, "P"
    for i in range(d):
        yield [eye[i] for _ in range(d)], q/(2*d), d, "C"
        yield [[v]*d for v in eye[i]], q/(2*d), d, "R"
    for i, j in product(range(d), repeat=2):
        yield [[x*y for y in eye[j]] for x in eye[i]], (1-p-q)/d**2, 1, "E"


def check_exact():
    total, tables = 0, 0
    for d, den in product((2, 3, 4), (2, 3, 7)):
        r, rho = Q(1, d**3), Q(den-1, den)
        data = list(records(d, r, rho, True))
        assert sum(w for _, w, _, _ in data) == 1
        def g(i, j):
            return Q(1) if i == j else r/(d-1)
        for i, j, k, l in product(range(d), repeat=4):
            z = sum(w*a[i][j]*a[k][l]/s for a, w, s, _ in data)
            assert z == g(i, k)*g(j, l)/d**2
            total += 1
        # 删掉星形记录时，恰好失去秩一的混合矩。
        s, p, q = params(d, r, rho)
        assert (p*(d/s-1))**2 < (1-q)*r*r
        tables += 1
    print("有理数二次矩", total, "组，删星形记录的反向检查", tables)


def bmat(d, t):
    return t*np.eye(d)+(1-t)*np.ones((d, d))/d


def ingredients(d, r, a, length):
    xi = (1-r/(d-1))/(1+r)
    theta = xi*(1-r)**2
    rho = (((a-1)/(a+d-1))/theta**(length-1))**(1/length)/(1-r)**2
    assert 0 < rho < 1
    c, h = bmat(d, 1-r), bmat(d, theta)
    u = np.trace(np.linalg.matrix_power(h, 4))
    raw, weight, sq, tag = zip(*records(d, r, rho))
    edge = (d/(1+r))*(c @ np.array(raw) @ c)/np.sqrt(sq)[:, None, None]
    return h, u, edge, np.array(weight), np.array(tag) == "P"


def moment(edge, weight, h):
    assert np.all(edge > 0)
    near(np.sum(weight), 1.)
    near(np.einsum("x,xij,xkl->ikjl", weight, edge, edge),
         np.einsum("ik,jl->ikjl", h, h))


def contract(x, y, h, u):
    return x @ h @ y / sqrt(u)


def fold(edge, weight, tags, h, u, length):
    path, prob, flags = edge.copy(), weight.copy(), tags.copy()
    for _ in range(1, length):
        path = contract(path[:, None], edge[None], h, u).reshape((-1,)+edge.shape[1:])
        prob = np.outer(prob, weight).reshape(-1)
        flags = np.logical_and.outer(flags, tags).reshape(-1)
    moment(path, prob, h)
    hh = np.linalg.matrix_power(h, 3)
    tilt = np.einsum("xij,xij->x", path, hh @ path @ hh)/u**2
    near(prob @ tilt, 1.)
    return path, prob, flags, tilt


def face_all(edge, u):
    two = edge[:, None] @ edge[None]
    return np.einsum("fyij,xbij->fybx", two, two)/u


def face(f, y, b, x, u):
    return np.einsum("...ij,...ij->...", f @ y, x @ b)/u


def check_square():
    rng = np.random.default_rng(228)
    count, gram, true, total, onepass = 0, 0, 0, 0, 0
    for d in [2, 3]:
        h, u, edge, prob, tags = ingredients(d, .004, 4., 2)
        m = len(edge)
        moment(edge, prob, h)
        w = face_all(edge, u)
        assert np.min(w) > 0
        count += w.size
        # 两条反射和转置。第二条切法沿反向底边。
        T = np.array([np.argmin(np.abs(edge-v.T).sum(axis=(1, 2))) for v in edge])
        near(edge[T], edge.transpose(0, 2, 1))
        near(prob[T], prob)
        near(w, w.transpose(2, 3, 0, 1)[T, :, :, :][:, T, :, :][:, :, T, :][:, :, :, T])
        other = np.einsum("fxij,ybij->fybx", edge.transpose(0, 2, 1)[:, None] @ edge[None],
                          edge[:, None] @ edge.transpose(0, 2, 1)[None])/u
        near(w, other)
        near(w, np.einsum("fyij,xbij->fybx", edge[:, None] @ edge[None],
                           edge[:, None] @ edge[None])/u)
        # 逐元换轴，底边和左边、顶边和右边交换。
        near(w, w.transpose(3, 2, 1, 0))
        gram += 2*w.size
        # 普通传递由原格权直接收缩。
        s = np.einsum("fybx,fzbt,f,b->xtyz", w, w, prob, prob, optimize=True)
        phi = np.einsum("xij,tij->xt", edge, h @ edge @ h)/u
        near(s, np.einsum("xt,yz->xtyz", phi, phi))
        near(np.sum(phi**2*np.outer(prob, prob)), 1.)
        near(np.einsum("xtyz,yzij,y,z->xtij", s, s, prob, prob, optimize=True), s)
        # 固定上下两条记录，积掉镜臂，逐格和真回程公式核对。
        hh = np.linalg.matrix_power(h, 3)
        z = np.einsum("xij,xij->x", edge, hh @ edge @ hh)/u**2
        for f, b in product(range(m), repeat=2):
            k = w[f, :, b, :].T
            p = k*np.einsum("xtyz,tz,t,z->xy", s, k, prob, prob, optimize=True)
            h2 = h @ h
            dual = face(h2 @ edge[f] @ h2, edge[None, :], h2 @ edge[b] @ h2,
                        edge[:, None], u)
            near(p, k*dual/u**2)
            near(prob @ p @ prob, z[f]*z[b])
            true += p.size
        # 两行各任意多步，检查真实路径底的归一。
        for length in range(1, 4):
            _, weights, good, tilt = fold(edge, prob, tags, h, u, length)
            onepass += len(weights)
            assert 0 < (weights*tilt)[good].sum() < 1
        if d == 2:
            # 二乘二开块四个内部记录直接枚举，不使用压缩公式来求左边。
            i, j, k, l = np.indices((m,)*4).reshape(4, -1)
            pp = prob[i]*prob[j]*prob[k]*prob[l]
            for _ in range(36):
                f, b, x, y = rng.integers(m, size=(4, 2))
                direct = (w[f[0], i, k, x[0]]*w[f[1], y[0], l, i]
                          *w[k, j, b[0], x[1]]*w[l, y[1], b[1], j]) @ pp
                F, B, X, Y = [contract(edge[z[0]], edge[z[1]], h, u) for z in (f, b, x, y)]
                near(direct, face(F, Y, B, X, u))
                total += pp.size
    print("方格", count, "双对角非负内积", gram, "真圆镜臂边缘", true,
          "直接枚举内部", total, "候选路径", onepass)


def label_form(f, b, x, active):
    # 若对应行不传递，其两个秩一因子分别乘入左右端。保留标签用原来的方向。
    d = x.shape[1]
    shape = [d if ok else 1 for ok in active]
    vl = x.copy()
    vr = x.copy()
    tables = []
    for j, m in enumerate((f, b)):
        if active[j]:
            t = m.min()
            vl *= t
            tables.append(m/t)
        else:
            u, v = m[:, 0], m[0]/m[0, 0]
            near(m, np.outer(u, v))
            if j == 0:
                vl *= u[None, :, None]
                vr *= v[None, :, None]
            else:
                vl *= u[None, None, :]
                vr *= v[None, None, :]
    def flatten(z):
        for axis, ok in enumerate(active, 1):
            if not ok:
                z = z.sum(axis=axis, keepdims=True)
        return z.reshape(-1, shape[0]*shape[1])
    vl, vr = flatten(vl), flatten(vr)
    left, right = vl.sum(1), vr.sum(1)
    mu, nu = vl/left[:, None], vr/right[:, None]
    A = np.array([[1.]])
    for table in tables:
        A = np.kron(A, table)
    k = mu @ A @ nu.T
    near(k*np.outer(left, right), face(f, x[None], b, x[:, None], 1.))
    return k, A, mu, nu, left, right


def joint(f, b, x, active, h):
    k, A, mu, nu, l, r = label_form(f, b, x, active)
    h2 = h @ h
    d = len(h)
    def mirror(m, ok):
        if ok:
            return h2 @ (m/m.min()) @ h2
        return h2 @ m @ h2
    # 镜像中仍按原同字表的常数缩放，不能再把新的非对角元取成一。
    k2, B, mu2, nu2, l2, r2 = label_form(mirror(f, active[0]), mirror(b, active[1]), x, active)
    for ok, mat in zip(active, (f, b)):
        if ok:
            factor = mirror(mat, True).min()
            k2 *= factor
            B *= factor
            l2 /= factor
    hprod = np.array([[1.]])
    for _ in range(sum(active)):
        hprod = np.kron(hprod, h)
    near(B, np.linalg.matrix_power(hprod, 2) @ A @ np.linalg.matrix_power(hprod, 2))
    assert A.shape == (d**sum(active),)*2
    return k, k2, A, B, mu, nu, mu2, nu2, l*l2, r*r2, hprod


def check_labels():
    total, endpoints, bad, tests = 0, 0, 0., 0
    rng = np.random.default_rng(421)
    for d, clen, xlen in [(2, 2, 2), (3, 2, 1), (3, 3, 1)]:
        for a in [3., 14., 90.]:
            h, u, edge, pr, tags = ingredients(d, 1.e-4, a, clen)
            paths, w, flags, tilt = fold(edge, pr, tags, h, u, clen)
            x, px, _, _ = fold(edge, pr, tags, h, u, xlen)
            for active in product((False, True), repeat=2):
                m = sum(active)
                for _ in range(4):
                    i, j = (rng.choice(np.where(flags == ok)[0]) for ok in active)
                    f, b = paths[i], paths[j]
                    k, t, A, B, mu, nu, mu2, nu2, law, raw, joint_h = joint(f, b, x, active, h)
                    law *= px
                    raw *= px
                    law /= law.sum()
                    raw /= raw.sum()
                    z = law @ (k*t) @ raw
                    p = k*t*np.outer(law, raw)/z
                    h2 = h @ h
                    direct = face(f, x[None], b, x[:, None], u)*np.outer(px, px)
                    direct *= face(h2 @ f @ h2, x[None], h2 @ b @ h2, x[:, None], u)/u**2
                    near(direct, p*tilt[i]*tilt[j])
                    near((mu.T*law) @ mu2, joint_h/d**m)
                    near((nu.T*raw) @ nu2, joint_h/d**m)
                    near(A.max(), a**m)
                    near((p.sum(1) @ mu), np.full(d**m, 1./d**m))
                    near((p.sum(0) @ nu), np.full(d**m, 1./d**m))
                    near(p.sum(1) @ k @ p.sum(0), (1+(a-1)/d)**m)
                    s = (a*a+d-1)/d
                    z0 = np.trace(A.T @ joint_h @ B @ joint_h)/d**(2*m)
                    near(z, z0)
                    le(z, s**m)
                    le((k*t) @ raw, s**m)
                    le(law @ (k*t), s**m)
                    hdiag = h[0, 0]
                    for p0, v, v2 in [(law, mu, mu2), (raw, nu, nu2)]:
                        le((3*hdiag**m-2)/d**m, p0 @ ((v*v2)**2))
                    lower = B.max()**2/(d**m*z)*max(0., 3*hdiag**m-2)**2
                    le(lower, (p*k*t).sum()/a**(2*m))
                    le(np.log(k*t*z/s**(2*m)), np.log(p/np.outer(p.sum(1), p.sum(0))))
                    if m == 0:
                        near(p, np.outer(p.sum(1), p.sum(0)))
                    else:
                        # 把一臂直接归一一般并未读到正确的条件律。
                        model = np.outer(law, raw)*k
                        bad = max(bad, np.abs(model/model.sum()-p).sum()/2)
                    total += p.size
                    endpoints += mu.size+nu.size
                    tests += 1
    assert bad > .02
    print("真端表", tests, "份，联合格", total, "标签格", endpoints,
          "省掉镜像后的最大总变差", f"{bad:.6f}")


def permanents():
    rng = np.random.default_rng(191)
    cases, expansion, bounds, perms = 0, 0, 0, 0
    der = [1, 0]
    for j in range(2, 10):
        der.append((j-1)*(der[-1]+der[-2]))
    for n in range(1, 9):
        inds = np.arange(n)
        all_perm = np.array(list(permutations(range(n))))
        fixed = (all_perm == inds).sum(1)
        for j in range(6):
            b = rng.integers(0, 8, size=(n, n), dtype=np.int64)
            np.fill_diagonal(b, 0)
            s = int(b.sum())
            selected = b[inds, all_perm]
            # 每一个永久式系数均用整数逐项核验。
            coef = np.ones((len(all_perm), 1), dtype=np.int64)
            for col in selected.T:
                zero = np.zeros_like(col[:, None])
                coef = np.hstack([coef, zero])+np.hstack([zero, coef*col[:, None]])
            for r, value in enumerate(coef.sum(0)):
                assert int(value)*factorial(r) <= s**r*factorial(n-r)
                assert factorial(n-r)*factorial(r) <= factorial(n)
                expansion += 1
            count = np.prod(1+selected, axis=1)
            assert coef.sum() == count.sum()
            le(log(count.sum()/factorial(n)), 2*sqrt(s))
            v = rng.integers(1, 4*n, n)
            table = b+1
            np.fill_diagonal(table, v)
            mass = np.prod(table[inds, all_perm], axis=1)
            z = int(mass.sum())
            assert z > 0 and np.all(mass > 0)
            cap = int(v.max())
            ideal = sum(comb(n, r)*cap**r*der[n-r] for r in range(n+1))
            le(log(z), log(ideal)+2*sqrt(s))
            # 剩余子表允许多计额外固定点。
            for cutoff in sorted(set(map(int, v))):
                g = int(np.sum(v >= cutoff))
                for r in range(g+1):
                    assert int(mass[fixed == r].sum()) >= comb(g, r)*cutoff**r*der[n-r]
                    bounds += 1
            # NIL10：按低于 n 的对角筛选，另核倾斜行和之积。
            scaled = table*np.exp(rng.uniform(-2, 1, size=(n, 1)))
            diag = np.diag(scaled)
            bminus = np.maximum(-np.log(scaled), 0.)
            np.fill_diagonal(bminus, 0.)
            lnz = log(np.prod(scaled[inds, all_perm], axis=1).sum())
            le(np.log(np.maximum(n, diag)).sum()-n-log(3.)-sqrt(2.)*np.linalg.norm(bminus)
               -np.maximum(-np.log(diag), 0.).sum(), lnz)
            tilted = scaled*np.maximum(1., diag/n)[:, None]
            np.fill_diagonal(tilted, diag)
            rhs = np.maximum(n, diag)*(1+(scaled.sum(1)-diag)/n)
            le(tilted.sum(1), rhs)
            for factor in [.1, .7, 1., 3., 7.]:
                w = mass*(factor**fixed)
                e = (w @ fixed)/w.sum()
                for tilt in [-.5, .5]:
                    ratio = log(w @ np.exp(tilt*fixed)/w.sum())
                    le(tilt*e, ratio)
                    cases += 1
            perms += len(all_perm)
    print("永久式排列", perms, "展开系数", expansion, "固定点分层下界", bounds,
          "对角倾斜", cases)


def critical():
    # 均匀基准的精确错排计数，使用对数递推防止极大阶乘溢出。
    worst = []
    for n in [100, 1000, 10000, 100000]:
        count = np.arange(n+1, dtype=float)
        lf = np.r_[0., np.cumsum(np.log(count[1:]))]
        der = np.cumsum(np.where(count % 2, -1., 1.)*np.exp(-lf))
        assert der[1] == 0 and np.all(der[2:] >= .33333333)
        err = 0.
        for scale in [.2, .51, .96, 1., 1.04, 1.51, 3.]:
            a = count*log(n*scale)-lf
            weight = np.exp(a-a.max())*der[::-1]
            hit = (weight @ count)/n/weight.sum()
            err = max(err, abs(hit-min(1., scale)))
        worst.append(err)
    assert np.all(np.diff(worst) < 0) and worst[-1] < .004
    print("对角临界曲线七档最大误差", [round(e, 6) for e in worst])


def scales():
    # 真底上一条整行全主的概率直接从二次矩和归一常数获得。
    total = 0
    for k in range(7, 52):
        d = k
        r = d**-3
        a = sqrt(d)*log(d)**2
        xi = (1-r/(d-1))/(1+r)
        theta = xi*(1-r)**2
        length = 2*k
        tau = (a-1)/(a+d-1)
        rho = (tau/theta**(length-1))**(1/length)/(1-r)**2
        assert 0 < rho < 1
        s, p, q = params(d, r, rho)
        u = 1+(d-1)*theta**4
        log_active = length*log(p*d*d/((1+r)**2*s))-(length+1)*log(u)
        log_active += log(1+(d-1)*tau**2*theta**6)
        assert log_active < -log(k*k)
        total += 1
    # 大 d 的计算改用 x=log d，避免依赖天文大小的副本数。
    for x in [10., 20., 40., 80., 160.]:
        m = int(2*x)
        lna = x/2+2*log(x)
        excess = exp(m*log(1+exp(lna-x)))-1
        assert excess < .1 or x <= 20.
        assert m*log(1+x**-4) < .01
    print("移动尺度", total, "组，另核五档稀疏余项")



def acyclic(n):
    for size in range(n+1):
        for domain in combinations(range(n), size):
            for target in permutations(range(n), size):
                edges = dict(zip(domain, target))
                good = True
                for i in domain:
                    v = i
                    for _ in range(size):
                        v = edges.get(v, -1)
                        if v == i:
                            good = False
                if good:
                    yield domain, target


def forests():
    cases, full, forms = 0, 0, 0
    for n in [2, 3]:
        stages = [np.array([[20., 1.], [3., 40.]]), np.array([[80., 1.], [2., 30.]]),
                  np.array([[8., 4., 1.], [1., 1., 300.]])]
        # 在最后一步保留第三个末态；让整段后验与中段读数不同。
        step = [x/x.sum(1)[:, None] for x in stages]
        xx = np.array(list(product(range(2), range(2), range(2), range(3))))
        q0 = np.array([.97, .03])
        base = q0[xx[:, 0]]
        for i in range(3):
            base = base*step[i][xx[:, i], xx[:, i+1]]
        nu = q0 @ step[0] @ step[1] @ step[2]
        end = step[0] @ step[1] @ step[2]
        k = end/nu[None, :]
        joint = q0[:, None]*end
        delta = min(joint[0, 2], joint[1, 0])*.8
        emp = joint+delta*np.array([[1., 0., -1.], [-1., 0., 1.]])
        near(emp.sum(1), q0)
        near(emp.sum(0), nu)
        truth = emp/np.outer(q0, nu)
        P = base*(truth/k)[xx[:, 0], xx[:, 3]]
        kl = (emp*np.log(truth/k)).sum()
        seq = np.array(list(product(range(len(xx)), repeat=n)))
        prob, pq = P[seq].prod(1), base[seq].prod(1)
        paths = xx[seq]
        near(prob.sum(), 1.)
        near(pq.sum(), 1.)
        x, y = paths[:, :, 0], paths[:, :, -1]
        val = np.maximum(np.log(truth[x, y])-log(n), 0)
        fs = np.zeros(len(seq))
        for domain, target in acyclic(n):
            term = np.prod(truth[x[:, domain], y[:, target]], axis=1)
            near(pq @ term, 1.)
            fs += term/n**len(domain)
            forms += 1
        le(pq @ fs, 2.**n)
        perms = np.array(list(permutations(range(n))))
        ids = np.arange(n)
        worst, chain = np.zeros(len(seq)), np.zeros(len(seq))
        for i, j in combinations(range(4), 2):
            g = np.linalg.multi_dot(step[i:j]) if j-i > 1 else step[i]
            left, right = paths[:, :, i], paths[:, :, j]
            u = np.prod(g[left[:, None, :], right[:, perms]], axis=2)
            u = u/u.sum(axis=1)[:, None]
            a = (perms != ids).astype(float)
            c = (u @ a*val).sum(1)
            # 直接按有序前缀及无序尾巴归并，不用重抽公式计算右边。
            digits = np.array([27, 9, 3, 1])
            pcode = paths[:, :, :i+1] @ digits[:i+1]
            ycode = np.sort(paths[:, :, j:] @ digits[j:], axis=1)
            code = np.column_stack((pcode, ycode))
            _, inv = np.unique(code, return_inverse=True, axis=0)
            inv = inv.reshape(-1)
            efs = np.bincount(inv, weights=pq*fs)/np.bincount(inv, weights=pq)
            le(np.exp(c/2), efs[inv])
            worst = np.maximum(worst, c)
            if (i, j) in [(0, 3), (1, 3), (1, 2)]:
                chain = np.maximum(chain, c)
            cases += len(seq)
        le(prob @ worst/n, 2*log(2)+2*log(6)/n+2*kl)
        le(prob @ chain/n, 2*log(2)+4*kl+4*log(2)/n)
        full += len(seq)
    print("森林", forms, "组，重排真路径", full, "个，条件均值逐样本比较", cases)


def hetero():
    # 交叉元均为一。两类真槽分别放不同权，导数用固定点计数的恰当一阶矩。
    def missroot(left, right, frac):
        lo, hi = 0., 1.
        for _ in range(80):
            x = (lo+hi)/2
            if frac/(x+left)+(1-frac)/(x+right) >= 1:
                lo = x
            else:
                hi = x
        return (lo+hi)/2
    worst = []
    for n in (30, 120, 480):
        err = 0.
        g = n//3
        for lo, hi in [(.04, .5), (.3, 1.2), (1., 1.5), (.01, 100.)]:
            # 用 a_i-1 作固定点加权，再除去被指定的固定点来读真正对角概率。
            k = np.r_[np.full(g, lo*n), np.full(n-g, hi*n)]
            c = np.zeros(n+1)
            c[0] = 1.
            v = np.zeros(n+1)
            for i, x in enumerate(k):
                t = (x-1)/np.arange(n, 0, -1)
                v[1:] += v[:-1]*t + c[:-1]*x/np.arange(n, 0, -1)*int(i < g)
                c[1:] += c[:-1]*t
                normal = c.sum()
                c /= normal
                v /= normal
            fit = v.sum()/g
            root = missroot(lo, hi, 1/3)
            err = max(err, abs(fit-lo/(root+lo)))
        worst.append(err)
    assert worst[-1] < .01 and np.all(np.diff(worst) < 0)
    print("两类不同对角的标记命中率，四档最大误差", [round(x, 6) for x in worst])


def sparse():
    # 小版本的单行修正和精确交点。D 很大时用运算公式，交叉表另用可展开的 D。
    for d in range(3, 42):
        D = d**10
        a = sqrt(d)*log(d)**2
        R = (a+d-1)**2/(a*a+d-1)-1
        T = d*(R+1)-1-2*R
        near(T-R*R, (1+R)*(d-1-R))
        lo, hi = 0., 2*sqrt(T)/(D-1)
        for _ in range(65):
            mid = (lo+hi)/2
            if ((1-mid)*R+mid*(D-1)/2)**2 < (1-mid)*T:
                lo = mid
            else:
                hi = mid
        r = (1-lo)*R+lo*(D-1)/2
        near(r*r, (1-lo)*T)
        g = r/(D-1)
        le(log1p((1+r)**4/D), 16*d**4/D)
        assert 0 < g < 1
    d, D, n, a = 3, 17, 14, 7
    rng = np.random.default_rng(997)
    A = np.ones((d, d))+(a-1)*np.eye(d)
    def make(i, j):
        l, r = rng.choice(np.arange(d, D), d-1, replace=False), rng.choice(np.arange(d, D), d-1, replace=False)
        full = np.zeros((D, D))
        full[np.ix_(np.r_[i, l], np.r_[j, r])] = A[rng.permutation(d)]
        return full
    f = np.zeros((D, D))
    f[:d, :d] = A
    idx = rng.integers(d, size=(n, 4))
    X = [make(i, j) for i, j, _, _ in idx]
    Y = [make(k, l) for _, _, k, l in idx]
    for i, j in product(range(n), repeat=2):
        h, k = idx[i, :2]
        l, m = idx[j, 2:]
        near(face(f, Y[j], f, X[i], 1.), X[i][h, k]*Y[j][l, m]*A[h, l]*A[k, m])
    print("两步稀疏版混合率 39 组，原矩阵交叉表", n*n)


def rotations():
    # 两个不平行的定向向量给出伴随标架。独立点规后，边旋转的标架读数保持。
    rng = np.random.default_rng(82)
    def rot():
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        return q*np.linalg.det(q)
    def frame(pair):
        x, y = pair
        x = x/np.linalg.norm(x)
        z = np.cross(x, y)
        z /= np.linalg.norm(z)
        return np.column_stack((x, np.cross(z, x), z))
    for _ in range(300):
        p, q = rng.normal(size=(2, 2, 3))
        a, b, u = rot(), rot(), rot()
        change = a @ u @ b.T
        f, g = frame(p), frame(q)
        x, y = frame(p @ a.T), frame(q @ b.T)
        near(x.T @ change @ y, f.T @ u @ g)
        near(y.T @ change.T @ x, (f.T @ u @ g).T)
    print("伴随标架与反向读数 300 组")


def corrected():
    rng = np.random.default_rng(1041)
    entries, cases, gap, bridge_trials = 0, 0, 0., 0
    for m in [2, 3, 4]:
        for _ in range(8):
            t, v = np.exp(rng.normal(size=(2, m, m)))
            w = t @ v
            # 另一只正 Gram 回程；故意让对角替代与真律不重合。
            vec = rng.uniform(.2, 2., (m*m, 4))
            s = vec @ vec.T
            d = np.sqrt(np.diag(s))
            dd = np.outer(d, d)
            dl = d.reshape(m, m)
            hh = np.kron(w, w)
            P = hh*s
            Q0 = hh*dd
            h = Q0.sum()/P.sum()
            P /= P.sum()
            Q0 /= Q0.sum()
            r = dl @ w @ dl.T
            p = P.reshape(m, m, m, m).sum((1, 3))
            q0 = Q0.reshape(m, m, m, m).sum((1, 3))
            near(q0, w*r/(w*r).sum())
            left = Q0.reshape(m, m, m, m).sum(3)
            # 直接按 i,a,j 取左头双臂与右头单臂。
            one = np.einsum("ij,ab,jb,ia->iaj", w, w, dl, dl)
            near(left, one/one.sum())
            le((p*np.log(p/q0)).sum(), (P*np.log(P/Q0)).sum())
            le((P*np.log(P/Q0)).sum(), log(h))
            # 局部两墙版本，把外段与对角积分收掉；核对截过的真密度比。
            bridge_p = np.einsum("ix,xj,ij->ixj", t, v, p/w)
            bridge_q = np.einsum("ix,xj,ij->ixj", t, v, q0/w)
            for axis, kit in [(2, t*(r @ v.T)), (0, v*(t.T @ r))]:
                p_local = bridge_p.sum(axis)
                q_local = bridge_q.sum(axis)
                near(q_local, kit/kit.sum())
                left0, right0 = q_local.sum(1), q_local.sum(0)
                left1, right1 = p_local.sum(1), p_local.sum(0)
                clipped = p_local/np.outer(left1, right1)
                clipped *= np.outer(np.minimum(1., left1/left0), np.minimum(1., right1/right0))
                le(clipped @ right0, 1.)
                le(left0 @ clipped, 1.)
                le((p_local*np.log(p_local/q_local)).sum(), log(h))
                le(np.maximum(left1, left0).sum(), 2.)
                le(np.maximum(right1, right0).sum(), 2.)
            # 整段费用，使用任意正的公共行列价，真回程留在 p。
            mu, nu = p.sum(1), p.sum(0)
            law = np.outer(mu, nu)
            info = np.log(p/law)
            scaled = w*np.exp(np.linspace(-10., 3., m))[None, :]
            dminus = sqrt(np.sum(law*np.maximum(0., -np.log(scaled))**2))
            le(np.sum(p*np.maximum(0., info/2-np.log(scaled))), dminus+log(h)+2/np.e)

            def fit(q):
                a, b = p.sum(1), p.sum(0)
                x = q.copy()
                for _ in range(3000):
                    x *= (a/x.sum(1))[:, None]
                    x *= (b/x.sum(0))[None, :]
                    if np.max(abs(x.sum(1)-a)/a) < 1.e-13:
                        break
                near(x.sum(1), a)
                near(x.sum(0), b)
                return x
            q = fit(q0)
            near((p*np.log(p/q0)).sum(), (p*np.log(p/q)).sum()+(q*np.log(q/q0)).sum())
            eta = rng.normal(size=q.shape)
            qt = q0*np.exp(eta)
            qt /= qt.sum()
            le((p*np.log(p/fit(qt))).sum(), log(h)+log((q0*np.exp(eta)).sum())-(p*eta).sum())
            # 公开前缀、无序后缀下，只在候选段内部积分，另乘完整端的修正。
            full = np.einsum("ix,xj,ij->ixj", t, v, q/w)
            near(full.sum(1), q)
            permutations3 = np.array(list(permutations(range(3))))
            idx = np.arange(3)
            for _ in range(24):
                lft, mid, rhs = rng.integers(m, size=(3, 3))
                for kernels, actual in [
                    (t[lft[:, None], mid[None, :]], full[lft[:, None], mid[None, :], rhs[None, :]]),
                    (v[mid[:, None], rhs[None, :]], full[lft[:, None], mid[:, None], rhs[None, :]])]:
                    score = kernels*r[lft[:, None], rhs[None, :]]
                    def posterior(mat):
                        z = mat[idx, permutations3].prod(1)
                        return z/z.sum()
                    near(posterior(score), posterior(actual))
                    gap = max(gap, np.max(abs(posterior(kernels)-posterior(actual))))
                    bridge_trials += 1
            entries += m**4
            cases += 1
    assert gap > .001
    print("对角回程", cases, "张表", entries, "个联合格，条件改序", bridge_trials,
          "份，直接略掉修正的最大概率偏差", f"{gap:.6f}")


def main():
    parser = ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    forests()
    corrected()
    check_exact()
    check_square()
    check_labels()
    permanents()
    critical()
    scales()
    sparse()
    hetero()
    rotations()
    if args.lean:
        verify_lean()


if __name__ == "__main__":
    main()
