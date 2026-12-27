"""第 227 轮 NSY。确定性有限表、后验路径及框几何。无网络和生产抽样。"""
from argparse import ArgumentParser
from itertools import combinations, product
from math import exp, log, sqrt
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def verify_lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    lib = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((p / "Mathlib/Tactic/Linarith.olean").is_file() for p in lib)
    path = here / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(axiom|unsafe|native_decide|admit|sorry|opaque|set_option)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names == re.findall(r"^#print axioms Synergy227\.(\w+)", src, re.M)
    assert len(names) == len(set(names)) == 63
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
                          cwd=here, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, lib))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    report = re.findall(r"'Synergy227\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    report += [(name, "") for name in re.findall(
        r"'Synergy227\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in report) == sorted(names)
    assert all(not deps or set(deps.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, deps in report)
    print("Lean 4.32 有限引理及逐名公理核查", len(names))


def near(x, y, tol=2e-10):
    a, b = np.asarray(x), np.asarray(y)
    err = float(np.max(abs(a-b)/(1+np.maximum(abs(a), abs(b)))))
    assert err < tol, err
    return err


def lower(x, y, tol=2e-10):
    a, b = np.asarray(x), np.asarray(y)
    err = float(np.max((a-b)/(1+np.maximum(abs(a), abs(b)))))
    assert err < tol, err


def cap(x, a):
    t = np.e*a
    return np.where(x <= t, x*np.log(x)-x+1, x*np.log(t)-t+1)


def scalar():
    samples = 0
    for a in [1., 7., 1.e4, 1.e12]:
        x = np.geomspace(1.e-16, a, 83)[:, None]
        y = np.geomspace(1.e-18, a*1.e18, 127)[None, :]
        d = cap(y, a)-cap(x, a)-np.log(x)*(y-x)
        lower((np.sqrt(y)-np.sqrt(x))**2, d)
        lower(cap(y, a), 1+y*(1+log(a)))
        samples += x.size*y.size
    binary = 0
    for r in [1/3, .17, .07, .005, .0008]:
        t = np.linspace(-r, r, 121)
        q = (1+t[:, None])/2
        p = (1+t[None, :])/2
        H = (np.sqrt(q)-np.sqrt(p))**2+(np.sqrt(1-q)-np.sqrt(1-p))**2
        kl = q*np.log(q/p)+(1-q)*np.log((1-q)/(1-p))
        m = 2*(q-p)
        lower(m*m/(4*(1+r)), H)
        lower(H, m*m/(4*(1-r)))
        lower(m*m/2, kl)
        lower(kl, m*m/(2*(1-r*r)))
        lower(H, kl/(2*(1-r)))
        binary += H.size
    print("NSY13–15 截断凸性差", samples, "二元费用", binary)


def nodes(raw, steps):
    # 行号为报告树的叶，列号为同一隐变量；返回逐层的真联合概率表。
    leaves, letters = raw.shape
    assert leaves == 2**steps
    return [raw.reshape(2**j, -1, letters).sum(axis=1) for j in range(steps+1)]


def posterior_table(rng, raw, steps, a, rho=None):
    # 先按少给外场的报告概率建 D，费用另在真联合表上逐前缀算。
    levels = nodes(raw, steps)
    mu = levels[0][0]
    n = len(mu)
    selected, gated, maskrows = [], [], []
    bstar, drift = np.zeros(n), np.zeros(n)
    end = np.zeros(n)
    crossed = np.zeros((1, n), bool)
    vstart = np.zeros((1, n))
    got = 0
    cap_before = 0.
    pathlog = np.zeros_like(raw)
    overshoot = np.zeros_like(raw)
    postlog = np.zeros_like(raw)
    counts = np.zeros_like(raw)
    h2path = np.zeros_like(raw)
    klpath = np.zeros_like(raw)
    defs = []
    for j in range(steps):
        pre, post = levels[j:j+2]
        p = pre.sum(1, keepdims=True)
        pp = post.sum(1, keepdims=True)
        u = np.sqrt(pre/p/mu)
        w = np.sqrt(post/pp/mu)
        marginal = pp/p.repeat(2, axis=0)
        q = post/pre.repeat(2, axis=0)
        change = w-u.repeat(2, axis=0)
        d = u-(marginal*w).reshape(-1, 2, n).sum(1)
        lower(0., d)
        near((u*u)@mu, 1.)
        near((w*w)@mu, 1.)
        near(w*w, (u*u).repeat(2, axis=0)*q/marginal)
        near(crossed*u, vstart)
        old = np.repeat(crossed, 2, axis=0)
        # 用带余量的固定阈值，避免浮点数恰落在门槛。
        new = (~old) & (w*w > a)
        active = old | new
        b = w*new
        z = w*old
        v = w*active
        near(z+b, v)
        near(change*old, z-vstart.repeat(2, axis=0))
        bstar += (pp*b).sum(0)
        drift += (p*d*crossed).sum(0)
        end = (pp*v).sum(0)
        near(drift, bstar-end)
        lower(bstar, 1/sqrt(a))
        # 只对已知前缀选取要计分的步。未计步仍更新真后验。
        keep = ((np.arange(len(p))+j) % 4 != 2)
        live = keep.repeat(2)[:, None]
        delta = change*live
        row = np.sqrt(pp*mu)*delta
        selected.append(row)
        gated.append(row*old)
        maskrows.append(old)
        got += int(np.sum(new))
        capstep = cap(w*w, a)-cap((u*u).repeat(2, axis=0), a)
        cond = (marginal*capstep).reshape(-1, 2, n).sum(1)
        lower(0., cond)
        cap_before += np.sum(p*mu*cond*(~crossed))
        h2 = (marginal*(np.sqrt(q/marginal)-1)**2).reshape(-1, 2, n).sum(1)
        kl = (q*np.log(q/marginal)).reshape(-1, 2, n).sum(1)
        lower(h2, kl)
        near(h2*u*u, (marginal*change**2).reshape(-1, 2, n).sum(1))
        mul = len(raw)//len(w)
        pathlog += np.log(q/marginal).repeat(mul, axis=0)
        overshoot += (new*np.log(w*w)).repeat(mul, axis=0)
        postlog += (old*np.log(q/marginal)).repeat(mul, axis=0)
        counts += new.repeat(mul, axis=0)
        klpath += kl.repeat(2*mul, axis=0)
        h2path += (h2*keep[:, None]).repeat(2*mul, axis=0)
        defs.append((pre, u, marginal, pp, old))
        vstart = v
        crossed = active
    D = np.vstack(selected)
    Dhi = np.vstack(gated)
    gate = np.vstack(maskrows)
    near(counts, crossed)
    near(pathlog, np.log(raw/raw.sum(1, keepdims=True)/mu))
    near(postlog+overshoot, pathlog*counts)
    near(np.sum(klpath*raw), np.sum(pathlog*raw))
    near(np.sum(h2path*raw), np.sum(D**2))
    lower(cap_before, 2+log(a))
    kappa = 1. if rho is None else .5/(1-rho)
    lower(np.sum((D-Dhi)**2), kappa*cap_before)
    gram, high = D.T@D, Dhi.T@Dhi
    lower(np.sum(high**2), 16/a)
    values, basis = np.linalg.eigh(gram)
    _, basis_hi = np.linalg.eigh(high)
    random_basis = np.linalg.qr(rng.normal(size=(n, n)))[0]
    projections = 0
    mismatch = 0.
    for rank in sorted({1, 2, n//2, n}):
        lower(sqrt(max(0., np.sum(values[-rank:]))),
              sqrt(kappa*(log(a)+2))+2*(rank/a)**.25)
        for V in (basis, basis_hi, random_basis):
            P = V[:, -rank:]@V[:, -rank:].T
            wgt = np.sqrt(np.diag(P)/mu)
            near(np.sum(mu*wgt**2), rank)
            lower(np.sum((Dhi@P)**2), np.sum(mu*wgt*(4*bstar-end)))
            lower(np.sum(mu*wgt*(4*bstar-end)), 4*sqrt(rank/a))
            lower(np.sum(((D@P)*gate)**2), 2*rank/a)
            mismatch = max(mismatch, np.linalg.norm(Dhi@P-(D@P)*gate))
            # 两次求期望的底分别是真联合与起始边缘积，必须除以 L_j(E)。
            for rows in (D, Dhi):
                path = np.zeros_like(raw)
                start = 0
                for pre, u, marginal, pp, _ in defs:
                    count = len(pp)
                    block = (rows[start:start+count]@P)/np.sqrt(pp*mu)
                    conditional = (marginal*block**2).reshape(-1, 2, n).sum(1)/(u*u)
                    path += conditional.repeat(len(raw)//len(pre), axis=0)
                    start += count
                near(np.sum(raw*path), np.sum((rows@P)**2))
            projections += 1
    R = rng.normal(size=(n, n))
    R = R@R.T
    leverage = np.sqrt(np.diag(R@R)/mu)
    lower(np.trace(R@high), np.sum(mu*leverage*(4*bstar-end)))
    lower(np.sum(mu*leverage*(4*bstar-end)), 4*np.linalg.norm(R)/sqrt(a))
    return projections, got, mismatch


def posterior():
    rng = np.random.default_rng(227001)
    roots = hits = comparisons = 0
    largest = 0.
    steps = 7
    for trial in range(18):
        n = (5, 9, 14)[trial % 3]
        if trial % 2:
            rho = None
            table = np.exp(rng.normal(scale=(2+trial % 4), size=(2**steps, n)))
        else:
            rho = (.31, .21, .09)[trial % 3]
            table = rng.uniform(.3, 1., (1, n))
            for j in range(steps):
                p = .5*(1+rng.uniform(-rho, rho, table.shape))
                table = np.stack([table*p, table*(1-p)], axis=1).reshape(-1, n)
        table /= table.sum()
        for a in (1.000001, 1.15, 1.9, 4.02, 10.1, 60.):
            check, hit, diff = posterior_table(rng, table, steps, a, rho)
            roots += table.size
            hits += hit
            largest = max(largest, diff)
            comparisons += check
    assert largest > .1 and hits > 1000
    print("NSY3–21 逐叶与外场组合", roots, "首次越线节点", hits,
          "投影", comparisons, "截投次序最大范数差", f"{largest:.4f}")


def weak_limit():
    # 一只隐藏公平号，每步为独立弱读数。按迄今正号数合并前缀。
    results = []
    for t, count in ((.3, 100), (.15, 400), (.1, 1500), (.07, 3200)):
        pp = np.array([[.5, .5]])
        plus = np.array([.5*(1-t), .5*(1+t)])
        energy = 0.
        information = 0.
        for _ in range(count):
            total = pp.sum(1, keepdims=True)
            rate = np.divide(pp@plus, total.ravel(), out=np.full(len(pp), .5),
                             where=total.ravel() > 1.e-270)[:, None]
            energy += np.sum(pp*((np.sqrt(plus)-np.sqrt(rate))**2
                              +(np.sqrt(1-plus)-np.sqrt(1-rate))**2))
            information += np.sum(pp*(plus*np.log(plus/rate)
                              +(1-plus)*np.log((1-plus)/(1-rate))))
            new = np.zeros((len(pp)+1, 2))
            new[:-1] += pp*(1-plus)
            new[1:] += pp*plus
            pp = new
        near(pp.sum(), 1.)
        pos = pp.sum(1) > 1.e-255
        terminal = pp[pos]/pp[pos].sum(1, keepdims=True)
        near(information, np.sum(pp[pos]*np.log(np.maximum(2*terminal, 1.e-300))))
        lower((1-t)*information/2, energy)
        lower(energy, information/(2*(1-t)))
        results.append(energy/log(2))
    assert abs(results[-1]-.5) < .001
    print("NSY14 后的弱码二次质量除以 log 2", [round(x, 6) for x in results])


def periodic_boundary():
    shape = np.array([9, 9, 9, 9])
    vertices = np.array(list(product(*[range(n) for n in shape])), dtype=int)
    units = np.eye(4, dtype=int)

    def inside(U):
        return ((U > 1) & (U < 7)).all(axis=1)

    def outside(U):
        return ((U < 1) | (U > 7)).any(axis=1)

    def edge(U, V):
        outer = ~inside(U) & ~inside(V)
        inner = ~outside(U) & ~outside(V)
        bands = ((U <= 1) | (U >= 7)) & ((V <= 1) | (V >= 7))
        # 基本键不能一端越过面、另一端严格在内。
        assert np.all(outer | inner)
        assert np.all(bands.any(axis=1) == outer)
        return outer & inner, ~outer, ~inner

    faces = 0
    for a, b in combinations(range(4), 2):
        x = vertices
        y, z = (x+units[a]) % shape, (x+units[b]) % shape
        u = (y+units[b]) % shape
        terms = [edge(x, y), edge(y, u), edge(x, z), edge(z, u)]
        boundary, left, right = np.any(terms, axis=0)
        assert not np.any(left & right)
        assert np.any(left & boundary) and np.any(right & boundary)
        faces += len(x)
    print("NSY2、24–27 四轴周期框的基本面", faces)


def product_quat(x, y):
    a, u = x[0], x[1:]
    b, v = y[0], y[1:]
    return np.r_[a*b-u@v, a*v+b*u+np.cross(u, v)]


def wall_signs():
    rng = np.random.default_rng(227002)
    count = 0
    one = np.array([1., 0., 0., 0.])

    def sample():
        z = rng.normal(size=4)
        return z/np.linalg.norm(z)

    def action(z, a, b):
        return product_quat(product_quat(a, z), b*np.array([1, -1, -1, -1]))

    # 两块各一棵树去规后检查两只剩余环的共同稳定子。
    for _ in range(64):
        for k in range(2):
            f, g = sample()[1:], sample()[1:]
            assert np.linalg.matrix_rank(np.column_stack((f, g))) == 2
            def crossmat(u):
                return np.stack([np.cross(u, v) for v in np.eye(3)], axis=1)
            assert np.linalg.matrix_rank(np.vstack([crossmat(f), crossmat(g)])) == 3
        h = 6
        chain = [sample() for k in range(h)]
        m = one
        for z in chain:
            m = product_quat(m, z)
        for i, j in product((-1, 1), repeat=2):
            gauge = [i*one]+[sample() for k in range(h-1)]+[j*one]
            new = one
            for k, z in enumerate(chain):
                update = action(z, gauge[k], gauge[k+1])
                near(update, action(z, i*gauge[k], i*gauge[k+1]))
                new = product_quat(new, update)
            near(new, i*j*m)
            assert (np.sign(new[0]) == np.sign(m[0])) == (i == j)
            count += 1
    print("NSY22 两个稳定子及相对中心号", count)


def conditional_columns():
    rng = np.random.default_rng(227003)
    count = 0
    for _ in range(24):
        # 在墙上原正交，代入给定资料再对真条件底重作投影。
        x, y = 8, 9
        Q, R = (np.linalg.qr(rng.normal(size=(n, n)))[0] for n in (x, y))
        U = np.kron(Q, R)
        a, b = sorted(rng.uniform(size=x)), sorted(rng.uniform(size=y))
        a, b = np.array(a)-a[0], np.array(b)-b[0]
        energy = np.add.outer(a, b).ravel()
        for cutoff in (.05, .35, .8, 1.4, 2.):
            keep = energy <= cutoff
            for g in (.2, .7, 1.5):
                lower(keep.sum(), exp(g*cutoff)*np.exp(-g*a).sum()*np.exp(-g*b).sum())
            for support in (np.arange(8), np.r_[13:26, 57:70]):
                p = rng.uniform(.2, 1, len(support))
                p /= p.sum()
                V = np.sqrt(p)[:, None]*U[support][:, keep]
                P = V@np.linalg.pinv(V)
                near(P, P.T, 2.e-8)
                near(P@P, P, 2.e-8)
                near(P@V, V, 2.e-8)
                lower(np.trace(P), keep.sum(), 2.e-8)
                if cutoff == 2.:
                    near(P, np.eye(len(support)))
                count += 1
    print("NSY22–23 条件墙空间与热秩", count)


def four_axes():
    # 前 6 位为真报告，再 2 位已知，一位折路，四位外带。
    # 此处把折路并入外边界，检查链与预给步骤；面分隔另查。
    rng = np.random.default_rng(227004)
    depth = 13
    labels = np.arange(2**depth)
    bits = [1 << i for i in range(depth)]
    G = sum(bits[:6])
    Z = sum(bits[6:8])
    D = bits[8]
    W = bits[9:]
    owned = [[0, 2, 4], [1, 3, 5]]
    expanded = [[0, 1, 2, 4], [1, 2, 3, 5]]
    gmask = [sum(bits[j] for j in g) for g in expanded]
    zmask = bits[6:8]
    largest = 0.
    reps = 10
    for _ in range(reps):
        w = rng.lognormal(0, .85, len(labels))
        w /= w.sum()
        memo = {}

        def prob(mask):
            if mask not in memo:
                v = labels & mask
                memo[mask] = np.bincount(v, weights=w)[v]
            return memo[mask]

        def logcond(a, b):
            return np.log(prob(a | b)/prob(b))

        def info(a, b, k):
            return logcond(a, b | k)-logcond(a, k)

        def density(a, k):
            yes = np.exp(logcond(a, k))
            plus = np.where((labels & a) != 0, yes, 1-yes)
            return np.column_stack((np.sqrt(plus), np.sqrt(1-plus)))

        # NSY2 的四条链用有重叠的观测；S 模拟一只墙上的位。
        C, T = bits[5], G
        Zm = Z
        S = W[0]
        endpoint = D | W[0] | W[1] | W[2]
        baseline = Zm | W[3] | S
        I = info(G-C, D, Zm | C)
        near(info(T, endpoint, baseline),
             I+info(C, D, Zm)+info(T, W[3] | endpoint, Zm | D)
             -info(T, W[3] | S, Zm))

        first = np.zeros((2, len(labels)))
        small, full, local, star = np.zeros((4, len(labels)))
        hcost = np.zeros((2, 4))
        for j in range(6):
            key = bits[j]
            q = j % 2
            assert j in owned[q]
            prior = (key-1) | Z
            f = zmask[q] | ((key-1) & gmask[q])
            outside = (G ^ gmask[q]) | (Z ^ zmask[q])
            end = f | outside | D | sum(W)
            assert prior & end == prior and end & key == 0
            first[q] += logcond(key, end)-logcond(key, prior | D)
            small += logcond(key, prior)-logcond(key, f)
            full += logcond(key, end)-logcond(key, f)
            a, b = density(key, end), density(key, f)
            local += np.sum((a-b)**2, axis=1)
            costs = []
            for i, coset in enumerate(W):
                single = density(key, f | coset)
                hcost[q, i] += w@np.sum((single-b)**2, axis=1)
                costs.append(np.sum((a-single)**2, axis=1))
            star += np.min(costs, axis=0)
        near(full-info(G, D, Z), first.sum(0)+small)
        near(np.exp(-first)@w, 1.)
        near(np.exp(-small)@w, 1.)
        largest = max(largest, abs(w@np.exp(-first.sum(0))-1))
        lower(w@((np.sqrt(local)-np.sqrt(star))**2), hcost.sum())
        for q, i in product(range(2), range(4)):
            lower(hcost[q, i], w@info(gmask[q], W[i], zmask[q]))
    assert largest > 1.e-5
    print("NSY2、24–28 严格正联合表格", reps*len(labels),
          "把两块错作统一过滤时的最大偏差", f"{largest:.6f}")



def sequential():
    from itertools import permutations
    rng = np.random.default_rng(227005)
    comparisons = chains = 0
    for count in (2, 3, 4):
        m = 1 << count
        order = range(count)
        labels = np.arange(m)
        steps = 5
        for _ in range(3):
            raw = rng.lognormal(0, 1.4, (1 << steps, m))
            # 两墙时按交换两墙的反射对称化。
            if count == 2:
                raw = (raw+raw[:, [0, 2, 1, 3]])/2
            raw /= raw.sum()
            layers = nodes(raw, steps)
            true, correction = {}, {}
            observed = {}
            for parents in range(m):
                for i in order:
                    key = 1 << i
                    if key & parents:
                        continue
                    # 每个已给真值的纤维可以单独选择一维列。
                    out = np.zeros((*raw.shape, steps, 2))
                    fit = np.zeros_like(out)
                    logs = np.zeros_like(raw)
                    for subset in np.unique(labels & parents):
                        group = ((labels & parents) == subset)
                        sub = [np.flatnonzero(group & ((labels & key) == k))
                               for k in (0, key)]
                        hist = [np.stack([arr[:, z].sum(1) for z in sub], axis=1)
                                for arr in layers]
                        mu = hist[0][0]/hist[0].sum()
                        vec = rng.normal(size=2)
                        vec = vec/np.linalg.norm(vec)
                        P = np.outer(vec, vec)
                        L = hist[-1]/hist[-1].sum(1, keepdims=True)/mu
                        for k in range(2):
                            logs[:, sub[k]] = np.log(L[:, k:k+1])
                        for j in range(steps):
                            base = hist[j]
                            nxt = hist[j+1].reshape(2**j, 2, 2)
                            a = nxt.sum(2)/base.sum(1, keepdims=True)
                            q = nxt/base[:, None, :]
                            u = np.sqrt(base/base.sum(1, keepdims=True)/mu)
                            h = np.sqrt(q)-np.sqrt(a)[:, :, None]
                            # sqrt(a) * Delta * sqrt(mu) = h * u * sqrt(mu)
                            factor = (u*np.sqrt(mu))[:, None, :]
                            F = ((h*factor)@P)/factor
                            lower(np.sum((F**2)*base[:, None, :]),
                                  np.sum((h**2)*base[:, None, :]))
                            mult = 2**(steps-j)
                            for k in range(2):
                                out[:, sub[k], j] = np.repeat(h[:, :, k], mult, axis=0)[:, None]
                                fit[:, sub[k], j] = np.repeat(F[:, :, k], mult, axis=0)[:, None]
                            comparisons += 1
                    true[parents, i], correction[parents, i] = out, fit
                    observed[parents, i] = logs
            full = np.log(raw/raw.sum(1, keepdims=True)/raw.sum(0, keepdims=True))
            target = None
            errors = np.zeros_like(raw)
            score = np.full((*raw.shape, steps), np.inf)
            for pi in permutations(order):
                p = 0
                entries = []
                for i in pi:
                    entries.append((p, i))
                    p |= 1 << i
                near(sum(observed[t] for t in entries), full)
                truth = sum(true[t] for t in entries)
                if target is None:
                    target = truth
                near(truth, target)
                estimate = sum(true[t]-correction[t] for t in entries)
                score = np.minimum(score, np.sum(estimate**2, axis=-1))
                errors += sum(np.sum(correction[t]**2, axis=(2, 3)) for t in entries)
                chains += raw.size
            diff = np.sqrt(np.sum(score, axis=2))-np.sqrt(np.sum(target**2, axis=(2, 3)))
            lower(diff**2, count*errors)
            if count == 2:
                left = np.maximum(observed[0, 0], observed[2, 0])
                right = np.maximum(observed[0, 1], observed[1, 1])
                near(left[:, [0, 2, 1, 3]], right)
                lower(full/2, np.maximum(left, right))
                for t in (-.4, 0., .05, .1, .4, .7):
                    lower(np.sum(raw*(full > 2*t)), 2*np.sum(raw*(left > t)))
    print("NSY29–34 单组条件投影", comparisons, "次序与终场组合", chains)



def restart_rows():
    rng = np.random.default_rng(227006)
    steps = 7
    checks = entries = 0
    for trial in range(24):
        n = (5, 9, 13)[trial % 3]
        raw = np.exp(rng.normal(scale=2.2, size=(2**steps, n)))
        raw /= raw.sum()
        layers = nodes(raw, steps)
        mu = layers[0][0]
        # H 的每行按 mu 消去平方根后表示试词。允许非自伴、非正算子。
        R = rng.normal(size=(n, n))
        if trial % 2:
            V = np.linalg.qr(R)[0][:, :2]
            R = V@V.T
        else:
            R = R/(3*sqrt(n))
        H = R/np.sqrt(mu[:, None])
        sq = np.sum(H*H, axis=1)
        near(mu@sq, np.sum(R*R))
        p = [layer.sum(1, keepdims=True) for layer in layers]
        L = [layer/prob/mu for layer, prob in zip(layers, p)]
        root = [np.sqrt(mu*l) for l in L]
        X = [a@H.T for a in root]
        Y = [a@abs(H.T) for a in root]
        diff = [X[j+1]-X[j].repeat(2, axis=0) for j in range(steps)]
        expected = []
        cost = np.zeros_like(raw)
        last = Y[-1]
        for j in reversed(range(steps)):
            weight = p[j+1]/p[j].repeat(2, axis=0)

            def mean(V):
                return (weight*V).reshape(-1, 2, n).sum(1)
            cost = mean(cost+diff[j]**2)
            last = mean(last)
            expected.append(cost)
            lower(abs(X[j]-mean(X[j+1])), Y[j]-mean(Y[j+1]))
            lower(cost, 2*np.sqrt(sq)*Y[j]-X[j]**2-np.sqrt(sq)*last)
            lower(cost, 2*sq)
            entries += cost.size
        expected.reverse()
        for A in (np.full(n, 1.01), np.full(n, 4.), np.maximum(1., sq)):
            hit = np.zeros_like(L[0], dtype=bool)
            probability = np.zeros(n)
            postcost = np.zeros(n)
            restarted = np.zeros(n)
            for j in range(steps+1):
                new = (~hit) & (L[j] > A)
                probability += (p[j]*new).sum(0)
                hit |= new
                if j < steps:
                    restarted += (p[j]*new*expected[j]).sum(0)
                    hit = hit.repeat(2, axis=0)
                    postcost += (p[j+1]*hit*diff[j]**2).sum(0)
            near(restarted, postcost)
            lower(probability, 1/A)
            lower(postcost, 2*sq*probability)
            lower(mu@postcost, 2*mu@(sq/A))
            checks += n
    print("NSY35–39 停后条件总平方", entries, "固定候选及越线门槛", checks)


def finite_tail():
    # NSY16 分支两种符号的条件指数与 NSY40 参数。每个网点都直接取真均值。
    count = 0
    for eps in (.02, .05, .1, .2, .5, .8, 1.):
        eta = eps/4
        lam = eta/16
        rho = lam
        lower(2/(1-rho)+2*lam*(1+rho)/(1-rho*rho)**2, 2+eta)
        lower((2+eta)*(1+eta), 2+eps)
        v = np.linspace(-rho, rho, 89)
        q, a = (1+v[:, None])/2, (1+v[None, :])/2
        yes, no = np.log(q/a), np.log((1-q)/(1-a))
        kl = q*yes+(1-q)*no
        m = 2*(q-a)
        H2 = (np.sqrt(q)-np.sqrt(a))**2+(np.sqrt(1-q)-np.sqrt(1-a))**2
        fee = lam*m*m/(2*(1-rho*rho)**2)
        lower(kl+fee, (2+eta)*H2)
        for sign in (-1, 1):
            mgf = (q*np.exp(lam*(sign*(yes-kl)-fee))+
                   (1-q)*np.exp(lam*(sign*(no-kl)-fee)))
            lower(mgf, 1.)
            count += kl.size
    print("NSY16、40 弱码局部指数及常数", count)


def local_peeling():
    # G_Q 用弱二元树。外场有四只 W_i 和一只块外位。
    # 每只 W_i 及剩余位共同确定外场。条件底按 W_i 重新归一。
    rng = np.random.default_rng(227007)
    steps, dim, trials = 11, 32, 5
    labels = np.arange(dim)
    rho, lam, eta = .324, .08, .17
    fee = 2/(1-rho)+2*lam*(1+rho)/(1-rho*rho)**2
    us = np.array([.04, .21, .77, 1.8, 3.8])
    high = np.zeros(3, dtype=int)
    early = last = missed = branches = cases = 0
    spread = 0.
    for trial in range(trials):
        start = rng.uniform(.6, 1.4, dim)
        start /= start.sum()
        raw = start[None, :]
        for j in range(steps):
            mean = rng.choice([-1., 1.], raw.shape)*rng.uniform(.30, rho, raw.shape)
            raw = np.stack([raw*(1+mean)/2, raw*(1-mean)/2], 1).reshape(-1, dim)
        near(raw.sum(), 1.)
        history = nodes(raw, steps)
        menus = []
        ranks = np.zeros((4, dim))
        for i in range(4):
            for arm in range(2):
                z = np.nonzero(((labels >> i) & 1) == arm)[0]
                # 只给本轴允许的资料，定列、权和秩，均不读真报告前缀。
                V = np.linalg.qr(rng.normal(size=(len(z), 3)))[0]
                weights = np.array([.49, .30, .21] if arm == 0 else [.34, .42, .24])
                projectors = [V[:, :r]@V[:, :r].T for r in (1, 2, 3)]
                ranks[i, z] = 1+arm
                menus.append((i, z, weights, projectors))
        # 中间一行取本块的四轴最大秩，依赖全部 W_i。
        C = np.stack([np.ones(dim), ranks.max(0), np.full(dim, 1.e3)])
        shape = (len(C), *raw.shape)
        pre, skip, post, hpost, res, err = np.zeros((6, *shape))
        select_log = np.zeros_like(raw)
        cut_log = np.zeros_like(pre)
        max_star = np.ones_like(history[0])
        max_band = np.ones((4, 1, dim))
        shift = np.zeros((4, 1, dim))
        K = np.zeros((1, dim))
        axis_charge = np.zeros(4)
        axis_cost = np.zeros((len(menus), 3, len(us)))
        permit_cost = np.zeros_like(raw)
        for j, joint in enumerate(history):
            pref = joint.sum(1, keepdims=True)
            star = joint/(pref*start)
            if j == 0:
                # L_0 恰为一，不能让求和误差把它当作越过一。
                near(star, 1.)
                star.fill(1.)
            max_star = np.maximum(max_star, star)
            near(max_star, np.maximum.reduce([
                np.repeat(layer/layer.sum(1, keepdims=True)/start,
                          len(joint)//len(layer), axis=0) for layer in history[:j+1]]))
            if j < steps:
                nxt = history[j+1].reshape(-1, 2, dim)
                q = nxt/joint[:, None]
                b = nxt.sum(2)/pref
                d = np.sqrt(q)-np.sqrt(b)[:, :, None]
                H2 = np.sum(d*d, axis=1)
                keep = ((np.arange(len(joint))+j+trial) % 4 != 1)[:, None]
                best = np.full_like(joint, np.inf)
                single = np.full_like(joint, np.inf)
                single_err = np.zeros_like(joint)
                next_shift = shift.repeat(2, axis=1)
                deleted = np.zeros_like(joint)
                band_error = np.zeros_like(joint)
            for a, (i, z, weights, ps) in enumerate(menus):
                mass = start[z].sum()
                mu = start[z]/mass
                sub = joint[:, z]
                pj = sub.sum(1, keepdims=True)
                L = sub/(pj*mu)
                near(np.log(star[:, z]/L), shift[i][:, z])
                near(shift[i][:, z], np.log(pj/(pref*mass)))
                max_band[i][:, z] = np.maximum(max_band[i][:, z], L)
                if j == steps:
                    continue
                law = nxt[:, :, z].sum(2)/pj
                next_shift[i][:, z] += np.log(law/b).ravel()[:, None]
                Istep = np.sum(law*np.log(law/b), axis=1)
                axis_charge[i] += pj.ravel()@Istep
                delta = np.sum((np.sqrt(law)-np.sqrt(b))**2, axis=1)
                lower(delta, Istep)
                band_error[:, z] += delta[:, None]
                h = np.sqrt(q[:, :, z])-np.sqrt(law)[:, :, None]
                best[:, z] = np.minimum(best[:, z], np.sum(h*h, 1))
                base = np.sqrt(sub/pj)[:, None, :]
                for m, (w, P) in enumerate(zip(weights, ps)):
                    rank = m+1
                    near(np.trace(P), rank)
                    A = rank/w
                    fit = ((h*base)@P)/base
                    f2 = np.sum(fit*fit, 1)
                    rest = np.sum((h-fit)**2, 1)
                    active = max_star[:, z] >= A
                    high[m] += np.count_nonzero(active & keep)
                    best[:, z] = np.minimum(best[:, z], np.where(active, rest, np.inf))
                    deleted[:, z] += active*f2
                    if rank == ranks[i, z[0]]:
                        assert np.all(rank == ranks[i, z])
                        single[:, z] = np.minimum(single[:, z], rest)
                        single_err[:, z] += f2
                    # 同一投影换回本轴条件起点的门槛。K 的未来部分不参与。
                    for l, u in enumerate(us):
                        threshold = .97*exp(-u)*A
                        own = max_band[i][:, z] > threshold
                        assert np.all(~active | (K[:, z] > u) | own)
                        if threshold < 1:
                            assert np.all(own)
                        axis_cost[a, m, l] += np.sum(sub*own*f2)/mass
                        branches += 1
            if j == steps:
                break
            lower(H2, (1+eta)*best+2*(1+1/eta)*(band_error+deleted))
            lower(H2, (1+eta)*single+2*(1+1/eta)*(band_error+single_err))
            # j 为给出的报告数。j+1 才越线时，本次仍属前段。
            before = max_star[None, :, :] <= C[:, None, :]
            assert np.all(before[1] | (max_star > ranks[:, None, :]))
            after = ~before
            owned = keep[None, :, :]
            mult = len(raw)//len(joint)
            logbit = np.log(q/b[:, :, None]).reshape(-1, dim)
            obs = logbit.repeat(mult//2, axis=0)
            select_log += keep.repeat(mult, axis=0)*obs
            pre += (owned & before).repeat(mult, axis=1)*obs
            skip += (~owned & before).repeat(mult, axis=1)*obs
            post += (owned & after).repeat(mult, axis=1)*obs
            hpost += (owned*after*H2).repeat(mult, axis=1)
            # 最大秩版本只取各轴仅有的那个投影。它不占动态菜单的权。
            options = np.stack([best, single, best])
            charges = np.stack([deleted, single_err, deleted])+band_error
            res += (owned*after*options).repeat(mult, axis=1)
            err += (owned*after*charges).repeat(mult, axis=1)
            permit_cost += (keep*deleted).repeat(mult, axis=0)
            updated = star.repeat(2, axis=0)*np.exp(logbit)
            switched = before.repeat(2, axis=1) & (updated > C[:, None, :])
            cut_log += (switched*np.log(updated)).repeat(mult//2, axis=1)
            if j+1 == steps:
                last += np.count_nonzero(switched)
            else:
                early += np.count_nonzero(switched)*(mult//2)
            shift = next_shift
            K = np.maximum(K.repeat(2, axis=0), shift.max(0))
            max_star = max_star.repeat(2, axis=0)
            max_band = max_band.repeat(2, axis=1)
        no_hit = max_star <= C[:, None, :]
        missed += np.count_nonzero(no_hit)
        cut_log += no_hit*np.log(star)
        near(cut_log, pre+skip)
        near(select_log, pre+post)
        lower(cut_log, np.log(C[:, None, :])+log(2))
        cond = raw/start
        near(np.sum(cond*np.exp(-skip), axis=1), 1.)
        spread = max(spread, np.max(abs(np.sum(cond*np.exp(skip), axis=1)-1.)))
        lower(np.sum(cond*np.exp(lam*(post-fee*hpost)), axis=1), 1.)
        lower(select_log-np.log(C[:, None, :])-fee*(1+eta)*res,
              log(2)+np.maximum(-skip, 0)+np.maximum(post-fee*hpost, 0)
              +2*fee*(1+1/eta)*err)
        near(np.sum(raw*shift, (1, 2)), axis_charge)
        for u in us:
            lower(u*np.sum(raw*(K > u)), np.sum(axis_charge)+4/np.e)
            lower(np.sum(raw*(K <= u)*permit_cost), 8*exp(u))
        for a, (_, z, weights, ps) in enumerate(menus):
            for m, w in enumerate(weights):
                rank = m+1
                A = rank/w
                lower(axis_cost[a, m], 2*rank/np.maximum(1., .97*np.exp(-us)*A))
                lower(axis_cost[a, m], 2*np.exp(us)*w/.97)
        cases += pre.size
    assert early and missed and last and np.all(high > 0)
    assert early+missed+last == cases
    assert spread > 1.e-4
    m = np.arange(100, dtype=float)
    weights = 1/((m+1)*(m+2))
    near(np.cumsum(weights), 1-1/(m+2))
    x = np.geomspace(2, 2.**90, 4096)
    chosen = np.sum((2**m/weights)[:, None] <= x, axis=0)-1
    lower(x/(2*(np.log2(x)+2)*(np.log2(x)+3)), 2.**chosen)
    print("NSY42–49 子集与停时组合", cases, "前段越线、末位越线、未越线",
          (early, last, missed), "获准的三档投影", high.tolist(),
          "门槛比较", branches, "漏项反用符号的最大偏差", f"{spread:.6f}")


def main():
    cli = ArgumentParser()
    cli.add_argument("--lean", action="store_true")
    args = cli.parse_args()
    scalar()
    posterior()
    weak_limit()
    periodic_boundary()
    wall_signs()
    conditional_columns()
    four_axes()
    sequential()
    restart_rows()
    finite_tail()
    local_peeling()
    if args.lean:
        verify_lean()


if __name__ == "__main__":
    main()
