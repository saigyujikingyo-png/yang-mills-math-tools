"""EXK. Deterministic finite checks only. No network or generated project files."""
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def audit():
    path = Path(__file__).resolve().parent
    core = path.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert any((p / "Mathlib").is_dir() for p in libs)
    result = subprocess.run(
        ["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
        text=True, cwd=path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        env={**os.environ, "LEAN_PATH": os.pathsep.join(map(str, libs))})
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    required = re.findall(r"^theorem (\w+)", (path / "Audit.lean").read_text(), re.M)
    lines = re.findall(r"'Corners224\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    lines += [(x, "") for x in re.findall(
        r"'Corners224\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(required) == sorted(k for k, _ in lines) and len(lines) == 39
    assert all(set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in lines if d)
    print("Lean 4.32.0", len(lines), "条，逐条核公理通过。")


def close(x, y, tol=3e-11):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def mul(q, p):
    w, x, y, z = q
    a, b, c, d = p
    return (w*a-x*b-y*c-z*d, w*b+x*a+y*d-z*c,
            w*c-x*d+y*a+z*b, w*d+x*c-y*b+z*a)


def inv(q):
    a, b, c, d = q
    return (a, -b, -c, -d)


def rotate(q, p):
    return mul(mul(q, p), inv(q))


def unit(a, b, c):
    den = 1+a*a+b*b+c*c
    return tuple(Q(i, den) for i in (2-den, 2*a, 2*b, 2*c))


def quat_tests():
    one = (1, 0, 0, 0)
    count = changes = 0
    for k in range(1, 13):
        v = [unit(k+j+1, -j-2, 3*k-j) for j in range(4)]
        x = unit(k+4, 1, 2)
        y = unit(k-2, 3, -4)
        # Check transported labels against all common rotations.
        alt = [mul(mul(x, a), y) for a in v]
        for i, j in product(range(4), repeat=2):
            assert mul(inv(v[i]), v[j])[0] == mul(inv(alt[i]), alt[j])[0]
        for i, r in product(range(4), range(1, 7)):
            # V_i h V_i^{-1} is perpendicular to the axis of u.
            z = unit(r, 2*k, 1-k)
            axis = rotate(z, unit(Q(1, 7+r), 0, 0))
            flip = rotate(z, (0, 0, 1, 0))
            h = rotate(inv(v[i]), flip)
            assert rotate(rotate(v[i], h), axis) == inv(axis)
            vp = [mul(axis, a) if j == i else a for j, a in enumerate(v)]
            for j in range(4):
                comm = mul(rotate(vp[j], h), inv(rotate(v[j], h)))
                assert comm == (mul(axis, axis) if j == i else one)
                count += 1
            changes += (mul(inv(v[i]), v[(i+1) % 4])[0]
                        != mul(inv(vp[i]), vp[(i+1) % 4])[0])
    assert changes > 200
    print("EXK3、9  有理四元数交换子逐分量", count, "项，伴随相对迹改变", changes, "次。")


def local_curvature():
    # d parallel links. Interactions in a transverse chain and private staples.
    def random_quaternion():
        x = rng.normal(size=4)
        return x/np.linalg.norm(x)

    rng = np.random.default_rng(22416)
    tests = 0
    for d, beta in product((2, 4, 9), (1, 2, 8, 32)):
        for _ in range(15):
            v = [random_quaternion() for _ in range(d)]
            # In tree coordinates, tree plaquettes reduce to V_i V_j^{-1}.
            # Include a further nontree face and external staples.
            left, right = random_quaternion(), random_quaternion()
            pins = [[random_quaternion() for _ in range(4)] for _ in range(d)]

            def logw(u):
                s = sum(np.dot(a, q) for a, pp in zip(u, pins) for q in pp)
                s += sum(np.dot(u[i-1], u[i]) for i in range(1, d))
                s += np.dot(mul(left, u[0]), mul(u[-1], right))
                return beta * s

            for diag in (False, True):
                n = d if diag else 1
                t = 0.5/math.sqrt(n*(1+beta))
                h = (math.cos(t), math.sin(t), 0, 0)

                def move(z):
                    if diag:
                        return [mul(a, z) for a in v]
                    return [mul(z, v[0]), *v[1:]]

                midpoint = (logw(move(h))+logw(move(inv(h))))/2
                bound = (24*d if diag else 6)*beta*t*t/2
                assert abs(midpoint-logw(v)) <= bound+1e-10
                tests += 1
    print("EXK6  固定种子四元数面和，左右移中点界", tests, "组。")


S3 = list(permutations(range(3)))
G = np.array([[S3.index(tuple(p[j] for j in q)) for q in S3] for p in S3])
Gi = np.argmin(G, axis=1)


def finite_convolution():
    # K=S3^2, F=S3. This tests finite convolution bookkeeping, not the SU2 gap.
    H = list(product(range(6), repeat=3))
    ix = np.arange(len(H))
    left = np.array([[36*G[i, a]+6*G[j, b]+G[r, c] for a, b, c in H]
                     for i, j, r in H])
    linv = np.array([36*Gi[i]+6*Gi[j]+Gi[r] for i, j, r in H])
    diff = left[:, linv]
    pi = np.kron(np.ones((36, 36))/36, np.eye(6))
    perp = np.eye(216)-pi
    relclass = np.array([sum(i == j for i, j in enumerate(g)) for g in S3])
    curve = np.zeros(216)
    curve[0] = 1
    sigma = 1
    upper = peak = 0
    for step in range(1, 8):
        weights = np.array([
            (1+(7*i+11*j+step*i*j+3*step) % 17)
            * (1+20*(r == (step+relclass[G[Gi[i], j]]) % 6))
            for i, j, r in H])
        p = weights/weights.sum()
        operator = p[diff]
        close(operator @ pi, pi @ operator)
        norm = np.linalg.svd(operator @ perp, compute_uv=False)[0]
        assert norm < 1
        # Direct product law by independent table summation.
        new = np.zeros_like(curve)
        for i in ix:
            np.add.at(new, left[i], p[i]*curve)
        close(new, operator @ curve)
        curve = new
        actual = np.max(np.abs((curve-curve@pi)*216))
        if step == 1:
            peak = np.linalg.norm(p)
        else:
            assert actual <= 216*peak*np.linalg.norm(p)*sigma+1e-11
            upper += 1
        if step >= 2:
            sigma *= norm
        close(sum(curve), 1)
    print("EXK7–10  非交换群三重积直接枚举", step*216**2,
          "项，两端二范与中间压缩", upper, "段。")


def conditional_alphabet():
    # Test restricted common measure and loss of mass before renormalization.
    rng = np.random.default_rng(34123)
    diff = G[:, Gi]
    centered = np.eye(6)-np.ones((6, 6))/6
    count = 0
    for n in (2, 3, 4, 8, 13):
        for _ in range(64):
            cur = np.eye(6)
            factors = []
            for j in range(n):
                nu = (rng.dirichlet(np.ones(6))+np.ones(6)/6)/2
                gap = 1-np.linalg.svd(nu[diff] @ centered, compute_uv=False)[0]
                trim = nu*(1-rng.random(6)*gap/4)
                lam = rng.uniform(0.001, 1)
                p = lam*trim+(1-lam*trim.sum())*rng.dirichlet(np.ones(6))
                bound = 1-lam*gap/2
                assert np.linalg.svd(p[diff] @ centered, compute_uv=False)[0] <= bound
                cur = cur @ p[diff]
                factors.append(bound)
                count += 1
            assert np.max(np.abs(6*cur-1)) <= 6*math.prod(factors)+1e-12
    print("EXK11–14  非均匀字母边缘、限集与外场余量", count, "层。")


def sign_tests():
    # A half-wall has raw coordinates (x, y), only y is reported.
    hits = 0
    for scale in (2, 5, 11, 31, 101):
        states = list(product(range(3), range(2), range(3)))
        m = {(x, y, b): scale**2*(x == b)+1+(2*y+b) % 3 for x, y, b in states}
        z = sum(m.values())
        p = {s: Q(v, z) for s, v in m.items()}
        pb = [sum(p[x, y, b] for x, y in product(range(3), range(2))) for b in range(3)]
        tv = sum(abs(sum(p[x, y, b] for x in range(3))-pb[b]/2)
                 for y, b in product(range(2), range(3)))/2
        eta = Q(0)
        terms = []
        for l, r in product(states, repeat=2):
            i, y, b = l
            j, t, d = r
            q = Q(m[i, y, d]*m[j, t, b], m[l]*m[r])
            w = p[l]*p[r]
            eta += w*min(1, q)
            terms.append((y, t, b, d, q, w))
        for strength in (2, 3, 10):
            pred = {(y, b): 1+strength*(y == b % 2) for y, b in product(range(2), range(3))}
            for threshold in (1, 2, 4, 8):
                success = Q(0)
                for y, t, b, d, q, w in terms:
                    hat = Q(pred[y, d]*pred[t, b], pred[y, b]*pred[t, d])
                    if hat >= threshold*q:
                        success += w
                    hits += 1
                assert success >= Q(1, 2)-2*tv-threshold*eta
    print("EXK16–17  正折线表和两根交比的有理阈值比较", hits, "项。")


def coarse_table():
    # W=(z,y,a stored coin) hides a central defect. z=2 is a rare bad state.
    # Both outer arms are conditionally independent given W. A public bit J
    # carries noisy parity and is averaged out in the coarse table.
    count = exceptional = 0
    for rare, repeat, noise in product((7, 31, 101), (2, 5, 13), (5, 19)):
        pz = [Q(rare-1, 2*rare), Q(rare-1, 2*rare), Q(1, rare)]
        pleft = [[Q(1+repeat*(a == z % 2), repeat+2) for a in range(2)]
                 for z in range(3)]
        pright = [[Q(1+repeat*(b == (1+z) % 2), repeat+2) for b in range(2)]
                  for z in range(3)]
        py = [[Q(1, 4)]*4, [Q(1, 4)]*4, [Q(1), Q(0), Q(0), Q(0)]]
        w = {(z, a, b, y, j): pz[z]*pleft[z][a]*pright[z][b]*py[z][y]
             *Q(1+noise*(j == a ^ b), 2+noise)
             for z, a, b, y, j in product(range(3), range(2), range(2), range(4), range(2))}
        assert sum(w.values()) == 1
        pairs = list(product(range(2), repeat=2))
        ab = {(a, b): sum(val for (z, c, d, y, j), val in w.items() if (a, b) == (c, d))
              for a, b in pairs}
        ayb = {(a, b, y): sum(w[z, a, b, y, j] for z, j in product(range(3), range(2)))
               for a, b, y in product(range(2), range(2), range(4))}
        left = [sum(ab[a, b] for b in range(2)) for a in range(2)]
        right = [sum(ab[a, b] for a in range(2)) for b in range(2)]
        x = [[r[i]/left[i] for r in pleft] for i in range(2)]
        u = [[r[i]/right[i] for r in pright] for i in range(2)]
        mass = []
        for a, b in pairs:
            kg = sum(pz[z]*x[a][z]*u[b][z] for z in (0, 1))
            k0 = ab[a, b]/(left[a]*right[b])
            assert k0 == sum(pz[z]*x[a][z]*u[b][z] for z in range(3))
            for y in range(4):
                h = ayb[a, b, y]*4/(left[a]*right[b])
                assert h >= kg
                mass.append((h/k0, ab[a, b]/4))
        plus = sum(max(0, t-1)*v for t, v in mass)
        minus = sum(max(0, 1-t)*v for t, v in mass)
        assert plus == minus <= pz[2]
        cutoff = Q(5, 4)
        assert sum(t*v for t, v in mass if t > cutoff) <= 5*pz[2]
        # Full pair experiment sampled with the actual common record y,j.
        total = Q(0)
        expected = Q(0)
        full_expected = Q(0)
        overruns = {e: Q(0) for e in (1, 2, 5, 9)}
        for y, j in product(range(4), range(2)):
            joint = {(a, b): sum(w[z, a, b, y, j] for z in range(3)) for a, b in pairs}
            weight = sum(joint.values())
            for (a, b), (c, d) in product(pairs, repeat=2):
                trial = joint[a, b]*joint[c, d]/weight
                total += trial
                rf = joint[a, d]*joint[c, b]/(joint[a, b]*joint[c, d])
                rc = ayb[a, d, y]*ayb[c, b, y]/(ayb[a, b, y]*ayb[c, d, y])
                t1 = 4*ayb[a, b, y]/ab[a, b]
                t2 = 4*ayb[c, d, y]/ab[c, d]
                if max(t1, t2) <= cutoff:
                    # Exact rational coarsening of the inner-product lower bound.
                    ov = sum(pz[z]*min(x[a][z]*u[d][z], x[c][z]*u[b][z])
                             for z in (0, 1))
                    s1 = sum(pz[z]*x[a][z]*u[b][z] for z in range(3))
                    s2 = sum(pz[z]*x[c][z]*u[d][z] for z in range(3))
                    assert rc*cutoff**2*s1*s2 >= ov**2
                    # Original Cauchy square with the two actual Gram terms.
                    geom = sum(float(pz[z])*math.sqrt(float(x[a][z]*u[d][z]
                                                            * x[c][z]*u[b][z]))
                               for z in (0, 1))
                    assert float(rc*cutoff**2*s1*s2)+1e-13 >= geom**2
                else:
                    exceptional += 1
                expected += trial*min(1, rc)
                full_expected += trial*min(1, rf)
                for e in overruns:
                    if rc > e*rf:
                        overruns[e] += trial
                count += 1
        assert total == 1
        for e, val in overruns.items():
            assert expected <= e*full_expected + val
    assert exceptional > 0
    print("EXK18–26  罕见事件表和同底两根重配", count, "项，直配超额", exceptional, "项。")


def list_bound():
    # Chain inequality with an independent reference on internal coordinates.
    done = 0
    for n, k in product((2, 5, 13, 31), (2, 8, 41)):
        w = {(e, r): Q(1+(k if (3*e+2*r) % 5 == 1 else 0))
             for e, r in product(range(n), repeat=2)}
        total = sum(w.values())
        w = {key: v/total for key, v in w.items()}
        pe = [sum(w[i, r] for r in range(n)) for i in range(n)]
        pr = [sum(w[e, i] for e in range(n)) for i in range(n)]
        q = [Q(2*(i+1), n*(n+1)) for i in range(n)]
        for a, b in product((1, 2, 5, 18), (1, 3, 6)):
            err1 = sum(v for (e, r), v in w.items() if v > a*pe[e]*q[r])
            err2 = sum(pr[r] for r in range(n) if q[r] > b*pr[r])
            assert err2 <= Q(1, b)
            for d in (1, 2, 4):
                pick = [(e, r) for e, r in w if (e-r) % n < d]
                lhs = sum(w[e, r] for e, r in pick)
                rhs = a*b*sum(pe[e]*pr[r] for e, r in pick)+err1+err2
                assert lhs <= rhs
                done += 1
    print("EXK4–5  参考概率与候选列表的有理界", done, "组。")


def abelian():
    # Exact cyclic grid at spacing 1/(5*N), nearest label in Z/N.
    count = 0
    for a in range(2, 14):
        n = a*a
        errors = {0: 1}
        for _ in range(a):
            nxt = {}
            for e, c in errors.items():
                for u in range(-2, 3):
                    nxt[e+u] = nxt.get(e+u, 0)+c
            errors = nxt
        assert sum(errors.values()) == 5**a
        assert max(abs(u) for u in errors) == 2*a
        # Under independent uniform X, the chance of this support tube is small.
        assert Q(len(errors), 5*n) <= Q(a, n)
        count += 1
    print("EXK27  交换群相位取整的全部误差卷积", count, "种长度。")



def permutation_checks():
    # Verify the low-dimensional projection and common bound for all 120
    # hidden shifts, including distributions supported on a point stabilizer.
    n = 5
    perms = list(permutations(range(n)))
    N = len(perms)
    lookup = {g: i for i, g in enumerate(perms)}
    muls = np.array([[lookup[tuple(g[i] for i in h)] for h in perms] for g in perms])
    invs = np.argmin(muls, axis=1)
    perms = np.array(perms)
    sign = np.array([(-1)**sum(s[i] > s[j] for i in range(n) for j in range(i+1, n))
                     for s in perms])
    mat = np.eye(n)[perms].transpose(0, 2, 1)
    j = np.ones((n, n))/n
    def conv(x, y):
        return x @ y[muls[invs, :]]
    def avg(x):
        return np.tensordot(x, mat, axes=1)

    def one_step(pt, parity, noisy):
        w = (perms[:, pt] == pt) * (sign == parity)
        if noisy:
            w = w*(1+0.13*(perms[:, (pt+1) % n] == (pt+1) % n))
        p = w/w.sum()
        assert p.max()*N <= n**1.6
        m = avg(p)
        hi = m*(m > n**(-0.1))
        lo = m-hi
        close(np.sum((lo-j)**2), np.sum(lo**2)-1+2*hi.sum()/n)
        t = 0.7
        z = np.sum(lo[perms, np.arange(n)], axis=1)
        mu = np.mean(np.exp(t*z))
        assert mu <= math.exp(math.expm1(t*n**(-0.1))*n**0.1)+1e-12
        close(z @ p, np.sum(lo**2))
        return p

    samples = totals = 0
    for parity, noisy in product((-1, 1), (False, True)):
        a = one_step(0, parity, noisy)
        b = one_step(1, 1, noisy)
        qa = np.eye(N)[0]
        qb = qa.copy()
        for _ in range(100):
            qa, qb = conv(qa, a), conv(qb, b)
        d, e = avg(qa)-j, avg(qb)-j
        close(d, np.linalg.matrix_power(avg(a)-j, 100))
        close(e, np.linalg.matrix_power(avg(b)-j, 100))
        assert np.linalg.norm(d) > 0.99 and np.linalg.norm(e) > 0.99
        rows, cols = np.abs(d).sum(axis=1), np.abs(e).sum(axis=0)
        cover = 2+2*(n-1)*np.einsum('i,kij,j->k', rows, mat, cols)
        close(cover.mean(), 2+2*(n-1)*rows.sum()*cols.sum()/n)
        laws = []
        for z, g in enumerate(mat):
            law = conv(conv(qa, np.eye(N)[z]), qb)
            low = (1+sign[z]*sign)*(1+(n-1)*np.sum(mat*(d @ g @ e), axis=(1, 2)))
            close(avg(law)-j, d @ g @ e)
            assert np.max(low-cover) <= 1e-9
            close(law*N, low)
            laws.append(law)
            samples += N
        # Independent sampling of the two contexts and a comparison with swapping.
        chosen = np.array(laws)[::10]
        overlap = 0.
        for x, y in product(chosen, repeat=2):
            table = np.outer(x, y)
            overlap += np.minimum(table, table.T).sum()/len(chosen)**2
            totals += 1
        assert overlap >= cover.mean()**(-2)-1e-12
    print("EXK29–31  固定点子群和两种奇偶，全部中间置换", samples, "格，重合比较", totals, "对。")


def soft_pivot():
    cnt = 0
    for power, offset in product((1, 5, 17), (1, 4, 11)):
        # Exactly uniform marginal emissions under the uniform input.
        raw = [[Q(1+power*(i == j), 6+power) for i in range(6)] for j in (0, 2)]
        hard = [[Q(i == j) for j in range(6)] for i in range(6)]
        soft = [[(1-Q(1, 17))*hard[i][j]+Q(1, 17*6) for j in range(6)] for i in range(6)]
        score = [Q(6*(1+offset*(i == 0)), 6+offset) for i in range(6)]
        cap = max(x for row in raw for x in row)*6
        err = Q(0)
        for i, j in product(range(6), repeat=2):
            base = score[G[i, j]]
            average = sum(soft[i][r]*soft[j][s]*score[G[r, s]]
                          for r, s in product(range(6), repeat=2))
            err += raw[0][i]*raw[1][j]*abs(average-base)
            cnt += 36
        assert err <= 4*cap**2*Q(1, 17)
    print("EXK32–33  软硬两步原值和字母平均的有理比较", cnt, "项。")


if __name__ == "__main__":
    assert __debug__, "Assertions are required."
    assert sys.argv[1:] in ([], ["--lean"])
    quat_tests()
    list_bound()
    local_curvature()
    finite_convolution()
    conditional_alphabet()
    sign_tests()
    coarse_table()
    abelian()
    permutation_checks()
    soft_pivot()
    if "--lean" in sys.argv:
        audit()
