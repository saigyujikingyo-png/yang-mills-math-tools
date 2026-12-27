"""NFG229. Deterministic finite checks, no Wilson samples, no network."""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations, permutations
from math import comb, exp, factorial, log, prod, sqrt
from pathlib import Path
import os
import random
import re
import subprocess


def verify_lean():
    release = "leanprover/lean4:v4.32.0"
    here = Path(__file__).resolve().parent
    roots = [Path(os.environ.get("VERIFIED_CORE", "."))]
    roots.extend(p/"VerifiedCore" for p in (*here.parents, Path.cwd(), *Path.cwd().parents))
    for root in roots:
        t = root/"lean-toolchain"
        if t.is_file() and t.read_text().strip() == release:
            libs = sorted((root/".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p/"Mathlib/Tactic/Ring.olean").is_file() for p in libs):
                break
    else:
        raise RuntimeError("请用 VERIFIED_CORE 指向含 Lean 4.32.0 和 Mathlib 缓存的 VerifiedCore")
    file = here/"Audit.lean"
    src = file.read_text()
    assert not re.search(r"\b(axiom|unsafe|native_decide|admit|sorry|opaque|set_option)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names == re.findall(r"^#print axioms Flag229\.(\w+)", src, re.M)
    assert len(names) == len(set(names)) and len(names) == 54
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
                           str(file)], cwd=here, env=dict(os.environ,
                           LEAN_PATH=os.pathsep.join(str(p.resolve()) for p in libs)),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    reports = re.findall(r"'Flag229\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    reports += [(name, "") for name in re.findall(
        r"'Flag229\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in reports) == sorted(names), proc.stdout
    assert all(not deps or set(deps.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, deps in reports)
    print("Lean 4.32.0 逐名公理与警告核查", len(names))


def table(m, n, f):
    return tuple(tuple(f(i, j) for j in range(n)) for i in range(m))


def square(n, f):
    return table(n, n, f)


def mm(a, b):
    return table(len(a), len(b[0]), lambda i, j:
                 sum(a[i][k]*b[k][j] for k in range(len(b))))


def trace_power(a, r):
    v = a
    for _ in range(r-1):
        v = mm(v, a)
    return sum(v[i][i] for i in range(len(v)))


def mass(a):
    return sum(map(sum, a))


def normalize(a):
    z = mass(a)
    return tuple(tuple(F(x, z) for x in row) for row in a)


def marg(a):
    return tuple(map(sum, a)), tuple(map(sum, zip(*a)))


def likelihood(a):
    x, y = marg(a)
    return table(len(x), len(y), lambda i, j: a[i][j]/(x[i]*y[j]))


def subsets(n):
    return [s for m in range(n+1) for s in combinations(range(n), m)]


def sub(a, s):
    return tuple(tuple(a[i][j] for j in s) for i in s)


@lru_cache(None)
def perms(n):
    return tuple(permutations(range(n)))


@lru_cache(maxsize=16384)
def post(a):
    n = len(a)
    w = [prod((a[i][j] for i, j in enumerate(p)), start=F(1)) for p in perms(n)]
    z = sum(w)
    pi = tuple(sum(t for p, t in zip(perms(n), w) if p[i] == i)/z for i in range(n))
    return z/w[0], pi, all(t < w[0] for t in w[1:])


def mask_checks():
    cases = tags = slots = 0
    wrong = ((F(1), F(9), F(2)), (F(7), F(1), F(13)))
    p = normalize(((1, 6, 10), (18, 1, 2)))
    L = likelihood(p)
    for n in (2, 3, 4):
        ss = subsets(n)
        zlist = (F(1, 3), F(2), F(5))
        for score in (L, wrong):
            recips = [F(0)]*len(ss)
            root = [F(0)]*len(ss)
            mom = [[F(0)]*4 for _ in zlist]
            true_minus = F(0)
            for data in product(product(range(2), range(3)), repeat=n):
                x, y = zip(*data)
                pr = prod(p[i][j] for i, j in data)
                k = square(n, lambda i, j: score[x[i]][y[j]])
                ell = [L[i][j] for i, j in data]
                allread = [post(sub(k, s)) for s in ss]
                pi = allread[-1][1]
                w = [n*a/b for a, b in zip(pi, ell)]
                if score == L:
                    true_minus += pr*sum(min(1, b/n)/a for a, b in zip(pi, ell))/n
                for idx, (s, (zz, _, _)) in enumerate(zip(ss, allread)):
                    recips[idx] += pr/zz/prod(ell[i] for i in s)
                    root[idx] += pr*prod(w[i] for i in s)
                    tags += 1
                for z, out in zip(zlist, mom):
                    B = [prod(max(F(1), z/ell[i]) for i in s) for s in ss]
                    out[0] += pr*max(b/r[0] for b, r in zip(B, allread))
                    out[1] += pr*max(b for b, r in zip(B, allread) if r[2])
                    out[2] += pr*prod(1+z*a for a in w)
                    out[3] += pr*max(r[0]/b for b, r in zip(B, allread))
                    if n < 4 and score == L:
                        for u in (0., 0.3, 0.9, 2.):
                            f = max((log(z)-u)*len(s)-log(r[0])
                                    for s, r in zip(ss, allread))
                            t = sum(max(0., min(log(z), log(a))-u) for a in ell)
                            lo = max(log(b/r[0]) for b, r in zip(B, allread))
                            hi = max(log(r[0]/b) for b, r in zip(B, allread))
                            assert -hi-1e-10 <= f-t <= lo+1e-10
                            slots += 1
                cases += 1
            if score == L:
                assert true_minus <= 2-F(1, n)
            for s, a, b in zip(ss, recips, root):
                assert a == F(1, factorial(len(s)))
                assert b <= F(n**len(s), factorial(len(s)))
            for z, (mask, best, mgf, opp) in zip(zlist, mom):
                def cap(v):
                    return sum(comb(n, m)*v**m/factorial(m) for m in range(n+1))
                assert mask <= cap(z) and best <= cap(z) and mgf <= cap(n*z)
                if score == L:
                    assert opp <= prod(1+i/z for i in range(n))
                assert float(cap(z)) <= exp(2*sqrt(n*z))
    print("NFG7–11、28–31 有理端表", cases, "个，子集", tags, "个，浮点正部比较", slots)


def mirror_checks():
    # Each bridge label gives two independent half-arms. The total return matrix
    # is a sum of two positive tensor squares, d(a,a') = 5 s(a)s(a').
    Ns = (((3, 1), (1, 12)), ((4, 5), (5, 16)))
    ss = tuple(product(range(2), repeat=2))
    S = square(4, lambda i, j: sum(t[ss[i][0]][ss[j][0]]*t[ss[i][1]][ss[j][1]]
                                   for t in Ns))
    d = (5, 10, 10, 20)
    assert all(S[i][i] == d[i]**2 for i in range(4))
    trials = direct = both = 0
    for M in (((7, 2), (1, 12)), ((1, 8), (6, 13)), ((43, 2), (5, 27))):
        dbl = square(4, lambda i, j: M[ss[i][0]][ss[j][0]]*M[ss[i][1]][ss[j][1]])
        full = square(4, lambda i, j: S[i][j]*dbl[i][j])
        ref = square(4, lambda i, j: d[i]*d[j]*dbl[i][j])
        def half(W):
            return square(2, lambda x, y: sum(W[2*x+u][2*y+v] for u, v in ss))
        p, q = normalize(half(full)), normalize(half(ref))
        h = F(mass(ref), mass(full))
        D = sum(F(d[i]**2*d[j]**2*dbl[i][j], S[i][j]*mass(full))
                for i, j in product(range(4), repeat=2))
        assert 1 < h*h <= D
        L = likelihood(p)
        mu, nu = marg(p)
        _, nq = marg(q)
        b = [j/i for i, j in zip(nu, nq)]
        assert sum(x*y*y for x, y in zip(nu, b)) <= D/(h*h)
        assert any(t != 1 for t in b)
        Lt = square(2, lambda i, j: L[i][j]/b[j])
        assert all(sum(row[j]*nq[j] for j in range(2)) == 1 for row in Lt)
        p2, q2 = normalize(full), normalize(ref)
        _, nu2 = marg(p2)
        _, nq2 = marg(q2)
        ll = likelihood(p2)
        b2 = [x/y for x, y in zip(nq2, nu2)]
        assert sum(x*y*y for x, y in zip(nu2, b2)) <= D/(h*h)
        projected = square(4, lambda x, y: L[ss[x][0]][ss[y][0]])
        combined = square(4, lambda x, y: (ll[x][y]+projected[x][y])/2)
        for W in (ll, projected, combined):
            V = square(4, lambda x, y: W[x][y]/b2[y])
            assert all(sum(row[j]*nq2[j] for j in range(4)) == 1 for row in V)
            for base in (F(1), F(2), F(7)):
                # Only the two local open integrals enter this score ratio.
                C = square(4, lambda j, k: sum(
                    p2[i][j]*dbl[i][k]/dbl[i][j]*min(F(1), V[i][j]/base) for i in range(4)))
                for r in range(2, 7):
                    assert trace_power(C, r) <= h**r/base**(r-1)
                    both += 1
        for base in (F(1), F(2), F(7)):
            for length in range(2, 7):
                # For a weighted r-cycle the integral is the trace of an r-th power.
                for law, target, cost in ((q, Lt, h), (p, L, F(1))):
                    B = square(2, lambda i, j: min(1, target[i][j]/base))
                    K = square(2, lambda y, y2: sum(p[x][y]*B[x][y]*law[x][y2]/law[x][y]
                                                  for x in range(2)))
                    assert trace_power(K, length) <= cost**length/base**(length-1)
                    trials += 1
                bb = square(2, lambda i, j: min(1, Lt[i][j]/base**2))
                mirror = square(4, lambda j, k: sum(
                    F(full[i][j]*dbl[i][k], mass(full)*dbl[i][j])*bb[ss[i][0]][ss[j][0]]
                    for i in range(4)))
                right = trace_power(mirror, length)
                assert right <= h**length/base**(2*(length-1))
                one = square(2, lambda y, y2: sum(p[x][y]*sqrt(bb[x][y])*M[x][y2]/M[x][y]
                                                for x in range(2)))
                left = trace_power(one, length)
                assert left**2 <= float(right)*(1+1.e-12)
                if length <= 4:
                    brute = 0.
                    for pairs in product(ss, repeat=length):
                        x, y = zip(*pairs)
                        brute += prod(p[i][j]*sqrt(bb[i][j])*M[i][l]/M[i][j]
                                      for i, j, l in zip(x, y, y[1:]+y[:1]))
                        direct += 1
                    assert abs(left-brute) < 1.e-12
                trials += 1
    print("NFG1–4、13–14 镜臂和回程圈矩", trials, "个，逐项另算", direct, "个")
    print("NFG35–36 双臂实得局部积分与完整、投影、混合信息", both, "个圈矩")


@lru_cache(None)
def cycles(n):
    return tuple((s[0],)+v for s in subsets(n) if len(s) >= 2
                 for v in permutations(s[1:]))


def cycle_value(a, cyc):
    return prod((F(a[i][j], a[i][i]) for i, j in zip(cyc, cyc[1:]+cyc[:1])), start=F(1))


def determinant(a):
    return sum((-1)**sum(p[i] > p[j] for j in range(len(p)) for i in range(j))
               *prod((a[i][j] for i, j in enumerate(p)), start=F(1)) for p in perms(len(a)))


def price_checks():
    rng = random.Random(229)
    counts = positive = exact = minor = 0
    for n in range(2, 7):
        for run in range(9):
            delta = F(1, 1+run % 3)
            base = (7, 2000, 200)[run % 3]
            k = square(n, lambda i, j: F(base+rng.randrange(5) if i == j else rng.randint(1, 8)))
            b = square(n, lambda i, j: F(0) if i == j else k[i][j]/k[i][i]/delta)
            mat = square(n, lambda i, j: F(i == j)-b[i][j])
            dd = {s: determinant(sub(mat, s)) for s in subsets(n)}
            weights = {c: cycle_value(k, c) for c in cycles(n)}
            for s, val in dd.items():
                if not s:
                    continue
                ok = all(sum(u*(2/delta)**len(c) for c, u in weights.items()
                             if i in c and set(c) <= set(s)) < 1 for i in s)
                for i in s:
                    tail = dd[tuple(j for j in s if j != i)]
                    rhs = tail-sum(u/delta**len(c)*dd[tuple(j for j in s if j not in c)]
                                   for c, u in weights.items() if i in c and set(c) <= set(s))
                    assert rhs == val
                    if ok:
                        assert 2*val > tail > 0
                    counts += 1
                if ok:
                    # Solve the price equation by exact column replacement.
                    a = sub(mat, s)
                    m = len(s)
                    price = [determinant(square(m, lambda i, j: F(1) if j == t else a[i][j]))/val
                             for t in range(m)]
                    assert min(price) >= 1
                    for i, x in enumerate(s):
                        assert sum(k[x][y]*price[j] for j, y in enumerate(s)
                                   if x != y) < delta*k[x][x]*price[i]
                    _, pi, unique = post(sub(k, s))
                    assert unique and min(pi) >= 1-delta**2
                    assert all(sum(u for c, u in weights.items() if i in c
                                   and set(c) <= set(s)) <= delta**2 for i in s)
                    positive += 1
                    signed = square(m, lambda i, j: delta*k[s[i]][s[j]] if i == j else
                                    (-1)**(i+j)*k[s[i]][s[j]])
                    assert determinant(signed) != 0
                    minor += 1
                exact += 1
    print("NFG17–19、24", exact, "个子表，行列式递推", counts, "次，共同定价", positive, "个，带号满秩", minor)


def bridge_checks():
    steps = (((61, 1), (1, 51)), ((47, 1), (2, 64)), ((55, 1), (1, 61)), ((51, 2), (1, 49)))
    menus = (
        ([(0, 4), (0, 3), (1, 3), (1, 2)], 1),
        ([(0, 4), (0, 2), (2, 4), (0, 1), (1, 2), (2, 3), (3, 4)], 1),
        (list(combinations(range(5), 2)), 2))
    kernels = {}
    for a in range(4):
        m = steps[a]
        kernels[a, a+1] = m
        for b in range(a+2, 5):
            m = mm(m, steps[b-1])
            kernels[a, b] = m
    whole = kernels[0, 4]
    slots = tuple(product(range(2), repeat=3))
    cc = tuple(c for c in cycles(3) if 0 in c)
    families = (cc, tuple(c for c in cc if len(c) == 3),
                ((0, 1),), ((0, 2),))
    # The two 3-cycles must be protected together.
    assert len(families[1]) == 2
    @lru_cache(None)
    def ratios(j, x, y):
        k = square(3, lambda i, v: kernels[j][x[i]][y[v]])
        return tuple(cycle_value(k, c) for c in cc)
    trials = rows = strict = proof = crossed = 0
    for x, y in (((0, 1, 1), (0, 1, 1)), ((1, 0, 0), (1, 0, 0)),
                 ((0, 0, 1), (0, 1, 1))):
        num = prod(whole[i][j] for i, j in zip(x, y))
        endpoint = ratios((0, 4), x, y)
        fee = ((3, 5), (7, 11))
        coeff = tuple(cycle_value(square(3, lambda i, v: fee[x[i]][y[v]]), c) for c in cc)
        data, av = [], {j: [F(0)]*len(cc) for j in kernels}
        for states in product(slots, repeat=3):
            p = (x,)+states+(y,)
            prob = F(prod(steps[a][p[a][i]][p[a+1][i]] for i in range(3)
                          for a in range(4)), num)
            line = {j: ratios(j, p[j[0]], p[j[1]]) for j in kernels}
            data.append((prob, line))
            for j, row in line.items():
                for idx, val in enumerate(row):
                    av[j][idx] += prob*val
            trials += 1
        assert sum(w for w, _ in data) == 1
        assert all(tuple(vals) == endpoint for vals in av.values())
        for ix, (menu, omega) in enumerate(menus):
            def cross(s, t):
                return s[0] < t[0] < s[1] < t[1] or t[0] < s[0] < t[1] < s[1]
            families0 = subsets(len(menu))
            assert omega == max(len(a) for a in families0 if all(
                cross(menu[i], menu[j]) for i, j in combinations(a, 2)))
            for fam, factor, corrected in product(families, (1, 2), (False, True)):
                if corrected and ix:
                    continue
                w = [factor**len(c)*(coeff[i] if corrected else 1)
                     if c in fam else 0 for i, c in enumerate(cc)]
                @lru_cache(None)
                def value(vec):
                    return sum(u*v for u, v in zip(w, vec))
                r0 = value(endpoint)
                maxsum = [(prob, max(value(line[j]) for j in menu)) for prob, line in data]
                for t in (F(1, 2), F(1), F(7, 2), F(12)):
                    hit = sum(prob for prob, m in maxsum if m >= t)
                    bound = (1/t if corrected else 1+omega/t)*r0
                    assert hit <= bound
                    strict += int(0 < hit <= bound < 1)
                    crossed += int(ix == 2 and 0 < hit <= bound < 1)
                    rows += 1
        # Recover the exterior-conditional mean across every strict inclusion.
        for large, small in product(kernels, repeat=2):
            a, b = large
            if large == small or not (a <= small[0] and small[1] <= b):
                continue
            gr = {}
            for (w, line), states in zip(data, product(slots, repeat=3)):
                p = (x,)+states+(y,)
                group = p[:a+1]+p[b:]
                err = gr.setdefault(group, [F(0)]*len(cc))
                for t, (u, v) in enumerate(zip(line[large], line[small])):
                    err[t] += w*(u-v)
            assert all(not any(row) for row in gr.values())
            proof += len(gr)*len(cc)
    assert crossed and strict
    print("NFG15–16、20、29 三根桥", trials, "份，外侧条件平均", proof, "个，选段", rows,
          "项，非平凡界", strict, "项，含交叉段", crossed)


def generating():
    # Enumerate every cycle type from the permutation itself.
    trials = 0
    for n in range(1, 9):
        coeff = [0]*n
        for permutation in perms(n):
            seen = set()
            degree = 0
            for start in range(n):
                if start not in seen:
                    i = start
                    degree -= 1
                    while i not in seen:
                        seen.add(i)
                        degree += 1
                        i = permutation[i]
            coeff[degree] += 1
            trials += 1
        for x in (F(1, 9), F(2, 3), F(11, 5)):
            assert sum(k*x**j for j, k in enumerate(coeff)) == prod(1+j*x for j in range(n))
            assert sum(log(1+j*x) for j in range(n)) <= n*(n-1)*float(x)/2 + 1.e-10
    print("NFG29 逐排列核循环数", trials)


def greedy(x, y, h):
    left, right = set(range(len(x))), set(range(len(y)))
    result = {}
    for k in range(h, -1, -1):
        for label in range(1 << k):
            lx = sorted(i for i in left if x[i] >> (h-k) == label)
            ly = sorted(i for i in right if y[i] >> (h-k) == label)
            for i, j in zip(lx, ly):
                result[i] = j
                left.remove(i)
                right.remove(j)
    return result


def tree_checks():
    cases = labels = ok = 0
    h = 2
    def length(a, b):
        return h-(a ^ b).bit_length()
    for data in product(product(range(1 << h), repeat=2), repeat=3):
        x, y = zip(*data)
        found = greedy(x, y, h)
        assert sorted(found.values()) == list(range(3))
        for k in range(h):
            assert sum(length(x[i], y[j]) <= k for i, j in found.items()) <= sum(
                length(i, j) <= k for i, j in data)
        for row, (a, b) in enumerate(data):
            k = length(a, b)
            if k == h:
                continue
            others = [q for i, q in enumerate(data) if i != row]
            if any(a in pair or b in pair for pair in others):
                continue
            if any(((u >> (h-j)) == (leaf >> (h-j))) != ((v >> (h-j)) == (leaf >> (h-j)))
                   for u, v in others for leaf in (a, b) for j in range(k+1, h+1)):
                continue
            assert found[row] == row
            ok += 1
        cases += 1
    for H in (16, 17, 32, 64, 128, 512):
        n = 2**(H-5)
        partial = F(0)
        for k in range(H):
            p = F(2**k, 64*n*H)
            L = 2**(k+1)*p
            assert 0 < L <= F(n, 2)
            assert F(1, 2**k)*(partial+p) <= F(2, 64*n*H)
            assert partial+p <= 2*p
            assert p**2*n/(32*L) == F(1, 4096*H)
            partial += p
            labels += 1
        assert 0 < partial < F(1, 2*H)
        assert F(4*(n-1), 2**H)+F(4*H*(n-1), 64*n*H) <= F(1, 4)
    print("NFG32–33 二元树逐表", cases, "份，隔离搭档", ok, "项，临界矩精确平方", labels)


def price_example():
    rng = random.Random(22920261227)
    tests = hits = 0
    for m in (4, 8, 16, 32):
        n = m*m
        for _ in range(100):
            # A finite-grid diagnostic for the deterministic sorted-price argument.
            points = [(rng.randrange(n**5), rng.randrange(n**5)) for _ in range(n)]
            chosen = {}
            for x, y in points:
                if x*m//(n**5) == y*m//(n**5):
                    chosen[x*m//(n**5)] = (x, y)
            points = sorted(chosen.values())
            if not all(min(y2-y, x2-x) >= n**2 for (x, y), (x2, y2)
                       in zip(points, points[1:])):
                continue
            phi2 = [0]
            for (x, y), (x2, y2) in zip(points, points[1:]):
                phi2.append(phi2[-1]-(x2+x)*(y2-y))
            for i, (x, y) in enumerate(points):
                for j, (_, b) in enumerate(points):
                    assert 2*x*(b-y)+phi2[j]-phi2[i] <= -n**4*abs(j-i)
                    tests += 1
            hits += len(points)
    print("§7.1 错表有序子集", hits, "行，整数对数价格比较", tests)


def packing_checks():
    cases = retained = minors = 0
    for n, pairs, w, best in (
        (6, [(0, 1), (2, 3), (4, 5)], F(1), 3),
        (3, [(0, 1), (1, 2), (2, 0)], F(1, 2), 1),
        (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)], F(1, 2), 2)):
        tests = []
        for a, b in pairs:
            k = square(n, lambda i, j: F(1) if i == j or (i in (a, b) and j in (a, b))
                       else F(1, 32))
            assert k[a] == k[b]
            assert determinant(sub(k, tuple(i for i in range(n) if i != a))) != 0
            assert determinant(sub(k, (a, b))) == 0
            # Delta=1/2 makes this both a rank-one witness and a 2-cycle witness.
            assert cycle_value(k, (a, b)) >= F(1, 4)
            tests.append(k)
            minors += 2
        assert all(sum(w for pair in pairs if i in pair) <= 1 for i in range(n))
        fits = []
        for t in subsets(n):
            feasible = all(not set(pair) <= set(t) for pair in pairs)
            for k, pair in zip(tests, pairs):
                unit_prices = all(sum(k[i][j] for j in t if i != j) < k[i][i]/2 for i in t)
                assert unit_prices == (not set(pair) <= set(t))
            if feasible:
                assert len(t) <= n-w*len(pairs)
                fits.append(len(t))
                retained += 1
            cases += 1
        assert max(fits) == best
        assert n-w*len(pairs) < n-1
    print("NFG38–39 跨段合收子集", cases, "项，其中可留", retained, "项，核查子式", minors)


def projection_counterexample():
    tests = 0
    for m in (16, 25, 49, 64, 125, 2048, 65536):
        N, n = m*m, m**3
        eta = F(1, N**4)
        assert N/(1+(N-1)*eta) <= N and n == N*m
        assert (n-1)*eta < F(1, 2)
        kept = 1-2*(N-1)*eta-F(n-1, N**2)
        assert 0 < kept and kept**2*m > 9  # stronger than e/sqrt(m)
        tests += 1
    print("NFG40 错换投影的反例参数", tests, "项")


def advice_checks():
    n, z = 3, F(3, 2)
    xs, fam, orders = tuple(product(range(2), repeat=n)), subsets(n), perms(n)
    P = normalize(((5, 12), (16, 3)))
    L = likelihood(P)
    count = strict = 0
    groups = {(a, s): tuple(q for q in orders if all(q[i] == s[i] for i in range(n) if i not in a))
              for a in fam for s in orders}
    for noisy in (False, True):
        cap = sum(comb(n, m)*z**m/factorial(m) for m in range(n+1))
        fixed = {(use_all, a): F(0) for use_all in (False, True) for a in fam}
        top = [F(0), F(0)]
        for x, y in product(xs, repeat=2):
            wt = {s: prod(P[i][y[j]] for i, j in zip(x, s))/factorial(n) for s in orders}
            for r in range(2):
                channel = {s: (F(3, 4) if noisy else F(1)) if r == (s[0] == 0)
                           else (F(1, 4) if noisy else F(0)) for s in orders}
                guess = {s: 7 if r == (s[0] == 0) else 2 for s in orders}
                for s in orders:
                    if not channel[s]:
                        continue
                    best = [F(0), F(0)]
                    for a in fam:
                        pool = groups[a, s]
                        mass = wt[s]*channel[s]
                        p = F(guess[s], sum(guess[q] for q in pool))
                        ell = prod(L[x[i]][y[s[i]]] for i in a)
                        for use_all, group in enumerate((pool, orders)):
                            conditional = sum(wt[q]*channel[q] for q in group)/sum(wt[q] for q in group)
                            value = mass*p*conditional/channel[s]/ell
                            fixed[use_all, a] += value
                            best[use_all] = max(best[use_all], value*z**len(a))
                            count += 1
                    for j in range(2):
                        top[j] += best[j]
        for (_, a), value in fixed.items():
            target = F(1, factorial(len(a)))
            assert value <= target
            if noisy:
                assert value == target
            if value < target:
                strict += 1
        assert max(top) <= cap
    assert strict > 0
    print("NFG41–42 提示的整体与局部扣除", count, "项，缺支持的严格界", strict)


def mask_decode():
    n = 3
    tests = budget = 0
    for x, y in product(product(range(2), repeat=n), repeat=2):
        k = square(n, lambda i, j: F(1) if x[i] == y[j] else F(1, 20))
        for order in perms(n):
            possible = {}
            for i in range(n):
                if x[i] == y[order[i]]:
                    possible[x[i]] = i
            rows = tuple(sorted(possible.values()))
            cols = tuple(sorted(order[i] for i in rows))
            # The decoder only receives the two sets of slots and the score table.
            scores = {q: prod(k[i][j] for i, j in zip(rows, q)) for q in permutations(cols)}
            best = [q for q in scores if scores[q] == max(scores.values())]
            assert best == [tuple(order[i] for i in rows)]
            for reveal in (False, True):
                decoded = dict(zip(rows, best[0]))
                if reveal:
                    decoded.update({i: order[i] for i in range(n) if i not in rows})
                for i in decoded:
                    assert decoded[i] == order[i] and (len(decoded)-1)*F(1, 4*n) < F(1, 2)
                tests += 1
    for rate in (F(0), F(1, 3), F(4, 9), F(11, 12), F(1)):
        for b in range(26):
            d, unit = 7, 16
            theta = F(0) if rate == 1 or b < d else min(F(1), F(b-d, 1)/((1-rate)*unit))
            if b >= d:
                assert d+theta*(1-rate)*unit <= b
            assert rate+theta*(1-rate) == min(1, rate+F(max(0, b-d), unit))
            budget += 1
    print("NFG44 两份掩码及余项解码", tests, "次，预算比例", budget, "项")


def main():
    parser = ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("请启用 Python 断言")
    mask_checks()
    mirror_checks()
    price_checks()
    bridge_checks()
    generating()
    tree_checks()
    price_example()
    packing_checks()
    projection_counterexample()
    advice_checks()
    mask_decode()
    if args.lean:
        verify_lean()


if __name__ == "__main__":
    main()
