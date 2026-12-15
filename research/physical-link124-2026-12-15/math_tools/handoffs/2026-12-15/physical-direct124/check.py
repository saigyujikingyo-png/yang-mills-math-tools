"""Finite independent checks for DR1–DR67. Run with python3 -I -B check.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import cos, gcd, isclose, log, sin
from pathlib import Path
from random import Random
import re

rng = Random(1242718)


def close(x, y, tol=2e-11):
    if not isclose(x, y, rel_tol=tol, abs_tol=tol):
        raise AssertionError((x, y))


def prop(weights):
    total = sum(weights.values())
    return {k: F(w, total) for k, w in weights.items()}


def marginal(p, key):
    out = defaultdict(F)
    for event, prob in p.items():
        out[key(*event)] += prob
    return dict(out)


def basis_and_trim():
    cases = 0
    for p in range(2, 41):
        for b in range(1, p):
            if gcd(b, p) != 1:
                continue
            a = pow(b, -1, p)
            j = (1 - a*b) // p
            # New columns j*T+a*Y and -b*T+p*Y in units t/p and y.
            assert j*p+a*b == 1
            assert (j*p+a*b, a) == (1, a) and -b*p+p*b == 0
            for x in (F(3), F(7, 2), F(4)):
                rho = (x/8)**2 + (x/32)**2
                y = x * F(101, 100)
                assert rho*y/x+x/(p*p*y) < 1
                assert 1-rho >= F(47, 64)
            cases += 1
        for _ in range(20):
            f = [F(rng.randrange(24), 23) for _ in range(p)]
            allf = sum(f)
            keep = [v if allf >= 2 else 0 for v in f]
            assert F(allf-sum(keep), p) <= F(2, p)
            assert all(y <= allf-x and y <= x for x, y in zip(f, keep))
    print("DR7,12,13   integral rebasing and orbit trimming", cases)


def words(n):
    return list(product(range(2), repeat=n))


def info(p):
    a = marginal(p, lambda x, y: x)
    b = marginal(p, lambda x, y: y)
    return {key: w / (a[key[0]] * b[key[1]]) for key, w in p.items()}


def entropy(p):
    return -sum(float(w)*log(w) for w in p.values())


def mi(p):
    r = info(p)
    return sum(float(w)*log(r[k]) for k, w in p.items())


def masks_and_entropy():
    states = words(3)
    p = prop({(x, y): rng.randrange(1, 100)
              for x, y in product(states, repeat=2)})
    u, v = marginal(p, lambda x, y: x), marginal(p, lambda x, y: y)
    r = info(p)
    cache = {}
    for i, j in product((1, 2, 3), repeat=2):
        cache[i, j] = info(marginal(p, lambda x, y: (x[:i], y[:j])))
    retained = marginal(p, lambda x, y: (x[:1], y[:1]))
    xi, ei, el = {}, F(0), 0.
    for (x, y), w in p.items():
        def rij(i, j):
            return cache[i, j][x[:i], y[:j]]

        xi[x, y] = u[x]*v[y]*rij(1, 1)
        likelihood = r[x, y] / rij(1, 1)
        assert w / xi[x, y] == likelihood
        el += float(w)*log(likelihood)
        lhs = F(1)
        for i in range(2, 4):
            lhs *= rij(i, 3)/rij(i-1, 3)
            lhs *= rij(3, i)/rij(3, i-1)
        cond = r[x, y]*rij(1, 1)/(rij(3, 1)*rij(1, 3))
        assert lhs == likelihood*cond
        ei += w / cond
    assert ei == sum(xi.values()) == 1
    close(el, mi(p)-mi(retained))
    # Total correlations bound the cost of joining separate time strips.
    strips = [marginal(p, lambda x, y: (x[i], y[i])) for i in range(3)]
    upper = sum(map(entropy, strips))-entropy(p)+sum(map(mi, strips))
    assert upper+1e-12 >= mi(p)
    # A shared bit, one message from each side. Under product inputs the
    # terminal transcript splits the two private histories exactly.
    leaves = defaultdict(lambda: defaultdict(F))
    for x, y in product(states, repeat=2):
        for seed, r1, r2 in product(range(2), repeat=3):
            msg = x[0] ^ r1 ^ seed
            reply = y[0] ^ r2 ^ msg
            out = ((x[0], x[1]^reply, r1), (y[0], y[1]^seed, r2))
            leaves[seed, msg, reply][out] += u[x]*v[y]/8
    for joint in leaves.values():
        assert set(info(prop(joint)).values()) == {1}
    assert len(leaves) == 8
    print("DR2,3,17,20,28   exact marginal and transcript tests", len(p))


def stopped_exchange():
    # Conditional observation of three noisy bits, one at a time.
    likelihood = (F(3, 5), F(4, 5), F(9, 10))
    p = {}
    for u in (0, 1):
        for y in words(3):
            w = F(1, 2)
            for bit, a in zip(y, likelihood):
                w *= a if bit == u else 1-a
            p[u, y] = w
    assert sum(p.values()) == 1
    lam = F(6, 5)
    ratios = []
    for j in range(3):
        edge = marginal(p, lambda u, y: (y[:j], u, y[j]))
        prev = marginal(p, lambda u, y: y[:j])
        r = {}
        for b in prev:
            table = {(u, v): edge[b, u, v]/prev[b]
                     for u, v in product(range(2), repeat=2)}
            rb = info(table)
            r.update({(b, u, v): d for (u, v), d in rb.items()})
            reverse, direct, joint = 0., 0., 0.
            for uv, w in table.items():
                direct += float(w)*log(rb[uv])
                reverse -= float(w/rb[uv])*log(rb[uv])
                swapmass = F()
                u, v = uv
                for (u1, v1), w1 in table.items():
                    d = (table[u, v]*table[u1, v1] /
                         (table[u, v1]*table[u1, v]))
                    swapmass += w*w1/d
                    joint += float(w*w1)*log(d)
                assert swapmass == w/rb[uv]
            close(joint, 2*(direct+reverse))
        ratios.append(r)
    hits = [F() for _ in range(3)]
    success = F()
    for (u, y), w in p.items():
        for j in range(3):
            b, v = y[:j], y[j]
            if ratios[j][b, u, v] < lam**2:
                continue
            hits[j] += w
            second = prop({(u1, y1): w1 for (u1, y1), w1 in p.items()
                           if y1[:j] == b})
            for (u1, y1), w1 in second.items():
                v1, r = y1[j], ratios[j]
                d = r[b, u, v]*r[b, u1, v1]/(r[b, u, v1]*r[b, u1, v])
                if d >= lam:
                    success += w*w1
            break
    assert sum(1 for v in hits if v) >= 2
    assert success >= (1-1/lam)*sum(hits) > 0
    print("DR29–31,39–41   sequential stopping and true swap", hits, success)


def matrix(m, n, bound=6):
    return [[F(rng.randrange(1, bound)) for _ in range(n)] for _ in range(m)]


def tr(a):
    return list(map(list, zip(*a)))


def mm(a, b):
    return [[sum(t*u for t, u in zip(x, y)) for y in tr(b)] for x in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def hs2(a):
    return sum(x*x for row in a for x in row)


def rank(a):
    rows = [row[:] for row in a]
    r = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(r, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        for i in range(r+1, len(rows)):
            ratio = rows[i][j]/rows[r][j]
            rows[i] = [x-ratio*y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def bridge_checks():
    fset = range(3)
    bits = range(2)
    full = words(2)
    k = [matrix(2, 2) for _ in fset]
    m = [mm(matrix(2, 1), matrix(1, 2)) for _ in fset]
    assert all(rank(t) == 1 for t in m)

    def combine(kernel):
        return [[sum(kernel[i][a][b]*kernel[i][c][d] for i in fset)
                 for b, d in full] for a, c in full]

    s0, s1 = combine(k), combine(m)
    short, short1, moment = F(), F(), F()
    for i, j in product(fset, repeat=2):
        for a, b, c, d in product(bits, repeat=4):
            w, dprod = F(1), F(1)
            fourth = F()
            for f, v, z in [(i, a, b), (i, c, d), (j, a, b), (j, c, d)]:
                ratio = m[f][v][z]/k[f][v][z]
                w *= k[f][v][z]
                dprod *= ratio
                fourth += ratio**4
            short += w
            short1 += w*dprod
            moment += w*fourth/4
    assert hs2(s0) == short and hs2(s1) == short1 <= moment
    # The long trace contains two substituted bridges, and two arbitrary
    # accepted arcs. Bound the latter using their Hilbert–Schmidt norms.
    arcs = matrix(4, 4), matrix(4, 4)
    value = trace(mm(mm(mm(s1, arcs[0]), s1), arcs[1]))
    assert value**2 <= short1**2*hs2(arcs[0])*hs2(arcs[1])
    # Conditional on the four fixed vertical wall records.
    vectors = words(4)
    terms = (0, 0, 2, 2)
    def mass(t, x, y):
        v = F(1)
        for a, b, f in zip(x, y, terms):
            v *= t[f][a][b]
        return v
    left, right = matrix(4, 16), matrix(16, 5)
    def pair(t):
        return mm(mm(left, [[mass(t, x, y) for y in vectors]
                              for x in vectors]), right)
    total, sub = pair(k), pair(m)
    assert rank(sub) == 1
    norm = sum(map(sum, total))
    for factor in (F(1), F(1, 5), F(1, 64), F(1, 1000)):
        p = {(i, j): total[i][j]/norm for i, j in product(range(4), range(5))}
        nu = {(i, j): sub[i][j]*factor/norm for i, j in p}
        for z in (1, 2, 7):
            px, py = marginal(p, lambda i, j: i), marginal(p, lambda i, j: j)
            nx, ny = marginal(nu, lambda i, j: i), marginal(nu, lambda i, j: j)
            kept = {(i, j) for i, j in p
                    if nx[i] <= z*px[i] and ny[j] <= z*py[j]}
            assert sum(p[k] for k in p.keys()-kept) <= 2*sum(nu.values())/z
            weighted = sum(nu[i, j]**2/(px[i]*py[j]) for i, j in kept)
            assert weighted <= z*z
    half = matrix(4, 4)
    half = mm(tr(half), half)
    proj = [[F(1, 4)]*4 for _ in range(4)]
    assert mm(proj, proj) == proj
    assert hs2(mm(mm(half, proj), half)) <= hs2(mm(half, half))
    print("DR45,46,48,54,55   double bridge closure and rank", short, short1)


def transport():
    test = 0
    for _ in range(12):
        costs = matrix(3, 3, 7)
        left = [0, 1, 2]+[rng.randrange(3) for _ in range(3)]
        right = [0, 1, 2]+[rng.randrange(3) for _ in range(3)]
        primal = min(sum(costs[a][b] for a, b in zip(left, order))
                     for order in set(permutations(right)))
        dual = -10**6
        for h, j in product(range(-7, 8), repeat=2):
            phi = (0, h, j)
            psi = [min(costs[a][b]-phi[a] for a in range(3)) for b in range(3)]
            score = sum(phi[a]+psi[b] for a, b in zip(left, right))
            dual = max(dual, score)
        assert primal == dual
        test += 1
    print("DR49–51   exact assignment and dual potentials", test)


def su2_check():
    # One internal SU(2) link X, boundary staples u(s), v(z), and (1,0).
    # Haar is the invariant measure on S^3. The resulting partition
    # function equals sum w^n/(n! (n+1)!), w=beta^2 |u+v+(1,0)|^2/4.
    beta, da, db = 1.3, .83, -1.29

    def local(s, z):
        a, b = -.31+da*s, 1.64+db*z
        x, y = 1+cos(a)+cos(b), sin(a)+sin(b)
        c = beta*beta/4
        w = c*(x*x+y*y)
        ws = 2*c*da*(-x*sin(a)+y*cos(a))
        wz = 2*c*db*(-x*sin(b)+y*cos(b))
        wsz = 2*c*da*db*cos(a-b)
        term, zeroth, fst, snd = 1., 1., 0., 0.
        for n in range(1, 35):
            term *= w/(n*(n+1))
            zeroth += term
            fst += n*term/w
            snd += n*(n-1)*term/(w*w)
        deriv = fst/zeroth
        return log(zeroth), (snd/zeroth-deriv**2)*ws*wz+deriv*wsz

    exact = sum((-1)**(a+b)*local(a, b)[0] for a, b in words(2))
    def integ(n):
        def weight(k):
            return 1 if k in (0, n) else 4 if k % 2 else 2
        return sum(weight(i)*weight(j)*local(i/n, j/n)[1]
                   for i, j in product(range(n+1), repeat=2))/(9*n*n)

    result = (16*integ(32)-integ(16))/15
    close(exact, result, 2e-9)
    assert abs(exact) > 1e-3
    print("DR32,52   SU(2) mixed action response", f"{exact:.11g}", f"{result:.11g}")


def parity():
    n, q, noise = 3, 4, F(1, 11)
    states = list(product(range(q), repeat=n))
    p = {(x, y): (noise+(1-noise)*q*((sum(x)-sum(y)) % q == 0))/q**(2*n)
         for x, y in product(states, repeat=2)}
    assert sum(p.values()) == 1
    assert all(p[x, y] == p[x, y[1:]+y[:1]] for x, y in p)
    for i in range(n):
        dropped = marginal(p, lambda x, y: (x[:i]+x[i+1:], y))
        assert set(info(dropped).values()) == {1}
    assert len(set(info(p).values())) == 2
    print("DR57   strict parity law", len(p))


def midpoint():
    # A conditioned slab. The common end data (a,b) are binary here.
    # The two exterior arcs couple to u and z, four independent bridges
    # have hidden midpoint bits x. Conditional on x the arcs are separate.
    inner = [matrix(2, 2) for _ in range(4)]
    outer = [matrix(2, 2) for _ in range(4)]
    u0, z0 = matrix(2, 2), matrix(2, 2)
    raw = {}
    for u, a, b, z in words(4):
        for x in words(4):
            w = u0[u][a]*z0[b][z]
            for i in range(4):
                w *= inner[i][a][x[i]]*outer[i][x[i]][b]
            raw[u, a, x, b, z] = w
    p = prop(raw)
    pxz = marginal(p, lambda u, a, x, b, z: (x, z))
    puz = marginal(p, lambda u, a, x, b, z: (u, z))
    px = marginal(p, lambda u, a, x, b, z: x)
    pz = marginal(p, lambda u, a, x, b, z: z)
    rxz, ruz = info(pxz), info(puz)
    proj = defaultdict(F)
    checks = [F(), F()]
    for (u, a, x, b, z), prob in p.items():
        proj[u, z] += prob/rxz[x, z]
        posterior = F(1)
        for i, v in enumerate(x):
            def kernel(s):
                return inner[i][a][s]*outer[i][s][b]
            posterior *= kernel(v)/(kernel(0)+kernel(1))
        ref = F(1, 16)
        r1 = posterior*pz[z]/pxz[x, z]
        r2 = px[x]/ref
        assert posterior/ref == rxz[x, z]*r1*r2
        checks[0] += prob/r1
        checks[1] += prob/r2
    assert checks == [1, 1]
    assert all(proj[k] == puz[k]/ruz[k] for k in puz)
    print("DR62,63   four conditional midpoint laws", len(raw))


def local_reports():
    # One orbit of the reported vertical wall. Its hidden sign has
    # sixteen values. On horizontal reports two and four signs remain.
    raw = {(f, x, y, sx, sy): rng.randrange(1, 30)
           for f, x, y, sx, sy in product(range(16), range(2), range(2),
                                         range(2), range(4))}
    p = prop(raw)
    coarse = marginal(p, lambda f, x, y, sx, sy: (x, y))
    cx = marginal(coarse, lambda x, y: x)
    cy = marginal(coarse, lambda x, y: y)
    cinfo = info(coarse)
    pf = marginal(p, lambda f, x, y, sx, sy: f)
    for f in pf:
        fine = {((x, sx), (y, sy)): prob/pf[f]
                for (ff, x, y, sx, sy), prob in p.items() if ff == f}
        mid = marginal(fine, lambda a, b: (a[0], b[0]))
        fx = marginal(fine, lambda a, b: a)
        fy = marginal(fine, lambda a, b: b)
        mx = marginal(mid, lambda x, y: x)
        my = marginal(mid, lambda x, y: y)
        fi, mi0 = info(fine), info(mid)
        for a, b in fine:
            x, y = a[0], b[0]
            assert fi[a, b]/mi0[x, y] <= 8*(mx[x]/2/fx[a])*(my[y]/4/fy[b])
            assert mi0[x, y]/cinfo[x, y] <= cx[x]*cy[y]/(pf[f]*mx[x]*my[y])
    print("DR65–67   finite hidden signs", len(p))


def page():
    path = Path(__file__).with_name("README.md")
    doc = path.read_text(encoding="utf-8")
    tags = [int(n) for n in re.findall(r"\\tag\{DR(\d+)\}", doc)]
    assert tags == list(range(1, 68)), tags
    for name in re.findall(r"\]\(([^)]+)\)", doc):
        assert (path.parent / name.split("#", 1)[0]).is_file(), name
    assert doc.count(r"\(") == doc.count(r"\)")
    displays = doc.replace("\\\\", "")
    assert displays.count(r"\[") == displays.count(r"\]")
    assert all(c.isprintable() or c in "\t\n\u3000" for c in doc)
    print("README   DR1–67, links, math delimiters")


if __name__ == "__main__":
    page()
    basis_and_trim()
    masks_and_entropy()
    stopped_exchange()
    bridge_checks()
    transport()
    su2_check()
    parity()
    midpoint()
    local_reports()
    print("All finite checks passed")
