"""DFK224. Exact finite-algebra checks and a free dispersion control."""
from collections import Counter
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
RNG = Random(22420261227)
B = range(2)
D = range(4)
D2 = tuple(product(D, repeat=2))
B2 = tuple(product(B, repeat=2))


def lean():
    base = HERE.parents[3] / "VerifiedCore"
    v = (base / "lean-toolchain").read_text().strip()
    assert v == "leanprover/lean4:v4.32.0"
    libs = sorted((base / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((p / "Mathlib").is_dir() for p in libs)
    src = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|partial)\b", src)
    defs = re.findall(r"^theorem (\w+)", src, re.M)
    audits = re.findall(r"^#print axioms Forks224\.(\w+)", src, re.M)
    assert defs and len(defs) == len(set(defs)) and sorted(defs) == sorted(audits)
    result = subprocess.run(["elan", "run", v, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
                            cwd=HERE, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    print(result.stdout, end="")
    result.check_returncode()
    got = re.findall(r"'Forks224\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    got += [(s, "") for s in re.findall(r"'Forks224\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(s for s, _ in got) == sorted(defs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in got)
    print(v, len(got), "checked declarations")


def mm(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*b)) for row in a)


def gram():
    t = [[RNG.randrange(5) for _ in D] for _ in B]
    return tuple(tuple(sum(row[i]*row[j] for row in t) + 1 +
                       (RNG.randrange(2, 30) if i == j else 0) for j in D) for i in D)


def dsign(m, i, j, u, v):
    a = m[i][u]*m[j][v]
    b = m[i][v]*m[j][u]
    return (a > b) - (a < b)


def masked(m, left, right):
    def indices(i, trim):
        return (i & 2, (i & 2) + 1) if trim else (i,)
    return tuple(tuple(sum(F(m[u][v], (1 + left)*(1 + right))
                           for u in indices(i, left) for v in indices(j, right)) for j in D)
                 for i in D)


def averaged(m):
    return tuple(tuple(F(m[i][j]+m[i][j ^ 1], 2) for j in D) for i in D)


def kernel_checks():
    # In the center-commuting family even projection factors through every cut.
    def center():
        tmp = [RNG.randrange(1, 17) for _ in range(8)]
        return tuple(tuple(tmp[4*(i//2) + 2*(j//2) + ((i ^ j) & 1)] for j in D) for i in D)
    for _ in range(48):
        a, b, c = (center() for _ in range(3))
        root = mm(mm(a, b), c)
        assert averaged(root) == mm(mm(averaged(a), averaged(b)), averaged(c))
        assert masked(root, True, True) == averaged(root)
        C["center-compositions"] += 1

    # Real roots may be viewed in their given order. Compare with the wrong
    # implementation that takes the cross-ratio before integrating the ends.
    for turn in range(8):
        a, b, c = (gram() for _ in range(3))
        assert mm(a, b) != mm(b, a)
        root, bc = mm(mm(a, b), c), mm(b, c)
        ao, co = masked(a, True, False), masked(c, False, True)
        bo = mm(b, co)
        proj = masked(root, True, True)
        assert mm(ao, bo) == proj == mm(mm(ao, b), co)
        assert bo == masked(bc, False, True)
        C["masked-compositions"] += 1
        denom = sum(root[i][j]*root[k][m] for i, j, k, m in product(B, B, (2, 3), (2, 3)))
        assert denom == 16*proj[0][0]*proj[2][2]
        av = sum(F(root[i][m]*root[k][j], root[i][j]*root[k][m])
                 for i, j, k, m in product(B, B, (2, 3), (2, 3)))/16
        assert av != proj[0][2]*proj[2][0]/(proj[0][0]*proj[2][2])
        C["ratio-order-controls"] += 1
        if turn >= 3:
            continue
        # A pair of paths in a strictly positive model. Check every 3-cut
        # sign formula, including the zero minors in the discrete model.
        def signs(m):
            return {(x, y): dsign(m, *x, *y) for x, y in product(D2, repeat=2)}
        p, l, mid, r, z = map(signs, (proj, ao, b, co, bo))
        p0, l0, r0, z0 = map(signs, (root, a, c, bc))
        for x, y, v, w in product(D2, repeat=4):
            L = p[x, w]*l[x, y]*z[y, w]
            R = z[y, w]*mid[y, v]*r[v, w]
            T = p[x, w]*l[x, y]*mid[y, v]*r[v, w]
            assert L*R == T*z[y, w]**2
            if T < 0 and z[y, w]:
                assert (L < 0) != (R < 0)
                C["strict-ternary-forks"] += 1
            if p[x, w] == -1 and l[x, y]*mid[y, v]*r[v, w] == 1 and z[y, w]:
                if min(p0[x, w], l0[x, y], mid[y, v], r0[v, w], z0[y, w],
                       l[x, y], r[v, w]) == 1:
                    C["masked-only-forks"] += 1
            C["all-ordered-paths"] += 1
    assert C["masked-only-forks"] > 0


def information():
    # Full return is included in the true table and absent in the scorer.
    for _ in range(12):
        a, b, h = gram(), gram(), gram()
        m = mm(a, b)
        q = {(i, j): m[i][j]*h[i][j] for i, j in D2}
        n = sum(q.values())
        for keep in (1, 2):
            g = {(i, j): F(1 + ((2*i+j) % 4), 4) for i, j in D2}
            law, sub = Counter(), Counter()
            for (i, j), val in q.items():
                cell = i//keep, j//keep
                law[cell] += F(val, n)
                sub[cell] += F(val, n)*g[i, j]
            size = range(4//keep)
            mu = [sum(law[i, j] for j in size) for i in size]
            nu = [sum(law[i, j] for i in size) for j in size]
            likelihood = {(i, j): law[i, j]/(mu[i]*nu[j]) for i, j in law}
            score = masked(m, keep == 2, keep == 2)
            wrong = {((i, j), (k, v)): int(dsign(score, keep*i, keep*k, keep*j, keep*v) <= 0)
                     for (i, j), (k, v) in product(law, repeat=2)}
            rates = {e: sum(sub[z]*wrong[e, z] for z in sub) for e in sub}
            for b0 in (F(1, 3), F(4, 5), F(1), F(7, 5), F(2), F(10)):
                low = [e for e in sub if likelihood[e] <= b0]
                mass = sum((sub[e] for e in low), F(0))
                ww = sum((sub[e]*sub[z]*wrong[e, z] for e, z in product(low, repeat=2)), F(0))
                assert 2*b0*b0*ww >= mass**4
                C["weighted-rectangles"] += 1
                for t in (F(1, 10), F(1, 4), F(1, 2), F(1)):
                    thin = sum(sub[e] for e in low if rates[e] <= t)
                    assert thin**3 <= 2*b0*b0*t
                    C["opponent-lower-tails"] += 1
    # Information-density chain, before any averages.
    raw = {i: RNG.randrange(1, 211) for i in product(D, B, B)}
    den = sum(raw.values())
    for (i, j, k), mass in raw.items():
        def prob(x=None, y=None, z=None):
            return F(sum(v for (u, s, t), v in raw.items() if
                         x in (u, None) and y in (s, None) and z in (t, None)), den)
        pc = prob(z=k)
        lhs = F(mass, den)*pc/(prob(i, z=k)*prob(y=j, z=k))
        rhs = prob(i, j)/(prob(i)*prob(y=j))*F(mass, den)/(pc*prob(i, j))
        rhs /= (prob(i, z=k)/(prob(i)*pc))*(prob(y=j, z=k)/(prob(y=j)*pc))
        assert lhs == rhs
        C["information-chains"] += 1


def diagonal_split():
    # Four open gaps on a periodic finite transfer. Keep the measured arcs
    # unchanged. Normalize by a row-sum bound to make t a contraction.
    for _ in range(5):
        t = gram()
        z = sum(t[i][i] for i in D)
        t2 = mm(t, t)
        assert all(t[i][j]**2 <= t[i][i]*t[j][j] for i, j in D2)
        assert all(t2[i][j]**2 <= t2[i][i]*t2[j][j] for i, j in D2)
        for u, v, w, x in product(D, repeat=4):
            cycle = t[u][v]*t[v][w]*t[w][x]*t[x][u]
            direct = cycle**2
            sep = (t[u][u]*t[w][w])**2*(t[v][v]*t[x][x])**2
            assert direct <= sep
            C["diagonal-products"] += 1
        assert sum(prod(t[i][i] for i in (u, v, w, x))
                   for u, v, w, x in product(D, repeat=4)) == z**4
        cap = max(map(sum, t))
        # Twice the sum of the gaps' separated square roots on one measured
        # arc is bounded by the expression on the left via 2xy <= x² + y².
        assert sum(t[i][j]*(t[i][i]+t[j][j]) for i, j in D2) <= 2*cap*z
        total = 0
        for a, b, c, d, e, f, g, h in product(D, repeat=8):
            kept = t[a][b]*t[c][d]*t[e][f]*t[g][h]
            crossed = t[b][c]*t[d][e]*t[f][g]*t[h][a]
            split = (t[a][a]*t[b][b]*t[c][c]*t[d][d]*
                     t[e][e]*t[f][f]*t[g][g]*t[h][h])
            assert (kept*crossed)**2 <= kept**2*split
            total += kept*crossed
            C["eight-endpoint-gaps"] += 1
        t4 = mm(t2, t2)
        assert total == sum(t4[i][j]*t4[j][i] for i, j in D2)
    # Swap only the two central left labels, leaving the rest of that wall
    # alone. A raw two-variable diagonal need not survive the same move.
    for _ in range(3):
        core, rest = gram(), gram()
        d1, d2 = [RNG.randrange(1, 6) for _ in D], [RNG.randrange(1, 6) for _ in D]
        loose = gram()
        for x, u, y, v, a, b in product(D, repeat=6):
            uncut = core[x][a]*core[y][b]*rest[u][a]*rest[v][b]
            crossed = core[y][a]*core[x][b]*rest[u][a]*rest[v][b]
            r = F(core[x][b]*core[y][a], core[x][a]*core[y][b])
            old = (d1[x]*d2[u])*(d1[y]*d2[v])
            new = (d1[y]*d2[u])*(d1[x]*d2[v])
            assert old*uncut*r == new*crossed
            assert (x-y)*(a-b) == -(y-x)*(a-b)
            if loose[x][u]*loose[y][v] != loose[y][u]*loose[x][v]:
                C["raw-diagonal-changed"] += 1
            C["partial-end-swap"] += 1
    assert C["raw-diagonal-changed"]


Q = (1, -1, 2, -2, 3, -3, 4, -4)


def mul(x, y):
    i, j = abs(x), abs(y)
    sgn = 1 if x*y > 0 else -1
    if min(i, j) == 1:
        return sgn*i*j
    if i == j:
        return -sgn
    return sgn*(9-i-j)*(1 if (i, j) in ((2, 3), (3, 4), (4, 2)) else -1)


def inv(x):
    return x if abs(x) == 1 else -x


def loop(*args):
    y = 1
    for x in args:
        y = mul(y, x)
    return y


def realpart(x):
    return x if abs(x) == 1 else 0


def forest():
    # The same finite group is used on all four sides. No independence
    # assumption on the true missing coordinates is needed for the Haar sum.
    z = sum(F(4)**(realpart(x)-1) for x in Q)/8
    for _ in range(9):
        anchor, p, q, r, s, t, u = [RNG.choice(Q) for _ in range(7)]
        seen = set()
        total = 0
        for x, y, v in product(Q, repeat=3):
            triples = (loop(x, p, inv(anchor), q), loop(y, r, inv(x), s),
                       loop(v, t, inv(x), u))
            assert triples not in seen
            seen.add(triples)
            total += F(4)**(sum(map(realpart, triples))-3)
            C["forest-haar-tuples"] += 1
        assert len(seen) == 8**3 and total/8**3 == z**3
    for x, y, a, b in product(Q, repeat=4):
        goods = loop(x, a, inv(y), b)
        moved = loop(-x, a, inv(-y), b)
        assert moved == goods
        C["center-plaquettes"] += 1


def old_new():
    # A nonconstant, reflection-positive return on four whole-wall
    # coordinates. The core and missing coordinates are both binary.
    # All sums are unnormalized counting sums unless divided by 2 below.
    m = ((18, 3, 2, 5), (3, 11, 4, 1), (2, 4, 17, 2), (5, 1, 2, 13))
    def d(u, v):
        return 7 if (u ^ v) & 1 == 0 else 1
    def w(u):
        return F(1, 2) if u in (1, 2) else F(1)
    zm = F(5, 8)
    de = {(u, v): 5*w(u)*w(v)/zm for u, v in D2}
    drop = masked(m, True, True)
    assert sum(t*t for t in de.values()) == sum(d(i, j)**2 for i, j in D2)
    for a, ap in B2:
        old = [(2*a+x, 2*ap+y) for x, y in B2]
        assert sum(d(i, j)**2 for i, j in old) == 100
        assert sum(de[z]**2 for z in old)/4 == 25
        assert sum(d(i, j)*w(i)*w(j) for i, j in old)/4 <= zm*5
        for i, j in old:
            assert de[i, j]*zm/(w(i)*w(j)) == 5
            C["old-new-caps"] += 1
    roots = []
    total = 0
    for a, ap, b, bp in product(D, repeat=4):
        q = m[a][b]*m[ap][bp]*d(a, ap)*d(b, bp)
        roots.append((a, ap, b, bp, q))
        total += q
    # The projection is integrated inside each of the four arm factors.
    # Group the 65,536 pairs by all retained coordinates for an independent
    # calculation of the old and new sums.
    tm = {(u, v): F(drop[u][v]) for u, v in D2}
    lhs = old = new = 0
    counts = Counter()
    for u, v in product(roots, repeat=2):
        a, ap, b, bp, r = u
        c, cp, j, jp, t = v
        if a//2 == b//2:
            wpos = w(a)*w(b)*w(c)*w(j)
            wneg = w(ap)*w(bp)*w(cp)*w(jp)
            ratio = tm[a, j]*tm[c, b]/(m[a][b]*m[c][j])
            ratio2 = tm[ap, jp]*tm[cp, bp]/(m[ap][bp]*m[cp][jp])
            lhs += r*t*ratio*wpos
            old += r*t*ratio*ratio2*wpos*wneg
        if a//2 == j//2:
            weight = 1
            for x, y in ((a, ap), (b, bp), (c, cp), (j, jp)):
                weight *= de[x, y]/(d(x, y)*w(x)*w(y))
            new += r*t*weight*zm**8
        counts[(a//2, ap//2, b//2, bp//2, c//2, cp//2, j//2, jp//2)] += 1
        C["old-new-pairs"] += 1
    assert len(counts) == 256 and set(counts.values()) == {256}
    assert lhs*lhs < old*total*total and old < new
    # Removing all four return densities after the new cap is restored
    # leaves 5^4 times four independent sums of projected arm weights.
    test = sum(tm[2*i, 2*j]*tm[2*u, 2*v] for i, j, u, v in product(B, repeat=4) if i == v)
    test *= sum(tm[2*i, 2*j] for i, j in B2)**2
    test *= 5**4 * zm**4 * 2**8
    assert test == new
    C["independent-projection-sums"] += 1


def local_terms():
    # Exponential interpolation between two Wilson weights, with parameter
    # r=exp(s). Derivatives are evaluated from a Laurent polynomial and
    # independently via a posterior average of the local score.
    for _ in range(45):
        coeff = [{x: RNG.randrange(1, 17) for x in Q} for _ in B]
        u = RNG.choice(Q)
        face = [RNG.choice(Q) for _ in range(3)]
        v = realpart(loop(u, *face))
        terms = [(realpart(loop(x, *face))-v, x) for x in Q]
        pol = [{j: sum(co[x] for i, x in terms if i == j) for j in range(-2, 3)}
               for co in coeff]
        for r in map(F, (1, 2, 3, 5, 8, 13, 21)):
            z = [sum(c*r**i for i, c in p.items()) for p in pol]
            der = [sum(i*c*r**i for i, c in p.items()) for p in pol]
            posterior = [sum(i*co[x]*r**i for i, x in terms)/sum(co[x]*r**i for i, x in terms)
                         for co in coeff]
            delta = (der[0]*z[1]-der[1]*z[0])/(z[0]*z[1])
            assert delta == posterior[0]-posterior[1] and abs(delta) <= 4
            pp = z[0]/sum(z)
            assert pp*(1-pp)*delta == (der[0]*z[1]-der[1]*z[0])/sum(z)**2
            C["bounded-local-contrasts"] += 1
    # Exact clipping of the integral for a nonmonotone sequence of log odds.
    def clip(x):
        return max(F(0), min(F(1), x+2))
    for n in (2, 4, 9, 31):
        for _ in range(45):
            y = [F(-3)] + [F(RNG.randrange(-21, 7), 6) for _ in range(n)] + [F(1, 4)]
            signed = positive = span = 0
            for a, b in zip(y, y[1:]):
                width = max(F(0), min(-1, max(a, b))-max(-2, min(a, b)))
                val = width*((b > a)-(b < a))
                assert clip(b)-clip(a) == val and abs(b-a) <= 5
                signed += val
                positive += max(0, val)
                span += F(width, 4)
                C["clipped-steps"] += 1
            assert signed == 1 <= positive and span >= F(1, 4)
            C["crossing-paths"] += 1


def controls():
    for k in (16, 32, 128, 1024, 2048, 4096):
        A = 8*32*k*k
        for h in (1, 2, 3, k//2):
            n = 2*k
            missing_t = [t for t in range(n) if not (h <= t < n-h)]
            missing_yz = [t for t in range(1, n) if not (h <= t <= n-h)]
            q = A*(len(missing_t)+2*len(missing_yz))
            assert q == 2*A*(3*h-2)
            for u in (1, 2, 3):
                # Two crossing layers, each t-face normal to x, y, z.
                count = 2*A*(u+2*(u+1))
                assert count <= 6*(u+1)*A
                C["surface-counts"] += 1
        for L in (1, 17, 128, 4096):
            energy = 2*k*asinh(sin(pi/(k*L)))
            assert 0 < L*energy <= 2*pi+1e-12 and abs(L*energy-2*pi) < 25/(k*L)**2
            C["Maxwell-dispersions"] += 1
        assert 4*sin(pi/k)**2*log(k) < 1 and abs(8*sin(pi/4)**2-4) < 1e-13


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--lean"])
    kernel_checks()
    information()
    diagonal_split()
    forest()
    old_new()
    local_terms()
    controls()
    print(dict(C))
    if "--lean" in sys.argv:
        lean()

