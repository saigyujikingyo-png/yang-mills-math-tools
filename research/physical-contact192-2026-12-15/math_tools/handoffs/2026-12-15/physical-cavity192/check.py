"""Exact, finite tests for physical-cavity192. No external data or production chains."""
import argparse
import math
import os
import re
import subprocess
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in p.parts for p in libs)
    path = HERE / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|set_option)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(set(names)) == len(names) == 65
    assert names == re.findall(r"^#print axioms (\w+)", src, re.M)
    run = subprocess.run(
        ["elan", "run", version, "lean", "-j1", "-DwarningAsError=true", str(path)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    deps = re.findall(r"'Cavity192\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    deps += [(n, "") for n in re.findall(
        r"'Cavity192\.(\w+)' does not depend on any axioms", run.stdout)]
    assert sorted(n for n, _ in deps) == sorted(names), run.stdout
    for n, val in deps:
        assert not val or set(val.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print("Lean", len(names), version, "single-threaded, warnings fatal, standard axioms only")


def geometry():
    # Rays are (r,u,v,s) on the normal axis. The transversal interval wraps if needed.
    shape = (16, 16, 3, 3)
    sites = tuple(product(*map(range, shape)))

    def nxt(z, h):
        return z[:h] + ((z[h]+1) % shape[h],) + z[h+1:]

    edge = {(z, h): (z, nxt(z, h)) for z in sites for h in range(4)}
    plaquettes = [((z, i), (nxt(z, i), j), (nxt(z, j), i), (z, j))
                  for z in sites for i, j in combinations(range(4), 2)]
    steps = corners = 0
    for origin, normal, transverse, cuts in product(
            ((0, 0), (13, 14)), (0, 1), (8, 10),
            ((0, 3, 9, 12), (1, 5, 7, 11), (0, 2, 10, 12))):
        r, u, v, s = cuts
        pos = {z: tuple((z[h]-origin[h]) % shape[h] for h in (normal, 1-normal))
               for z in sites}
        side = {e for e, (a, b) in edge.items()
                if pos[a][1] in (0, transverse) and pos[a][1] == pos[b][1]
                and max(pos[a][0], pos[b][0]) <= 12}
        walls = {}
        for t in cuts:
            raw = {e for e, (a, b) in edge.items()
                   if pos[a][0] == pos[b][0] == t and max(pos[a][1], pos[b][1]) <= transverse}
            assert len(raw & side) == 4*shape[2]*shape[3]
            corners += len(raw & side)
            walls[t] = raw-side
        rims = set().union(*walls.values())
        blocks = []
        for i, j in zip(cuts, cuts[1:]):
            closed = {z for z, (a, b) in pos.items() if i <= a <= j and b <= transverse}
            inside = {z for z, (a, b) in pos.items() if i < a < j and 0 < b < transverse}
            fill = {e for e, (a, b) in edge.items()
                    if a in closed and b in closed and (a in inside or b in inside)}
            assert not fill & (side | rims)
            blocks.append(fill)
            allowed = fill | side | walls[i] | walls[j]
            for face in plaquettes:
                if not fill.isdisjoint(face):
                    assert allowed.issuperset(face)
            steps += len(plaquettes)
        # Deleting the two endpoint pairs has left three disjoint interiors.
        assert not any(a & b for a, b in combinations(blocks, 2))
        outer = {z for z, (a, b) in pos.items() if r <= a <= s and b <= transverse}
        interior = {z for z, (a, b) in pos.items() if r < a < s and 0 < b < transverse}
        free = {e for e, (a, b) in edge.items()
                if a in outer and b in outer and (a in interior or b in interior)}
        assert free == set().union(*blocks) | walls[u] | walls[v]
        # Include faces meeting the free inner cuts, even if they avoid each filling.
        whole = free | walls[r] | walls[s] | side
        pieces = [block | walls[i] | walls[j] | side
                  for block, i, j in zip(blocks, cuts, cuts[1:])]
        for face in plaquettes:
            if not free.isdisjoint(face):
                assert whole.issuperset(face)
                assert any(piece.issuperset(face) for piece in pieces)
        steps += len(plaquettes)
    print("4D geometry", steps, "plaquette checks,", corners, "single corner assignments")


def marginal(law, key):
    out = defaultdict(F)
    for atom, prob in law.items():
        out[key(atom)] += prob
    return out


def normalize(weights):
    z = sum(weights.values())
    return {key: F(t, z) for key, t in weights.items()}


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def kproduct(kernels):
    out = kernels[0]
    for m in kernels[1:]:
        out = matmul(out, m)
    return out


def ratio(M, x, y, s, t):
    return F(M[x][y] * M[s][t], M[x][t] * M[s][y])


def diameter(M):
    return max(ratio(M, i, j, k, l) for i, k in product(range(len(M)), repeat=2)
               for j, l in product(range(len(M[0])), repeat=2))


def cavity_tables():
    rng = Random(90192)
    swap_count = bridge_count = 0
    states = (0, 1)
    # Both a clamped, open transfer and an actual periodic positive exterior.
    for ring, rep in product((True, False), range(9)):
        def positive():
            return [[rng.randint(1, 9)**2 for _ in states] for _ in states]

        A0, A1, D, B0, B1, H = [positive() for _ in range(6)]
        if not ring:
            H = [[(i+1)*(j+2) for j in states] for i in states]
        # Interior variables h,k are integrated in the two arms. The central label y is kept.
        L, R = positive(), positive()
        A, B = matmul(A0, A1), matmul(B0, B1)
        D = matmul(L, R)
        Z1 = kproduct([A, D, B])
        Z2 = kproduct([B, H, A])
        raw = {(r, h, u, y, v, k, s):
               H[s][r]*A0[r][h]*A1[h][u]*L[u][y]*R[y][v]*B0[v][k]*B1[k][s]
               for r, h, u, y, v, k, s in product(states, repeat=7)}
        Z = sum(raw.values())
        p = normalize(raw)
        O = marginal(p, lambda a: (a[0], a[6]))
        I = marginal(p, lambda a: (a[2], a[4]))
        P = marginal(p, lambda a: ((a[0], a[6]), (a[2], a[4])))
        rxy = {(o, i): w/(O[o]*I[i]) for (o, i), w in P.items()}
        rho = marginal(p, lambda a: a[3])
        true = marginal(p, lambda a: ((a[0], a[6]), a[3]))
        chk = defaultdict(F)
        for atom, prob in p.items():
            r, h, u, y, v, k, s = atom
            o, i = (r, s), (u, v)
            d = rxy[o, i]
            assert d == F(Z*A[r][u]*B[v][s], Z1[r][s]*Z2[v][u])
            # The new law draws i independently of o, then conditions on all new endpoints.
            new = (O[o]*I[i]*F(A0[r][h]*A1[h][u], A[r][u]) *
                   F(L[u][y]*R[y][v], D[u][v]) * F(B0[v][k]*B1[k][s], B[v][s]))
            assert new == prob/d
            chk[o] += prob*true[o, y]/O[o]/rho[y]/d
            bridge_count += 1
        assert chk == O
        cap = diameter(A)*diameter(B)
        for (x, y), (xp, yp) in product(P, repeat=2):
            s, t = x
            u, v = y
            h, k = xp
            a, b = yp
            J = ratio(A, s, u, h, a)*ratio(B, v, t, b, k)
            assert J <= cap and J == rxy[x, y]*rxy[xp, yp]/(rxy[x, yp]*rxy[xp, y])
            assert P[x, y]*P[xp, yp]/J == P[x, yp]*P[xp, y]
            swap_count += 1
        for (x, y) in P:
            assert sum(p*rxy[x, j] for (h, j), p in P.items()) == 1
            assert sum(p*rxy[h, y] for (h, j), p in P.items()) == 1
            assert sum(P[xp, yp]*P[x, yp]*P[xp, y]/(P[x, y]*P[xp, yp])
                       for xp, yp in P) == 1/rxy[x, y]
        # FCV24 before taking a tail. Use sqrt(d) = fourth_root(d**2).
        mean = sum(mass * upper_fourth(rxy[key]**2) for key, mass in P.items())
        assert mean**4 <= cap
        for cutoff in {F(1), F(3, 2), F(4), *rxy.values()}:
            high = sum(w for a, w in P.items() if rxy[a] >= cutoff)
            # p(high)^2 <= sqrt(cap)/cutoff, checked without any floating point.
            assert high**4 * cutoff**2 <= cap
    print("Exact open/ring bridges", bridge_count, "atoms,", swap_count, "full exchanges")


def one_sided():
    """FCV30 on both arms, including a nontrivial exterior left completely fixed."""
    rng = Random(30192)
    states = (0, 1)
    checks = swaps = 0
    for rep in range(12):
        # The first case is a uniform binary chain with 3:1 odds for staying put.
        def positive():
            return [[rng.randint(1, 9) for _ in states] for _ in states]

        if rep:
            A, L, R, B, H, F0 = [positive() for _ in range(6)]
        else:
            A = L = R = B = [[3, 1], [1, 3]]
            H = F0 = [[1, 1], [1, 1]]
        # o is retained exterior. The central edge y is part of the new filling.
        p = normalize({(o, r, u, y, v, s):
                       H[s][o]*F0[o][r]*A[r][u]*L[u][y]*R[y][v]*B[v][s]
                       for o, r, u, y, v, s in product(states, repeat=6)})
        for arm in (A, list(map(list, zip(*B)))):
            out = marginal(p, lambda a: (a[0], a[1], a[5]))
            out_y = marginal(p, lambda a: (a[0], a[1], a[5], a[3]))
            out_u = marginal(p, lambda a: (a[0], a[1], a[5], a[2]))
            out_v = marginal(p, lambda a: (a[0], a[1], a[5], a[4]))
            origin = marginal(p, lambda a: a[5])
            target = marginal(p, lambda a: (a[5], a[3]))
            given = marginal(p, lambda a: (a[5], a[2]))
            cut = marginal(p, lambda a: (a[5], a[1], a[2]))
            outer = marginal(p, lambda a: (a[5], a[1]))
            pin = marginal(p, lambda a: (a[2], a[4]))
            pin_y = marginal(p, lambda a: (a[2], a[4], a[3]))
            real, test, wrong = defaultdict(F), defaultdict(F), defaultdict(F)
            for (o, r, u, y, v, s), mass in p.items():
                e, ey = (o, r, s), (o, r, s, y)
                d = cut[s, r, u]*origin[s]/(outer[s, r]*given[s, u])
                # Draw u given s, then jointly v,y conditioned on u and the exterior.
                redraw = out[e]*given[s, u]/origin[s]*mass/out_u[o, r, s, u]
                assert redraw == mass/d
                real[ey] += redraw
                test[e] += redraw*(out_y[ey]/out[e])/(target[s, y]/origin[s])
                # Negative control: keep the former v, and fill only y.
                wrong[ey] += out_v[o, r, s, v]*given[s, u]/origin[s]*pin_y[u, v, y]/pin[u, v]
                checks += 1
            assert test == out
            for (o, r, s, y), mass in real.items():
                assert mass == out[o, r, s]*target[s, y]/origin[s]
            for s, r, u, rr, uu in product(states, repeat=5):
                assert (cut[s, r, u]*cut[s, rr, uu]/(cut[s, r, uu]*cut[s, rr, u])
                        == ratio(arm, r, u, rr, uu))
                swaps += 1
            if not rep:
                e = (0, 0, 0)
                assert real[e+(0,)]/out[e] == F(5, 8)
                assert wrong[e+(0,)]/out[e] == F(437, 680)
                assert sum(wrong[e+(y,)]/out[e]*(out_y[e+(y,)]/out[e]) /
                           (target[0, y]/origin[0]) for y in states) == F(1457, 1445)
            p = {(o, s, v, y, u, r): w for (o, r, u, y, v, s), w in p.items()}
    print("One-sided redraw", checks, "atoms,", swaps,
          "swaps, stale endpoint gives 437/680 instead of 5/8")


def upper_fourth(x, bits=36):
    # A rational upper enclosure. No numerical comparison of algebraic roots is needed.
    scale = 2**bits
    k = math.isqrt(math.isqrt((x.numerator*scale**4)//x.denominator))
    lo, hi = F(k, scale), F(k+1, scale)
    assert lo**4 <= x < hi**4
    return lo if lo**4 == x else hi


def quantile(p, eta):
    cdf = 0
    for x in sorted(p):
        cdf += p[x]
        if cdf >= eta:
            return x
    raise AssertionError("unnormalized companion")


def towers():
    binary = (0, 1)
    rng = Random(2192)
    identities = tails = partners = 0
    for k, rep in product((3, 4), range(4)):
        # Order: (common exterior, coarser exterior, m cuts from inner to outer, Y).
        def transition():
            return {a: normalize({b: rng.randint(1, 9)**3 for b in binary}) for a in binary}

        prior = normalize({b: rng.randint(1, 8) for b in binary})
        start = transition()
        steps = {(e, j): transition() for e, j in product(binary, range(k+1))}
        weights = normalize({pair: rng.randint(1, 7) for pair in combinations(range(k), 2)})
        p = {}
        for e, z, b, y in product(binary, binary, product(binary, repeat=k), binary):
            seq = (y,) + b + (z,)
            p[e, z, b, y] = prior[e]*start[e][z]*math.prod(
                steps[e, j][seq[j+1]][seq[j]] for j in range(k+1))
        assert min(p.values()) > 0 and sum(p.values()) == 1
        source = marginal(p, lambda atom: (atom[1], atom[-1]))
        pz = marginal(p, lambda atom: atom[1])
        for e in binary:
            P = {(z, b, y): value/prior[e] for (h, z, b, y), value in p.items() if e == h}
            assert sum(P.values()) == 1
            pb = marginal(P, lambda atom: atom[1])
            py = marginal(P, lambda atom: atom[2])
            single = [marginal(pb, lambda b: b[j]) for j in range(k)]
            pair = {a: marginal(pb, lambda b: (b[a[0]], b[a[1]])) for a in weights}
            def d(a, b, c):
                i, j = a
                return pair[a][b[i], c[j]]/(single[i][b[i]]*single[j][c[j]])
            # The external z need not give the posterior of the nearest conditioned pair.
            def witness(z, b, y):
                return source[z, y]/pz[z]/py[y]
            for a in weights:
                i, j = a
                actual = marginal(P, lambda v: (v[0], v[1][j:]))
                val = {v: mass*witness(*v)/d(a, v[1], v[1]) for v, mass in P.items()}
                assert marginal(val, lambda v: (v[0], v[1][j:])) == actual
                identities += len(actual)
            for size in range(2, k+1):
                for sub in combinations(range(k), size):
                    pp = marginal(pb, lambda b: tuple(b[j] for j in sub))
                    for b in pb:
                        assert (pp[tuple(b[j] for j in sub)] ==
                                math.prod(single[j][b[j]] for j in sub) *
                                math.prod(d(a, b, b) for a in zip(sub, sub[1:])))
                        tails += 1
            inv = {b: sum(w/d(a, b, b) for a, w in weights.items()) for b in pb}
            assert sum(mass*witness(*v)*inv[v[1]] for v, mass in P.items()) == 1
            threshold = F(21, 20)
            good = {v: prob for v, prob in P.items() if witness(*v) >= threshold}
            g = sum(good.values())
            eta = F(1, 50)
            if g < 2*eta:
                continue
            agree = marginal(good, lambda v: v[1])
            assert sum(prob*inv[b] for b, prob in agree.items()) <= 1/threshold
            for b in pb:
                hist = defaultdict(F)
                mean = F(0)
                for c, prob in pb.items():
                    cross = sum(w*upper_fourth(d(a, b, c)*d(a, c, b)/
                                               (d(a, b, b)*d(a, c, c)))
                                for a, w in weights.items())
                    hist[cross] += prob
                    mean += agree[c]*cross
                assert sum(hist.values()) == 1
                assert mean**4 <= inv[b]/threshold
                q = quantile(hist, eta)
                assert (eta*q)**4 <= inv[b]/threshold
                partners += 1
    assert partners
    print("Exact towers", identities, "exterior identities,", tails,
          "subsequence densities,", partners, "outward-rounded companion quantiles")


def slabs():
    rng = Random(3192)
    n = equal = 0
    for i in range(400):
        dims = tuple(rng.randint(2, 4) for _ in range(3))
        a, b = ([[rng.randint(1, 15)**2 for _ in range(q)] for _ in range(p)]
                for p, q in zip(dims, dims[1:]))
        if i % 4 == 0:
            u, v = rng.randint(1, 12), rng.randint(1, 12)
            a, b = [[u, 1], [1, u]], [[v, 1], [1, v]]
        A, B, C = diameter(a), diameter(b), diameter(matmul(a, b))
        # sqrt(C)(sqrt(A)+sqrt(B)) <= 1+sqrt(AB).
        assert 1 <= C <= min(A, B)
        left = 1+A*B-C*(A+B)
        right2 = 4*A*B*(C-1)**2
        assert left >= 0 and left**2 >= right2
        if i % 4 == 0:
            assert left**2 == right2
            equal += 1
        n += 1
    # An exact check of the independent strip argument including the small-sum event.
    moments = 0
    for m in range(1, 9):
        for cap in (F(1, 8), F(1, 4), F(2, 3), F(5, 4)):
            for _ in range(10):
                base = normalize({F(0): rng.randint(1, 5), F(1, 3): rng.randint(1, 5),
                                  F(1): rng.randint(1, 5)})
                p = {F(0): F(1)}
                for _ in range(m):
                    q = defaultdict(F)
                    for u, v in product(p, base):
                        q[u+v] += p[u]*base[v]
                    p = q
                mass = sum(w for x, w in p.items() if x <= cap)
                mean = sum(x*w for x, w in p.items())
                var = sum((x-mean)**2*w for x, w in p.items())
                assert var <= mean and mass*max(F(0), mean-cap)**2 <= var
                assert mean <= max(2*cap, 4/mass)
                moments += 1
    print("Slab contraction", n, "positive products,", equal,
          "sharp cases,", moments, "exact independent strip tests")


def graph_kernel(n, h):
    return [[h*(i == j)+(1-h)/n for j in range(n)] for i in range(n)]


def graph_heat():
    exact = paths = 0
    for n in (2, 3, 4, 7):
        keep = F(3, 4)
        eps = F(1, n**(n+3))
        hidden, visible = graph_kernel(n, keep), graph_kernel(n, eps/keep)
        total = graph_kernel(n, eps)
        assert matmul(visible, hidden) == matmul(hidden, visible) == total
        assert sum(total[x][x] for x in range(n)) == 1+(n-1)*eps
        assert diameter(hidden) == (1+3*n)**2
        assert max(abs(n*u-1) for row in total for u in row) < F(1, n**2)
        # A visible displacement mark followed by an independent residual heat step.
        for x, y in product(range(n), repeat=2):
            assert sum(visible[0][m]*hidden[(x+m) % n][y] for m in range(n)) == total[x][y]
            exact += 1
    for n, two in product((2, 3, 4), (False, True)):
        eps = F(1, n**(n+3))
        left, right = F(3, 4), F(3, 4) if two else eps
        K, H, G = graph_kernel(n, left), graph_kernel(n, right), graph_kernel(n, eps)
        K2, H2 = graph_kernel(n, left**2), graph_kernel(n, right**2)
        through = graph_kernel(n, (left*right)**2 * eps)
        # Use transported coordinates: r -> u -> y -> z -> v -> s.
        # Only the two outer two-step stretches may be marked.
        raw = {(r, u, y, z, v, s): K[r][u]*K[u][y]*G[y][z]*H[z][v]*H[v][s]/n
               for r, u, y, z, v, s in product(range(n), repeat=6)}
        assert sum(raw.values()) == 1
        inner = marginal(raw, lambda a: (a[2], a[3]))
        outer = marginal(raw, lambda a: (a[0], a[5]))
        pair = marginal(raw, lambda a: ((a[0], a[5]), (a[2], a[3])))
        center = marginal(raw, lambda a: (a[1], a[4]))
        cross = marginal(raw, lambda a: ((a[0], a[5]), (a[1], a[4])))
        assert all(inner[i, j] == G[i][j]/n for i, j in inner)
        assert all(center[i, j] == graph_kernel(n, left*eps*right)[i][j]/n
                   for i, j in center)
        for ((r, s), (y, z)), prob in pair.items():
            assert (prob/(inner[y, z]*outer[r, s]) ==
                    n*K2[r][y]*H2[z][s]/through[r][s])
        for (r, u, y, z, v, s) in raw:
            e = (r, s)
            h = 2 if two else 1
            if r == u == y and (not two or z == v == s):
                source = pair[e, (y, z)]/(inner[y, z]*outer[e])
                odds = cross[e, (u, v)]/(center[u, v]*outer[e])
                assert F(n**h, 10) <= source <= 4*n**h
                assert F(n**h, 10) <= odds <= 4*n**h
            paths += 1
        for r, u, j, k in product(range(n), repeat=4):
            if r != u and j != k:
                J = ratio(K, r, r, u, u)*ratio(H, j, j, k, k)
                assert (3*n)**(2*h) <= J <= (4*n)**(2*h)*4
    print("Graph heat", exact, "unconditioned entries,", paths, "marked trajectories")


def physics():
    x, y = (1/math.tanh(math.pi*s/32) for s in (1, 3))
    c = 4*x*y/(x+y)**2
    assert 0 < c**3 < c < 1
    assert F(4, 3)**3 == F(64, 27)
    for u, v in product((F(1), F(1, 3), F(2, 7)), repeat=2):
        p, q = 2, 3
        assert ((p*u+q*v)*(p*u**3+q*v**3)-(p*u**2+q*v**2)**2 ==
                p*q*u*v*(u-v)**2)
    assert 2-40*F(1, 20) == 0
    for n in (512, 1024, 4096):
        a, b, c0 = [2*n*math.asinh(math.sin(math.pi/(n*m))) for m in (1, 16, 256)]
        assert 2*math.pi > a > b > c0 and a > 6.28 and c0 < .025
        assert 4*math.sin(math.pi/n)**2*math.log(n) < .001
    assert 4*math.pi < 32 and abs(8*math.sin(math.pi/4)**2-4) < 1e-12
    print("Physical scales", round(c, 8), round(c**3, 8), "Maxwell, thermal, UV")


def docs():
    md = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{FCV(\d+)\}", md)
    assert tags == list(map(str, range(1, 35)))
    for l, r in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        assert md.count(l) == md.count(r), (l, md.count(l), md.count(r))
    for expr in re.findall(r"\\\[(.*?)\\\]", md, re.S):
        assert expr.count("{") == expr.count("}"), expr
        stack = []
        for tag, env in re.findall(r"\\(begin|end)\{([^}]+)\}", expr):
            if tag == "begin":
                stack.append(env)
            else:
                assert stack.pop() == env
        assert not stack
    for p in re.findall(r"\]\(([^)]+)\)", md):
        assert (HERE/p).is_file(), p
    print("README", len(tags), "ordered equations, delimiters and local links checked")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    geometry()
    cavity_tables()
    one_sided()
    towers()
    slabs()
    graph_heat()
    physics()
    docs()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()

