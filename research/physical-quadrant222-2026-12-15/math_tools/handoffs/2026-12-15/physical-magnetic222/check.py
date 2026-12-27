"""NM222. Exact, deterministic certificates. No production configurations."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod
import os
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def lean_audit():
    core = ROOT.parents[3] / "VerifiedCore"
    assert (core / "lean-toolchain").read_text().strip() == "leanprover/lean4:v4.32.0"
    toolchain = Path(os.environ.get("ELAN_HOME", str(Path.home() / ".elan")))
    lean = toolchain / "toolchains/leanprover--lean4---v4.32.0/bin/lean"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert lean.is_file() and any("mathlib" in str(p) for p in libs)
    source = (ROOT / "Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", source, re.M)
    prints = re.findall(r"^#print axioms Magnetic222\.(\w+)$", source, re.M)
    assert names == prints and len(names) == len(set(names)) == 64
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide|run_tac)\b", source)
    env = {"HOME": str(Path.home()), "LANG": "C.UTF-8",
           "LEAN_PATH": os.pathsep.join(map(str, libs))}

    def run(*args):
        result = subprocess.run([str(lean), *args], cwd=ROOT, env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        print(result.stdout, end="")
        result.check_returncode()
        return result.stdout
    assert "version 4.32.0" in run("--version")
    log = run("-j2", "-DwarningAsError=true", "Audit.lean")
    assert not re.search(r"\b(warning|error):", log)
    seen = re.findall(r"'Magnetic222\.(\w+)' depends on axioms: \[([^\]]+)\]", log)
    seen += [(x, "") for x in re.findall(
        r"'Magnetic222\.(\w+)' does not depend on any axioms", log)]
    assert sorted(x for x, _ in seen) == sorted(names)
    for name, desc in seen:
        assert not desc or set(desc.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, desc)
    print("Lean checked by declaration", len(seen))


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def mul(q, r):
    w, x, y, z = q
    a, b, c, d = r
    return (w*a-x*b-y*c-z*d, w*b+x*a+y*d-z*c,
            w*c+y*a+z*b-x*d, w*d+z*a+x*c-y*b)


def inv(q):
    w, x, y, z = q
    return w, -x, -y, -z


def neg(q):
    return tuple(-x for x in q)


G = tuple(tuple(s*int(i == j) for i in range(4))
          for j in range(4) for s in (1, -1))
ONE, I, J = G[0], G[2], G[4]


def sandwich(g, u, h):
    return mul(mul(g, u), inv(h))


def geometry():
    # Counts at k=3, with smaller transverse periods.
    k, ny, nz = 3, 8, 12
    m, ell = ny*nz, 2*k
    periods = (2*ell, 2*ell, ny, nz)

    def shift(v, i):
        w = list(v)
        w[i] = (w[i]+1) % periods[i]
        return tuple(w)

    def face(v, i, j):
        return frozenset(((v, i), (shift(v, i), j),
                          (shift(v, j), i), (v, j)))

    around = defaultdict(set)
    touched = set()
    count = raw = active = 0
    for v in product(*(range(a) for a in periods)):
        t, x, y, z = v
        for i, j in combinations(range(4), 2):
            p = face(v, i, j)
            assert len(p) == 4
            for e in p:
                around[e].update(p-{e})
            count += 1
        if x == 2 and t % 2 and z % 2 == 0 and y % 2 == 0:
            p = face(v, 2, 3)
            assert touched.isdisjoint(p)
            touched.update(p)
        if x == 2:
            raw += 1 + 2*int(t % ell != 0)
            active += int(t % ell == ell-1) + 2*int(t % ell != 0)
    assert set(map(len, around.values())) == {18}
    assert len(touched) == 4*2*k*(m//4)
    assert raw == (6*ell-4)*m and active == (4*ell-2)*m
    print("Geometry, faces, links, 18-neighbor tests, raw and retained",
          count, len(around), sum(map(len, around.values())), raw, active)


def frames():
    # Two oriented square loops with one common vertex and no common edge.
    # Deleting each chord leaves a rooted tree.
    tree = ((0, 1), (1, 2), (2, 3), (0, 4), (4, 5), (5, 6))
    chords = ((3, 0), (6, 0))
    checked = 0
    for i, j in product(G, repeat=2):
        p = [mul(i, G[(a*a+3*a+2) % 8]) for a in range(7)]
        u = {e: ONE for e in tree}
        u[chords[0]], u[chords[1]] = I, j
        d = {(v, w): sandwich(p[v], u[v, w], p[w]) for v, w in tree+chords}
        answers = []
        for root in G:
            rec = {0: root}
            for v, w in tree:
                rec[w] = mul(mul(inv(d[v, w]), rec[v]), u[v, w])
            if all(sandwich(rec[v], u[v, w], rec[w]) == d[v, w] for v, w in chords):
                answers.append(tuple(rec[v] for v in range(7)))
            checked += 1
        if mul(I, j) != mul(j, I):
            assert set(answers) == {tuple(p), tuple(map(neg, p))}
        else:
            assert len(answers) == 4
    # Free vertex average on a length-three boundary-to-boundary staple.
    assert mul(I, J) != mul(J, I)
    for p, q, r in product(G, repeat=3):
        target = mul(mul(p, q), r)
        rows = [(mul(p, inv(g)), sandwich(g, q, h), mul(h, r))
                for g, h in product(G, repeat=2)]
        assert all(mul(mul(a, b), c) == target for a, b, c in rows)
        for i, j in combinations(range(3), 2):
            assert len({(row[i], row[j]) for row in rows}) == 64
    print("Two-chord root tests, ordered staple changes", checked, 8**5)


def wilson(u, w):
    # exp(beta*(dot-1)) at beta=log 2, multiplied by four, for Q8.
    return 2**(1+dot(u, w))


@lru_cache(maxsize=None)
def marked(u, w):
    # Start with one parent cube, then orthants, then children isolating Q8.
    # Includes a deliberately coarser root to exercise the min-increment sum.
    seen = 0
    result = {}
    for depth in (-1, 0, 1):
        def cell(v):
            if depth == -1:
                return ()
            unit = 1 << depth
            return tuple(min(2*unit-1, (x+1)*unit) for x in v)

        address = cell(u)
        level = min(wilson(z, w) for z in G if cell(z) == address)
        assert level >= seen
        if level > seen:
            result[depth, address] = level-seen
        seen = level
    assert sum(result.values()) == wilson(u, w) == seen
    return result


def finite_cut():
    # A t=0,1,2 two-column strip. First and last longitudinal steps,
    # one interior transverse edge, fixed endpoint connectors.
    left = [(x, mul(I, x), mul(x, J)) for x in G]
    right = [(mul(J, x), mul(x, I), inv(x)) for x in G]
    # Include states sharing the first transverse value to test sharing of codes.
    left[3] = (left[2][0], left[2][1], neg(left[2][2]))
    right[5] = (right[4][0], neg(right[4][1]), right[4][2])
    marks = defaultdict(Counter)
    k = Counter()
    num = 0
    for i, j in product(range(8), repeat=2):
        u, v = left[i], right[j]
        for g, h in product(G, repeat=2):
            # Both fixed endpoints enter the first and final t-plaquettes.
            prefix = wilson(ONE, sandwich(I, ONE, g))*wilson(ONE, sandwich(J, ONE, h))
            w = (sandwich(g, v[0], h), sandwich(g, v[1], J), sandwich(h, v[2], I))
            price = prefix*prod(wilson(a, b) for a, b in zip(u, w, strict=True))
            k[i, j] += price
            pieces = tuple(marked(a, b) for a, b in zip(u, w, strict=True))
            for z in product(*pieces):
                marks[z][i, j] += prefix*prod(pieces[t][z[t]] for t in range(3))
                num += 1
    assert all(sum(x[i, j] for x in marks.values()) == k[i, j]
               for i, j in product(range(8), repeat=2))
    minors = 0
    for z, matrix in marks.items():
        i0, j0 = next(iter(matrix))
        for i, j in product(range(8), repeat=2):
            assert matrix[i, j]*matrix[i0, j0] == matrix[i, j0]*matrix[i0, j]
            minors += 1
    assert any(k[i, j]*k[0, 0] != k[i, 0]*k[0, j] for i, j in k)
    print("Q8 cut expansions, nonempty labels, anchored minors", num, len(marks), minors)
    return k, marks


def return_test(k, marks):
    # A folded finite integral, with a nonconstant ordinary positive Gram return.
    R = range(8)
    H = {(i, j): wilson(G[i], G[j]) for i, j in product(R, repeat=2)}
    back = {(i, j): sum(H[i, t]*H[t, j] for t in R) for i, j in H}
    c2 = back[0, 0]
    assert {back[i, i] for i in R} == {c2} and min(back.values()) < c2
    assert all(back[i, j] <= c2 for i, j in H)
    # The central factor is intentionally directed.
    middle = {(i, j): 1+(i*3+j*5+i*j) % 13 for i, j in H}
    to_right = {(i, j): sum(middle[i, t]*k[j, t] for t in R) for i, j in H}
    total = bound = 0
    test_count = 0
    for M in marks.values():
        cut = {(i, j): sum(M[i, t]*to_right[t, j] for t in R) for i, j in H}
        exact = {(i, j): cut[i, j]*back[i, j] for i, j in H}
        assert all(exact[i, j] <= c2*cut[i, j] for i, j in H)
        i0, j0 = next(e for e in H if cut[e])
        for i, j in H:
            assert cut[i, j]*cut[i0, j0] == cut[i, j0]*cut[i0, j]
            test_count += 1
        total += sum(exact.values())
        bound += c2*sum(cut.values())
    ref = {(i, j): sum(k[i, t]*to_right[t, j] for t in R) for i, j in H}
    assert total == sum(ref[e]*back[e] for e in H)
    assert bound == c2*sum(ref.values()) > total
    print("Return majorants and minors, total mass ratio", test_count, F(bound, total))


def selector_test():
    # Two binary columns contain different signals. Only one index is the true
    # one and selecting it must reproduce the correct law slot by slot.
    data = Counter()
    bits = tuple(product((0, 1), repeat=2))
    for i, j in product((0, 1), repeat=2):
        for a, b in product(bits, repeat=2):
            weight = (1+2*i+3*j+7*(i == j))*(2+3*(a[i] == b[j]))
            data[a, b, i, j] = weight*(1+a[1-i])*(3-b[1-j])
    norm = sum(data.values())
    table = Counter()
    raw = Counter()
    li, ri, left, right, selected = (Counter() for _ in range(5))
    for (a, b, i, j), x in data.items():
        table[a, b] += x
        li[a, i] += x
        ri[b, j] += x
        left[a] += x
        right[b] += x
        selected[a[i], b[j]] += x
    for i, j, s, t in product((0, 1), repeat=4):
        raw[s, t] += 15*(1+2*i+3*j+7*(i == j))*(2+3*(s == t))
    assert raw == selected
    for (a, b, i, j), x in data.items():
        complete = F(x*norm, li[a, i]*ri[b, j])
        quoted = F(table[a, b]*norm, left[a]*right[b])
        assert complete <= quoted*F(left[a], li[a, i])*F(right[b], ri[b, j])
    for tau in range(1, 31):
        bad = sum(x for (a, i), x in li.items() if 2*tau*x < left[a])
        assert tau*bad <= norm
    print("Selector entries and surprise thresholds", len(data), 30)



def parity(pi):
    return (-1)**sum(pi[i] > pi[j] for i, j in combinations(range(len(pi)), 2))


def determinant(table):
    return sum(parity(pi)*prod(table[i][j] for i, j in enumerate(pi))
               for pi in permutations(range(len(table))))


def relative_rows():
    masks = vanished = active = 0
    delta = F(1, 11)
    for n in range(2, 6):
        slots = range(n)
        signs = tuple((p, parity(p)) for p in permutations(slots))

        def alt(matrix):
            return sum(sign*prod(matrix[i][j] for i, j in enumerate(p))
                       for p, sign in signs)

        for r in range(1, n):
            for seed in range(5):
                base = [[sum((i+1)**a*(1+(j+seed+1)**a) for a in range(r))
                         for j in slots] for i in slots]
                approx = [[12*z for z in row] for row in base]
                diff = [[base[i][j]*(((i+1)*(j+2)+i+2*seed+int(i == j)) % 3-1)
                         for j in slots] for i in slots]
                price = [[approx[i][j]+diff[i][j] for j in slots] for i in slots]
                assert all(11*abs(diff[i][j]) <= price[i][j]
                           for i, j in product(slots, repeat=2))
                per = sum(prod(price[i][j] for i, j in enumerate(p)) for p, _ in signs)
                rhs = sum(comb(n, j)*(1+delta)**j*delta**(n-j) for j in range(r+1))
                check = 0
                for mask in range(1 << n):
                    j = mask.bit_count()
                    term = alt([approx[i] if (mask >> i) & 1 else diff[i] for i in slots])
                    if j > r:
                        assert not term
                        vanished += 1
                    else:
                        assert abs(term) <= per*(1+delta)**j*delta**(n-j)
                    check += term
                    masks += 1
                assert check == alt(price)
                assert F(abs(check), per) <= rhs <= 2**n*(1+delta)**r*delta**(n-r)
                active += bool(check)
    assert active
    for A, t0, t in product(map(F, range(1, 8)), repeat=3):
        lam, xi = 4*A/t0**3, 3*A/t0**4
        assert 256*A*xi**3 == 27*lam**4
        assert A/t**3+t*xi >= lam
        assert (A/t**3+t*xi == lam) == (t == t0)
    print("Relative row masks, rank zeros, nonzero determinants, saddle checks",
          masks, vanished, active, 7**3)


def interpolation():
    tests = 0
    for h, m in product(range(2, 9), range(1, 14)):
        rho = F(1, 1 << h)
        nodes = [rho*(1+F(j+1, m+1)) for j in range(m)]
        coeff = [prod(y/(y-x) for y in nodes if y != x) for x in nodes]
        assert sum(map(abs, coeff)) <= F((16*m)**(m-1), factorial(m-1))
        assert 2*rho/(4-2*rho) <= rho
        for j in range(m+1):
            err = int(j == 0)-sum(a*x**j for a, x in zip(coeff, nodes, strict=True))
            assert err == (prod(-x for x in nodes) if j == m else 0)
            tests += 1
    print("Radial interpolation, exact moments including first remainder", tests)


def elementary_symmetric_check(mat, lower):
    # Check by Sylvester that the smallest eigenvalue strictly exceeds lower.
    assert all(mat[i][j] == mat[j][i]
               for i, j in product(range(len(mat)), repeat=2))
    for k in range(1, len(mat)+1):
        sub = [[mat[i][j]-lower*(i == j) for j in range(k)] for i in range(k)]
        assert determinant(sub) > 0


def factorial_bound():
    # The positive recursion majorizing each normalized cumulant in NM61.
    bound = []
    for p in range(81):
        b = F(1, factorial(p))+sum(t/factorial(p-j) for j, t in enumerate(bound))
        assert b <= 2*4**p
        bound.append(b)
    print("Normalized power-series majorants", len(bound))


def exterior_bound():
    # A selfadjoint positive transfer in a four point space, with distinct
    # positive diagonal fields between steps. All minors are checked.
    space = range(4)
    tau = (F(1), F(1, 4), F(1, 8), F(1, 16))
    chars = [[(-1)**((x & i).bit_count()) for x in space] for i in space]
    transfer = [[sum(tau[i]*chars[i][x]*chars[i][y] for i in space)/4
                 for y in space] for x in space]
    count = 0
    for g in range(3, 7):
        matrix = transfer
        amplitude = 1
        for i in range(g-1):
            field = [F(2+((3+x)*(1+i)+x) % 5, 4) for x in space]
            amplitude *= max(field)
            matrix = [[sum(matrix[x][j]*field[j]*transfer[j][y] for j in space)
                       for y in space] for x in space]
        assert any(matrix[i][j] != matrix[j][i] for i, j in product(space, repeat=2))
        lo = min(map(min, matrix))
        assert lo > 0
        for n in range(1, 5):
            for I, J in product(combinations(space, n), repeat=2):
                sub = [[matrix[x][y] for y in J] for x in I]
                per = sum(prod(sub[i][j] for i, j in enumerate(p))
                          for p in permutations(range(n)))
                bound = amplitude**n*prod(tau[:n])**g
                assert abs(determinant(sub)) <= bound
                assert abs(determinant(sub))/per <= bound/(factorial(n)*lo**n)
                count += 1
    print("Ordered positive products, all nonempty minors", count)


def cardinal_letters():
    # Three sign bits. The last bit is the unobservable center.
    # The first four eigenfunctions are even, the other four odd.
    n, size = 4, 8
    slots, walls = range(n), range(size)
    chi = [[(-1)**((i & x).bit_count()) for x in walls] for i in walls]
    eigen = [F(1)]+[F(1, 2**(j+1)) for j in range(1, size)]
    d = [1+F(20, 97)*sum(chi[j][x] for j in (1, 2, 3))
         +F(chi[4][x], 7)+F(chi[6][x], 13) for x in walls]
    assert min(d) > 0 and any(d[x] != d[x ^ 4] for x in walls)
    w = [F(97, 103)]+[F(20, 103)]*3
    assert dot(w, w) == 1
    # Householder reflection taking the constant mode to normalized P_W d.
    u = [int(j == 0)-w[j] for j in slots]
    transform = [[int(i == j)-2*u[i]*u[j]/dot(u, u) for j in slots] for i in slots]
    assert transform[0] == w
    f = [[sum(transform[i][a]*chi[a][x] for a in slots) for x in walls]
         for i in slots]
    assert all(dot(f[i], f[j]) == size*int(i == j) for i, j in product(slots, repeat=2))
    assert all(dot(d, f[j]) == 0 for j in (1, 2, 3))
    assert all(f[i][x] == f[i][x ^ 4] for x in walls for i in slots)
    v = [[chi[i][j] for j in slots] for i in slots]
    tests = 0
    for depth in (1, 2, 5):
        kernel = [[sum(eigen[j]**depth*chi[j][x]*chi[j][y] for j in walls)
                   for y in walls] for x in walls]
        assert min(map(min, kernel)) > 0
        trace = sum(kernel[x][x] for x in walls)/size
        twisted = sum(kernel[x][x ^ 4] for x in walls)/size
        even = sum(eigen[j]**depth for j in slots)
        assert trace/2 <= even == (trace+twisted)/2 <= trace
        full = [[d[x]*kernel[x][y]*d[y] for y in walls] for x in walls]
        mass = sum(map(sum, full))

        def projected(columns):
            return [[sum(full[x][y]*a[x]*b[y] for x in walls for y in walls)/mass
                     for b in columns] for a in columns]

        for gamma in (F(1, 16), F(1, 32)):
            q = [[(1+gamma*sum(v[j][i]*f[j][x] for j in (1, 2, 3)))/n
                  for x in walls] for i in slots]
            assert all(sum(a[x] for a in q) == 1 for x in walls)
            assert all(F(1, 2*n) <= val <= F(3, 2*n) for a in q for val in a)
            for j in slots:
                for x in walls:
                    assert sum(v[j][i]*q[i][x] for i in slots) == (
                        gamma*f[j][x] if j else 1)
                    tests += 1
            matrix = projected(q)
            assert sum(map(sum, matrix)) == 1
            d0 = determinant(matrix)
            per = sum(prod(matrix[i][j] for i, j in enumerate(p))
                      for p in permutations(slots))
            # With n labels for n slots, nonzero determinants require two
            # complete lists. Each list has n! permutations.
            tn = factorial(n)*d0**2/per
            e0 = eigen[n-1]**depth*gamma**2/1000
            elementary_symmetric_check([[n*z for z in a] for a in matrix], e0)
            assert 0 < (e0**2/(n*n*max(map(max, matrix))))**n <= tn < 1
            # The extra random index in NM58. Integrate its signs explicitly.
            columns = []
            for j in slots:
                coin = [(1+gamma*eigen[j]*chi[j][x])/2 for x in walls]
                columns.append([F(2, n)*(2*z-1) for z in coin])
            elementary_symmetric_check(projected(columns), e0*eigen[n-1]**2/n)
    print("Center twists, cardinal channels, exact tests of pulled functions",
          3, 6, tests)


def covariance_minor(n, m, rows, cols):
    ia = next(i for i, x in enumerate(rows) if not x)
    ib = next(i for i, x in enumerate(cols) if not x)
    cov = [[m[x, y]-m[x, 0]*m[0, y] for y in cols if y]
           for x in rows if x]
    return (-1)**(ia+ib)*determinant(cov)/factorial(n)


def zeta(table, d):
    # All Boolean monomial moments in a single upper-set transform.
    t = list(table)
    for i in range(d):
        for j in range(len(t)):
            if not (j >> i) & 1:
                t[j] += t[j | (1 << i)]
    return t


def connected(n):
    # Ordered slots, repeated letters included. The hidden permutation maps
    # each row to its true column, irrespective of repetitions.
    w = ((26, 3, 7, 4), (1, 15, 3, 6), (5, 7, 31, 9), (9, 4, 3, 19))
    k = sum(map(sum, w))
    symbols = range(4)
    perms = [(pi, parity(pi)) for pi in permutations(range(n))]
    d = 4*n
    num = [0]*(1 << d)
    den = [0]*(1 << d)
    normal = factorial(n)*k**n
    prob = F(0)
    for word in range(1 << d):
        a = [(word >> (2*i)) & 3 for i in range(n)]
        b = [(word >> (2*n+2*i)) & 3 for i in range(n)]
        for pi, sign in perms:
            vote = prod(w[x][b[j]] for x, j in zip(a, pi, strict=True))
            den[word] += vote
            num[word] += sign*vote
        prob += F(num[word]**2, den[word]*normal)
    assert sum(den) == normal and sum(num) == 0 and 0 < prob < 1
    # NM44 by Cauchy-Binet in true marginal coordinates.
    row = list(map(sum, w))
    col = list(map(sum, zip(*w)))
    cap = max(F(k*w[i][j], row[i]*col[j]) for i, j in product(symbols, repeat=2))
    en = sum(F(determinant([[w[i][j] for j in J] for i in I])**2,
               prod(row[i] for i in I)*prod(col[j] for j in J))
             for I, J in product(combinations(symbols, n), repeat=2))
    assert 0 < en/cap**n <= prob
    signmom = [F(x, normal) for x in zeta(num, d)]
    mom = [F(x, normal) for x in zeta(den, d)]
    m = {(u, v): F(sum(w[x][y] for x, y in product(symbols, repeat=2)
                        if x & u == u and y & v == v), k)
         for u, v in product(symbols, repeat=2)}
    cumulant = []
    smallest = skipped = nonzero = 0
    for u in range(1 << d):
        a = [(u >> (2*i)) & 3 for i in range(n)]
        b = [(u >> (2*n+2*i)) & 3 for i in range(n)]
        # Independent determinant on the single-pair laws.
        assert signmom[u] == determinant([[m[i, j] for j in b] for i in a])/factorial(n)
        acc = F(0)
        v = u
        while v:
            v = (v-1) & u
            if cumulant[v]:
                acc += cumulant[v]*mom[u ^ v]
        cumulant.append(signmom[u]-acc)
        deg = u.bit_count()
        if deg < 2*(n-1) or len(set(a)) < n or len(set(b)) < n:
            assert not cumulant[u]
            skipped += 1
        elif deg == 2*(n-1):
            assert not acc and 0 in a and 0 in b
            assert cumulant[u] == covariance_minor(n, m, a, b)
            smallest += 1
        if cumulant[u]:
            nonzero += 1
    assert smallest and nonzero > smallest
    print("Cumulants n, masks, forced zeros, first minors, active",
          n, 1 << d, skipped, smallest, nonzero)
    return prob


def hidden_parity():
    # Enumerating both complete words is enough because all word parities
    # have equal multiplicities.
    count = 0
    for d in range(1, 5):
        mask = (1 << d)-1
        for a in (1, 2, 3):
            w = {}
            for x, y in product(range(1 << d), repeat=2):
                w[x, y] = 5+a*(-1)**((x ^ y).bit_count())
            for z in range(2*d):
                for q in range(1 << (2*d)):
                    x, y = q & mask, q >> d
                    j = q ^ (1 << z)
                    assert w[x, y]+w[j & mask, j >> d] == 10
                    count += 1
            t = F(a, 5)
            per = [5-a, 5+a]
            score = F(0)
            for x, y, u, v in product(range(2), repeat=4):
                straight = per[x ^ u]*per[y ^ v]
                cross = per[x ^ v]*per[y ^ u]
                score += F((straight-cross)**2,
                           (straight+cross)*2*(4*5)**2)
            assert score == t*t/(1+t*t)
    print("Highest-order hidden parity, all one-coordinate erasures", count)


def payoff(a, b):
    if abs(a) <= b:
        return F(a*a, b) if b else F(0)
    return 2*abs(a)-b


def clipping():
    vals = tuple(F(u, 3) for u in range(-5, 6))
    count = 0
    for a, b in product(vals, repeat=2):
        opt = payoff(a, b)
        choices = [F(i, 12) for i in range(-12, 13)]
        if b > 0 and abs(a) <= b:
            choices.append(a/b)
        assert opt == max(2*a*z-z*z*b for z in choices)
        for x, y in product(vals, repeat=2):
            assert abs(opt-payoff(x, y)) <= 2*abs(a-x)+abs(b-y)
            count += 1
    print("Signed payoff inequalities with negative denominators", count)


def harmonic_coefficients():
    # Characters U_j(real q), with semicircle probability measure.
    def mul_x(p):
        return [0]+p

    def add(p, q):
        n = max(len(p), len(q))
        return [x+y for x, y in zip(p+[0]*(n-len(p)), q+[0]*(n-len(q)), strict=True)]

    def scale(c, p):
        return [c*x for x in p]

    @lru_cache(maxsize=None)
    def moment(d):
        if d % 2:
            return F(0)
        r = d//2
        return F(comb(2*r, r), (1+r)*4**r)

    U = [[1], [0, 2]]
    for _ in range(2, 34):
        U.append(add(scale(2, mul_x(U[-1])), scale(-1, U[-2])))
    orth = rec = 0
    for i, p in enumerate(U):
        for j, q in enumerate(U):
            value = sum(a*b*moment(x+y) for x, a in enumerate(p) if a
                        for y, b in enumerate(q) if b)
            assert value == int(i == j)
            orth += 1

    def chi(y):
        if y <= 1:
            return F(1)
        if y >= 2:
            return F(0)
        t = y-1
        return 1-35*t**4+84*t**5-70*t**6+20*t**7

    for d in range(33):
        coef = [sum(c*moment(j+d) for j, c in enumerate(p)) for p in U[:d+1]]
        for base in (1, 2, 3, 4, 7):
            total = [0]
            for j, h in enumerate(coef):
                if not h:
                    continue
                prev = F(0)
                for i in range(8):
                    new = chi(F(j+1, base << i))
                    B = new-prev
                    if B:
                        assert 0 <= B <= 1 and j+1 < 2*(base << i)
                        if i:
                            assert j+1 > (base << (i-1))
                        total = add(total, scale(B*h, U[j]))
                    prev = new
                assert prev == 1
            assert total == [0]*d+[1]
            rec += 1
    print("Exact S3 character inner products, band reconstructions", orth, rec)


def tensor_color():
    # Z/2 nearest-neighbor cycle. Haar averaging and subtraction are the
    # two complementary frequency blocks. Costs paid first on an independent
    # color, even when all bands occur at once.
    count = 0
    for n in (4, 6, 8):
        size = 1 << n
        w = []
        for x in range(size):
            equal = sum(((x >> i) ^ (x >> ((i+1) % n))) & 1 == 0 for i in range(n))
            w.append(4**equal)
        z = sum(w)
        even = sum(1 << j for j in range(0, n, 2))
        part = [0]*size
        for h in range(size):
            # Conditional one-spin high block has relative l1 norm <= 15/17.
            big = max((h & even).bit_count(), (h & ~even).bit_count())
            assert 2*big >= h.bit_count()
            character = [(-1)**((x & h).bit_count()) for x in range(size)]
            coef = sum(x*y for x, y in zip(w, character, strict=True))
            assert abs(coef)*17**big <= z*15**big
            for i, a in enumerate(character):
                part[i] += coef*a
            count += 1
        assert part == [size*x for x in w]
    # Finite growth function in the proof of NM37.
    for sites in range(1, 8):
        rows = [1]+[0]*24
        for _ in range(sites):
            rows = [sum((j+1)**2*rows[d-j] for j in range(d+1))
                    for d in range(len(rows))]
        for d in range(len(rows)):
            expected = sum(comb(sites, j)*comb(3*sites+d-j, 3*sites)
                           for j in range(min(sites, d)+1))
            assert sum(rows[:d+1]) == expected
    print("Color bounds, projected dimensions", count, 7*25)


def posterior_sign():
    # Nontrivial selected labels from a finite list. Gram determinants of
    # square-root amplitudes are checked over rationals, no floating roots.
    prices = ((4, 1, 9), (1, 16, 4), (9, 4, 1))
    root = ((2, 1, 3), (1, 4, 2), (3, 2, 1))
    vec = tuple(range(3))
    norm = sum(map(sum, prices))
    overlap = F(0)
    trace = F(0)
    for x, y, u, v in product(vec, repeat=4):
        overlap += F(root[x][u]*root[x][v]*root[y][u]*root[y][v], norm**2)
    for x, y in product(vec, repeat=2):
        trace += F(sum(root[x][u]*root[y][u] for u in vec)**2, norm**2)
    assert trace == overlap < 1
    # Exact NM20 components supplied by rows.
    masssq = sum(F(sum(row), norm)**2 for row in prices)
    assert masssq**2 <= overlap
    print("Four-corner affinity, row collision", overlap, masssq)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Usage: python3 -IB check.py [--lean]")
    tags = list(map(int, re.findall(r"\\tag\{NM(\d+)\}", (ROOT / "README.md").read_text())))
    assert tags == list(range(1, 64))
    geometry()
    frames()
    return_test(*finite_cut())
    selector_test()
    posterior_sign()
    t2, t3 = connected(2), connected(3)
    assert 0 < t3 < t2 < 1
    hidden_parity()
    clipping()
    harmonic_coefficients()
    tensor_color()
    relative_rows()
    interpolation()
    cardinal_letters()
    factorial_bound()
    exterior_bound()
    if sys.argv[1:]:
        lean_audit()
    print("NM222 finite offline checks passed")


if __name__ == "__main__":
    main()

