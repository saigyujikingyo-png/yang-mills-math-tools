"""TRI: exact finite checks. No production data, external packages or file output."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
import os
from pathlib import Path
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("read-only Mathlib cache needed by --lean")
    target = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", toolchain, "lean", "-j2",
                           "-DwarningAsError=true", str(target)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Triads251\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Triads251\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", target.read_text(), flags=re.MULTILINE)
    assert len(names) == 64 and sorted(a for a, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)
    print("TRI Lean", len(names), "named theorems, allowed axioms only")


def mat(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def diag(a):
    return mat(len(a), lambda i, j: a[i] if i == j else F(0))


def transpose(a):
    return list(map(list, zip(*a)))


def multiply(*ms):
    m = ms[0]
    for a in ms[1:]:
        cols = transpose(a)
        m = [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in m]
    return m


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def hs(a, b):
    return sum(x*y for s, t in zip(a, b) for x, y in zip(s, t))


def power(a, n):
    r = diag([F(1)]*len(a))
    for _ in range(n):
        r = multiply(r, a)
    return r


# Exact arithmetic in Q(omega), omega^2+omega+1=0.
phase = ((1, 0), (0, 1), (-1, -1))


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(a, x):
    return a*x[0], a*x[1]


def conj(x):
    return x[0]-x[1], -x[1]


def times(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c-b*d


def norm2(x):
    a, b = x
    return a*a-a*b+b*b


def esum(terms):
    z = (0, 0)
    for term in terms:
        z = plus(z, term)
    return z


def scores(n):
    pairs = list(combinations(range(n), 2))
    for signs in product((-1, 0, 1), repeat=len(pairs)):
        a = mat(n, lambda i, j: 0)
        for (i, j), sign in zip(pairs, signs):
            a[i][j], a[j][i] = sign, -sign
        yield a


def cocycles():
    tables = exact = laws = equal = pivots = replicas = 0
    for n in (2, 3, 4):
        rows = range(n)
        for a in scores(n):
            tables += 1
            bad = [(i, j, k) for i, j, k in product(rows, repeat=3)
                   if (a[i][j]+a[j][k]+a[k][i]) % 3]
            if not bad:
                exact += 1
            for i, j, k in product(rows, repeat=3):
                # Every nonzero residue is a zero edge with unequal other
                # comparisons, or a transitive all-nonzero triple.
                e = a[i][j], a[j][k], a[k][i]
                assert (sum(e) % 3 != 0) == (
                    (0 in e and sum(e) != 0) or (0 not in e and abs(sum(e)) == 1))
            for w in ([1]*n, list(range(1, n+1)), [2**i for i in rows]):
                laws += 1
                s = sum(w)
                fail = sum(w[i]*w[j]*w[k] for i, j, k in bad)
                p = [sum(w[i]*w[j] for i, j in product(rows, repeat=2)
                         if a[i][j] % 3 == c) for c in range(3)]
                mean = esum(scale(p[c], phase[c]) for c in range(3))
                t = 0
                for pivot in rows:
                    pivots += 1
                    q = [sum(w[i] for i in rows if a[i][pivot] % 3 == c) for c in range(3)]
                    b = esum(scale(q[c], phase[c]) for c in range(3))
                    assert sum((3*z-s)**2 for z in q) == 6*norm2(b)
                    t += w[pivot]*norm2(b)
                    if not bad:
                        assert all((a[i][j]-a[i][pivot]+a[j][pivot]) % 3 == 0
                                   for i, j in product(rows, repeat=2))
                assert mean[1] == 0
                assert 2*abs(t-s*mean[0]) <= 3*fail
                if not bad:
                    assert t == s*mean[0]
                    if 3*p[0] == s*s:
                        assert t == 0
                        equal += 1
                if n != 3:
                    continue
                # Two clones for each of the three vertices.
                tri, wide = Counter(), Counter()
                for i, j, k in product(rows, repeat=3):
                    tri[a[i][j], a[j][k], a[k][i]] += w[i]*w[j]*w[k]
                for u in product(rows, repeat=6):
                    b = []
                    for lo, hi in ((0, 2), (2, 4), (4, 0)):
                        v = {a[i][j] for i in u[lo:lo+2] for j in u[hi:hi+2]}
                        if len(v) != 1:
                            break
                        b.append(v.pop())
                    if len(b) == 3:
                        wide[tuple(b)] += prod(w[i] for i in u)
                for event in product((-1, 0, 1), repeat=3):
                    assert wide[event]*s**18 >= tri[event]**8
                    replicas += 1
    assert (tables, exact, laws) == (759, 39, 2277) and equal > 0
    print("TRI1-5", tables, "tables,", exact, "cocycles,", laws, "laws,",
          pivots, "pivots,", equal, "balanced,", replicas, "clone bounds")


def rectangle():
    rows = list(product((0, 1), repeat=4))
    pairs = list(product(range(3), repeat=4))
    tab = lambda a, x, y: a[2*x+y]
    first = defaultdict(list)
    second = defaultdict(list)
    for a, b in product(pairs, repeat=2):
        first[tuple((tab(a, i, j)+tab(b, k, l)) % 3 for i, j, k, l in rows)].append((a, b))
        second[tuple((tab(a, j, k)+tab(b, l, i)) % 3 for i, j, k, l in rows)].append((a, b))
    both = first.keys() & second.keys()
    assert len(both) == 3**5 and len(first) == len(second) == 3**7
    count = 0
    for r in both:
        for (a, b), (c, d) in product(first[r], second[r]):
            # Use an arbitrary anchor in each complement. All choices
            # give a decomposition mod 3 when the two cut reports agree.
            for x, y, z, t in rows:
                for i, j, k, l in rows:
                    p = tab(c, j, z)+tab(d, t, i)-tab(b, z, t)
                    q = tab(c, y, k)+tab(d, l, x)-tab(a, x, y)
                    assert (p-tab(a, i, j)) % 3 == (q-tab(b, k, l)) % 3 == 0
                count += 1
    print("TRI6", len(first), "functions per cut,", len(both), "common,", count, "anchors")


def bridge_tests():
    checks = conditional = mismatched = 0
    for n in (2, 3):
        for scale0 in range(2, 6):
            K = mat(n, lambda i, j: F(1+(i+1)*(j+1)+scale0*(i == j)))
            K1, K2, K4 = K, power(K, 2), power(K, 4)
            rows = range(n)
            for seed in range(6):
                # Full bridge y -> v -> x of total length four.
                inner = {}
                raw = {}
                D = mat(n, lambda i, j: F(0))
                for x, a, b, y in product(rows, repeat=4):
                    w = [K2[y][v]*K2[v][x] for v in rows]
                    h0 = [(x+2*a+3*b+4*y+5*v+seed*(1+x*v)) % 7-3 for v in rows]
                    h = sum(p*q for p, q in zip(w, h0))
                    raw[x, a, b, y] = h
                    inner[x, a, b, y] = h/K4[y][x]
                    assert sum(w) == K4[y][x]
                    mismatched += int(h != F(sum(h0), n)*K4[y][x])
                    D[x][y] += K[x][a]*K2[a][b]*K[b][y]*F(h0[0]+3, 6)
                    conditional += 1
                for s in range(7, 12):
                    moving = power(K, s-6)
                    true = avg = F(0)
                    for key in raw:
                        x, a, b, y = key
                        t = K1[x][a]*moving[a][b]*K1[b][y]
                        true += t*raw[key]
                        avg += t*inner[key]*K4[y][x]
                    assert true == avg
                    assert hs(D, power(K, s-4))**2 <= hs(D, K4)*trace(power(K, 2*s-8))
                    checks += 1
    assert mismatched > 0
    print("TRI7,13", conditional, "conditional sums,", mismatched,
          "nonuniform anchors,", checks, "moved-gap and Cauchy tests")


def spectral():
    truncations = traces = clocks = 0
    for x in (F(1), F(15, 16), F(13, 14), F(101, 100), F(33, 32)):
        for j in range(1, 21):
            p = x*sum((1-x)**i for i in range(j))
            b = x*sum((i+1)*(1-x)**i for i in range(j))
            assert 1-p == (1-x)**j and 1-x*b == (1-x)**j*(1+j*x)
            truncations += 1
    for d in range(1, 6):
        a = mat(d, lambda i, j: F((i+1)*(i+1)+j, d*d+d))
        b = mat(d, lambda i, j: F(1+(i-2*j)**2, d*d+1))
        words = [diag([F(1)]*d)]
        for _ in range(5):
            words = [multiply(z, x) for z in words for x in (a, b)]
            for z in words:
                # Unitarily conjugate copies, with cyclically permuted bases.
                copies = [mat(d, lambda i, j: z[(i+c) % d][(j+c) % d]) for c in range(3)]
                assert esum(scale(trace(cp), phase[i]) for i, cp in enumerate(copies)) == (0, 0)
                for c in range(3):
                    # L sends (c,j) to (c+1,j+c-(c+1 mod 3)).
                    def shift(i, j):
                        u = (i+1) % 3
                        return u, (j+i-u) % d
                    for j in range(d):
                        v, k = shift(c, j)
                        assert shift(*shift(*shift(c, j))) == (c, j)
                        assert phase[v] == times(phase[1], phase[c])
                        assert all(copies[v][shift(c, i)[1]][k] == copies[c][i][j] for i in range(d))
                        clocks += 1
                traces += 1
    for x in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1)):
        a, b = 1+4*x*x, 4*x
        for p in range(1, 13):
            assert a**p-b**p == (1-2*x)**2*sum(a**j*b**(p-1-j) for j in range(p))
            assert (a**p == b**p) == (x == F(1, 2))
    print("TRI8-12", truncations, "inverse truncations,", traces,
          "block words,", clocks, "shift vectors, 60 split-root comparisons")


def poly_eval(p, x):
    a = F(0)
    for c in reversed(p):
        a = a*x+c
    return a


def inverse_poly(nodes, n):
    # Interpolate x^(-n) in the Newton basis, retaining each distinct root once.
    points = sorted(set(nodes))
    lower, upper = min(points), max(points)
    p, basis = [F(0)]*len(points), [F(1)]
    for j, x in enumerate(points):
        a = (x**(-n)-poly_eval(p, x))/poly_eval(basis, x)
        assert abs(a) <= comb(n+j-1, j)*lower**(-n-j)
        for i, z in enumerate(basis):
            p[i] += a*z
        basis = [u-x*v for u, v in zip([F(0)]+basis, basis+[F(0)])]
    assert all(poly_eval(p, x)*x**n == 1 for x in nodes)
    budget = sum(comb(n+j-1, j)*lower**(-n-j)*(1+upper)**j for j in range(len(points)))
    assert sum(map(abs, p)) <= budget
    return p, budget


def filter_tests():
    interp = gram = noncomm = 0
    for m, r, d in product((4, 16, 256), range(1, 6), (4, 9, 20)):
        nodes = [1+F(j, m*r) for j in range(r)]
        nodes += [nodes[0]]
        x0 = F(1, 3)
        for h in (1, 2):
            p, bound = inverse_poly(nodes, h*d)
            assert abs(x0**d*poly_eval(p, x0)) <= x0**d*bound
            interp += 1
    for m, d, seed in product((8, 16, 64), (4, 8, 12), range(1, 10)):
        roots = (F(1), F(m-1, m), F(1, 2))
        p = diag((1, 1, 0))
        x = diag(roots)
        y = diag([x0**(-d) for x0 in roots[:2]]+[0])
        z = diag([x0**(-d//2) for x0 in roots[:2]]+[0])
        a = mat(3, lambda i, j: F((seed+i*j+2*(i+j)) % 13, 16))
        b = mat(3, lambda i, j: F((seed+2*i*j+3*(i+j)) % 17, 20))
        t = multiply(p, a, y, b, p)
        q = multiply(z, a, z, z, b, z)
        assert hs(t, t) == trace(multiply(p, a, y, b, p, b, y, a))
        assert hs(q, q) <= roots[1]**(-2*d)*hs(t, t)
        noncomm += int(multiply(a, x) != multiply(x, a))
        gram += 1
    # A first block leads globally. The other block has an odd probe.
    # Its reflected cross term remains negative after relative normalization.
    for m, L, d in product((5, 7, 11), (4, 8, 12), (1, 4)):
        l = F(m-1, m)
        x = diag((1, l, l))
        pb = diag((0, 1, 1))
        g = diag((0, l**d, -l**d))
        rg = diag((0, -l**d, l**d))
        path = multiply(pb, power(x, 4*L), g, power(x, 2*L), rg)
        assert trace(path)/l**(6*L+2*d) == -2
    print("TRI15-20", interp, "Newton tables,", gram, "Gram budgets,",
          noncomm, "noncommuting insertions, 18 relative-root controls")


# Unit complex numbers with rational real and imaginary parts.
def cmul(z, w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def unit(a):
    return (1-a*a)/(1+a*a), 2*a/(1+a*a)


def cabs2(z):
    return z[0]*z[0]+z[1]*z[1]


def cpowers(z, n):
    a = [(F(1), F(0))]
    for _ in range(n):
        a.append(cmul(a[-1], z))
    return a


def rotations():
    checks = 0
    for b, jump in product(range(1, 8), range(1, 5)):
        # Deliberately allow collisions of characters on the chosen jump.
        atoms = [unit(F(i % 4-2, 3)) for i in range(b)]
        p = [(F(1), F(0))]
        values = [(F(0), F(0))]*20
        for i, z in enumerate(atoms):
            w = cpowers(z, jump)[jump]
            p = [plus(u, cmul(scale(-1, w), v)) for u, v in
                 zip([(0, 0)]+p, p+[(0, 0)])]
            values = [plus(v, scale(i+2, t)) for v, t in zip(values, cpowers(w, 19))]
        assert p[-1] == (1, 0)
        assert all(cabs2(v) <= comb(b, i)**2 for i, v in enumerate(p))
        for i in range(20-b):
            assert esum(cmul(x, y) for x, y in zip(p, values[i:])) == (0, 0)
            checks += 1
    print("TRI23-26", checks, "finite character recurrences")


def fourier(a):
    return mat(3, lambda i, j: esum(
        scale(a[x][y]/3, phase[(j*y-i*x) % 3])
        for x, y in product(range(3), repeat=2)))


def momentum():
    comparisons = rows = spectral = 0
    for v in (F(1, 4), F(1, 2), F(3, 4)):
        K = mat(3, lambda i, j: (1-v)/3 + v*(i == j))
        roots = [F(1), v, v]
        K8 = trace(power(K, 8))
        assert K8 == 1+2*v**8
        source = []
        for n in range(7):
            M = mat(3, lambda i, j: K[i][j]*F((i*i+3*j+n*i+2*n) % 9-4, 4))
            A = multiply(K, M, K, K)
            H = fourier(A)
            assert hs(A, A) == sum(norm2(x) for row in H for x in row) <= K8
            for i in range(3):
                assert sum(map(norm2, H[i])) <= roots[i]**2
                assert sum(norm2(row[i]) for row in H) <= roots[i]**2
                rows += 2
            source.append((A, H))
        for (a, h), (b, g) in product(source, repeat=2):
            for shift in range(3):
                b0 = mat(3, lambda i, j: b[(i+shift) % 3][(j+shift) % 3])
                coeff = mat(3, lambda i, j: times(times(conj(h[i][j]), g[i][j]),
                                                      phase[(shift*(i-j)) % 3]))
                assert esum(t for row in coeff for t in row) == (hs(a, b0), 0)
                comparisons += 1
                for level in (1, 3):
                    # One of the four products in the signed Fourier sum.
                    psi = sum(norm2(x[i][j]) for x in (h, g)
                              for i, j in product(range(level), repeat=2) if i != j)
                    assert psi <= 4*sum(r*r for r in roots[1:level])
                    assert psi <= 2*K8
                    tail = esum(coeff[i][j] for i, j in product(range(3), repeat=2) if i != j)
                    charge = psi/2 + 2*sum(r*r for r in roots[level:])
                    assert norm2(tail) <= charge*charge
                    spectral += 1
    print("TRI27-31,33", comparisons, "shifted Fourier sums,", rows,
          "row/column bounds,", spectral, "cutoffs")


def propagation():
    samples = 0
    for N in range(1, 23):
        coeff = [0]*(2*N)
        for m in range(N, 2*N):
            for x in range(2*N-m):
                coeff[m+x] += comb(2*N-1, m)*comb(2*N-1-m, x)*(-1)**x
        assert sum(coeff) == 1 and not any(coeff[:N])
        assert sum(map(abs, coeff)) <= 3**(2*N-1)
        for i in range(-4, 5):
            z = unit(F(i, 64))
            assert cabs2(plus((1, 0), scale(-1, z))) <= F(1, 64)
            zz = cpowers(z, 2*N-1)
            err = plus((1, 0), esum(scale(-x, y) for x, y in zip(coeff, zz)))
            assert cabs2(err) <= F(1, 4)**N
            samples += 1
    print("TRI32", samples, "rational unit-circle extrapolations")


def dyadic():
    windows = partial_sums = layers = 0
    for T in range(1, 13):
        # Discrete analogue of the T-fold unit-mass window in TRI35.
        # Compare its exact transform by convolution and direct summation.
        W = {j: F(1) for j in range(-3*T, 3*T+1)}
        for _ in range(T):
            W = {j: sum(W.get(j+r, F(0)) for r in (-1, 0, 1))/3
                 for j in range(min(W)-1, max(W)+2)}
        assert all(0 <= w <= 1 for w in W.values())
        assert min(W) == -4*T and max(W) == 4*T
        assert all(W[j] == 1 for j in range(-2*T, 2*T+1))
        for n in range(3, 10):
            z = unit(F(n, 2))
            powers = cpowers(z, 4*T)

            def at(j):
                a, b = powers[abs(j)]
                return a, b if j >= 0 else -b

            interval = esum(at(j) for j in range(-3*T, 3*T+1))
            factor = (1+2*z[0])/3
            direct = esum(scale(w, at(j)) for j, w in W.items())
            assert direct == scale(factor**T, interval)
            assert abs(factor) <= F(1, 2)
            assert cabs2(direct) <= F(6*T+1, 2**T)**2
            windows += 1
    for mask in range(1, 1 << 12):
        powers = [1 << j for j in range(12) if mask & (1 << j)]
        assert sum(powers) < 2*max(powers)
        partial_sums += 1
    for q in range(1, 91):
        for j in range(21):
            x = F((20+j)*q, 20)
            assert F(q, 1+x*x) >= F(1, 5*q)
            layers += 1
    print("TRI34-37", windows, "discrete windows,", partial_sums, "dyadic subsets,",
          layers, "layer bounds")


def rank(rows):
    a = [list(map(F, z)) for z in rows]
    h = 0
    for j in range(len(a[0])):
        i = next((i for i in range(h, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[h], a[i] = a[i], a[h]
        for k in range(h+1, len(a)):
            if a[k][j]:
                m = a[k][j]/a[h][j]
                a[k] = [x-m*y for x, y in zip(a[k], a[h])]
        h += 1
    return h


def excitations():
    blocks = rates = 0
    for b, d, n in product(range(2, 6), range(1, 5), range(1, 5)):
        # A rational orthogonal change mixes all colour coordinates with
        # a dark vector. Rank is read off directly, before taking Gram.
        N = b*d+1
        v = [i+1 for i in range(N)]
        r = sum(x*x for x in v)
        H = mat(N, lambda i, j: (i == j)-F(2*v[i]*v[j], r))
        R = [[F((i+1)**j, d**j*(d+1)) for j in range(n)] for i in range(d)]
        Y = [[R[i % d][j % n] if i//d == j//n else F(0) for j in range(b*n)]
             for i in range(N)]
        X = multiply(H, Y)
        G = multiply(transpose(R), R)
        assert multiply(transpose(X), X) == mat(
            b*n, lambda i, j: G[i % n][j % n] if i//n == j//n else F(0))
        assert rank(X) == b*rank(G) == b*min(d, n)
        assert multiply([H[-1]], X) == [[0]*(b*n)]
        blocks += 1
        for t in (1, 2, 4, 9):
            for j in range(n):
                root = F(1, 2)
                connected = root**t*G[j][j]
                assert b*connected <= (b*d)*root**t
                rates += 1
    print("TRI39-43", blocks, "mixed Gram blocks with dark vectors,", rates,
          "connected bounds")


def phase_reflection():
    comparisons = offdiag = cuts = balanced = 0
    for mult, seed in product(range(1, 5), range(9)):
        n = 3*mult
        rows = range(n)
        labels = [(i+seed) % 3 for i in rows]
        funcs = [[F(((i+2*j+seed)**2+seed*i*j) % 13-6, 6) for i in rows]
                 for j in range(6)]
        for e in range(3):
            vectors = [esum(scale(f[i]/n, phase[-e*labels[i] % 3]) for i in rows)
                       for f in funcs]
            for i, j in product(range(len(funcs)), repeat=2):
                pair = esum(scale(funcs[i][u]*funcs[j][v]/(n*n),
                                  phase[e*(labels[u]-labels[v]) % 3])
                            for u, v in product(rows, repeat=2))
                assert pair == times(conj(vectors[i]), vectors[j])
                if i == j:
                    assert pair == (norm2(vectors[i]), 0)
                else:
                    offdiag += 1
                comparisons += 1
    # Exhaust all successful left or right removals on an integer grid.
    # Each successful removal leaves a positive gap for the new antipodes.
    def admissible(seq, half):
        nonlocal cuts
        if not seq:
            return True
        ok = False
        for i in (0, -1):
            a = seq[i]
            if a+sum(seq) >= half:
                continue
            tail = seq[1:] if i == 0 else seq[:-1]
            if not admissible(tail, half):
                continue
            h = F(half-a-sum(seq), 4*len(seq)+4)
            v = sum(seq)+len(seq)*h
            u = a+h
            r = u+h/2
            assert 0 < u < r < u+h and r-half < -v
            cuts += 1
            ok = True
        return ok

    for n in range(1, 5):
        for seq in product(range(1, 7), repeat=n):
            ok = admissible(seq, 10)
            if sum(seq)+max(seq) < 10:
                assert ok
            if n == 1:
                assert ok == (seq[0] < 5)
    assert admissible((18,)*10, 200)
    # Moment matching of empirical centres determines their multiplicities.
    for m in range(1, 7):
        seen = {}
        for labels in product(range(3), repeat=m):
            moments = tuple(sum(i**p for i in labels) for p in range(3))
            counts = tuple(labels.count(i) for i in range(3))
            assert seen.setdefault(moments, counts) == counts
            balanced += 1
    print("TRI44-48", comparisons, "phase pairings,", offdiag, "off-diagonal,",
          cuts, "admissible cuts,", balanced, "multiplicity tests")


def contact_words():
    profiles = half_steps = tensors = 0
    for n in range(1, 10):
        for j in range(1, 200):
            s = F(j, 100)
            lengths = [s*2**i/(2**n-1) for i in range(n)]
            assert sum(lengths) == s
            assert all(sum(lengths[i:])+a == 2**n*s/(2**n-1)
                       for i, a in enumerate(lengths))
            assert all(sum(lengths[i:])+a < 2 for i, a in enumerate(lengths)) == (
                s < 2-F(2, 2**n))
            profiles += 1
    for i in range(1, 41):
        # t is the next square-root step. No floating-point roots.
        t = F(i, 40)
        for e in (t**2, t**4, t**8, t**16):
            assert 3*t*t+e <= (3*t-e)**2
            assert 3*t*t+2*e <= (4*t-e)**2
            half_steps += 1

    def expand(values, n):
        if n == 1:
            return [[tuple(values)]]
        cols = len(values)//2
        a = values[:cols]
        b = values[cols:]
        assert max(map(abs, values)) <= 1
        # In the binary case the maximal-minor construction is explicit.
        pivots = max(range(2*cols), key=lambda i: abs(values[i]))
        if not values[pivots]:
            return []
        i, j = divmod(pivots, cols)
        if all(a[k]*b[j] == a[j]*b[k] for k in range(cols)):
            c = (a[j]/values[pivots], b[j]/values[pivots])
            assert max(map(abs, c)) <= 1
            return [[c]+t for t in expand([a, b][i], n-1)]
        return [[(1, 0)]+t for t in expand(a, n-1)]+[[(0, 1)]+t for t in expand(b, n-1)]

    for n in range(2, 7):
        for seed in range(1, 19):
            values = [F((i*i*seed+i+5) % 15-7, 7) for i in range(2**n)]
            for k in range(seed % n):
                m = 2**(n-k-1)
                values[m:2*m] = [x/2 for x in values[:m]]
            ranks = [rank([values[i:i+2**p] for i in range(0, 2**n, 2**p)])
                     for p in range(1, n)]
            terms = expand(values, n)
            assert len(terms) <= prod(ranks) <= max(ranks)**(n-1)
            for i, xs in enumerate(product((0, 1), repeat=n)):
                assert values[i] == sum(prod(z[x] for z, x in zip(t, xs)) for t in terms)
            tensors += 1
    print("TRI49-53", profiles, "touching partitions,", half_steps, "square-root steps,",
          tensors, "exact bounded decompositions")


def loop_checks():
    paths = contractions = polynomials = masses = 0
    zero = F(0), F(0)
    one = F(1), F(0)

    def turn(i, d):
        a, b = unit(F(i+1, i+3))
        if d == 2:
            if i % 2:
                return [[(a, b), zero], [zero, (a, -b)]]
            return [[(a, 0), (b, 0)], [(-b, 0), (a, 0)]]
        A = mat(3, lambda u, v: one if u == v else zero)
        j, k = i % 3, (i+1) % 3
        A[j][j] = A[k][k] = a, F(0)
        A[j][k], A[k][j] = (b, F(0)), (-b, F(0))
        return A

    for d, jumps, start in product((2, 3), range(2, 7), range(3)):
        matrices = [turn(j+start, d) for j in range(jumps)]
        whole = mat(d, lambda i, j: one if i == j else zero)
        for U in matrices:
            assert all(cabs2(z) <= 1 for row in U for z in row)
            whole = mat(d, lambda i, j: esum(cmul(whole[i][k], U[k][j]) for k in range(d)))
        w = scale(F(1, d), esum(whole[i][i] for i in range(d)))
        assert w[1] == 0 and abs(w[0]) <= 1
        value, budget = zero, F(0)
        for indices in product(range(d), repeat=jumps):
            t = one
            for j, U in enumerate(matrices):
                t = cmul(t, U[indices[j]][indices[(j+1) % jumps]])
            value = plus(value, scale(F(1, d), t))
            budget += F(1, d)
            contractions += 1
        assert value == w and budget == d**(jumps-1)
        paths += 1
    for N in range(1, 13):
        for j in range(N+1):
            coeff = [F(1)]
            for k in range(N):
                sign = 1 if k < j else -1
                coeff = [(x+sign*y)/2 for x, y in zip(coeff+[F(0)], [F(0)]+coeff)]
            assert sum(map(abs, coeff)) <= 1
            for m in range(12):
                x = F(m, 11)
                assert poly_eval(coeff, 2*x-1) == x**j*(1-x)**(N-j)
            polynomials += 1
        for m in range(12):
            x = F(m, 11)
            law = [comb(N, j)*x**j*(1-x)**(N-j) for j in range(N+1)]
            assert sum(law) == 1
            assert sum(p*(2*F(j, N)-2*x)**2 for j, p in enumerate(law)) <= F(1, N)
            masses += 1
    print("TRI54-56", paths, "unitary trace expansions,", contractions,
          "crossing contractions,", polynomials, "Bernstein polynomials,", masses, "laws")


if __name__ == "__main__":
    cocycles()
    rectangle()
    bridge_tests()
    spectral()
    filter_tests()
    rotations()
    momentum()
    propagation()
    dyadic()
    excitations()
    phase_reflection()
    contact_words()
    loop_checks()
    if "--lean" in sys.argv:
        lean()
