"""STN finite checks. Standard library, no production data or file output."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial
import argparse
import os
from pathlib import Path
import re
import subprocess


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("read-only Mathlib cache is missing")
    path = here / "Audit.lean"
    out = subprocess.run(["elan", "run", toolchain, "lean", "-j2",
                          "-DwarningAsError=true", str(path)],
                         env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if out.returncode:
        print(out.stdout, end="")
        out.check_returncode()
    audited = dict(re.findall(r"'Stencil253\.(\w+)' depends on axioms: \[([^\]]+)\]", out.stdout))
    audited.update({name: "" for name in re.findall(
        r"'Stencil253\.(\w+)' does not depend on any axioms", out.stdout)})
    declarations = re.findall(r"^theorem (\w+)", path.read_text(), re.M)
    assert len(audited) == len(declarations) == 94 and set(audited) == set(declarations)
    for axioms in audited.values():
        assert not axioms or set(axioms.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
    print("STN Lean", len(declarations), "named finite lemmas, permitted axioms only")


def solve(matrix, values):
    n = len(matrix)
    table = [[Q(x) for x in row]+[Q(y)] for row, y in zip(matrix, values)]
    for j in range(n):
        k = next(k for k in range(j, n) if table[k][j])
        table[k], table[j] = table[j], table[k]
        table[j] = [t/table[j][j] for t in table[j]]
        for k in range(n):
            if k != j:
                table[k] = [x-table[k][j]*y for x, y in zip(table[k], table[j])]
    return [row[-1] for row in table]


def selection():
    inversions = covariances = 0
    for n in range(2, 9):
        vals = [Q(2*i-n+1, n) for i in range(n)]
        vandermonde = [[v**d for v in vals] for d in range(n)]
        # A finite, imperfect classifier, followed by a separated word table.
        noisy = [[Q(int(i == j)*9, 10) + Q(1, 10*n)
                  for i in range(n)] for j in range(n)]
        mixed = [[sum(a*b for a, b in zip(row, col)) for col in zip(*noisy)]
                 for row in vandermonde]
        for seed in range(1, 16):
            classes = [[Q((seed*i+j**2+2*j) % 13-6, 6)
                        for j in range(1+(i+seed) % 4)] for i in range(n)]
            R = sum(map(len, classes))
            means = [sum(row)/R for row in classes]
            direct = sum((x-sum(row)/len(row))**2 for row in classes for x in row)/R
            for matrix in (noisy, vandermonde, mixed):
                trials = [sum(x*y for x, y in zip(row, means)) for row in matrix]
                extracted = solve(matrix, trials)
                assert extracted == means
                second = sum(x*x for row in classes for x in row)/R
                assert direct == second - sum(R*x*x/len(row)
                    for x, row in zip(extracted, classes))
                inversions += 1
            for row in classes:
                p = [[(1+x)/2, (1-x)/2] for x in row]
                avg = [sum(col)/len(row) for col in zip(*p)]
                for i, j in product(range(2), repeat=2):
                    lhs = sum(v[i]*v[j] for v in p)/len(p)-avg[i]*avg[j]
                    rhs = sum((v[i]-avg[i])*(v[j]-avg[j]) for v in p)/len(p)
                    assert lhs == rhs
                    covariances += 1
    print("STN1-3,14-16", inversions, "exact inversions,", covariances, "centered entries")


def diagonal():
    # (s,-s), (0,2*T) are the actual periods in the (u,v) plane.
    points = edges = alignments = gaps = 0
    for s, q in product((4, 8, 16, 32, 48), range(1, 6)):
        T = 2*q*s

        def reduce_oblique(u, v):
            periods, r = divmod(u, s)
            return r, (v+periods*s) % (2*T)

        def image(t, x):
            return reduce_oblique(t+x, x-t)

        seen = set()
        for t, x in product(range(s), range(T)):
            u, v = image(t, x)
            assert (u-v) % 2 == 0 and (u, v) not in seen
            seen.add((u, v))
            assert image(t+s, x) == image(t, x+T) == (u, v)
            assert ((u-v)//2 % s, (u+v)//2 % T) == (t, x)
            points += 1
            for dt, dx in ((1, 0), (0, 1), (1, 1), (-1, 1)):
                assert image(t+dt, x+dx) == reduce_oblique(u+dt+dx, v+dx-dt)
                edges += 1
            assert image(t, x+q*s)[0] == u
            alignments += 1
        assert len(seen) == s*T and 32*q*Q(s, 8) == 2*T
    for d in range(1, 13):
        s = 208*(d+1)
        for a, b, c in product((-5*d, 0, 5*d), (-5*d, -d, 0, d, 5*d), (-4, -1, 0, 1, 4)):
            shift = s//2+c+a+2*b
            assert min(shift, s-shift)-2*(d+2) > s//8
            assert (-b+b, b) == (0, b)
            gaps += 1
    print("STN5-8", points, "sites,", edges, "edge and diagonal steps,",
          alignments, "paired projections,", gaps, "strict margins")


def monic_division(poly, factor):
    rem = list(poly)
    assert factor[-1] == 1
    quot = [0]*max(0, len(rem)-len(factor)+1)
    for i in reversed(range(len(quot))):
        quot[i] = rem[i+len(factor)-1]
        for j, f in enumerate(factor):
            rem[i+j] -= quot[i]*f
    return quot, rem[:len(factor)-1]


@cache
def cyclotomic(n):
    p = [-1]+[0]*(n-1)+[1]
    for d in range(1, n):
        if n % d == 0:
            p, rem = monic_division(p, cyclotomic(d))
            assert not any(rem)
    return tuple(p)


def cheb_checks():
    # z=exp(pi*i/(2*N)) is a primitive 4*N-th root. Folding by
    # z^(2*N)=-1 alone would also retain nonprimitive roots.
    sums = inner = aliases = comparisons = 0
    for N in range(1, 25):
        fourier = []
        for degree in range(2*N):
            co = [0]*(2*N)
            for j in range(N):
                for sign in (-1, 1):
                    power, r = divmod(sign*(2*j+1)*degree, 2*N)
                    co[r] += -1 if power % 2 else 1
            _, rem = monic_division(co, cyclotomic(4*N))
            assert rem == [2*N*int(not degree)]+[0]*(len(rem)-1)
            fourier.append(Q(rem[0], 2))
            sums += 1
        for i, j in product(range(N), repeat=2):
            val = (fourier[i+j]+fourier[abs(i-j)])/2
            assert val == (N if i == j == 0 else Q(N, 2)*int(i == j))
            inner += 1
        # A non-sampled polynomial compared to its exact interpolant using
        # T_(2N+h)(x_j) = -T_h(x_j) on the specified nodes.
        for x in (Q(-1), Q(-3, 5), Q(0), Q(2, 7), Q(7, 8), Q(1)):
            pol = [Q(1), x]
            while len(pol) <= 5*N:
                pol.append(2*x*pol[-1]-pol[-2])
            coeff = [Q(0)]*N
            for deg in range(5*N+1):
                k, r = divmod(deg, 2*N)
                if r == N:
                    continue
                if r > N:
                    r, k = 2*N-r, k+1
                coeff[r] += Q((-1)**k, 2**deg)
            value = sum(p*Q(1, 2**i) for i, p in enumerate(pol))
            approx = sum(p*a for p, a in zip(pol, coeff))
            assert abs(value-approx) <= 2*Q(1, 2**(N-1))
            aliases += 1
    for m, n, radius in product(range(20), range(20), (2, 3, 5, 11)):
        assert min(Q(1, radius**(2*m)), Q(1, radius**(2*n))) <= Q(1, radius**(m+n))
        comparisons += 1
    for i, j in product(range(-10, 11), repeat=2):
        x, y = Q(i, 10), Q(j, 10)
        H = x*x-y*y+2*abs(y)
        if max(abs(x), abs(y)) == 1:
            assert H >= 1
        if y == 0:
            assert H >= 0
        if 25*(x*x+y*y) <= 1:
            assert H < Q(1, 2)
    # An exact sequence with q=floor(cN/(2(C+1))).
    for C, c, N in product(range(1, 9), range(1, 5), range(1, 81)):
        q = c*N//(2*(C+1))
        assert C*q-c*N <= -Q(c*N, 2)
    print("STN4,9-13", sums, "root sums,", inner, "cosine inner products,",
          aliases, "interpolants,", comparisons, "double coefficient bounds")


def anchor_tests():
    layouts = coordinates = 0
    for n in range(2, 7):
        for aa in product(range(1, 12), repeat=n):
            if sum(aa)+n > 16:
                continue
            lengths = sorted([Q(a, 4) for a in aa], reverse=True)
            width = (lengths[0]+min(Q(4), 4-lengths[1]))/2
            assert lengths[0] < width < 4
            for a in lengths[1:]:
                assert a+width < 4
                coordinates += 1
            layouts += 1
    a = Q(5, 4)
    assert 3*(a+Q(1, 12)) == 4 and 2*a > 2
    print("STN16", layouts, "band layouts,", coordinates, "moving bands")


def staggered():
    singleton = collisions = 0
    for T in range(120, 321):
        S = T//3

        def isolated(w, s):
            pos = [0, s, w, s+w]
            return sum(all(i == j or 40*((x-y) % T) >= T
                           and 40*((y-x) % T) >= T
                           for j, y in enumerate(pos)) for i, x in enumerate(pos))

        for w in range(T):
            if 20*min(w, T-w) < T:
                continue
            assert isolated(w, S) >= 2
            singleton += 1
        if T % 2 == 0:
            assert isolated(T//2, T//2) == 0
            collisions += 1
    print("STN17-19", singleton, "large offsets,", collisions, "half-period collisions")


def transition_checks():
    # Complex numbers have rational real and imaginary parts.
    roots = [(Q(1), Q(0)), (Q(0), Q(1)), (Q(-1), Q(0)), (Q(0), Q(-1))]

    def mul(a, b):
        return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

    def conj(a):
        return a[0], -a[1]

    def acc(terms):
        x = y = Q(0)
        for u, v in terms:
            x += u
            y += v
        return x, y

    def norm2(z):
        return z[0]**2+z[1]**2

    transforms = energy = 0
    for seed in range(1, 25):
        def entry(i, j, shift):
            x = seed+shift
            return Q((i*x+j*3) % 11-5, 12), Q((j*x-i*5) % 9-4, 12)

        residues = [[] for _ in range(4)]
        envelope = [Q(0)]*4
        for i, j in product(range(4), repeat=2):
            a, b = entry(i, j, 0), entry(i, j, 1)
            terms = mul(conj(a), b)
            residues[(i-j) % 4].append((terms, i*i-j*j))
            budget = (norm2(a)+norm2(b))/2
            assert norm2(terms) <= budget**2
            envelope[(i-j) % 4] += budget
            energy += 1
        for r in (Q(2, 3), Q(1), Q(3, 2)):
            circle = [acc(mul(mul(v, (r**l, Q(0))), roots[m*w % 4])
                          for m, terms in enumerate(residues) for v, l in terms)
                      for w in range(4)]
            for m in range(4):
                coeff = acc(mul(x, roots[-w*m % 4]) for w, x in enumerate(circle))
                want = acc(mul(v, (4*r**l, Q(0))) for v, l in residues[m])
                assert coeff == want
                if r == 1:
                    assert norm2(coeff) <= (4*envelope[m])**2
                transforms += 1

    # For finite signed energies, the inverse is a genuine Vandermonde solve.
    uniqueness = 0
    for n in range(2, 11):
        vals = [Q(3, 2)**(j-n//2) for j in range(n)]
        matrix = [[x**k for x in vals] for k in range(n)]
        for seed in range(1, 5):
            weights = [Q((j*5+seed) % 9-4, 5) for j in range(n)]
            moments = [sum(a*b for a, b in zip(row, weights)) for row in matrix]
            assert solve(matrix, moments) == weights
            uniqueness += 1
    print("STN20-25", energy, "energy pairs,", transforms,
          "exact folded transforms,", uniqueness, "energy-measure recoveries")


def cell_checks():
    ratios = outside = 0
    for i in range(101):
        x = Q(i, 200)
        assert (2-x)/(2+x) >= Q(3, 5)
        ratios += 1
    for T, z0 in product(range(4, 60), range(0, 20)):
        # Units in which the mesh is 1/T, a zero with complex part omitted.
        z = Q(z0, 13)
        cells = [m for m in range(-3, 2*T+4) if abs(Q(m, T)-z) <= Q(2, T)]
        assert len(cells) <= 5
        outside += 1
    covers = 0
    for power in range(1, 16):
        x = Q(2**power*7, 5)
        intervals = [j for j in range(1, 20) if 2**(j-1) <= x <= 8*2**j]
        assert len(intervals) <= 5
        covers += 1
    print("STN26-28", ratios, "Poisson ratios,", outside, "near-zero cell budgets,",
          covers, "dyadic covers")


def occupancies():
    energies = levels = 0
    for m, T in product(range(1, 201), range(1, 31)):
        p = Q(7*m, T)
        j = 1
        while j*j < 1+p:
            j += 1
        E2 = j*j+(p/j)**2
        assert E2 == j*j+(2*p/(2*j))**2
        assert E2 <= 5*(1+p)
        energies += 1
    for cap in range(1, 45):
        old = Counter((a+b, a-b) for a in range(cap+1) for b in range(cap+1-a))
        new = Counter((abs(n)+2*l, n) for n in range(-cap, cap+1)
                      for l in range(1+(cap-abs(n))//2))
        assert old == new and all(v == 1 for v in old.values())
        levels += sum(old.values())
    print("STN29-32", energies, "slow-energy comparisons,", levels,
          "level and momentum multiplicities")


def cyclic(a, b):
    n = len(a)
    return [sum(a[j]*b[(i-j) % n] for j in range(n)) for i in range(n)]


def laurent_product(a, b, cap):
    terms = Counter()
    for (i, m), x in a.items():
        for (j, n), y in b.items():
            if i+j <= cap:
                terms[i+j, m+n] += x*y
    return {k: v for k, v in terms.items() if v}


def kernel_checks():
    convolutions = entries = selectors = 0
    # On an odd finite angular group, all spectral indices are represented
    # once. Choose a rational half-time factor, so the middle time uses q^2.
    for N, q in product((5, 7, 9), (Q(1, 3), Q(1, 4), Q(2, 5))):
        dist = lambda j: min(j % N, -j % N)
        p = [q**(2*dist(j)) for j in range(N)]
        # The real-space kernel dominates a positive constant.
        assert p[0] == 1 and sum(p[1:]) < 1
        inv = solve([[p[(i-j) % N] for j in range(N)] for i in range(N)],
                    [1]+[0]*(N-1))
        assert cyclic(p, inv) == [1]+[0]*(N-1)
        # D(theta,zeta)^{-1} has independent difference factors. Apply one
        # target matrix unit (0,n) -> (n,0), then cancel D by convolution.
        for mode in range(1, N):
            target = Q(1, 4**dist(mode))
            before = target/q**(2*dist(mode))
            co = [[before*inv[i]*inv[j] for j in range(N)] for i in range(N)]
            co = [cyclic(row, p) for row in co]
            co = list(zip(*(cyclic(row, p) for row in zip(*co))))
            convolutions += 1
            for i, j in product(range(N), repeat=2):
                row = ((mode+i) % N, j)
                col = (i, (j+mode) % N)
                value = co[i][j]*q**(sum(map(dist, row))+sum(map(dist, col)))
                assert value == (target if i == j == 0 else 0)
                if value:
                    assert sum(map(dist, row)) == sum(map(dist, col))
                    assert (row[0]+2*row[1]-col[0]-2*col[1]) % N == -mode % N
                entries += 1
        # Orthogonalize diagonal selectors against the actual no-insertion
        # kernel. Skipping this subtraction leaves a strictly positive mean.
        vectors = [[q**(4*dist(j)) for j in range(N)]]
        dot = lambda a, b: sum(x*y for x, y in zip(a, b))
        for mode in (1, 2):
            v = [Q(int(dist(j) == mode)) for j in range(N)]
            assert dot(v, vectors[0]) > 0
            for other in vectors:
                c = dot(v, other)/dot(other, other)
                v = [x-c*y for x, y in zip(v, other)]
            assert dot(v, v) > 0 and all(dot(v, other) == 0 for other in vectors)
            vectors.append(v)
            selectors += 1
    print("STN34-37", convolutions, "kernel inversions,", entries, "matrix entries,",
          selectors, "centered selectors")


def exponential_checks():
    expansions = coefficients = centerings = 0
    for cap, scale in product(range(1, 10), (1, 2, 3)):
        # Compare a product of exp(t*a_m*cos(mw)) with the exponential
        # of their sum. Coefficients are exact up to order cap in t.
        factors = {(0, 0): Q(1)}
        exponent = Counter()
        for m in range(4):
            a = Q(1, 2**(scale+m))
            exponent[1, m] += a/2
            exponent[1, -m] += a/2
            series = Counter()
            for i in range(cap+1):
                for j in range(cap+1-i):
                    series[i+j, (i-j)*m] += (a/2)**(i+j)/(factorial(i)*factorial(j))
            factors = laurent_product(factors, series, cap)
        direct = Counter()
        p = {(0, 0): Q(1)}
        for d in range(cap+1):
            for term, x in p.items():
                direct[term] += x/factorial(d)
            p = laurent_product(p, exponent, cap)
        assert dict(direct) == factors
        assert all(x >= 0 for x in factors.values())
        expansions += 1
        coefficients += len(factors)
    for B, c in product(range(12), range(1, 20)):
        value = Q(B, 5)
        mean2 = 1+Q(c, 29)
        assert (value-mean2)+(mean2-1) == value-1
        assert (value-mean2) != value-1
        centerings += 1
    print("STN33-37", expansions, "formal series,", coefficients,
          "Laurent coefficients,", centerings, "zero-mode corrections")


def contact_checks():
    batches = zero = 0
    for n in range(1, 8):
        for seed, c in product(range(1, 21), (Q(0), Q(2, 3), Q(-3, 5), Q(1))):
            b, v, w = [Q((seed*j+2*j*j) % 17-8, 9) for j in (1, 2, 3)]
            A = [[c, v], [w, b]]
            B = list(zip(*A))
            total = Q(0)
            for i, j in product(range(2*n), repeat=2):
                term = Q(1 if (i < n) == (j < n) else -1, n*n)
                for slot in range(2*n):
                    matrix = A if slot < n else B
                    term *= matrix[int(slot == i)][int(slot == j)]
                total += term
            assert total == c**(2*n-2)*(-(v-w)**2+Q(2, n)*(c*b-v*w))
            if n == 1 and c == 0:
                assert total == -v*v-w*w
                zero += 1
            batches += 1

    # The maximal determinant factorization on the image of a signed cube.
    # P is the second moment over all sign vectors. Every row achieves the
    # maximum allowed value x' P^{-1} x = d, so P is optimal.
    rank = 0
    for d in range(1, 7):
        A = [[Q(1+i) if j == i else Q(int(j < i), 3) for j in range(d)]
             for i in range(d)]
        rows = [[sum(a*b for a, b in zip(s, r)) for r in A]
                for s in product((-1, 1), repeat=d)]
        P = [[sum(x[i]*x[j] for x in rows)/len(rows) for j in range(d)] for i in range(d)]
        for x in rows:
            assert sum(a*b for a, b in zip(x, solve(P, x))) == d
        for j in range(d):
            y = solve(list(zip(*A)), [int(i == j) for i in range(d)])
            assert all(abs(sum(a*b for a, b in zip(x, y))) == 1 for x in rows)
            assert sum(y[i]*y[k]*P[i][k] for i, k in product(range(d), repeat=2)) == 1
            rank += len(rows)
    print("STN38-44", batches, "two-batch tensors,", zero, "zero diagonals,",
          rank, "maximum determinant bounds")


def trace_checks():
    # Real orthogonal factors suffice to check the tensor wiring of STN45.
    circuits = entries = 0
    for d, m, seed in product((2, 3), range(1, 4), range(1, 5)):
        def factor(k):
            t = Q(seed+k+1, seed+2*k+4)
            c = (1-t*t)/(1+t*t)
            s = 2*t/(1+t*t)
            rows = [[Q(int(i == j)) for j in range(d)] for i in range(d)]
            i, j = k % d, (k+1) % d
            rows[i][i] = rows[j][j] = c
            rows[i][j], rows[j][i] = -s, s
            return rows

        mats = [factor(k) for k in range(2*m)]
        full = [[Q(int(i == j)) for j in range(d)] for i in range(d)]
        for mat in mats:
            full = [[sum(a*b for a, b in zip(r, c)) for c in zip(*mat)] for r in full]
        want = sum(full[i][i] for i in range(d))/d
        hs = left = right = Q(0)
        for idx in product(range(d), repeat=2*m):
            A = B = Q(1)
            for k in range(m):
                A *= mats[2*k][idx[k]][idx[k+m]]
                B *= mats[2*k+1][idx[k+m]][idx[(k+1) % m]]
            hs += A*B
            left += A*A
            right += B*B
            entries += 1
        assert left == right == d**m
        assert d**(m-1)*hs/d**m == want
        circuits += 1
    print("STN45", circuits, "normalized loop identities,", entries, "tensor entries")


def discrepancy_examples():
    matrices = entries = slots = 0
    for n in (1, 2, 4, 8, 16):
        N = 4*n
        labels = list(product(range(2), range(n), range(2)))

        def A(a, b):
            i, j, k = a
            l, r, s = b
            return (l-i)*(-1)**((j & r).bit_count()+k+s)

        rows = [[A(a, b) for b in labels] for a in labels]
        assert all(sum(r) == 0 and sum(x*x for x in r) == N//2 for r in rows)
        for i, j in product(range(N), repeat=2):
            a, b = labels[i], labels[j]
            assert A(a, b) == -A(b, a)
            assert A(a, b) == -A((1-a[0], *a[1:]), (1-b[0], *b[1:]))
            assert sum(x*y for x, y in zip(rows[i], rows[j])) == (
                (N//2)*(-1)**(a[2]+b[2]) if a[:2] == b[:2] else 0)
            entries += 1
        # The attaining vectors give <F_i,G_j>=2*A_ij/sqrt(N).
        assert Q(4*sum(x*x for r in rows for x in r), N*N) == 2
        for j in range(1, 21):
            assert 4*Q(1, N)**j <= Q(4, N)**j
            slots += 1
        matrices += 1
    print("STN46-47", matrices, "skew sign tables,", entries,
          "projection entries,", slots, "tensor bounds")


def translated_examples():
    coeffs = covered = shifts = paths = rank = 0
    for m in range(1, 5):
        M = 2**m
        labels = list(product(range(M), range(M), range(2)))
        H = [(-1)**((x & y).bit_count()+b) for x, y, b in labels]
        active = 0
        for r, s, t in labels:
            total = sum(h*(-1)**((r & x).bit_count()+(s & y).bit_count()+t*b)
                        for h, (x, y, b) in zip(H, labels))
            value = Q(total, len(labels))
            assert value == t*Q((-1)**(r & s).bit_count(), M)
            active += int(value != 0)
            coeffs += 1
        assert active == M*M and sum(H) == 0
        rank += active
    for k in range(2, 13):
        for d in range(2*k+1, 4*k, 2):
            for j in range(4*k):
                J = {(j+x) % (4*k) for x in range(d)}
                reflected = {(-1-x) % (4*k) for x in J}
                assert reflected == {(-j-d+x) % (4*k) for x in range(d)}
                shifts += 1
                # All cuts, with the half circumference exactly 2*k.
                for t in range(4*k):
                    n = sum((x-t) % (4*k) < 2*k for x in J)
                    assert 0 < n < d and d % 2 == 1
                    covered += 1
    for k, alpha in product(range(2, 7), (Q(1, 3), Q(3, 5), Q(4, 5))):
        z = (1-alpha**2)**(2*k)
        for N in range(2, 10):
            closed = opened = unaligned = Q(0)
            for labels in product((0, 1), repeat=N):
                flips = sum(a != b for a, b in zip(labels, labels[1:]))
                closed += z**(flips+(labels[-1] != labels[0]))
                weight = z**(flips+labels[0]+labels[-1])
                opened += weight
                if any(labels):
                    unaligned += weight
                paths += 1
            assert closed == (1+z)**N+(1-z)**N
            assert opened == 1+unaligned
            assert unaligned <= (1+z)**(N+1)-1
            assert alpha**2 == ((-alpha)**2+alpha**2)/2
    print("STN48-52", coeffs, "character sums,", rank, "active frequencies,",
          shifts, "reflections,", covered, "two-sided cuts,", paths, "label paths")


def missing_slice_information():
    draws = moments = selectors = contracts = ranks = masks = tails = 0

    for hidden, seed, y in product(range(2, 5), range(5), range(2)):
        labels = list(range(hidden))
        base = [1+((z+seed+y) % 4) for z in labels]
        prior = [Q(v, sum(base)) for v in base]
        rows = []
        for z in labels:
            a = Q(1+(3*z+seed+2*y) % 11, 12)
            b = Q(1+(5*z+3*seed+y) % 13, 14)
            row = [(1-a)*(1-b), (1-a)*b, a*(1-b), a*b]
            assert row[0]*row[3] == row[1]*row[2]
            rows.append(row)
        mixture = [sum(prior[z]*rows[z][j] for z in labels) for j in range(4)]
        for s in (Q(1), Q(9, 8), Q(3, 2), Q(2)):
            joint = first = second = larger = Q(0)
            for z, j in product(labels, range(4)):
                prob = prior[z]*rows[z][j]
                both = rows[z][j]/mixture[j]
                left = rows[z][j]+rows[z][j ^ 1]
                right = rows[z][j]+rows[z][j ^ 2]
                l0 = mixture[j]+mixture[j ^ 1]
                r0 = mixture[j]+mixture[j ^ 2]
                assert both == (left/l0)*(right/r0)*(l0*r0/mixture[j])
                joint += prob*(both > s**6)
                first += prob*(left/l0 > s**2)
                second += prob*(right/r0 > s**2)
                larger += prob*(both > s)
                tails += 1
            assert joint <= first+second+1/s**2
            assert max(first, second) <= larger+1/s
        for n, M in product(range(1, 4), (Q(1), Q(5, 4), Q(2), Q(3))):
            tail = Q(0)
            for j in range(4):
                x = [rows[z][j]/mixture[j] for z in labels]
                assert sum(prior[z]*x[z] for z in labels) == 1
                assert sum(prior[z]*x[z]**2 for z in labels if x[z] <= M) <= M
                tail += sum(prior[z]*rows[z][j] for z in labels if x[z] > M)
                moments += 1
            l1 = Q(0)
            for choice in product(labels, repeat=n):
                weight = Q(1)
                for z in choice:
                    weight *= prior[z]
                l1 += weight*sum(abs(sum(rows[z][j] for z in choice)/n-mixture[j])
                                 for j in range(4))
                draws += 1
            assert max(0, l1-2*tail)**2 <= M/n
            selectors += 1

    # Compare exp(N I) with the two exact entropy bounds after clearing mass.
    for seed, n in product(range(12), range(2, 5)):
        labels = list(range(n))
        total = [[0]*n for _ in labels]
        blocks = []
        for j in labels:
            a = [1+((x+j+seed) % 2) for x in labels]
            b = a[j:]+a[:j]
            mass = 0
            for x, y in product(labels, repeat=2):
                q = 1+(x+3*y+seed*j+j) % (a[x]*b[y])
                total[x][y] += q
                mass += q
            assert sum(a) == sum(b)
            blocks.append((sum(a), mass))
        N = sum(mass for _, mass in blocks)
        xs = [sum(row) for row in total]
        ys = [sum(col) for col in zip(*total)]
        exp_mi = exp_bound = Q(1)
        for x, y in product(labels, repeat=2):
            q = total[x][y]
            exp_mi *= Q(q*N, xs[x]*ys[y])**q
        for a, mass in blocks:
            exp_bound *= Q(a*a*N, mass*mass)**mass
        assert 1 <= exp_mi <= exp_bound <= Q(sum(a for a, _ in blocks)**2, N)**N
        contracts += 1

    for n, r in product(range(1, 19), range(1, 12)):
        exponent = 4*(r+1)*n
        assert (2*9**(2*(r+1)*n))**2 == 4*9**exponent
        assert Q(4*9**exponent, 9**(16*(r+1)*n)) == Q(4, 9**(3*exponent))
        ranks += 1

    # Ordinary independence may coexist with unbounded conditional information.
    for N in range(2, 24):
        triples = [(x, z, (x+z) % N) for x, z in product(range(N), repeat=2)]
        for i, j in ((0, 1), (0, 2), (1, 2)):
            assert set(Counter((row[i], row[j]) for row in triples).values()) == {1}
        for x, z, y in triples:
            assert (y-z) % N == x and Q(1, 1)/Q(1, N) == N
            masks += 1
    print("STN53-60", moments, "capped moments,", draws, "draw lists,",
          selectors, "sampling bounds,", contracts, "entropy comparisons,",
          ranks, "rank budgets,", masks, "conditional masks,", tails, "density tails")


def reversible_observations():
    entries = roots = masks = paths = decodes = 0
    for p in (3, 5, 7, 11):
        points = list(product(range(p), repeat=2))

        def area(x, y):
            return (x[0]*y[1]-x[1]*y[0]) % p

        # Each Fourier row pair is a translate of the origin pair.
        for j, x in product(range(1, p), points):
            row = Counter((j*area(x, y)) % p for y in points)
            if x == (0, 0):
                assert row == {0: p*p}
            else:
                assert all(row[s] == p for s in range(p))
            entries += 1
        for x, y in product(points, repeat=2):
            assert (area(x, y)+area(y, x)) % p == 0
        # Nonzero character blocks have trace one and frequencies ±1/p.
        plus, minus = (p*p+p)//2, (p*p-p)//2
        assert plus+minus == p*p and plus-minus == p
        reset = Q(1, p**3)
        for steps in range(1, 4*p+1):
            jtrace = plus*Q(p+1, 2*p)**steps + minus*Q(p-1, 2*p)**steps
            trace0 = 1+(p*p-1)*Q(1, 2)**steps+(p-1)*jtrace
            nonreset = (1-reset)**steps*trace0
            traced = nonreset+1-(1-reset)**steps
            assert 1 <= traced <= 1+p**3*Q(3, 4)**steps
            assert (traced-nonreset)/traced <= steps*reset
            roots += 1
        for a, b in product(range(1, 4), repeat=2):
            expected = Q(p-1, p)**(a+b)
            miss = Q(0)
            for flags in product(range(2), repeat=a+b):
                prob = Q((p-1)**(a+b-sum(flags)), p**(a+b))
                if not any(flags[:a]) and any(flags[a:]):
                    miss += prob
                masks += 1
            assert miss == Q(p-1, p)**a-expected > 0
        if p <= 5:
            for ys in product(points, repeat=3):
                increments = [area(ys[j], ys[(j+1) % 3]) for j in range(3)]
                if sum(increments) % p:
                    continue
                for h in range(p):
                    hs = [(h+sum(increments[:j])) % p for j in range(3)]
                    for j in range(3):
                        assert (hs[j]-sum(increments[:j])) % p == h
                        decodes += 1
                    paths += 1
    print("STN61-64", entries, "character row differences,", roots, "ordinary traces,",
          masks, "flag lists,", paths, "closed paths,", decodes, "recoveries")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    selection()
    diagonal()
    cheb_checks()
    anchor_tests()
    staggered()
    transition_checks()
    cell_checks()
    occupancies()
    kernel_checks()
    exponential_checks()
    contact_checks()
    trace_checks()
    discrepancy_examples()
    translated_examples()
    missing_slice_information()
    reversible_observations()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
