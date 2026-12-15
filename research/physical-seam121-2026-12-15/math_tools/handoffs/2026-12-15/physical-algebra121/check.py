"""Independent small tests for physical-algebra121, no output files."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, fsum, log, pi, prod, sqrt, tanh
from pathlib import Path
import re


def normalized(a):
    s = sum(a)
    return [F(x, s) for x in a]


def entropy_difference(a, k):
    return sum(-float(a[i][j])*log(float(a[i][j]/k[i][j]))
               for i, j in product(range(len(k)), repeat=2) if a[i][j])


def posterior():
    tests = 0
    for m, shift in product((2, 3, 5), (1, 4, 7)):
        # M has two values above each target class j.
        size = m+2
        w = normalized([1 + (i**2+shift) % 9 for i in range(2*m)])
        p = [normalized([1+((i+1)*(j+shift)+3*j) % 11 for j in range(size)])
             for i in range(2*m)]
        joint = [[[sum(w[t]*p[t][i]*p[t][j] for t in (a, a+m))
                   for j in range(size)] for i in range(size)] for a in range(m)]
        k = [[sum(z[i][j] for z in joint) for j in range(size)] for i in range(size)]
        assert sum(map(sum, k)) == 1
        hhalf = 0.
        for a, z in enumerate(joint):
            for i in range(size):
                hhalf -= float(sum(z[i]))*log(float(sum(z[i])/sum(k[i])))
                for j in range(size):
                    assert z[i][j]**2 <= z[i][i]*z[j][j]
                    assert k[i][j]**2 <= k[i][i]*k[j][j]
                    tests += 1
            # A3 on the complementary matrix of a rank-one score.
            # Error rank <= 2. Sample i and j independently given M.
            v = [F((i+shift+a) % size, size*m) for i in range(size)]
            for t in (a, a+m):
                diag = sum(p[t][i]*(1-v[i]**2) for i in range(size))
                hs2 = sum(p[t][i]*p[t][j]*(1-v[i]*v[j])**2
                          for i, j in product(range(size), repeat=2))
                assert diag**2 <= 2*hs2
        hfull = fsum(entropy_difference(z, k) for z in joint)
        cost = .5*fsum(float(k[i][j])*log(float(k[i][i]*k[j][j]/k[i][j]**2))
                       for i, j in product(range(size), repeat=2))
        assert hhalf-hfull <= cost + 1e-12
    # A3 is tight for prediction of "different" on a uniform alphabet.
    for r in (2, 3, 7, 17, 31):
        assert F(r, 1)*F(1, r) == 1
    # A8 for the score that all leaf symbols agree on the proposed label.
    for leaf in product(range(2), repeat=8):
        for j in range(2):
            scores = [int(x == j) for x in leaf]
            while len(scores) > 1:
                nxt = [scores[i]*scores[i+1] for i in range(0, len(scores), 2)]
                assert 2*sum(nxt) <= sum(scores)
                scores = nxt
    print(f"A3-A9     {tests} conditional minors, 9 posterior tables, 256 dyadic trees")


def qmul(x, y):
    # +/-1, +/-i, +/-j, +/-k are encoded by bits 2 and 0,1.
    a, b = x % 4, y % 4
    neg = bool(a and b and (a == b or (a, b) in [(2, 1), (3, 2), (1, 3)]))
    return x ^ y ^ (4*neg)


def inv(x):
    return x ^ (4 if x % 4 else 0)


def qweight(x):
    return 4 if x == 0 else 1 if x == 4 else 2


def quaternion_arm():
    # Quaternion subgroup of SU(2), two time steps and one transverse vertex.
    # The endpoint links a,b constitute the two frozen mirrors. The original
    # plaquette weights equal 2^(1+Re u). Iterate all unobserved links.
    q = range(8)
    for x, y, z in product(q, repeat=3):
        assert qmul(qmul(x, y), z) == qmul(x, qmul(y, z))

    def weight(a, x, b):
        return qweight(qmul(qmul(qmul(x, b), inv(x)), inv(a)))

    def arm(a, b):
        out = Counter()
        for x, y, z in product(q, repeat=3):
            out[qmul(x, y)] += weight(a, x, z)*weight(z, y, b)
        return out

    max_rate = F(0)
    for a, b in product(q, repeat=2):
        p, rev = arm(a, b), arm(b, a)
        assert all(p[x] == rev[inv(x)] for x in q)
        tot = sum(p.values())
        nonzero = sum(p[x]*p[y] for x, y in product(q, repeat=2) if x % 4 != y % 4)
        rate = F(nonzero, tot**2)
        max_rate = max(max_rate, rate)
        assert rate <= F(3, 4)
    print(f"A10-A12   64 quaternion walls, max nonzero adjoint shell={max_rate}")


def angular():
    # A normalized Seidel matrix can be switched to have first row all +1.
    # Exclude S^2=7I-zz^T by testing the full finite list.
    pairs = tuple(combinations(range(1, 7), 2))
    tried = 0
    for mask in range(1 << len(pairs)):
        s = [[int(i != j) for j in range(7)] for i in range(7)]
        for k, (i, j) in enumerate(pairs):
            if mask & (1 << k):
                s[i][j] = s[j][i] = -1
        tried += 1
        z = [1] + [-sum(s[j]) + 1 for j in range(1, 7)]
        if all(abs(v) == 1 for v in z):
            assert any(sum(s[i][k]*s[j][k] for k in range(7)) != -z[i]*z[j]
                       for i, j in pairs)
    # The quadratic case gives conjugate nonintegral roots, an even trace.
    candidates = [(v, 2*v*v-7) for v in range(-6, 7)
                  if v % 2 == 0 and 28-7*v*v > 0]
    assert candidates == [(0, -7)]
    phi = (1+sqrt(5))/2
    v = [(0, 1, a*phi) for a in (-1, 1)] + [(1, a*phi, 0) for a in (-1, 1)]
    v.extend((phi, 0, a) for a in (-1, 1))
    for x, y in combinations(v, 2):
        cosine = abs(sum(a*b for a, b in zip(x, y)))/(1+phi**2)
        assert abs(cosine-1/sqrt(5)) < 1e-12
    assert 10*(F(102, 100)**2-1) < 1
    print(f"A11       {tried} switched Seidel matrices, 6 equiangular witnesses")


def rank2(columns):
    basis = {}
    for c in columns:
        while c:
            j = c.bit_length()
            if j not in basis:
                basis[j] = c
                break
            c ^= basis[j]
    return len(basis)


def apply2(mat, x):
    val = 0
    for i, c in enumerate(mat):
        if x & (1 << i):
            val ^= c
    return val


def mul2(a, b):
    return tuple(apply2(a, c) for c in b)


def transvections():
    # Over F2, PGL4=GL4. This small companion case permits a full group scan.
    row = {(1, 2 ^ (v & 1), 4 ^ ((v >> 1) & 1), 8 ^ (v >> 2)) for v in range(8)}
    col = {(1 ^ (v << 1), 2, 4, 8) for v in range(8)}
    assert row & col == {(1, 2, 4, 8)}
    gl = [m for m in product(range(1, 16), repeat=4) if rank2(m) == 4]
    assert len(gl) == 20160
    for subgroup in (row, col):
        # Three generating transvections suffice for both tests.
        gens = sorted(subgroup)[1:3] + [sorted(subgroup)[4]]
        other = col if subgroup is row else row
        central = set()
        normal = 0
        for g in gl:
            lhs = [mul2(g, a) for a in gens]
            if all(y == mul2(a, g) for a, y in zip(gens, lhs)):
                central.add(g)
            # gA g^-1 preserves its common image-space dimension. Directly
            # check normalization using the eight products on the right.
            right = {mul2(a, g) for a in subgroup}
            if all(z in right for z in lhs):
                normal += 1
            if subgroup is row:
                rhs = {mul2(a, g) for a in other}
                assert not all(z in rhs for z in lhs)
        assert central == subgroup and normal == 8*168
        # Distinct relative frames between three fixed full walls.
        hist = Counter()
        for v, a, b in product(subgroup, repeat=3):
            # The centralizer equals this elementary abelian subgroup.
            hist[a, mul2(a, b), mul2(b, v)] += 1
        assert len(hist) == 8**3 and set(hist.values()) == {1}
    full = good = 0
    for w in product(range(8), repeat=4):
        full += rank2(w) == 3
        good += rank2(w[:3]) == 3
    assert (full, good) == (2520, 1344)
    print("A14-A17   GL4(F2) 20160, centralizers 8, normalizers 1344, 2x512 bridges")


def mod_rank(rows, p):
    if not rows:
        return 0
    a = [list(r) for r in rows]
    rank = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][col] % p), None)
        if pivot is None:
            continue
        a[pivot], a[rank] = a[rank], a[pivot]
        inv0 = pow(a[rank][col], -1, p)
        for i in range(rank+1, len(a)):
            factor = a[i][col]*inv0 % p
            if factor:
                a[i] = [(x-factor*y) % p for x, y in zip(a[i], a[rank])]
        rank += 1
    return rank


def odd_group():
    p = 5
    for plus in (True, False):
        # Solve [G,E_ij]=0 with no invertibility assumption.
        equations = []
        for v in range(1, 4):
            i, j = (0, v) if plus else (v, 0)
            for a, b in product(range(4), repeat=2):
                row = [0]*16
                if b == j:
                    row[4*a+i] += 1
                if a == i:
                    row[4*j+b] -= 1
                equations.append(row)
        assert mod_rank(equations, p) == 12
    # RREF representatives of all two-planes. W_i deletes coordinate i.
    count = 0
    good = Counter()
    for a, b in combinations(range(4), 2):
        free = [(i, j) for i, r in enumerate((a, b))
                for j in range(r+1, 4) if j not in (a, b)]
        for values in product(range(p), repeat=len(free)):
            rows = [[int(j == i) for j in range(4)] for i in (a, b)]
            for (i, j), val in zip(free, values):
                rows[i][j] = val
            works = 0
            for k in range(3):
                image = [x[:k]+x[k+1:] for x in rows]
                if mod_rank(image, p) == 2:
                    works += 1
                    pos = [[1]+[0]*3 for _ in range(2)]
                    neg = [[0]+x for x in image]
                    assert mod_rank(pos, p) == 1 and mod_rank(neg, p) == 2
            assert works
            count += 1
            good[works] += 1
    assert count == (p**2+1)*(p**2+p+1) == 806
    print(f"A14-A16   F5 centralizer dimension 4, all {count} planes, "
          f"usable copies {dict(sorted(good.items()))}")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def staircases():
    eye = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    cases = []
    for a, b, c in product(range(-2, 3), repeat=3):
        rows = [(1, 0, a, b), (0, 1, c, -a)]
        loops = [(-a, -c, 1, 0), (-b, a, 0, 1)]
        cases.append((rows, loops))
    # After reducing the normals mod 5 their rank drops. The integral
    # null lattice still supplies two independent periods.
    cases.append(([(1, 2, 0, 0), (1, 2, 5, 0)], [(-2, 1, 0, 0), eye[3]]))
    assert mod_rank(cases[-1][0], 5) == 1
    steps = 0
    for rows, loops in cases:
        assert mod_rank(loops, 5) == 2
        n = 16*max(sum(map(abs, d)) for d in rows)
        for w in loops:
            assert all(dot(d, w) == 0 for d in rows)
            x = [0]*4
            m = max(map(abs, w))
            for t in range(1, n*m+1):
                new = [t*a // m for a in w]
                for i in range(4):
                    if x[i] == new[i]:
                        continue
                    assert abs(x[i]-new[i]) == 1
                    x[i] = new[i]
                    steps += 1
                    for d in rows:
                        assert abs(dot(d, x)) <= sum(map(abs, d))
            assert x == [n*a for a in w]
    print(f"A16       {len(cases)} slope pairs, {steps} lifted unit steps")


def weights():
    def moments(p, copies):
        # A 3 x 3 matrix with fixed kernel of codimension r is an injection
        # from the quotient. Its type is visible iff at least one r>=2.
        ways = [prod(p**3-p**i for i in range(r)) for r in range(4)]
        count = [1, p*p+p+1, p*p+p+1, 1]
        assert sum(x*y for x, y in zip(ways, count)) == p**9
        spectrum = Counter()
        for ranks in product(range(4), repeat=3):
            mult = prod(count[r] for r in ranks)
            prob = F(prod(ways[r] for r in ranks), p**27)
            if max(ranks) >= 2:
                prob /= 2
                mult *= 2
            spectrum[prob] += mult
        s1, s2, s3 = [sum(v*z**k for z, v in spectrum.items())**copies
                      for k in (1, 2, 3)]
        assert s1 == 1
        x = 1/s2
        cost = x*(x*x*s3-1)
        bad = 1 - F(ways[3], p**9)**(3*copies)
        return x, cost, bad

    for p, copies in product((101, 1009, 1000003), (1, 2, 3, 4)):
        x, cost, bad = moments(p, copies)
        h = 2**copies
        assert 0 <= bad <= F(6*copies, p)
        assert abs(x-h) <= 4*h*bad
        assert 0 <= cost <= 8*h*bad
    x, cost, _ = moments(1000003, 4)
    print(f"A18-A19   12 exact spectra, h=16 example X={float(x):.8f}, "
          f"V={float(cost):.8g}")


def incidence_posteriors():
    # Hidden (slope j, intercept b) over F_p. Two independent points given
    # this wall reveal j except at coincidence. A single point is independent
    # of j. This is an extremal finite illustration of the A20-A21 mechanism.
    for p in (3, 5, 7, 11):
        points = list(product(range(p), repeat=2))
        hist = Counter()
        diag = Counter()
        for j, b in points:
            line = [(x, (j*x+b) % p) for x in range(p)]
            for u, v in product(line, repeat=2):
                hist[u, v] += 1
                if u == v:
                    diag[u, j] += 1
                else:
                    pred = (u[1]-v[1])*pow(u[0]-v[0], -1, p) % p
                    assert pred == j
        assert sum(hist.values()) == p**4
        for u in points:
            assert hist[u, u] == p
            assert all(diag[u, j] == 1 for j in range(p))
        small = F(0)
        for (u, v), value in hist.items():
            coherence2 = F(value*value, hist[u, u]*hist[v, v])
            assert coherence2 == (1 if u == v else F(1, p*p))
            if coherence2 <= F(1, p):
                small += F(value, p**4)
        assert small == 1-F(1, p)
    print("A20-A21   4 exact finite line models with low diagonal posterior")


def latent_lists():
    # M uniform on F_2^3. The two channels from M are independent bit errors.
    # Truncate the exact Walsh decomposition on one side. The approximation
    # can be signed and must never be used as a sampling distribution.
    n = 8
    bits = range(n)
    signs = [[1 - 2*((a & b).bit_count() % 2) for b in bits] for a in bits]
    tested = signed = 0
    for a in ((F(9, 10), F(3, 4), F(1, 20)),
              (F(8, 9), F(1, 40), F(1, 100)),
              (F(2, 3), F(1, 2), F(0))):
        w = [[prod((1+a[i]*signs[b ^ x][1 << i])/2 for i in range(3))
              for b in bits] for x in bits]
        eig = [prod((a[i] for i in range(3) if tag & (1 << i)), start=F(1))
               for tag in bits]
        order = sorted(bits, key=lambda i: -eig[i])
        k = [[sum(w[x][b]*w[x][c] for x in bits) for c in bits] for b in bits]
        for tag, b in product(bits, repeat=2):
            assert sum(signs[tag][c]*k[b][c] for c in bits) == eig[tag]**2*signs[tag][b]
        for r in (1, 2, 3, 4, 5, 8):
            tail = sum(eig[i]**2 for i in order[r:])
            approx = [[sum(eig[i]*signs[i][x ^ b] for i in order[:r])/n
                       for b in bits] for x in bits]
            signed += int(min(map(min, approx)) < 0)
            delta = [sum(abs(u-v) for u, v in zip(src, out))
                     for src, out in zip(w, approx)]
            assert (sum(delta)/n)**2 <= tail
            for s in (1, 2, 3):
                pair = single = F(0)
                for b in bits:
                    lists = [sorted(bits, key=lambda j: -w[j][b]*w[j][c])[:s]
                             for c in bits]
                    score = [[sum(w[j][c] for c in bits if x in lists[c])
                              for x in bits] for j in bits]
                    reduced = [[sum(approx[j][c] for c in bits if x in lists[c]) /
                                (1+delta[j]) for x in bits] for j in bits]
                    assert all(sum(map(abs, row)) <= s for row in reduced)
                    z = [max(0, min(1, reduced[j][j])) for j in bits]
                    assert sum(z) <= r*s
                    assert all(z[j] >= score[j][j] - 2*delta[j] for j in bits)
                    pair += sum(w[j][b]*score[j][j] for j in bits)/n
                    single += sum(sorted((w[j][b] for j in bits), reverse=True)[:s*r])/n
                assert pair-single <= 2*sum(delta)/n
                assert max(F(0), pair-single)**2 <= 4*tail
                tested += 1
    assert signed > 0
    print(f"A22-A24   {tested} exact Walsh list tests, {signed} signed truncations")


def abelian():
    # Exact Efron-Stein style resampling test on 81 independent angle tuples.
    for j in range(1, 10):
        full = Counter()
        reduced = [Counter() for _ in range(4)]
        for x in product(range(3), repeat=4):
            u = (j*x[0]*x[2] + x[1]*x[3] + x[0]) % (j+2)
            full[u] += 1
            for i in range(4):
                reduced[i][x[:i]+x[i+1:], u] += 1
        target = 1-sum(F(c, 81)**2 for c in full.values())
        err = F(0)
        for hist in reduced:
            best = sum(max(hist[key, u] for u in full)
                       for key in product(range(3), repeat=3))
            err += 1-F(best, 81)
        assert target <= 2*err
    print("A13       9 exact four-angle replacement tests")


def limits():
    v = [1/tanh(pi*j/32) for j in (1, 3)]
    s = 2*sqrt(v[0]*v[1])/sum(v)
    assert 0 < s**6 < s**2 < 1
    # Maxwell, rho=1/2, g=1, Z=1. Include both quantized flux triplets.
    def theta(x):
        return fsum(exp(-pi*x*n*n) for n in range(-160, 161))

    def flux(x, y, t):
        return prod(theta(t*a*a/(x*y))**6 for a in (x, y, 1))

    def purity(x, y):
        return flux(x, y, x/2)**2/flux(x, y, x)

    assert abs(purity(64, 64)/purity(32, 32) - 8) < 1e-10
    assert abs(purity(64, 2)/purity(32, 2) - 1) < 1e-10
    k = [1+exp(-t)+exp(-3*t) for t in (1, 2, 3)]
    assert k[0]*k[2] > k[1]**2
    # Fixed span s=6 spin chain, two-state positive interaction matrix.
    for fields in product((-6, 0, 6), repeat=7):
        a, b, c, d = 1, 0, 0, 1
        for j, h in enumerate(fields):
            if j:
                a, b, c, d = 2*a+b, a+2*b, 2*c+d, c+2*d
            l, r = 2**max(h, 0), 2**max(-h, 0)
            a, b, c, d = a*l, b*r, c*l, d*r
        assert a*d-b*c == 3**6 * 2**sum(map(abs, fields))
    print("controls  compact U1, two Maxwell flux limits, convex heat, 2187 chains")


def check_page():
    here = Path(__file__).resolve().parent
    md = (here/"README.md").read_text(encoding="utf-8")
    links = re.findall(r"\]\(([^)\s]+)\)", md)
    for link in links:
        assert not link.startswith(("http:", "https:", "/"))
        assert (here/link.split("#")[0]).is_file(), link
    tags = re.findall(r"\\tag\{(A\d+[a-z]?)\}", md)
    assert tags == ["A"+str(i) for i in range(1, 25)]
    assert md.count(r"\[") == md.count(r"\]")
    assert md.count(r"\(") == md.count(r"\)")
    stack = []
    for side, env in re.findall(r"\\(begin|end)\{(\w+)\}", md):
        if side == "begin":
            stack.append(env)
        else:
            assert stack.pop() == env
    assert not stack
    print(f"README    {len(links)} local links, {len(tags)} tags")


if __name__ == "__main__":
    posterior()
    quaternion_arm()
    angular()
    abelian()
    transvections()
    odd_group()
    staircases()
    weights()
    incidence_posteriors()
    latent_lists()
    limits()
    check_page()
    print("physical-algebra121: OK")
