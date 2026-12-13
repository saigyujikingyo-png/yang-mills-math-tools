"""Round 92 finite checks.  Python standard library, no downloaded data."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import cos, cosh, exp, factorial, fsum, isqrt, log, pi, sin, sinh, sqrt
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
SHA = {
    "PublicWilson.lean": "c1542c816cd42d23448b66b4cb021c7f3bdad64b64f1c643dde27147ce0c3233",
    "YM/Gauge/Lie.lean": "800d00fc9afb8f5bd4591a55dd3664454074802f183dffbc7002169672dd54c4",
    "YM/Gauge/Colors.lean": "b908d8de3831e5bc9ba719d85304463c6c7387fba188c35b395944d487e5ab9c",
    "YM/Lattice/Scale.lean": "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/RG/History.lean": "ab604669cec205cd92020d34e4e672417ab40a0f484621067803548ba7bf81f6",
}


def sources(root):
    manifest = (root / "SOURCES.sha256").read_text()
    for name, expected in SHA.items():
        actual = sha256((root / name).read_bytes()).hexdigest()
        assert actual == expected and f"{expected}  {name}" in manifest
    print("October Lean files and manifest matched", len(SHA))


def docs(workspace):
    numbers = []
    links = set()
    for page in HERE.glob("*.md"):
        body = page.read_text()
        numbers.extend(map(int, re.findall(r"\\tag\{N([0-9]+)\}", body)))
        for url in re.findall(r"\]\(([^)\s]+)\)", body):
            if "://" not in url and (workspace or not url.startswith("..")):
                links.add(url.split("#")[0])
    assert sorted(numbers) == list(range(1, 86)), sorted(numbers)
    for link in sorted(links):
        assert (HERE / link).is_file(), link
    print("Unique labels N1 to N85 and checked local link destinations", len(links))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return b*f-c*e, c*d-a*f, a*e-b*d


def adj_num(q):
    s, a, b, c = q
    return ((s*s+a*a-b*b-c*c, 2*(a*b-s*c), 2*(a*c+s*b)),
            (2*(a*b+s*c), s*s-a*a+b*b-c*c, 2*(b*c-s*a)),
            (2*(a*c-s*b), 2*(b*c+s*a), s*s-a*a-b*b+c*c))


def hardy():
    calls = 0
    for q in product(range(-2, 3), repeat=4):
        n = dot(q, q)
        if not n:
            continue
        mat = adj_num(q)
        for v in [(1, 0, 0), (2, 1, -1), (3, 5, 7)]:
            diff = tuple(n*u - dot(row, v) for row, u in zip(mat, v))
            c = cross(q[1:], v)
            assert dot(diff, diff) == 4*n*dot(c, c)
            calls += 1
    assert [F(m-1, 2*(m-2)**2) for m in [3, 4, 6]] == [1, F(3, 8), F(5, 32)]
    assert (24+9*6)*F(5, 32) == F(195, 16)
    for m in range(3, 7):
        u = F(m-1, 2*(m-2)**2)
        for b, t, eta, x in product([F(1), F(9)], [F(1, 3), F(1), F(2)],
                                    [F(1, 10), F(2)], [F(1, 13), F(3), F(13)]):
            h0 = (24+9*m)*u + 2*m/((m-2)*b)
            def deficit(z):
                return t*z/(1+t*z)
            assert deficit(x)/(1+eta*max(h0, u/t)) <= deficit(x/(1+eta*(h0+u*x)))
            assert deficit(x)/max(h0, 1+u/t) <= deficit(x/(h0+u*x))
    print("SU(2) quaternion identities", calls, "and rational Hardy/deficit constants passed")


# Exact finite-field check with rational SO(3) rotations from integer quaternions.
P = 1000003
assert all(P % d for d in range(2, isqrt(P)+1))
I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def add(*vectors):
    return tuple(sum(entries) % P for entries in zip(*vectors))


def sub(x, y):
    return tuple((a-b) % P for a, b in zip(x, y))


def tr(mat):
    return tuple(zip(*mat))


def act(mat, v):
    return tuple(dot(row, v) % P for row in mat)


def mul(x, y):
    return tuple(tuple(dot(row, col) % P for col in tr(y)) for row in x)


def rot(index):
    w = 173*index + 919
    q = []
    for _ in range(4):
        w = (48271*w+11) % 2147483647
        q.append(1+w % 73)
    inv = pow(dot(q, q), -1, P)
    mat = tuple(tuple(x*inv % P for x in row) for row in adj_num(q))
    assert mul(mat, tr(mat)) == I3
    return mat


def reduce_mod(rows):
    m = [list(row) for row in rows]
    rank, det = 0, 1
    for j in range(len(m[0])):
        k = next((i for i in range(rank, len(m)) if m[i][j] % P), None)
        if k is None:
            continue
        if k != rank:
            m[k], m[rank] = m[rank], m[k]
            det = -det
        pivot = m[rank][j]
        det = det*pivot % P
        inv = pow(pivot, -1, P)
        for i in range(rank+1, len(m)):
            factor = m[i][j]*inv % P
            m[i] = [(x-factor*y) % P for x, y in zip(m[i], m[rank])]
        rank += 1
    return rank, det if rank == len(m) == len(m[0]) else None


def cube():
    axes = range(4)
    sites = list(product(range(3), repeat=4))
    triples = list(combinations(axes, 3))
    def sh(x, *indices, step=1):
        out = list(x)
        for i in indices:
            out[i] = (out[i]+step) % 3
        return tuple(out)

    U, X, V = {}, {}, {}
    for idx, (x, i) in enumerate(product(sites, axes), start=1):
        U[x, i] = rot(idx)
        X[x, i] = (idx**2+3, idx**3-5, idx**4+7)
        V[sh(x, i), i] = act(tr(U[x, i]), X[x, i])
    z = {}
    for x, i, j in product(sites, axes, axes):
        if i == j:
            continue
        y = sh(x, i, j)
        left = mul(U[x, i], U[sh(x, i), j])
        right = mul(U[x, j], U[sh(x, j), i])
        plaquette = mul(left, tr(right))
        d1 = add(X[x, i], act(U[x, i], X[sh(x, i), j]))
        d2 = add(X[x, j], act(U[x, j], X[sh(x, j), i]))
        C = sub(d1, act(plaquette, d2))
        def L(a, b):
            prev = sh(y, a, step=-1)
            return sub(act(tr(U[prev, a]), V[prev, b]), V[y, b])
        z[y, i, j] = sub(L(j, i), L(i, j))
        assert act(left, z[y, i, j]) == C
        # Cyclically move the first edge to the end of the same plaquette.
        moved = mul(mul(tr(U[x, i]), plaquette), U[x, i])
        other = act(tr(U[x, i]), sub(C, X[x, i]))
        C_shift = add(other, act(moved, V[sh(x, i), i]))
        assert sub(C, act(U[x, i], C_shift)) == sub(X[x, i], act(plaquette, X[x, i]))

    nonzero = []
    for y in sites:
        def M(w):
            def pair(i, j):
                return sub(act(tr(U[sh(y, i), j]), w[i]), act(tr(U[sh(y, j), i]), w[j]))
            def leg(i, j, k):
                return act(tr(U[sh(y, i, j), k]), pair(i, j))
            return tuple(t for i, j, k in triples
                         for t in add(leg(i, j, k), leg(j, k, i), leg(k, i, j)))

        w = [V[sh(y, i), i] for i in axes]
        def second(i, j, k):
            prev, end = sh(y, i, j), sh(y, i, j, k)
            return sub(act(tr(U[prev, k]), z[prev, i, j]), z[end, i, j])
        full = tuple(t for i, j, k in triples
                     for t in add(second(i, j, k), second(j, k, i), second(k, i, j)))
        assert M(w) == full
        columns = []
        for col in range(12):
            e = [tuple(int(3*i+j == col) for j in range(3)) for i in axes]
            columns.append(M(e))
        rank, det = reduce_mod(tr(columns))
        if rank == 12:
            nonzero.append(det)
    assert nonzero
    print("4D periodic curl and D^2 identities checked", len(sites), "sites")
    print("12 by 12 cube determinant mod", P, "at first regular site", nonzero[0],
          "nonzero sites", len(nonzero))
    # Six SU(2) layers, subtract the first layer instead of using the mean.
    rows = []
    for k in range(1, 6):
        r0, s0 = rot(700), rot(701)
        r, s = rot(700+2*k), rot(701+2*k)
        rows.extend(sub(a, b)+sub(c, d) for a, b, c, d in zip(r, r0, s0, s))
    rank, _ = reduce_mod(rows)
    assert rank == 6
    print("SU(2) six-layer single-base map rank", rank)


# Rational certificate for the local negative mode in NEGATIVE.md.
def negative():
    def sh(x, j, direction):
        return x[:j] + (x[j]+direction,) + x[j+1:]
    zero = (0, 0, 0, 0)
    unit = 2*8**5
    weights = {zero: unit}
    q = defaultdict(int)
    for k in range(6):
        step = defaultdict(int)
        for z, a in weights.items():
            if k == 5:
                assert a % 2 == 0
                q[z] += a//2
            else:
                q[z] += a
                assert a % 8 == 0
                for i, sign in product(range(4), [-1, 1]):
                    step[sh(z, i, sign)] += a//8
        weights = step
    j = defaultdict(int)
    for z, v in q.items():
        j[z, 0] += v
        j[sh(z, 0, 1), 1] += v
        j[sh(z, 1, 1), 0] -= v
        j[z, 1] -= v
    curvature, div = defaultdict(int), defaultdict(int)
    for (z, i), v in j.items():
        div[z] += v
        div[sh(z, i, 1)] -= v
        for l in range(4):
            if l == i:
                continue
            a, b, sign = (i, l, 1) if i < l else (l, i, -1)
            curvature[z, a, b] += sign*v
            curvature[sh(z, l, -1), a, b] -= sign*v
    assert all(v == 0 for v in div.values())
    h = curvature[zero, 0, 1]
    assert F(h, unit) == F(507, 128)
    assert all(curvature[z, 0, 1] for z in q)
    counts = Counter(abs(v) for v in curvature.values() if v)
    assert max(counts) == h
    lo_cost = hi_cost = lo_hess = hi_hess = F()
    for n, count in counts.items():
        v = F(n, h)
        x = F(66, 25)*v
        assert x*x < 12
        lo = sum((-1)**m*x**(2*m)/factorial(2*m) for m in range(12))
        hi = lo + x**24/factorial(24)
        lo_cost += count*(1-hi)
        hi_cost += count*(1-lo)
        lo_hess += count*v*v*lo
        hi_hess += count*v*v*hi
    assert F(53048, 10000) < lo_cost <= hi_cost < F(5305, 1000)
    assert -F(35, 10000) < lo_hess <= hi_hess < -F(34, 10000)
    assert 4-F(531, 100)*11/(3*F(314, 100)**2) > F(202, 100)
    print("Template", len(q), "nonzero Q entries and", sum(counts.values()), "nonzero curvatures")
    print("Exact rational enclosures   5.3048 < S < 5.3050  and  -0.0035 < Hess < -0.0034")
    print("Numerical display only", float(hi_cost), float(hi_hess),
          "production rank exponent", 4-5.31*11/(3*pi*pi))


def projections():
    cases = 0
    for n, q2, x, y in product(range(1, 10), [F(1), F(1, 2), F(3, 11)],
                                [F(1, 3), F(2)], [F(0), F(2, 3), F(3)]):
        c = F(n*n-1, n*n+1)
        s = F(2*n, n*n+1)
        assert c*c+s*s == 1
        q = (1+c)/2
        a, b = (q*q*q2)/(1+q*q*q2), q2/(1+q2)
        assert b*(c*x+s*y)**2 <= a*x*x+y*y
        assert 2*a <= 1 and 2*a <= q
        cases += 1
    print("Weighted projection comparisons in rational arithmetic", cases)

    # Three-state positive reversible transfer with nontrivial diagonal marginals.
    T = [[13/20, 4/20, 3/20], [4/20, 12/20, 4/20], [3/20, 4/20, 13/20]]
    index = range(3)
    s = 18
    K = [[[int(i == j) for j in index] for i in index]]
    for _ in range(s):
        K.append([[dot(row, col) for col in tr(T)] for row in K[-1]])
    Z = sum(K[s][j][j] for j in index)
    marginal = [K[s][j][j]/Z for j in index]
    A, info = [None], [None]
    for t in range(1, s):
        e = b = 0
        for i, j in product(index, repeat=2):
            p = K[t][i][j]*K[s-t][i][j]/Z
            e += p*log(K[t][i][j]/sqrt(marginal[i]*marginal[j]))
            b += p*log(p/(marginal[i]*marginal[j]))
        A.append(e-log(Z))
        info.append(b)
    A.append(0)
    errors = []
    for t in range(1, s):
        errors.append(abs(info[t]-log(Z)-A[t]-A[s-t]))
    S_half = log(sum(K[s//2][j][j] for j in index))
    assert log(Z)-1e-13 <= info[s//2] <= 2*S_half-log(Z)+1e-13
    for t, u in combinations(range(1, s), 2):
        pair = 0
        for i, j, k in product(index, repeat=3):
            p = K[t][i][j]*K[u-t][j][k]*K[s-u][k][i]/Z
            b = K[u-t][j][k]*K[s-u+t][j][k]/Z
            pair += p*log(p/(marginal[i]*b))
        errors.append(abs(pair-log(Z)-A[t]-A[s-u]+A[s-u+t]))
    assert max(errors) < 1e-13
    assert min(A[t]+A[t+2]-2*A[t+1] for t in range(1, s-1)) > -1e-13
    print("Finite transfer entropy identities", len(errors), "max error", f"{max(errors):.2e}")


def wave():
    xi, eta = F(1, 4), F(1, 8)
    assert 2*eta**2 == xi**2/2
    assert F(1, 1) - F(1, 64) - F(1, 3) > 0
    assert (1-F(1, 64)-F(1, 3))**2 > F(6, 16)
    assert 3*(cosh(float(eta))-1) <= 2*eta**2
    assert 3*(sinh(float(eta))-float(eta)) <= eta**3
    errors = []
    for j in range(1001):
        u = j/17
        a, b = pi/2, sqrt(pi*pi+u*u)
        integral = (sin(a-b)/(a-b)+sin(a+b)/(a+b))/2
        errors.append(abs((3*pi/2)*integral+cos(b)/(1+4*u*u/(3*pi*pi))))
        if u:
            assert (sin(u)/u)**2 <= 1/(1+u*u/3) + 1e-14
    assert max(errors) < 2e-14
    print("Cosine filter identity 1001 points, max error", f"{max(errors):.2e}")
    # Independent finite Fourier check on a scalar massive harmonic ring.
    n = 512
    d, L = n//2, n/8
    spectrum = [(1/n)**2+4*sin(pi*k/n)**2 for k in range(n)]
    norm = fsum(1/x for x in spectrum)
    err = abs(fsum(((-1)**k)*(1-(sin(L*sqrt(x)/2)/(L*sqrt(x)/2))**2)/x
                   for k, x in enumerate(spectrum)))/norm
    bound = 4*sqrt(3)*exp(-d/16)/(d/16)**2
    assert err < bound
    print("Scalar Fourier ring filter residual", f"{err:.2e}", "N59 bound", f"{bound:.2e}")


def center():
    # Exact quaternion trace identities and reconstruction on a small three-torus.
    sites = list(product(range(3), repeat=3))
    axes = range(3)
    def shift(x, i, amount):
        y = list(x)
        y[i] = (y[i]+amount) % 3
        return tuple(y)

    def quat(idx):
        a, b, c = (idx*idx+5) % 13+1, (idx*idx*idx+3) % 17+1, (idx*19+1) % 11+1
        n = a*a+b*b+c*c
        q = tuple(F(t, 1+n) for t in (1-n, 2*a, 2*b, 2*c))
        assert dot(q, q) == 1
        return q

    def inv(q):
        return q[0], -q[1], -q[2], -q[3]

    def pair(a, b):
        c = cross(a[1:], b[1:])
        return (a[0]*b[0]-dot(a[1:], b[1:]),) + tuple(
            a[0]*b[i+1]+b[0]*a[i+1]+c[i] for i in range(3))

    def multiply(*qs):
        q = (1, 0, 0, 0)
        for w in qs:
            q = pair(q, w)
        return q

    keys = list(product(sites, axes))
    index = {v: i for i, v in enumerate(keys)}
    U = {v: quat(i+1) for i, v in enumerate(keys)}
    gauge = {x: quat(i+400) for i, x in enumerate(sites)}

    def step(W, x, i, sign):
        if sign == 1:
            return W[x, i]
        return inv(W[shift(x, i, -1), i])

    def loops(W, x):
        out = []
        for si, sj in [(1, 1), (-1, 1), (1, -1), (-1, -1)]:
            for i, j in combinations(axes, 2):
                out.append(multiply(step(W, x, i, si), step(W, shift(x, i, si), j, sj),
                                    inv(step(W, shift(x, j, sj), i, si)), inv(step(W, x, j, sj))))
        return out

    def signature(ps):
        s = [p[0] for p in ps]
        products = {(0, 1): pair(ps[0], ps[1])[0]}
        for i, j in product([0, 1], range(2, 12)):
            products[i, j] = pair(ps[i], ps[j])[0]
        triples = [multiply(ps[0], ps[1], ps[j])[0] for j in range(2, 12)]
        v0, v1 = ps[0][1:], ps[1][1:]
        detvec = cross(v0, v1)
        assert dot(detvec, detvec) > 0
        for j in range(2, 12):
            formula = (s[0]*s[1]*s[j] - s[0]*(s[1]*s[j]-products[1, j])
                       - s[1]*(s[0]*s[j]-products[0, j])
                       - s[j]*(s[0]*s[1]-products[0, 1]) - triples[j-2])
            assert formula == dot(detvec, ps[j][1:])
        report = s+list(products.values())+triples
        assert len(report) == 43
        return report

    # Multiplying each periodic seam by a center element leaves all local words fixed.
    transformed = {}
    for x, i in keys:
        sign = -1 if x[i] == 2 else 1
        q = multiply(gauge[x], U[x, i], inv(gauge[shift(x, i, 1)]))
        transformed[x, i] = tuple(sign*t for t in q)
    for x in sites:
        assert signature(loops(U, x)) == signature(loops(transformed, x))
    # Each flat center twist flips its own straight winding trace only.
    for mask in range(8):
        for i in axes:
            path = [x for x in sites if all(x[j] == 0 for j in axes if j != i)]
            a = multiply(*(U[x, i] for x in path))
            signed = [tuple(-t for t in U[x, i]) if x[i] == 2 and mask & (1 << i)
                      else U[x, i] for x in path]
            b = multiply(*signed)
            assert b[0] == (-1 if mask & (1 << i) else 1)*a[0]

    def gf2rank(rows):
        pivots = {}
        for row in rows:
            while row:
                bit = row.bit_length()-1
                if bit not in pivots:
                    pivots[bit] = row
                    break
                row ^= pivots[bit]
        return len(pivots)

    faces = []
    for x in sites:
        for i, j in combinations(axes, 2):
            edgekeys = [(x, i), (shift(x, i, 1), j), (shift(x, j, 1), i), (x, j)]
            faces.append(sum(1 << index[e] for e in edgekeys))
    cycles = [sum(1 << index[x, i] for x in sites if all(x[j] == 0 for j in axes if j != i))
              for i in axes]
    gauge_rows = [sum(1 << index[x, i] for x, i in keys if x == v or shift(x, i, 1) == v)
                  for v in sites]
    counts = gf2rank(gauge_rows), gf2rank(faces), gf2rank(faces+cycles)
    assert counts == (26, 52, 55) and len(keys)-counts[2] == counts[0]
    print("SU(2) 43 loop traces verified at", len(sites), "vertices. GF(2) ranks", counts)

    # Balanced local coding by a random interval in LOCAL.md.
    probs = [F(1, 7), F(2, 7), F(4, 7)]
    nbits = 8
    damaged = 0
    for j in range(2**nbits):
        lo, hi = F(j, 2**nbits), F(j+1, 2**nbits)
        pos = F()
        p = []
        for mass in probs:
            p.append(max(F(), min(hi, pos+mass)-max(lo, pos))/mass)
            pos += mass
        assert dot(probs, p) == hi-lo
        damaged += sum(q > 0 for q in p) > 1
    assert damaged <= len(probs)-1
    for j in range(1, 1000):
        x = j/1000
        entropy = ((1+x)*log(1+x)+(1-x)*log(1-x))/2
        assert 0.5*x*x-1e-15 <= entropy <= log(2)*x*x+1e-15
    assert 3*log(2)+log(2) == log(16)
    assert 2**22 * 2 * 2**3 == 2**26
    print("Balanced local dyadic labels and the three center bits passed")


def switch():
    # Direct enumeration of the two possible pairings on two binary replicas.
    def mm(a, b):
        return [[dot(row, col) for col in tr(b)] for row in a]
    def unit(n):
        return [[F(i == j) for j in range(n)] for i in range(n)]
    def power(a, n):
        r = unit(len(a))
        for _ in range(n):
            r = mm(r, a)
        return r
    def trace(a):
        return sum(a[i][i] for i in range(len(a)))
    k = [[3, 1], [1, 2]]
    pairs = list(product(range(2), repeat=2))
    straight = [[k[a][c]*k[b][d] for c, d in pairs] for a, b in pairs]
    exchanged = [[k[a][d]*k[b][c] for c, d in pairs] for a, b in pairs]
    half = power(straight, 7)
    for i, j in product(range(2), repeat=2):
        a, b = (straight, exchanged)[i], (straight, exchanged)[j]
        mass = trace(mm(mm(half, a), mm(half, b)))
        assert mass == (trace(power(k, 16))**2 if i == j else trace(power(k, 32)))

    # Independent exact spin-chain test of the finite propagation and geometric-clock bounds.
    # Consecutive equal spins have weight 2, unequal spins weight 1.
    n = 8
    size = 2*n
    corr = [[F(3**d+3**(size-d), 3**size+1)
             for j in range(size) for d in [abs(i-j)]] for i in range(size)]
    def layer(parity):
        op = unit(size)
        for i in range(parity, size, 2):
            op[i][i] = 0
            op[(i-1) % size][i] = op[(i+1) % size][i] = F(3, 10)
        return op
    even, odd = layer(0), layer(1)
    P0 = mm(mm(even, odd), even)
    for j in range(n//2+1):
        value = mm(corr, power(P0, j))[0][n]
        assert (value == corr[0][n]) == (j < n//2)
    T = F((n//2)**2-1, 3)
    # Exact solve for R u, where u is the sum of the two observed spins.
    u = [F(i in (0, n)) for i in range(size)]
    a = [[(1+T)*(i == j)-T*P0[i][j] for j in range(size)] + [u[i]]
         for i in range(size)]
    for j in range(size):
        pivot = a[j][j]
        assert pivot
        a[j] = [x/pivot for x in a[j]]
        for i in range(size):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    Ru = [row[-1] for row in a]
    cu = [dot(row, u) for row in corr]
    flip = (1-dot(cu, Ru)/dot(cu, u))/2
    ratio = (1-corr[0][n])/(1+corr[0][n])
    assert 0 < 2*flip <= ratio < 1
    for m in range(2, 64):
        t = (m*m-1)/3
        for j in range(1, 257):
            theta = pi*j/512
            v = (sin(m*theta)/(m*sin(theta)))**2
            assert v <= 1/(1+t*sin(theta)**2)+1e-13
    print("Two-replica seam masses and spin-chain propagation passed. Exact flip", flip,
          "comparison", ratio)


def main():
    if not __debug__:
        raise SystemExit("Run without -O to retain the checks")
    parser = ArgumentParser()
    parser.add_argument("--source", type=Path)
    parser.add_argument("--workspace", action="store_true")
    parser.add_argument("--standalone", action="store_true", help="The default standalone checks")
    args = parser.parse_args()
    if args.source:
        sources(args.source)
    hardy()
    cube()
    negative()
    projections()
    wave()
    center()
    switch()
    docs(args.workspace)
    print("PASS  finite checks only. No production simulation or Lean compilation.")


if __name__ == "__main__":
    main()
