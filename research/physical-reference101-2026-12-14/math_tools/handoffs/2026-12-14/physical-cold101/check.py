#!/usr/bin/env python3
"""Offline finite algebra for physical-cold101. No simulation or file writes."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from math import ceil, comb, factorial, prod
from pathlib import Path
import re

SHAPES = ("301", "211", "202", "121", "112", "031", "022", "103", "013", "004")


def weights(q):
    v = 3*q*q - 2*q + 1
    m = (q*q, 2*q*(q-1), v, 1)
    out = {}
    for space, w in zip(("201", "111", "021", "003"), m):
        for i, a in enumerate((q, -q-1, 1)):
            count = list(map(int, space))
            count[i] += 1
            key = "".join(map(str, count))
            out[key] = out.get(key, 0) + w*a
    row = tuple(out[s] for s in SHAPES)
    assert len(out) == 10
    assert row == (q**3, q*q*(q-3), q*q, q*(q*q-2*q+3), 2*q*(q-1),
                   -(q+1)*v, v, q, -q-1, 1)
    assert sum(row) == 0
    assert sum(w*q**(int(s[1])+2*int(s[2])) for s, w in out.items()) == 0
    assert sum(m) == 6*q*q-4*q+2
    # The three vertices and the midpoint suffice for all hinge comparisons.
    mid = F(1+q*q, 2)
    for kink in (F(1), F(q), mid, F(q*q)):
        z = lambda x: max(F(0), x-kink)
        c = (q*z(1)-(q+1)*z(q)+z(q*q))/(q-1)
        j = (z(1)+z(q*q))/2-z(mid)
        assert 2*j <= (q-1)*c <= 2*q*j
    return row


def solve(M, rhs):
    a = [list(map(F, row)) + [F(b)] for row, b in zip(M, rhs)]
    n = len(a)
    for k in range(n):
        assert a[k][k]
        a[k] = [v/a[k][k] for v in a[k]]
        for i in range(n):
            if k != i:
                a[i] = [v-a[i][k]*w for v, w in zip(a[i], a[k])]
    return [r[-1] for r in a]


def bit_chain(z, l, t):
    """One spatial ring of a 1-vertex Z2 Wilson slice, pinned outer slices.

    With all three spatial directions of length 1 the three spins decouple.
    This small algebra example is outside the nondegenerate geometry theorem.
    """
    assert 0 < z < 1 and 1 <= t <= l
    n = 2*l+1
    c = z/(1+z*z)
    A = [[F(0) for _ in range(n)] for _ in range(n)]
    for j in range(1, n-1):
        A[j][j] = 1
        A[j-1][j] = A[j+1][j] = -c
    # (I+t^2 A)^{-1} X_0, in the invariant linear spin space.
    a = [[F(i == j)+t*t*A[i][j] for j in range(n)] for i in range(n)]
    w = solve(a, [int(i == l) for i in range(n)])
    r = sum(w[i]*z**abs(i-l) for i in range(n))
    r2 = sum(w[i]*w[j]*z**abs(i-j) for i in range(n) for j in range(n))
    assert 0 < r2 <= r <= 1
    # -log z >= 1-z, so this rational version is stricter than (5).
    assert 1-r <= 12*t*(1-z)
    assert r2 >= z**(2*l)
    tot = ex = sq = pred = F(0)
    k = min(2, l-1)
    jtest = F(0)
    for x in product((-1, 1), repeat=n):
        p = F(1, 2)*prod((1+z*b*d)/2 for b, d in zip(x, x[1:]))
        y = sum(v*u for v, u in zip(w, x))
        gen = F(0)
        for j in range(1, n-1):
            # Direct two-conditionals formula for these exact Wilson weights.
            a0, b0 = x[j-1], x[j+1]
            plus = (1+z*a0)*(1+z*b0)
            minus = (1-z*a0)*(1-z*b0)
            mean = (plus-minus)/(plus+minus)
            assert mean == c*(a0+b0)
            gen += w[j]*(x[j]-mean)
        assert y+t*t*gen == x[l]
        tot += p
        ex += p*x[l]*y
        sq += p*y*y
        pred += p*(x[l]-c*(x[l-1]+x[l+1]))**2
        jtest += p*(x[l]-F(sum(x[l:l+k]), k))**2
    assert (tot, ex, sq, pred) == (F(1), r, r2, (1-z*z)/(1+z*z))
    # The exact finite sum is also a useful check on temporal averaging.
    assert jtest == F(1, 2)*(1-z)
    # In the additional clock P=Q^2, Q the above resolvent, B_r=1+z^(rl/2)y*spin.
    e1, e2 = z**(l//2), z**(16*l//2)
    mixed = tot+e1*e2*sq
    assert mixed == 1+z**(17*l//2)*r2
    assert mixed**2 <= (1+e1*e1*sq)*(1+e2*e2*sq)
    return r


def s3():
    G = list(permutations(range(3)))

    def mul(x, y):
        return tuple(x[y[i]] for i in range(3))

    def inv(x):
        return tuple(x.index(i) for i in range(3))

    def fix(x):
        return sum(x[i] == i for i in range(3))

    def price(x):
        return F(16)**(fix(x)-3)

    # Actual two-dimensional Wilson kernel on one spatial loop per time.
    T = [[sum(price(mul(mul(mul(x, h), inv(y)), inv(h))) for h in G)/36
          for y in G] for x in G]
    chars = [[1]*6, [(-1 if fix(x) == 1 else 1) for x in G], [fix(x)-1 for x in G]]
    vals = []
    for f in chars:
        v = [sum(p*q for p, q in zip(row, f)) for row in T]
        lam = v[0]/f[0]
        assert v == [lam*x for x in f]
        assert sum(j*j for j in f) == 6
        vals.append(lam)
    assert vals[0] > max(vals[1:]) > min(vals[1:]) > 0
    assert all(T[i][j] == sum(v*f[i]*f[j]/6 for v, f in zip(vals, chars))
               for i in range(6) for j in range(6))
    # Check positivity of (12) even with unequal weights.
    c = (F(1), F(4, 5), F(1, 9))
    Z = lambda k: sum(a*x**(4*k) for a, x in zip(c, vals))
    assert Z(1)**4*Z(16) > Z(4)**5
    return [x/vals[0] for x in vals]


def increase():
    # Two-dimensional Z_101 regular representation, four links per spatial ring.
    b = F(1, 6364)
    z = (1-b)/(1+100*b)
    assert z == F(63, 64)
    x, y = z**16, 100
    slope = -4/(1+y*x)+5/(1+y*x**4)-1/(1+y*x**16)
    assert F(-1, 2) < slope < F(-1, 4)


def angles():
    # SU(2) adjoint rotations for the three pure quaternion units and identity.
    rows = ((1,-1,-1),(-1,1,-1),(-1,-1,1),(1,1,1))
    K = tuple(sum((1-v[k])**2 for v in rows) for k in range(3))
    assert K == (8, 8, 8)
    assert all(sum((1-v[k])**2 for v in ((1,1,1),)*4) == 0 for k in range(3))
    # Scalar spectral arithmetic used in (34)-(35).
    for x, y, b, d, s in product((F(0), F(1, 37), F(5), F(340)), (F(0), F(11, 2)),
                                (F(0), F(3,8)), (F(1), F(55, 2)), (F(1), F(7), F(10**8))):
        f = lambda v: v/(d+b*v)
        assert f(x)+f(y) >= f(x+y)
        e = b/(s+b)
        assert 1/(1+s*f(x)) == e+(1-e)/(1+(s+b)*x/d)


def bareiss(a):
    a = [row[:] for row in a]
    d = 1
    n = len(a)
    for k in range(n-1):
        p = a[k][k]
        assert p > 0
        for i in range(k+1, n):
            for j in range(k+1, n):
                a[i][j], rem = divmod(a[i][j]*p-a[i][k]*a[k][j], d)
                assert not rem
            a[i][k] = 0
        d = p
    return a[-1][-1]


def hodge(m):
    # T^3=(Z/2)^3 and time Z/m. No continuum constants in this computation.
    sizes = (2, 2, 2, m)
    sites = list(product(*(range(n) for n in sizes)))
    vol = len(sites)

    def shift(x, j, h):
        return tuple((xi+h*(i == j)) % sizes[i] for i, xi in enumerate(x))

    tree = set()
    for x in sites[1:]:
        j = next(i for i in range(4) if x[i])
        tree.add((shift(x, j, -1), j))
    tree.update((shift(sites[0], i, -1), i) for i in range(4))
    edges = [(x, i) for x in sites for i in range(4) if (x, i) not in tree]
    lookup = {e: i for i, e in enumerate(edges)}
    assert len(edges) == 3*(vol-1)
    gram = [[0]*len(edges) for _ in edges]
    for x in sites:
        for i, j in combinations(range(4), 2):
            f = [(x, i, 1), (shift(x, i, 1), j, 1),
                 (shift(x, j, 1), i, -1), (x, j, -1)]
            entries = [(lookup[y, k], sign) for y, k, sign in f if (y, k) in lookup]
            for a, u in entries:
                for b, v in entries:
                    gram[a][b] += u*v
    spectra = {2: (0, 4), 3: (0, 3, 3), 4: (0, 2, 4, 2)}
    dlap = prod((4*k+l)**comb(3, k) for k in range(4) for l in spectra[m] if k or l)
    assert bareiss(gram)*vol == dlap*dlap

    def axis_factor(lam):
        u, v = 2, lam+2
        for _ in range(m):
            u, v = v, (lam+2)*v-u
        return u-2

    assert m*m*prod(axis_factor(4*k)**comb(3, k) for k in range(1, 4)) == dlap
    return len(edges)


def conditional_reveal():
    def pair(a, b):
        assert a*a+b*b == 1
        return a, b
    p = (pair(F(3,5), F(4,5)), pair(F(5,13), F(12,13)), pair(F(7,25), F(24,25)))
    q = (p[1], p[2], p[0])
    a = [sum(x*y for x, y in zip(u,v)) for u,v in zip(p,q)]
    P = [p[0][i]*p[i+1][j] for i,j in product(range(2), repeat=2)]
    Q = [q[0][i]*q[i+1][j] for i,j in product(range(2), repeat=2)]
    hp = [u*v for u,v in zip(P,Q)]
    trial = [hp[2*i+j]/(a[0]*a[1+i]) for i,j in product(range(2), repeat=2)]
    assert sum(trial) == 1
    aff = sum(hp)
    assert sum(trial[2*i+j]*a[0]*a[1+i] for i,j in product(range(2), repeat=2)) == aff
    assert sum(min(u*u,v*v) for u,v in zip(P,Q)) < aff < 1
    return aff


def matching():
    # Test (56) with independent monotone scalar losses d(t)=a*t^2/(1+t^2).
    # Coordinates below use w=t^2/(1+t^2). This includes all zero-curve cases.
    cap = F(1, 2)
    count = 0
    for a, b, c, d in product((F(0), F(1, 7), F(1), F(19)), repeat=4):
        u = min(cap, a*cap/b if b else cap, d*cap/c if c else cap)
        v = b*u/a if a else cap
        w = c*u/d if d else cap
        assert a*v == b*u and d*w == c*u
        assert min(v, u, w) >= 0 and max(v, u, w) == cap
        if min(a, b, c, d) > 0:
            assert min(v, u, w) > 0
        count += 1
    return count


def layer_counts():
    # A 4^3 spatial torus, 8 time intervals with frozen outside slices.
    # Each free edge is assigned to the layer of its starting site.
    def shift(x, i):
        return tuple((a + int(i == j)) % (9 if j == 3 else 4) for j, a in enumerate(x))
    counts = {}
    for x in product(range(4), range(4), range(4), range(9)):
        for i, j in combinations(range(4), 2):
            if j == 3 and x[3] == 8:
                continue
            face = ((x,i), (shift(x,i), j), (shift(x,j), i), (x,j))
            free = [(y, k) for y,k in face if k == 3 or y[3] not in (0, 8)]
            for (y,k), (z,h) in permutations(free, 2):
                if y[3] != z[3]:
                    assert abs(y[3]-z[3]) == 1
                    counts[y,k] = 1+counts.get((y,k), 0)
    maxima = [max(v for (x, i), v in counts.items() if i == k) for k in range(4)]
    assert maxima == [4, 4, 4, 6]
    return maxima


def perron():
    # Dense rational example with nonconstant Perron vector. No Wilson claim.
    psi, perp = (3, 4), (4, -3)
    z = F(1, 3)
    T = [[(psi[i]*psi[j]+z*perp[i]*perp[j])/25 for j in range(2)] for i in range(2)]
    alpha = min(map(min, T))
    assert F(0) < alpha < max(map(max, T)) < 1
    g = [F(1), F(1)]
    for m in range(37):
        f = [F(psi[i], 2**m)/g[i] for i in range(2)]
        assert max(f)/min(f) <= 1+(1/alpha-1)*(1-alpha)**m
        assert max(f)-min(f) <= (1-alpha)**m
        g = [sum(u*v for u, v in zip(row, g))/2 for row in T]


def feedback():
    # Rational stress test of (50)-(52). Replace log(n+2) by the larger
    # harmonic sum H_(n+1), and round the known prefix bound up.
    # Both synthetic profiles obey the two assumed scalar bounds. No
    # Wilson-trajectory claims are made from these choices of increments.
    omega, Bq, C0, B = F(82, 27), F(30), F(2), F(8192)
    assert B >= 1+64*Bq*omega and B*B >= 1536*(2*C0+1)
    for high in (False, True):
        for use_bursts in (False, True):
            H, D, harm, err, invint = [F(0) for _ in range(5)]
            for n in range(35):
                harm += F(1, n+1)
                eps = 64*Bq*omega/(n+2)**4
                d = B+harm+ceil(D)
                h = C0*(1+H)-1
                x = 16*(1+h+harm)
                g = 48*x/d**3
                assert 1+H <= 2*d and g <= F(1, 2)
                a = (3*(1+H) if (n % 4 == 1) else F(0)) if use_bursts else F(1, n+1)
                assert a <= 4*omega*h/3 and a <= 3*(1+H)
                v = a/(1-48*h/d**3)**2 if high else (1-g)*max(F(0), a-eps)
                assert a <= 2*v+eps and abs(a-v) <= 6*g*a+eps
                invint += a/(1+H)**2
                err += abs(a-v)
                D += v
                H += a
                assert invint <= 16*(1-1/(1+H))
            assert abs(H-D) <= err
            assert err <= 64*Bq*omega + 6*48*16*(2*C0+1)*4*16


def abel_constant():
    # 3 < pi < 16/5 by the alternating arctan(1) sums.
    partial = sum(F((-1)**j, 2*j+1) for j in range(60))
    assert 3 < 4*partial < 4*(partial+F(1, 121)) < F(16, 5)
    assert sum(F(6**j, factorial(j)) for j in range(9)) > 201
    # coth(pi/16)>5, coth(pi)<101/100, and log x >= 2(x-1)/(x+1) for x >= 1.
    r = F(500, 101)
    x = (r+1)**2/(4*r)
    j = (x-1)/(2*(x+1))
    assert j > F(7,50)
    return j*6*82/81


def local_notes():
    here = Path(__file__).resolve().parent
    card = json.loads((here / "card.json").read_text(encoding="utf-8"))
    notes = [here / Path(p).name for p in card["notes"]]
    assert len(set(notes)) == 10
    tags = []
    for path in notes:
        content = path.read_text(encoding="utf-8")
        tags.extend(map(int, re.findall(r"\\tag\{(\d+)\}", content)))
        assert content.count(r"\[") == content.count(r"\]")
        for target in re.findall(r"\]\(([^/\s)]+)\)", content):
            assert (here / target).exists(), (path.name, target)
    assert sorted(tags) == list(range(1, 65))
    rows = (here / "MATCH.md").read_text(encoding="utf-8").splitlines()
    source = next(line for line in rows if line.startswith("|") and "倍对数权" in line)
    assert tuple(map(int, source.strip("|").split("|")[1:])) == weights(4)


def main():
    for q in range(4, 65):
        weights(q)
    print("4 <= q <= 64: weights, volumes, hinge inequalities pass")
    print("q=4", weights(4), "bit exponent", F(3**4, 8))
    for z in (F(1, 2), F(63, 64), F(2047, 2048)):
        for t in (1, 2, 4):
            r = bit_chain(z, 4, t)
    print("9 pinned Wilson spin resolvents, 512 paths each, last R =", r)
    print("S3 Wilson transfer ratios", [str(v) for v in s3()])
    increase()
    print("Z_101 Wilson auxiliary-time reversal: -1/2 < 3*y*C'(y) < -1/4")
    print("free edge cross-layer maxima", layer_counts())
    perron()
    print("37 Perron projective bounds pass")
    angles()
    print("SU(2) adjoint, torus and two-copy comparison pass")
    print("integer curl Gram dimensions", [hodge(m) for m in (2, 3, 4)])
    print("sequential affinity", conditional_reveal())
    print("matching profiles", matching())
    feedback()
    print("feedback inequalities pass, 4 synthetic scalar prefixes of length 35")
    print("q=4 rigorous lower constant in (37) exceeds", abel_constant())
    local_notes()
    print("10 local notes, 64 numbered equations, q=4 table read back")


if __name__ == "__main__":
    main()
