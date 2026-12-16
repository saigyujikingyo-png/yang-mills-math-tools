"""Finite exact checks for the oblique gluing and orbit calculations. No I/O."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb

I = tuple(range(4))
P4 = tuple(permutations(I))
V = tuple(range(16))
EDGES = tuple(combinations(I, 2))
ORD = tuple((i,) for i in I)
SL = tuple((i, j, s) for i, j in EDGES for s in range(2))
DIR = ORD + SL


def bit(v, i):
    return (v >> i) & 1


def form(g, x):
    return sum((bit(x, i) << g[i]) for i in I)


def supp(d):
    return sum(1 << i for i in d[:2])


def kind(d, e):
    if len(d) > len(e):
        return kind(e, d)
    m, n = supp(d), supp(e)
    if len(e) == 1:
        return "ordinary"
    if len(d) == 1:
        return "in" if m & n else "out"
    return "opposite" if m == n else "share" if m & n else "apart"


def passive(pair):
    return tuple(i for i in I if i not in pair)


def transform(d, g, v):
    if len(d) == 1:
        return (g[d[0]],)
    i, j, s = d
    return (*sorted((g[i], g[j])), s ^ bit(v, i) ^ bit(v, j))


def mirror(d):
    g, v = list(I), 0
    if len(d) == 1:
        return I, supp(d)
    i, j, s = d
    g[i], g[j] = j, i
    if s == 0:  # sign 0 denotes e_i+e_j
        v = supp(d)
    return tuple(g), v


def matmul(a, b):
    return tuple(tuple(sum(u * v for u, v in zip(row, col))
                       for col in zip(*b)) for row in a)


def test_basis():
    """H2,H9,H12. Affine deck action and centre signs, rational columns."""
    def D(x, y):
        return ((x, 0), (0, y))

    unit = D(1, 1)

    def slant(x, y):
        return ((Q(x + y, 2), Q(x - y, 2)),
                (Q(x - y, 2), Q(x + y, 2)))

    def factors(k):
        return [slant(1 + k, 1), slant(1, 1 - k)]

    def mul(xs):
        out = unit
        for x in xs:
            assert x[0][0]*x[1][1] - x[0][1]*x[1][0] > 0
            out = matmul(out, x)
        return out

    word = [D(Q(8, 3), 1), D(1, Q(16, 15)),
            *factors(Q(1, 2)), D(Q(1, 2), 1), *factors(Q(-1, 4))]
    assert mul(word) == ((1, 1), (0, 1))
    x, y = ((0, 1), (1, 0)), D(-1, 1)

    def conjugate(a, z):
        return matmul(matmul(a, z), a)

    path = [conjugate(x, z) for z in word] + [D(1, 2)] + [
        conjugate(y, z) for z in word]
    assert len(path) == 15 and mul(path) == ((1, -1), (1, 1))
    assert all(matmul(z, D(-1, -1)) == matmul(D(-1, -1), z)
               for z in path)

    seen = 0
    for q in (2, 4, 8):
        for x0, x1 in product((Q(1), Q(2), Q(5, 3)), repeat=2):
            p = (x1 / q, x0 / q)
            assert (q*p[0], q*p[1]-x0) == (x1, 0)
            assert p[0]*x0 == p[1]*x1
            for s, t in permutations((0, 1)):
                for c, d in product(range(2), repeat=2):
                    f = (c, d)
                    g = (f[s], f[t])
                    z = tuple(sum((f if j % 2 == 0 else g)[i]
                                  for j in range(q)) % 2 for i in range(2))
                    assert z == (0, 0) if q % 4 == 0 else z == (c ^ g[0], d ^ g[1])
                    seen += 1
        r = Q(2, q)
        assert (-1 + q*r/2, 1 + q*r/2) == (0, 2)
    for u in (Q(1, 2), Q(1), Q(2)):
        assert (u / Q(1, 4)) % 2 == 0
        for ell in (0, 1):
            for b, c, d in product(range(2), repeat=3):
                def gauge(a, t, z, y):
                    return (b*(y//u) + c*((t-a/2)//1) + d*((z-ell*a/2)//1)) % 2
                for a, t, z, y in product((Q(-3, 8), Q(0), Q(11, 8)), repeat=4):
                    v = gauge(a, t, z, y)
                    assert gauge(a+2, t, z, y) ^ v == c ^ (ell*d)
                    assert gauge(a, t, z, y+u) ^ v == b
                    assert gauge(a, t, z+1, y) ^ v == d
                    assert gauge(a+Q(1, 2), t+Q(1, 4), z+Q(ell, 4), y) == v
                    seen += 1
    print("H2,H9,H12  deck and parity checks", seen, "stretches", len(path))


def test_fold():
    """H7–8. Use free letters with an extra central sign on each edge.
    Compare ordered Wilson words up to cyclic shift and reversed inverse.
    """
    count = cells = 0
    # Coordinates (B, A, t, z), elementary links in original i,j,k,l order.
    step = ((-1, 1, 0, 0), (1, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))

    def go(x, a):
        return tuple(i + j for i, j in zip(x, step[a]))

    for n, time, dz in ((4, 2, 2), (8, 2, 2)):
        geoms = [(n, n, 0)]  # u, spatial A-shift, temporal A-shift
        geoms += [(length, 0, delta) for length in (n, 2*n) for delta in (0, n)]
        if n == 8:
            geoms += [(n//2, 0, delta) for delta in (0, n)]
        for (u, b, delta), (r, d, e) in product(geoms, product(range(2), repeat=3)):
            half = u // 2

            def phi(x):
                y, _, t, z = x
                second = t % (2*time) >= time
                return (r*((-y if second else y)//u) + d*(z//dz) + e*second) & 1

            def edge(x, j):
                y, a, t, z = x
                t %= 2*time
                sign = 0
                if t >= time:
                    sign = phi(x) ^ phi(go(x, j))
                    y, a, t = -y, a+delta, t-time
                    j = (1, 0, 2, 3)[j]
                q, y = divmod(y, u)
                a = (a-b*q) % (2*n)
                assert (a-y) % 2 == 0
                h = ((((y*n+a//2)*time+t)*dz+z % dz)*4+j)+1
                return (1 << h) ^ sign

            def ordered(arm, other):
                # The bit at position zero is the central sign. All higher
                # singleton bits are names for independent group elements.
                left, right = tuple(arm), tuple(other)
                vals = left + right
                sign = sum(x & 1 for x in vals) & 1
                letters = tuple(x.bit_length() for x in left)
                letters += tuple(-x.bit_length() for x in reversed(right))
                inv = tuple(-x for x in reversed(letters))
                canonical = min(z[j:]+z[:j] for j in I for z in (letters,inv))
                return sign, canonical

            def face(x, c, f):
                return ordered((edge(x,c), edge(go(x,c),f)),
                               (edge(x,f), edge(go(x,f),c)))

            def points(y, limit):
                return product((y,), range(y % 2, 2*n, 2), range(limit), range(dz))

            original = Counter(face(x, c, f) for y in range(u)
                               for x in points(y, time)
                               for c, f in EDGES)
            folded = Counter()
            links = set()
            for y in range(half+1):
                for x in points(y, 2*time):
                    for j in I:
                        if 0 <= go(x, j)[0] <= half:
                            links.add(edge(x, j) >> 1)
                    for c, f in EDGES:
                        plane = [y, go(x, c)[0], go(x, f)[0], go(go(x, c), f)[0]]
                        if min(plane) < 0 or max(plane) > half:
                            continue
                        if min(plane) == max(plane) and y in (0, half) and x[2] >= time:
                            continue
                        folded[face(x, c, f)] += 1
            assert len(links) == 4*n*u*time*dz
            for side in (0, 1):
                y = side*half
                lam = delta + side*b
                for x in points(y, time):
                    _, a, t, z = x
                    other = (y, a+lam, t+time, z)
                    for j in (2, 3):
                        expected = (int(z == dz-1)*d if j == 3
                                    else int(t == time-1)*(e ^ (side*r)))
                        assert edge(x,j) ^ edge(other,j) == expected
                    # Both interior two-link paths from A to A+2.
                    def path(x0):
                        j = 1-side
                        return edge(x0, j), edge(go(x0, j), 1-j)
                    folded[ordered(path(x),path(other))] += 1
            assert original == folded
            count += 1
            cells += sum(original.values())
    print("H7–8  ordered signed Wilson gluings", count, "plaquettes", cells)


def span(rows):
    pivots = {}
    for x in rows:
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return tuple(pivots.values())


def parity(x):
    return x.bit_count() & 1


def subspace(rows):
    s = {0}
    for x in rows:
        s.update(v ^ x for v in tuple(s))
    return frozenset(s)


def test_stabilizers():
    spaces = {subspace(rows) for rows in product(range(8), repeat=3)}
    assert len(spaces) == 16
    restricted = []
    for h in spaces:
        if all(((x & 1) + ((x & 2) << 1) + ((x & 4) >> 1)) in h for x in h):
            assert 2 not in h or 6 in h
            if (2 in h) == (6 in h):
                restricted.append(h)
                assert 3 not in h or len(h) == 8
    for a, b in product(range(2), repeat=2):
        m = [a+2*a+4*b, b+2*a+4*a, a+2*b+4*a]
        assert (m[0] ^ m[1] == m[2]) == (b == 0)
        if b == 0:
            assert int(m[0] == 3)-int(m[0] == 1) == a
        # An affine transposition of the first two coordinates.
        trace = {}
        for c in range(8):
            trace[c] = sum(((((v & 1) << 1) + ((v & 2) >> 1) +
                              (v & 4)) ^ m[0] ^ c) == v for v in range(8))
        assert sum(trace.values()) == 8
        assert sum(trace[c] for c in (0, 3, 4, 7)) == 8
        assert trace[4] == 4*b
    # H9/H11 act on dual variables by the transposed inverse.
    pulled = set()
    for ell in (0, 1):
        for y in (1, 2, 3, 4, 5, 6, 7):
            if all(parity(y & (b + 2*(a ^ (ell*d)) + 4*d)) == a
                   for a, b, d in product(range(2), repeat=3)):
                pulled.add(y)
    assert pulled == {2, 6}
    # Extract the tag translations invisible to each successive test.
    hidden = [v for v in range(8) if not any(parity(v & m) for m in (2, 4, 6))]
    assert hidden == [0, 1] and [v for v in hidden if not parity(v & 1)] == [0]
    print("H3–5,H11–14  stabilizers", len(spaces),
          "after invariant and first incidence filters", len(restricted))


def actual3(d, x):
    """A representative in the ambient V of the three bits on a quotient."""
    if len(d) == 1:
        return sum(bit(x, k) << i for k, i in enumerate(passive(d)))
    i, j, _ = d
    k, l = passive(d[:2])
    return (bit(x, 0) << i) | (bit(x, 1) << k) | (bit(x, 2) << l)


def restriction_rows(ds, families):
    rows = []
    for a, b in combinations(range(len(ds)), 2):
        d, e = ds[a], ds[b]
        if kind(d, e) not in families:
            continue
        for chi in V[1:]:
            if parity(chi & supp(d)) or parity(chi & supp(e)):
                continue
            rows.append(sum(parity(actual3(ds[t], 1 << j) & chi) << (3*t+j)
                            for t in (a, b) for j in range(3)))
    return rows


def test_ranks():
    cases = [(DIR, {"out"}, 7), (DIR, {"in"}, 16),
             (ORD, {"ordinary"}, 4), (SL, {"share"}, 5),
             (SL, {"share", "apart"}, 4),
             (DIR, {"share", "ordinary"}, 9), (DIR, {"out", "in"}, 4)]
    dims = []
    for ds, f, expected in cases:
        rows = restriction_rows(ds, f)
        dim = 3*len(ds) - len(span(rows))
        assert dim == expected, (f, dim)
        dims.append(dim)
    rows = restriction_rows(SL, {"share"})
    points = set()
    for v, a in product(V, range(2)):
        word = 0
        for n, d in enumerate(SL):
            i,j,_ = d
            k,l = passive(d[:2])
            x = bit(v,i) ^ bit(v,j) ^ a
            y = x + 2*bit(v,k) + 4*bit(v,l)
            word |= y << (3*n)
        assert all(not parity(word & row) for row in rows)
        points.add(word)
    assert len(points) == 32
    # O8, O9 written as ordinary row data, up to the common complement.
    rows = tuple((i, j) for i in I for j in I if j != i)
    good = set()
    for x in range(1 << len(rows)):
        a = {key: bit(x, j) for j, key in enumerate(rows)}
        if all(a[k,i] ^ a[k,j] == a[l,i] ^ a[l,j]
               for i,j in EDGES for k,l in [passive((i,j))]):
            good.add(x)
    assert good == {sum((bit(v,j) ^ bit(t,i)) << u
                        for u,(i,j) in enumerate(rows)) for v,t in product(V,V)}
    assert len(good) == 128
    print("O8–12,O24,H16,H21  dimensions", dims,
          "slant solutions", len(points), "ordinary row solutions", len(good))


def two(d, e, v):
    a, b = supp(d), supp(e)
    return min(v, v ^ a, v ^ b, v ^ a ^ b)


def table_loss(counts):
    p, q = Counter(), Counter()
    for (x, y), n in counts.items():
        p[x] += n
        q[y] += n
    total = sum(p.values())
    inter = sum(Q(n*n, max(p[x], q[y])) for (x, y), n in counts.items() if n)
    return 1-inter/total


def h21(d, v, f, a):
    if len(d) == 1:
        return v
    return v ^ f ^ (a << d[0])


def test_collisions():
    def price(p):
        return 4*(1-p) if p <= Q(1, 2) else 1/p
    for p in (Q(j, 100) for j in range(101)):
        assert p*price(p) <= 1
        assert p*price(p) + (1-p)*price(1-p) == 1+4*p*(1-p)
        assert 2+8*p*(1-p) <= (2 if p in (0, 1) else 4)
    ns = 0
    h16 = 0
    for d, e in combinations(DIR, 2):
        k = kind(d, e)
        tab = {}
        for f, a in product(V, range(2)):
            cnt = Counter((two(d, e, h21(d, v, f, a)),
                           two(d, e, h21(e, v, f, a))) for v in V)
            assert len(cnt) == (8 if k == "opposite" else 4)
            noise = {two(d, e, x ^ y) for x, y in cnt}
            assert len(noise) == 1
            b = noise.pop()
            if k in ("in", "out"):
                i, (j, l, _) = d[0], e
                ext = [x for x in I if x not in (i, j, l)]
                m = sum(bit(f, x) << x for x in ext)
                if k == "out":
                    m ^= (bit(f, j) ^ bit(f, l) ^ a) << j
            elif k == "apart":
                m = (a << d[0]) ^ (a << e[0])
            else:
                m = 0
            assert b == two(d, e, m)
            tab[f,a] = cnt
            ns += 1
        if len(d) == 3:
            for j in range(7):
                ct = Counter()
                for a, wt in enumerate((6-j, j)):
                    ct.update({k: wt*n for k,n in tab[0,a].items()})
                p = Q(j,6)
                assert table_loss(ct) == (2*p*(1-p) if k == "apart" else 0)
                h16 += 1
    orbits = Counter((f.bit_count(), a) for f, a in product(V, range(2)))
    assert len(orbits) == 10
    assert all(n == comb(4, j) for (j, a), n in orbits.items())
    print("H16–17,H21  raw quotient tables", ns, "Bernoulli tests", h16,
          "relative orbits", len(orbits))


def graph_rows():
    for targets in product(range(4), repeat=4):
        yield tuple(-1 if i == j else j for i, j in enumerate(targets))


def conjugate_r(r, g):
    inv = tuple(g.index(i) for i in I)
    return tuple(-1 if r[inv[i]] < 0 else g[r[inv[i]]] for i in I)


def test_combined():
    # A support graph is encoded by its six edge bits. For each it suffices
    # to count the S_4 images of the pair (r,G), then all independent cuts.
    graph = []
    for mask in range(64):
        edges = tuple((i,j) for k,(i,j) in enumerate(EDGES) if bit(mask,k))
        images = [frozenset(tuple(sorted((g[i],g[j]))) for i,j in edges)
                  for g in P4]
        cuts = {tuple(bit(v,i) ^ bit(v,j) for i,j in edges) for v in V}
        assert len(cuts) == (1 << len(span([(1 << i) ^ (1 << j) for i,j in edges])))
        graph.append((images, len(cuts), len(edges)))
    seen = set()
    tests = nonzero_sharp = 0
    for r in graph_rows():
        ss = sum(any(r[k] in pair for k in passive(pair)) for pair in EDGES)
        r_images = [conjugate_r(r,g) for g in P4]
        seen.add(min(r_images))
        for images, nc, ll in graph:
            n = nc*len(set(zip(r_images, images)))
            assert 12*(n-1) >= 6*ss+14*ll
            if 12*(n-1) == 6*ss+14*ll and n > 1:
                assert (n,ss,ll) in ((3,4,0), (8,0,6))
                nonzero_sharp += 1
            tests += 1
    assert len(seen) == 19
    assert nonzero_sharp == 4
    print("H18–20  row orbits", len(seen), "joint graphs", tests,
          "nonconstant sharp arrangements", nonzero_sharp)


def test_witnesses():
    # Matching r with z=0, and the orbit of z_{ij,s,0}=s with empty r.
    for kind_id in (0, 1):
        r0 = (1,0,3,2) if kind_id == 0 else (-1,)*4
        reps = set()
        for g, u in product(P4, V):
            r = conjugate_r(r0, g)
            z = [0]*len(SL)
            for d in SL:
                z[SL.index(transform(d, g, u))] = d[2]*kind_id
            reps.add((r,tuple(z)))
        assert len(reps) == (3,8)[kind_id]
        states = set()
        switched = sign = 0
        for (r,z),v in product(reps,V):
            f = {d:v ^ sum(1 << j for j in I if r[j] == d[0]) for d in ORD}
            for n, d in enumerate(SL):
                f[d] = v ^ (z[n] << d[0])
            states.add(tuple(min(f[d], f[d] ^ supp(d)) for d in DIR))
            d,e = ORD[:2]
            switched += two(d,e,f[d]) != two(d,e,f[e])
            d,e = SL[:2]
            sign += two(d,e,f[d]) != two(d,e,f[e])
        assert len(states) == 16*len(reps)
        assert len(states) % 8 == 0
        assert Q(len(states),8) == 2+Q(6*switched+14*sign,len(states))
        assert table_loss(Counter((x[4],x[5]) for x in states)) == 0
    print("H19  equality examples with 48 and 128 joint symbols")


def test_even():
    # H22–23. Count ordinary and slope differences without using the proposed
    # constants. Keep one pair of intersecting slopes and a disjoint partner.
    d,e = (0,1,0),(0,2,0)
    a,b = ORD[:2]
    g=(0,2,1,3)
    assert transform(d,g,0) == e
    assert all(two(d,e,v) == two(d,e,form(g,v)) for v in V)
    for cyc in ((1,2,0,3), (2,0,1,3)):
        for v in V:
            if not (v ^ form(cyc,v) ^ form(cyc,form(cyc,v))):
                assert two(d,e,v) == 0
    # Uniform residual orbit with a single geometric involution. Each swapped
    # pair has one common difference, fixed points have zero difference.
    checked=0
    for n in (3,4,5):
        worst=Q(0)
        for p in permutations(range(n)):
            if any(p[p[i]] != i for i in range(n)):
                continue
            pairs=[i for i,j in enumerate(p) if i<j]
            for vals in product(range(4), repeat=len(pairs)):
                noise=[0]*n
                for i, x in zip(pairs, vals):
                    noise[i]=noise[p[i]]=x
                hist=Counter(noise)
                col=1-sum(Q(v,n)**2 for v in hist.values())
                worst=max(col,worst)
                checked += 1
        assert worst == {3:Q(4,9),4:Q(1,2),5:Q(16,25)}[n]
    charges = {two((0,1,0),(2,3,0),v) for v in V}
    assert len(charges)==4
    even = [u for u in V if parity(u) == 0]
    def cut(u):
        return tuple(bit(u,i)^bit(u,j) for i,j in EDGES)
    assert len({cut(u) for u in even}) == 4
    assert len({cut(form(p,3)) for p in P4}) == 3
    for n in range(1,41):
        # Both linear bounds checked for the worst permitted collision.
        loss = {1:0,2:0,3:Q(4,9),4:Q(1,2)}.get(n,Q(3,4))
        assert 2*(n-1)>=9*loss
        if n>=4:
            evenloss={4:Q(1,2),5:Q(2,3)}.get(n,Q(3,4))
            assert 2*(n-1) >= max(6,9*evenloss+Q(3,2))
        if n>=8:
            oddloss=0 if n<=10 else Q(1,2) if n==11 else Q(3,4)
            assert 2*(n-1)>=14+9*oddloss
    # Equality case (H22): index b is moved by single sign flips.
    def signed_table(x,w):
        return tuple((parity(x),bit(w ^ x,i) ^ bit(w ^ x,j) ^ s,
                      *(bit(w,k) for k in passive((i,j)))) for i,j,s in SL)
    def matching_table(t,v):
        return tuple((0,bit(v,i)^bit(v,j),bit(v,k)^bit(t,l),bit(v,l)^bit(t,k))
                     for i,j,s in SL for k,l in [passive((i,j))])
    for signed in (True,False):
        table=Counter()
        letters=Counter()
        mismatch=0
        f=signed_table if signed else matching_table
        xs=V if signed else (3,5,6)
        seen=set()
        for x,w in product(xs,V):
            state=f(x,w)
            seen.add(state)
            letters[state[0]] += 1
            mismatch += f(x ^ (3 if signed else 0),w)[SL.index(e)] != state[SL.index(e)]
            def project(line):
                bb,t,k,l=state[SL.index(line)]
                return bb,t^k,l
            table[project(d),project(e)] += 1
        dx = table_loss(table)
        le = Q(mismatch,16*len(xs))
        assert (dx,le) == ((Q(1,2),1) if signed else (Q(4,9),0))
        assert Q(len(seen),len(letters)) == 2+9*dx+Q(3,2)*le
    # H23 coefficient 9, checked on all ordinary non-empty column orbits.
    p = Counter()
    for r in graph_rows():
        images = {conjugate_r(r,g) for g in P4}
        hist = Counter(tuple(int(row[k] in (0,1)) for k in (2,3)) for row in images)
        delta = 1-sum(Q(t,len(images))**2 for t in hist.values())
        assert 2*(len(images)-1) >= 9*delta
        p[len(images),delta] += 1
    assert p[3,Q(4,9)] == 3
    print("H22–23  involution profiles", checked,
          "two equality cases, ordinary collision types", len(p))


def test_unconditional():
    # H24–25: optimize each row over all ordered decompositions on the
    # indicated rational grid, either size allowed for every cell.
    checks=0
    for denom in (1,2,3,4,5,6,8,12,20,30,48,60):
        for a, mode in ((1,"pair"),(2,"pair"),(1,"same")):
            best=[Q(0)]
            for total in range(1,denom*a+1):
                vals=[]
                for ticks in range(1,total+1):
                    r=Q(ticks,denom)
                    for b in (1,2):
                        if mode=="pair":
                            if r>min(a,b):
                                continue
                            support=min(a*b,6*r)
                            cost=r*Q(a+b,2)
                            delta=r*(1-r/max(a,b))
                            assert support>=cost+delta
                            rem=support-cost-2*delta+r*(a!=b)/2
                        else:
                            rem=min(b,6*r)-b*r-2*r*(1-r)
                        vals.append(best[total-ticks]+rem)
                        checks+=1
                best.append(min(vals))
            assert best[-1] == 0
    # Two opposite mixed stars. These test the scalar bound only.
    a,b=(2,1,1),(1,1,2)
    sp={(0,0):1,(0,1):1,(1,2):1,(2,2):1}
    assert table_loss(sp)==Q(1,2)
    assert sum(v*(a[i]!=b[j]) for (i,j),v in sp.items())==4
    assert sum(a[i]*b[j] for i,j in sp)==8
    assert sum(v*(a[i]+b[j]) for (i,j),v in sp.items())==12
    print("H24–25  rational row minimizations",checks,"cell transitions")


def test_old_spectra():
    # One representative per type, all rational mixtures with denominator 8.
    def read(d, v, t):
        if len(d) == 1:
            return v ^ (15*bit(t,d[0]))
        i,j,_ = d
        k,l = passive((i,j))
        return v ^ (bit(t,l) << k) ^ (bit(t,k) << l)

    pairs = {kind(d,e):(d,e) for d,e in combinations(DIR,2)}
    assert len(pairs) == 6
    nchecks = 0
    for aa in range(9):
        for bb in range(9-aa):
            mult = (12*(8-aa-bb), 3*aa, 4*bb)
            z, w = Q(24-3*aa-4*bb,24), 1-Q(aa,4)
            expected = {"ordinary":[1,1,z,z], "opposite":[1]*8, "out":[1]*4,
                        "in":[1,z,z,z], "share":[1,1,z,z], "apart":[1,z,z,w]}
            assert 0 <= 1-w*w <= 2*(1-z*z)
            for k, (d,e) in pairs.items():
                hist = Counter()
                for t in range(8):
                    orbit = min(t.bit_count(), 4-t.bit_count())
                    # Use signed Fourier characters, not singular values.
                    hist[two(d,e,read(d,0,t) ^ read(e,0,t))] += mult[orbit]
                vals = [sum(Q(n*(-1)**parity(chi & x),96) for x,n in hist.items())
                        for chi in V if not (parity(chi & supp(d)) or parity(chi & supp(e)))]
                assert sorted(vals) == sorted(expected[k])
                assert sum(x*x for x in vals) == len(vals)*sum(Q(n,96)**2
                                                              for n in hist.values())
                nchecks += 1
            d,e=(0,1,0),(2,3,0)
            both = swap = 0
            for v,t in product(V,range(8)):
                def perm(z):
                    return (z >> 2) | ((z & 3) << 2)
                c = mult[min(t.bit_count(),4-t.bit_count())]
                a1 = two(d,e,read(d,v,t))
                a2 = two(d,e,read(d,perm(v),perm(t)))
                both += c*(a1 != a2)
                swap += c*(bit(t,0) != bit(t,1))
            T,S = Q(both,1536),Q(swap,1536)
            assert 2*T-1 == Q(aa,8)
            assert Q(3,2)*S-Q(3,4)*Q(aa,8) == Q(bb,8)
            assert -1+6*(T+S) == 2+Q(6*aa+4*bb,8)
    triples = 0
    for values in product(I, repeat=3):
        pairs0 = Counter((values[i],values[j]) for i,j in permutations(range(3),2))
        cnt = Counter(values)
        assert sum(max(pairs0[i,j] for j in I) for i in I)*2 <= (
            6 + sum(pairs0[i,i] for i in I))
        assert all(pairs0[i,j]+cnt[i]*(i == j) == cnt[i]*cnt[j] for i,j in product(I,I))
        triples += 1
    for d,e in combinations(DIR,2):
        a, u = mirror(d)
        b, v = mirror(e)
        # Signed columns, checked on each standard basis vector.
        for i in I:
            def act(x,g,w):
                return (g[x[0]],x[1]^bit(w,x[0]))
            def ab(x):
                return act(act(x,b,v),a,u)
            x=(i,0)
            y=x
            p = {"share":3,"in":4}.get(kind(d,e),2)
            for _ in range(p):
                y=ab(y)
            assert y == x
            if p == 4:
                assert act(act(act(x,a,u),b,v),a,u) == ab(ab(act(x,b,v)))
    print("O12–21  signed spectra", nchecks, "ordered triple tests", triples)


def test_orientation():
    # O22–27. Different encoding: signed tournament arrows, two choices per end.
    counts = Counter()
    for choice in product(range(4), repeat=6):
        arrows = tuple((edge[q//2], (-1)**(q%2)) for edge,q in zip(EDGES,choice))
        score = [sum(t for i,t in arrows if i == j) for j in I]
        w = 4*sum(t*t for t in score)
        assert 0 <= w <= 56
        counts[Q(w-24,96)] += 1
    assert min(counts) == Q(-1,4) and max(counts) == Q(1,3)
    # Build all subgroups by adjoining a permutation to a known subgroup.
    comp = {(g,h):tuple(g[h[i]] for i in I) for g,h in product(P4,P4)}
    some = [frozenset((I,))]
    groups = set(some)
    while some:
        s = some.pop()
        for x in P4:
            if x in s:
                continue
            ext = set(s)
            stack = [x]
            while stack:
                y = stack.pop()
                if y not in ext:
                    ext.add(y)
                    stack.extend(comp[y,z] for z in ext)
                    stack.extend(comp[z,y] for z in ext)
            t = frozenset(ext)
            if t not in groups:
                groups.add(t)
                some.append(t)
    assert len(groups) == 30
    for h in groups:
        if all(sum(i != g[i] for i in I) != 2 for g in h):
            assert len(h) <= 12
            if any(all(g[i] == i for g in h) for i in I):
                assert len(h) <= 3
        if all(comp[g,g] != I or g == I for g in h):
            assert len(h) <= 3
    def sign(g):
        return sum(g[i] > g[j] for i,j in EDGES) % 2
    base = {(d,k):sign((i,j,k,l))*(1-s) for d in SL for i,j,s in (d,)
            for k,l in permutations(passive((i,j)))}
    images = set()
    for g,u in product(P4,V):
        out = {}
        for (d,k), a in base.items():
            i,j,s = d
            high = g[i] > g[j]
            xi = bit(u,j)^s^1 if high else bit(u,i)
            out[transform(d,g,u),g[k]] = a^xi
        images.add(tuple(out[k] for k in sorted(out)))
    assert len(images) == 32
    print("O22–27  signed orientations", sum(counts.values()),
          "permutation subgroups", len(groups), "last orbit", len(images))


if __name__ == "__main__":
    test_basis()
    test_fold()
    test_stabilizers()
    test_ranks()
    test_collisions()
    test_combined()
    test_witnesses()
    test_even()
    test_unconditional()
    test_old_spectra()
    test_orientation()

