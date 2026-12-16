#!/usr/bin/env python3
"""Exact finite checks for BC1--19. Standard library, no files or network."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod
from random import Random


rng = Random(13520261216)
counts = Counter()
one = (1, 0, 0, 0)
group = tuple(tuple(s * int(j == k) for j in range(4))
              for s in (-1, 1) for k in range(4))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(x):
    a, b, c, d = x
    return a, -b, -c, -d


def path(values):
    ans = one
    for x in values:
        ans = mul(ans, x)
    return ans


def line_gauge(values):
    w = len(values)
    k = w // 2
    g = [one] * (w + 1)
    for j in range(k):
        g[j+1] = mul(g[j], values[j])
    for j in range(w-1, k, -1):
        g[j] = mul(g[j+1], inv(values[j]))
    new = [path((g[j], x, inv(g[j+1]))) for j, x in enumerate(values)]
    assert all(x == one for j, x in enumerate(new) if j != k)
    assert new[k] == path(values)
    return tuple(g), tuple(new)


def test_lines():
    assert mul(group[1], group[2]) != mul(group[2], group[1])
    for w in (3, 4, 5):
        outputs = set()
        for xs in product(group, repeat=w):
            g, new = line_gauge(xs)
            record = g[1:-1], new[w//2]
            assert record not in outputs
            outputs.add(record)
            restored = tuple(path((inv(g[j]), y, g[j+1])) for j, y in enumerate(new))
            assert restored == xs
        assert len(outputs) == len(group)**w
        counts["Q8_line_bijections"] += len(outputs)
    xs = list(group[:5])
    ys = list(xs)
    ys[2] = tuple(-u for u in xs[2])
    assert line_gauge(xs)[0] == line_gauge(ys)[0]
    assert path(xs) == tuple(-u for u in path(ys))
    for z in group:
        assert path((xs[2], z, inv(xs[2]))) == path((ys[2], z, inv(ys[2])))
        counts["same_adjoint_opposite_center"] += 1


def pack_int(z):
    bits = bin(1 + abs(z))[2:]
    return str(int(z < 0)) + "0" * (len(bits) - 1) + bits


def read_int(bits, cursor):
    sign = int(bits[cursor])
    cursor += 1
    first = bits.index("1", cursor)
    stop = 2*first-cursor+1
    v = int(bits[first:stop], 2)-1
    return (-v if sign else v), stop


def pack_vec(v):
    return "".join(map(pack_int, v))


def read_vec(bits, cursor):
    out = []
    for _ in range(4):
        v, cursor = read_int(bits, cursor)
        out.append(v)
    return tuple(out), cursor


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def cell(v, q, j):
    return tuple((a*q*(1 << j)) // 1 for a in v)


def step(v, axis, by, ny, nz):
    z = list(v)
    z[axis] += by
    if axis == 2:
        z[axis] %= ny
    if axis == 3:
        z[axis] %= nz
    return tuple(z)


def test_geometry(w, ny, nz, d=3):
    k = w // 2
    B = ny*nz
    m = (2*w-1)*B
    n = (3*w-2)*B

    def shift(v, axis, by=1):
        return step(v, axis, by, ny, nz)

    vertices = list(product(range(-d, d+1), range(w+1), range(ny), range(nz)))
    points = set(vertices)
    edges = {(v, a) for v in vertices for a in range(4) if shift(v, a) in points}
    raw = {e: rng.choice(group) for e in sorted(edges)}
    W = {e for e in edges if e[0][1] in (0, w) and e[1] != 1}
    E = {e for e in edges-W if abs(e[0][0]) == d and e[1] != 0}
    M = {e for e in edges-W if e[0][0] == 0 and e[1] != 0}
    tree = {e for e in M if e[1] == 1 and e[0][1] != k}
    X = M-tree
    assert len(M) == n and len(X) == m
    g = {v: one for v in points}
    lines = list(product(range(ny), range(nz)))
    for y, z in lines:
        vals = [raw[((0, x, y, z), 1)] for x in range(w)]
        frames, _ = line_gauge(vals)
        for x, f in enumerate(frames):
            g[(0, x, y, z)] = f

    def transform(e):
        v, a = e
        return path((g[v], raw[e], inv(g[shift(v, a)])))

    new = {e: transform(e) for e in edges}
    for e in W | E:
        assert new[e] == raw[e]
    for e in tree:
        assert new[e] == one
    for e in edges:
        v, a = e
        assert path((inv(g[v]), new[e], g[shift(v, a)])) == raw[e]
    counts["edges"] += len(edges)

    def square(v, a, b):
        return (v, a), (shift(v, a), b), (shift(v, b), a), (v, b)

    def real(field, face):
        x, y, z, u = (field[e] for e in face)
        return path((x, y, inv(z), inv(u)))[0]

    faces = {}
    cuts = set()
    for v in vertices:
        for a, b in combinations(range(4), 2):
            f = square(v, a, b)
            if not all(e in edges for e in f):
                continue
            key = frozenset(f)
            assert key not in faces
            faces[key] = f
            assert real(raw, f) == real(new, f)
            if key & X:
                if a == 0:
                    assert len(key & X) == 1 and not (key & (W | E))
                    cuts.add(key)
                else:
                    assert key <= M | W
            if a == 0 and key & W:
                assert not (key & X)
    assert len(cuts) == 2*m
    counts["plaquettes"] += len(faces)
    counts["crossing_plaquettes"] += len(cuts)
    independent = {((0, x, y, z), 2)
                   for x in range(1, w, 2) for y in range(ny)
                   for z in range(0, 2*(nz//2), 2)}
    assert independent <= X
    assert len(independent) == (w//2)*ny*(nz//2)
    assert 27*len(independent) >= n
    assert all(len(key & independent) <= 1 for key in faces)
    counts["BC20_independent_edges"] += len(independent)

    def staple(field, e, sign):
        v, a = e
        t0 = v if sign == 1 else shift(v, 0, -1)
        lo = t0, 0
        hi = shift(t0, a), 0
        mid = shift(v, 0, sign), a
        if sign == 1:
            s = path((field[lo], field[mid], inv(field[hi])))
        else:
            s = path((inv(field[lo]), field[mid], field[hi]))
        f = frozenset((lo, hi, mid, e))
        assert f in cuts
        assert all(abs(p[0]) <= 1 and abs(shift(p, a)[0]) <= 1 for p, a in f)
        return s, f

    time_values = {(e, sign): staple(new, e, sign)
                   for e in sorted(X) for sign in (-1, 1)}
    assert {f for _, f in time_values.values()} == cuts
    for (e, _), (s, f) in time_values.items():
        assert dot(new[e], s) == real(new, faces[f])

    # Only the free neighbor's gauge changes. The selected time edge
    # exhausts Q8, with every crossing staple and all central data fixed.
    pivot = (1, 1, 0, 0)
    private = ((0, 1, 0, 0), 0)
    orbit = set()
    incident = [e for e in edges if e[0] == pivot or shift(*e) == pivot]
    assert not set(incident) & (M | W | E)
    for h in group:
        moved = dict(new)
        for e in incident:
            moved[e] = mul(h, new[e]) if e[0] == pivot else mul(new[e], inv(h))
        orbit.add(moved[private])
        for key, target in time_values.items():
            assert staple(moved, *key) == target
        counts["gauge_seed_symmetries"] += 1
    assert orbit == set(group)

    # An explicit lossless coarse-code round trip, Delta = 1/16.
    beta = 15
    q = 16
    coarse = {e: cell(new[e], q, 0) for e in X}
    anchors = sorted(e for e in X if e[1] == 1 or e[0][1] in (1, w-1))
    assert len(anchors) == 5*B
    order = []
    paid = set(cuts)
    for y, z in lines:
        for a in (2, 3):
            for xs in (range(1, k+1), range(w-1, k, -1)):
                for l, r in zip(xs, xs[1:]):
                    f = frozenset(square((0, min(l, r), y, z), 1, a))
                    prev = (0, l, y, z), a
                    nxt = (0, r, y, z), a
                    assert len(f & tree) == 2 and f & X == {prev, nxt}
                    assert f not in paid
                    paid.add(f)
                    assert dot(new[prev], new[nxt]) == real(new, faces[f])
                    order.append((prev, nxt))
    assert len(paid) == 3*m-5*B
    assert len(order)+len(anchors) == m
    text = "1" + "".join(pack_vec(coarse[e]) for e in anchors)
    text += "".join(pack_vec(sub(coarse[nxt], coarse[prev])) for prev, nxt in order)
    text += "".join(pack_vec(sub(cell(s, q, 0), coarse[e]))
                    for (e, _), (s, _) in time_values.items())
    text += "0" * (2*m)  # all residuals on this Q8 example are zero
    out = {}
    pos = 1
    for e in anchors:
        out[e], pos = read_vec(text, pos)
    for prev, nxt in order:
        diff, pos = read_vec(text, pos)
        out[nxt] = add(out[prev], diff)
    assert out == coarse
    for (e, _), (s, _) in time_values.items():
        diff, pos = read_vec(text, pos)
        assert add(diff, out[e]) == cell(s, q, 0)
    assert text[pos:] == "0"*(2*m)
    # The actual Q8 stream can be bounded more sharply from the integer
    # coordinates directly.  At beta=15 all box indices are 0 or +/-16.
    assert len(text) <= 1+5*B*40+48*(3*m-5*B)+2*m
    counts["coarse_prediction_faces"] += len(paid)
    counts["coarse_codewords"] += 1


def sphere_point():
    a, b, c = (rng.randrange(-13, 14) for _ in range(3))
    d = rng.randrange(5, 18)
    s = a*a + b*b + c*c
    v = tuple(F(j, d*d+s) for j in (d*d-s, 2*d*a, 2*d*b, 2*d*c))
    assert dot(v, v) == 1
    return v


def corner(v, q, j):
    return tuple(F(i, q << j) for i in cell(v, q, j))


def refinements(x, y, q, j):
    prefix = "1"*j + "0"
    for i in range(1, j+1):
        for v in (x, y):
            old = cell(v, q, i-1)
            cur = cell(v, q, i)
            for a, b in zip(old, cur):
                assert b-2*a in (0, 1)
                prefix += str(b-2*a)
    return prefix


def read_refinements(x0, y0, text):
    j = text.index("0")
    assert len(text) == 1 + 9*j
    data = list(x0+y0)
    for p in range(j+1, len(text), 8):
        data = [2*v+int(z) for v, z in zip(data, text[p:p+8])]
    return tuple(data[:4]), tuple(data[4:])


def test_increment():
    for j in (0, 1, 2, 4, 8, 11):
        beta = 4**j - 1
        q = 4 << j
        assert q*q == 16*(1+beta)
        for _ in range(32):
            x, y = sphere_point(), sphere_point()
            x0, y0 = corner(x, q, 0), corner(y, q, 0)
            u = beta * dot(sub(x, x0), sub(y, y0))
            linear = beta * (dot(x, y0)+dot(x0, y)-dot(x0, y0))
            assert linear + u == beta * dot(x, y)
            assert 0 <= u <= F(1, 4)
            # A formal linear combination of exponentials with rational exponents.
            rhs = Counter()
            prev = F(0)
            for depth in range(13):
                xj, yj = corner(x, q, depth), corner(y, q, depth)
                v = beta * dot(sub(xj, x0), sub(yj, y0))
                assert 0 <= prev <= v <= u
                assert u-v <= F(1, 2 << depth)
                assert v == 0 or depth > 0
                if depth:
                    rhs[linear + prev] -= 1
                rhs[linear + v] += 1
                assert {z: a for z, a in rhs.items() if a} == {linear+v: 1}
                prev = v
                code = refinements(x, y, q, depth)
                rx, ry = read_refinements(cell(x, q, 0), cell(y, q, 0), code)
                assert rx == cell(x, q, depth) and ry == cell(y, q, depth)
                counts["dyadic_increment_depths"] += 1
    assert 1+F(1, 6)/(1-F(2, 3)) == F(3, 2)
    assert F(3, 2)**2/F(4, 3)**3 == F(243, 256)
    assert (1-F(243, 256))/2 > F(1, 40)
    assert F(64)+F(320, 3) < (2*(F(26, 3)-2))**2
    assert F(26, 3)**8 < 2**25
    assert 3*33+2+9*3 == 128 and 2*128 < 3*86
    # Lower chord bound divided by Delta and the peak-density exponent.
    assert 2*(F(3, 2)-F(3, 2)**3*F(1, 4)**2/6) > 2
    assert 6*F(5, 2)**2/2/16 == F(75, 64)
    # Exact cardinality bounds cover w=3 and odd periodic lengths.
    for w, nz in product(range(3, 67), range(4, 68)):
        assert 27*(w//2)*(nz//2) >= (3*w-2)*nz
        counts["BC20_size_checks"] += 1
    for z in range(-2048, 2049):
        bits = pack_int(z)
        assert read_int(bits+"0101", 0) == (z, len(bits))
        assert len(bits) == 2*(abs(z)+1).bit_length()
        counts["signed_integer_decodings"] += 1


def normalize(tab):
    total = sum(tab.values())
    assert total > 0
    return {k: F(v, total) for k, v in tab.items()}


def project(tab, func):
    out = defaultdict(F)
    for key, mass in tab.items():
        out[func(key)] += mass
    return dict(out)


def tv(p, q):
    return sum(abs(p.get(x, 0)-q.get(x, 0)) for x in p.keys() | q.keys()) / 2


FAIL = -1


def test_pair():
    # A discrete positive analogue of BC1--4. The interaction is 2**(x*y).
    # The integer truncations 0, 2*(x//2), x provide the exact increments.
    # Depth two is collapsed to the common failure letter.
    bits = range(2)
    values = range(4)
    we = list(product(bits, repeat=2))
    kernel, km, kt, kap, dec = {}, {}, {}, {}, {}
    for w, e in we:
        data = {}
        for x, y in product(values, repeat=2):
            a = 1+(w+1)*(x+1)
            b = 2+(1+w)*(3-y)+e*(1+y)**2
            exps = (0, 4*(x//2)*(y//2), x*y)
            partial = 0
            for j, power in zip((0, 1, FAIL), exps):
                increment = 2**power - partial
                assert increment >= 0
                if increment:
                    data[x, y, j] = a*b*increment
                partial += increment
            assert partial == 2**(x*y)
        law = kernel[w, e] = normalize(data)
        for x, v in project(law, lambda item: item[0]).items():
            km[w, e, x] = v
        for j, v in project(law, lambda item: item[2]).items():
            kt[w, e, j] = v
        for (x, j), v in project(law, lambda item: item[::2]).items():
            kap[w, e, x, j] = v/km[w, e, x]
            if j != FAIL:
                u = v/kt[w, e, j]
                assert dec.setdefault((w, j, x), u) == u
                assert km[w, e, x]*kap[w, e, x, j] == kt[w, e, j]*dec[w, j, x]
                counts["local_decoder_identities"] += 1
    assert any(kap[w, 0, x, 0] != kap[w, 1, x, 0] for w in bits for x in values)
    for w, e in we:
        # A wrong completion that fixes y=0 always emits 0, even though
        # the physical chance of 0 at x>0 is smaller than 1.
        fake = sum(dec[w, 0, x]/kap[w, e, x, 0] for x in values)
        assert fake > 1
        counts["wrong_completion_counterexamples"] += 1
    for w in bits:
        for c in (0, 1):
            assert sum(dec.get((w, c, x), 0) for x in values) == 1
        fail_posterior = [km[w, e, 3]*kap[w, e, 3, FAIL]/kt[w, e, FAIL] for e in bits]
        assert fail_posterior[0] != fail_posterior[1]
        counts["failure_loses_separation"] += 1

    # Each row r = (wall, endpoint, middle, neighbor, report).
    # Exterior weights introduce two different, correlated laws sharing
    # the same physical kernel given the walls and endpoints.
    rows = [(w, e, x, y, j) for w, e in we for x, y, j in kernel[w, e]]
    exterior = [normalize({(p, q): 1+(1+p[0]+2*q[1])*(1+p[1]+q[0])
                            for p, q in product(we, repeat=2)}),
                normalize({(p, q): 6+2*(p[1] == q[1])+p[0]+4*q[0]
                            for p, q in product(we, repeat=2)})]
    local = [normalize({(w, e, x): 2+w+2*x+(idx+1)*(e+1)*(4-x)
                        for w, e in we for x in values}) for idx in bits]
    psi = []
    for law in local:
        pw = project(law, lambda z: z[0])
        pwm = project(law, lambda z: (z[0], z[2]))
        psi.append({(w, x): pwm[w, x]/pw[w] for w in bits for x in values})
    krow = {r: kernel[r[:2]][r[2:]] for r in rows}
    laws = [{}, {}, {}, {}]  # R, rho, selected law, regenerated product
    for r, s in product(rows, repeat=2):
        rs = r, s
        k = krow[r]*krow[s]
        ext = r[:2], s[:2]
        laws[0][rs] = k*exterior[0][ext]
        laws[1][rs] = k*exterior[1][ext]
        laws[2][rs] = laws[1][rs]*(1+(r[3]+1)*(s[2]+2)+3*r[1]*r[2])
        laws[3][rs] = (local[0][r[:3]]*local[1][s[:3]] * k /
                       (km[r[:3]]*km[s[:3]]))
    laws[2] = normalize(laws[2])
    assert all(sum(law.values()) == 1 for law in laws)
    counts["paired_records"] += len(laws[0])
    base = lambda pair: tuple(r[:3] for r in pair)
    retained_r = project(laws[0], base)
    retained_p = project(laws[3], base)
    wrong_product = {tuple(t+(0, 0) for t in b): p for b, p in retained_p.items()}
    dist = tv(laws[0], laws[3])
    assert dist == tv(retained_r, retained_p)
    assert dist < tv(laws[0], wrong_product)
    counts["tv_regeneration_equalities"] += 1

    def key(pair, A, mode):
        ws = tuple(pair[i][0] for i in A)
        es = tuple(pair[i][1] for i in A)
        xs = tuple(pair[i][2] for i in A)
        ts = tuple(pair[i][4] for i in A)
        rest = tuple(pair[i][:4] for i in bits if i not in A)
        if mode == 0:
            side = ()
        elif mode == 1:
            side = rest
        else:
            side = (sum(sum(t) for t in rest)+sum(ws)) % 2
        return (ws, side), es, xs, ts

    distinct_denom = selected_shift = negative = 0
    for A in ((0,), (1,), (0, 1)):
        for mode in (0, 1, 2):
            tabs = [project(law, lambda rs: key(rs, A, mode)) for law in laws]
            R, rho, nu, regen = tabs
            assert R.keys() == rho.keys() == nu.keys() == regen.keys()
            sums = []
            for law in tabs[:3]:
                pv = project(law, lambda t: t[0])
                pve = project(law, lambda t: t[:2])
                pvm = project(law, lambda t: t[::2])
                pvt = project(law, lambda t: (t[0], t[3]))
                pvet = project(law, lambda t: (t[0], t[1], t[3]))
                pvem = project(law, lambda t: t[:3])
                pvmt = project(law, lambda t: (t[0], t[2], t[3]))
                sums.append((pv, pve, pvm, pvt, pvet, pvem, pvmt))
            markov = [F(0)]*3
            cross = [F(0)]*2
            selected = F(0)
            for g in R:
                v, es, xs, ts = g
                ws = v[0]
                k_m = prod(km[w, e, x] for w, e, x in zip(ws, es, xs))
                k_t = prod(kt[w, e, t] for w, e, t in zip(ws, es, ts))
                k_c = prod(kap[w, e, x, t] for w, e, x, t in zip(ws, es, xs, ts))
                predict = prod(psi[idx][w, x] for idx, w, x in zip(A, ws, xs))
                success = FAIL not in ts
                if success:
                    decoder = prod(dec[w, t, x] for w, t, x in zip(ws, ts, xs))
                    assert k_m*k_c == k_t*decoder
                denom = []
                for idx, sums_h in enumerate(sums):
                    pv, pve, pvm, pvt, pvet, pvem, pvmt = sums_h
                    q = pvt[v, ts]/pv[v]
                    denom.append(q)
                    q_e = pvet[v, es, ts]/pve[v, es]
                    if idx < 2:
                        assert q_e == k_t and pvem[v, es, xs]/pve[v, es] == k_m
                        q_m = pvm[v, xs]/pv[v]
                        q_cm = pvmt[v, xs, ts]/pvm[v, xs]
                        cross[idx] += R[g]*q_cm/k_c
                        if success:
                            assert k_t/q == (k_m/q_m)*(k_c/q_cm)
                            counts["BC10_cross_law"] += 1
                    else:
                        selected += nu[g]*k_t/q_e
                        selected_shift += int(q_e != k_t)
                    if success:
                        correction = predict*k_c/(decoder*q)
                        assert k_t/q == (k_m/predict)*correction
                        markov[idx] += regen[g]/correction
                        negative += int(correction < 1)
                        counts["BC11_predictor_changes"] += 1
                distinct_denom += int(denom[0] != denom[1])
            assert all(0 < u <= 1 for u in markov+cross+[selected])
            assert selected == 1
            counts["whole_projection_exponential_bounds"] += 6
            counts["subset_and_condition_pairs"] += 1
    assert distinct_denom and selected_shift and negative
    counts["different_true_denominators"] = distinct_denom
    counts["selected_numerator_differs"] = selected_shift
    counts["negative_log_corrections"] = negative


def test_small_examples():
    joint = {(m, e): F(1, 4) for m, e in product((0, 1), repeat=2)}
    reported = project(joint, lambda u: (u[1], u[1]))
    assert tv(joint, joint) == 0 and tv(reported, joint) == F(1, 2)
    counts["unconditional_TV_counterexample"] += 1
    # Discrete analogue of the posterior collision bound used in BC19.
    # A randomized channel on a uniform cube.
    for n in (2, 3, 4, 5):
        ms = list(product(range(2), repeat=n))
        for D in (2, 3, 4):
            p = {x: normalize({j: rng.randint(1, 8) for j in range(D)}) for x in ms}
            pt = {j: sum(p[x][j] for x in ms)/len(ms) for j in range(D)}
            posterior = {j: {x: p[x][j]/pt[j]/len(ms) for x in ms} for j in range(D)}
            for r in range(n):
                volume = sum(sum(x) <= r for x in ms)
                collision = F(0)
                affinity = F(0)
                for x, y in product(ms, repeat=2):
                    gap = sum(a != b for a, b in zip(x, y))
                    mass = sum(pt[j]*posterior[j][x]*posterior[j][y] for j in range(D))
                    affinity += mass*F(1, 2**gap)
                    if gap <= r:
                        collision += mass
                assert collision <= F(D*volume, len(ms))
                assert affinity <= collision+F(1, 2**(r+1))
                counts["posterior_collision_bounds"] += 1


def test_circle_comparison():
    # Integrate powers of cos times a Fourier mode via binomial coefficients.
    def moment(j, l):
        if l < abs(j) or (l+j) % 2:
            return F(0)
        return F(comb(l, (l+j)//2), 2**l)

    def coefficient(j, l):
        return moment(j, l)/factorial(l)

    for j in range(13):
        for l in range(25):
            lhs = sum((a+1)*coefficient(j, a+1)*coefficient(0, l-a)
                      - (l-a+1)*coefficient(j, a)*coefficient(0, l-a+1)
                      for a in range(l+1))
            integral = (moment(j-1, l)-moment(j+1, l))/2
            rhs = F(2**(l+1), factorial(l))*integral**2
            assert lhs == rhs >= 0
            counts["U1_convolution_coefficients"] += 1


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are checked.")
    test_lines()
    for i, w in enumerate((3, 4, 5, 6, 7, 8)):
        test_geometry(w, 4+i%2, 5-i%2)
    test_increment()
    test_pair()
    test_small_examples()
    test_circle_comparison()
    for key in sorted(counts):
        print(key, counts[key])
    print("BC checks passed")


if __name__ == "__main__":
    main()
