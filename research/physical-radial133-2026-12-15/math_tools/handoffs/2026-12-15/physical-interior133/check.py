"""Finite, offline checks for IN1-IN29. Python 3.10+, standard library only."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, sqrt
from random import Random

checks = Counter()


def check(tag, condition):
    if not condition:
        raise AssertionError(tag)
    checks[tag] += 1


def bit_indices(v):
    while v:
        bit = v & -v
        yield bit.bit_length() - 1
        v ^= bit


def image(v, columns):
    out = 0
    for j in bit_indices(v):
        out ^= columns[j]
    return out


def gf2_basis(columns):
    """Image basis and one preimage of each pivot, as integers over GF(2)."""
    basis = {}
    for i, col in enumerate(columns):
        src = 1 << i
        while col:
            lead = col.bit_length() - 1
            if lead not in basis:
                basis[lead] = col, src
                break
            pivot, x = basis[lead]
            col ^= pivot
            src ^= x
    return basis


def preimage(v, basis):
    src = 0
    while v:
        col, x = basis[v.bit_length() - 1]
        v ^= col
        src ^= x
    return src


def complex_cells(n, dim, torus=False):
    cells = []
    for p in range(dim + 1):
        part = []
        for dirs in combinations(range(dim), p):
            parts = [range(n + int(not torus and i not in dirs)) for i in range(dim)]
            part.extend((v, dirs) for v in product(*parts))
        cells.append(part)
    return cells


def on_boundary(cell, n):
    v, dirs = cell
    return any(i not in dirs and x in (0, n) for i, x in enumerate(v))


def coboundary(cells, p, mod=None):
    idx = {cell: j for j, cell in enumerate(cells[p])}
    cols = [0] * len(idx)
    for j, (v, dirs) in enumerate(cells[p + 1]):
        for i in dirs:
            short = tuple(k for k in dirs if i != k)
            end = list(v)
            end[i] = (end[i] + 1) % mod if mod else end[i] + 1
            for w in (v, tuple(end)):
                cols[idx[(w, short)]] ^= 1 << j
    return cols


def cohomology(cells, mod=None):
    mat = [coboundary(cells, i, mod) for i in range(len(cells) - 1)]
    ranks = [0] + [len(gf2_basis(cols)) for cols in mat] + [0]
    for i in range(len(mat) - 1):
        check("d squared", all(image(x, mat[i + 1]) == 0 for x in mat[i]))
    return tuple(len(c) - a - b for c, a, b in zip(cells, ranks, ranks[1:]))


def topology():
    # 4-cube [0,3]^4 containing [1,2]^4.  Boundary and relative solves.
    cells = complex_cells(3, 4)
    wall = [[x for x in c if on_boundary(x, 3)] for c in cells]
    shell = [[x for x in c if x != ((1, 1, 1, 1), (0, 1, 2, 3))] for c in cells]
    check("box", cohomology(cells) == (1, 0, 0, 0, 0))
    check("S3", cohomology(wall) == (1, 0, 0, 1, 0))
    check("shell", cohomology(shell) == (1, 0, 0, 1, 0))
    check("T3 contrast", cohomology(complex_cells(3, 3, True), 3) == (1, 3, 3, 1))

    def inner(cell):
        v, dirs = cell
        return all(1 <= x and x + int(i in dirs) <= 2 for i, x in enumerate(v))

    d1 = coboundary(cells, 1)
    d2 = coboundary(cells, 2)
    nfaces = len(cells[2])
    ie = sum(1 << j for j, e in enumerate(cells[1]) if inner(e))
    oe = sum(1 << j for j, e in enumerate(cells[1]) if on_boundary(e, 3))
    iface = sum(1 << j for j, e in enumerate(cells[2]) if inner(e))
    oface = sum(1 << j for j, e in enumerate(cells[2]) if on_boundary(e, 3))
    check("wall pin disjoint", ie & oe == 0 and iface & oface == 0)
    with_wall = [v | (((1 << i) & (ie | oe)) << nfaces) for i, v in enumerate(d1)]
    basis = gf2_basis(with_wall)
    rng = Random(13320261216)
    for _ in range(96):
        eps = rng.getrandbits(len(d1))
        exact = (eps & ie) | (rng.getrandbits(len(d1)) & ~(ie | oe))
        b = image(exact, d1)
        check("closed", image(b, d2) == 0)
        check("wall faces", b & oface == 0 and (b ^ image(eps, d1)) & iface == 0)
        theta = preimage(b | ((eps & ie) << nfaces), basis)
        check("theta", image(theta, d1) == b and theta & oe == 0 and (theta ^ eps) & ie == 0)

    # A single primal edge can change several local frames. Its affected
    # report group centers fit in any one of their own W_i.
    for v in product(range(4), repeat=4):
        for d in range(4):
            x = tuple(a // 2 for a in v)
            y = tuple((a + int(i == d)) // 2 for i, a in enumerate(v))
            affected = {x}
            if x == y:
                affected.update(tuple(x[k] - int(k == i) for k in range(4)) for i in range(4))
            check("link support", all(max(abs(a-b) for a, b in zip(g, h)) <= 1
                                      for g in affected for h in affected))


def sign_gas():
    # Exact conditional sign law of a 4-dimensional open Wilson hypercube.
    # 32 edges - 15 vertex signs = 17 effective signs.  For beta=(5/2) log 2,
    # a negative face costs a power of 2, exponent 5 or 3.
    cells = complex_cells(1, 4)
    d1 = coboundary(cells, 1)
    d2 = coboundary(cells, 2)
    basis = gf2_basis(d1)
    check("4d rank", len(basis) == 17 and len(d1) == 32 and len(d2) == 24)
    special = d1[0]  # one distinguished edge carrying Re P=3/5
    check("special", special.bit_count() == 3)
    adjacency = [sum(1 << i for i, b in enumerate(d2) if b & a) for a in d2]

    def components(mask):
        while mask:
            todo = mask & -mask
            mask ^= todo
            part = 0
            while todo:
                x = todo & -todo
                todo ^= x
                part |= x
                new = mask & adjacency[x.bit_length() - 1]
                todo |= new
                mask ^= new
            yield part

    def cost(bits):
        return 5 * bits.bit_count() - 2 * (bits & special).bit_count()

    active = 0
    normalizer, marked_weight = 0, 0
    checked = set()
    cols = [c for c, _ in basis.values()]
    for n in range(1 << len(cols)):
        if n:
            active ^= cols[(n & -n).bit_length() - 1]
        exponent = cost(active)
        factor = 1 << (120 - exponent)
        normalizer += factor
        if active & 1:
            marked_weight += factor
        parts = list(components(active))
        check("components partition", sum(parts) == active)
        for g in parts:
            if g not in checked:
                check("cochain fill", image(g, d2) == 0 and image(preimage(g, basis), d1) == g)
                checked.add(g)
            gain = exponent - cost(active ^ g)
            check("sign gain", gain == cost(g) and gain * 8 >= 5 * g.bit_count())
        if len(parts) >= 2:
            g = parts[0] | parts[-1]
            check("batch flip", image(g, d2) == 0 and cost(active ^ g) + cost(g) == exponent)
    check("sign marginal", 0 < 2*marked_weight < normalizer)
    # With every wall edge fixed, a cube [0,1]^4 has no free interior edges.
    check("pinned contrast", all(on_boundary(e, 1) for e in cells[1]) and d1[0] != 0)
    print(f"open hypercube 2^17 signs, {len(checked)} distinct connected components,"
          f" negative-probability {float(F(marked_weight, normalizer)):.12g}")


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def bar(x):
    return (x[0], -x[1], -x[2], -x[3])


def rot(t, axis):
    u = [F(1-t*t, 1+t*t), F(0), F(0), F(0)]
    u[axis] = 2*t/(1+t*t)
    return tuple(u)


def activation():
    rng = Random(133)
    delta = F(1, 2**22)
    unit = rot(F(0), 1)

    def trace(row):
        return mul(mul(row[0], row[1]), mul(bar(row[2]), bar(row[3])))[0]

    for _ in range(96):
        q = [rot(F(rng.randint(-8, 8), 20), rng.randint(1, 3)) for _ in range(4)]
        z = [mul(u, rot(F(rng.choice((-1, 1))) * delta / 2, (j % 3)+1))
             for j, u in enumerate(q)]
        check("diameter", all(sum((a-b)**2 for a, b in zip(x, y)) <= delta**2
                              for x, y in zip(q, z)))
        us = [q, z]
        sums = []
        for mask in product((0, 1), repeat=4):
            faces = [[us[d ^ keep][j] for j, keep in enumerate(mask)] for d in (0, 1)]
            sums.append(sum(trace(row) for row in faces))
        check("W5 noncommuting", max(sums)-min(sums) <= 12*delta**2)
    q = [unit, rot(F(1, 3), 1), unit, unit]
    z = [rot(delta/2, 1)] + q[1:]
    # For opposite face signs, exchange creates a first-order defect.
    wrong = 2 * abs(trace(q) - trace(z))
    check("opposite-sign contrast", wrong > delta and wrong > 12*delta**2)
    check("activation cost", 4 * 2048**2 * 12 * F(1, 2**40) < F(1, 4))
    check("sign exponent", 2 * (F(19, 100) - F(1, 20)) >= F(1, 4))
    print(f"opposite face signs, first-order defect / diameter {float(wrong/delta):.9g}")


def inner(p, a, b):
    return sum(p[x] * a[x] * b[x] for x in p)


def combination(*terms):
    return {x: sum(c*a[x] for c, a in terms) for x in terms[0][1]}


def conditional(p, u, erase):
    sizes, means = Counter(), Counter()
    keys = {x: tuple(v for i, v in enumerate(x) if i not in erase) for x in p}
    for x, v in p.items():
        sizes[keys[x]] += v
        means[keys[x]] += v*u[x]
    return {x: means[keys[x]]/sizes[keys[x]] for x in p}


def solve(mat, values):
    rows = [list(a) + [v] for a, v in zip(mat, values)]
    for i in range(len(rows)):
        pivot = rows[i][i]
        if not pivot:
            raise ArithmeticError("zero pivot")
        rows[i] = [v/pivot for v in rows[i]]
        for j, row in enumerate(rows):
            if j != i and row[i]:
                rows[j] = [a-row[i]*b for a, b in zip(row, rows[i])]
    return [row[-1] for row in rows]


def projections():
    rng = Random(7133)
    states = list(product((-1, 1), repeat=5))
    p = {x: F(rng.randint(3, 100)) for x in states}
    norm = sum(p.values())
    p = {x: v/norm for x, v in p.items()}
    u = {x: F(rng.randint(-23, 23), 23) for x in p}
    blocks = [{i} for i in range(5)] + [{i, (i+1) % 5} for i in range(5)]
    for a, b in combinations(blocks, 2):
        left = conditional(p, u, a)
        right = conditional(p, u, b)
        base = conditional(p, u, a | b)
        A = combination((1, left), (-1, base))
        B = combination((1, right), (-1, base))
        z = combination((1, u), (-1, base), (-1, A), (-1, B))
        lres = combination((1, u), (-1, left))
        rres = combination((1, u), (-1, right))
        both = combination((1, u), (-1, base))
        T = inner(p, lres, lres) + inner(p, rres, rres)
        S = inner(p, A, A) + inner(p, B, B)
        J = inner(p, A, B)
        check("IN9 inner", inner(p, lres, rres) == inner(p, z, z)-J)
        check("IN9 energy", T == S+2*inner(p, z, z)-4*J)
        check("IN9 variance", 2*inner(p, both, both) == T+S)
        for rate in (F(0), F(1, 100), F(1, 4)):
            tail = max(F(0), (abs(J)-rate*S/2)/2)
            check("IN10", S*(1-2*rate) <= T+8*tail
                  and inner(p, lres, rres) >= -rate*T-4*tail
                  and inner(p, both, both) <= (1+2*rate)*T+8*tail)
    # A positive density need not yield commuting residuals after compression.
    for numerator in range(1, 26):
        rho = F(numerator, 100)
        p2 = {x: (1+rho*x[0]*x[1])/4 for x in product((-1, 1), repeat=2)}
        v = {x: F(sum(x)) for x in p2}
        res = [combination((1, v), (-1, conditional(p2, v, {k}))) for k in range(2)]
        v1 = inner(p2, res[0], res[0])
        check("lost commutation", inner(p2, *res) == -rho*v1 < 0)

    # Verify the paired-source commutator and resolvent on one finite dense law.
    weights = [F(x, 4) for x in range(4, -1, -1)]
    s = F(2)
    f = {x: F(x[0]) for x in p}
    g = {x: F(x[-1]) for x in p}

    def heat_res(v, i):
        return combination((1, v), (-1, conditional(p, v, {i})))

    def L(v, power=0):
        return combination(*[(weights[i]**power, heat_res(v, i)) for i in range(5)])

    columns = []
    for x in p:
        delta = {y: F(int(x == y)) for y in p}
        columns.append(list(combination((s, delta), (1, L(delta))).values()))
    sol = dict(zip(p, solve(list(zip(*columns)), list(f.values()))))
    Lu, Lv, Lv2 = [L(sol, i) for i in range(3)]
    by_pairs = -sum((weights[i]-weights[j])**2 *
                    inner(p, heat_res(sol, i), heat_res(sol, j))
                    for i, j in combinations(range(5), 2))
    check("IN8 expansion", inner(p, Lv, Lv)-inner(p, Lu, Lv2) == by_pairs)
    check("IN8 bound", by_pairs <= s*inner(p, sol, Lu))
    h = combination((s, sol))
    gap = combination((1, f), (-1, h))
    q = inner(p, f, Lu)
    diff = combination((1, f), (-1, g))
    check("resolvent", q == inner(p, Lu, Lu)+s*inner(p, sol, Lu)
          == inner(p, gap, gap)+inner(p, h, L(h))/s
          == inner(p, diff, Lv))
    check("upper bound", q <= 2*inner(p, diff, diff) and max(map(abs, h.values())) <= 1)
    print(f"rational paired source Q={float(q):.9g}")


def geometry():
    # Probe the three collar cases, including equal-weight pairs excluded
    # from the weighted commutator.
    D = 48
    radii = list(range(8*D, 24*D+1, 9))
    radii += [j*D+k for j in (10, 12, 20, 22) for k in (-1, 0, 1)]
    counter = Counter()

    def weight(r):
        return max(0, min(8*D, 20*D-r))

    for a, b in combinations(sorted(set(radii)), 2):
        if weight(a) == weight(b):
            continue
        for distance in {b-a, a+b, max(b-a, D), max(b-a, D+1)}:
            if distance <= D:
                check("near-wall margin", min(a-8*D, 24*D-b) >= 3*D)
                counter["local"] += 1
            elif any(10*D <= x <= 22*D for x in (a, b)):
                check("one local shell", max(min(x-8*D, 24*D-x) for x in (a, b)) >= 2*D)
                counter["far"] += 1
            else:
                check("opposite wall", a < 10*D and b > 22*D and distance <= 48*D)
                counter["both"] += 1
    check("all distances covered", len(counter) == 3)
    # Geometric counting for the cavity and the random overlapping cuts.
    spacing = 2**23
    minimum = 2**19
    check("walk bound", 384*(F(1, minimum)+F(16, spacing)) < F(1, 200))
    for t in list(range(196, 5000)) + [2**k+j for k in range(13, 61) for j in (-1, 0, 1)]:
        a = isqrt(t)
        lo, hi = (t+2)//3, 2*t//3
        check("overlap depth", 4*max(hi+a, t-lo+a+1) <= 3*t)
        check("overlap charge", (2*a+1)**2*t <= 144*(hi-lo+1)**2)
    for start in product((192, 256, 311, 473), repeat=4):
        dims = list(start)
        for _ in range(4):
            index = max(range(4), key=lambda j: dims[j])
            t = dims[index]
            dims[index] = 2*t//3 + isqrt(t)+1
        check("four-steps", 4*max(dims) <= 3*max(start))
    check("error budget", 4**4 <= (F(4, 3))**20)
    print("collar split", dict(counter))


def coding_law(sites, cycle):
    """Ungauged finite hidden Ising ring for the chain-rule check only."""
    labels = list(product((0, 1), repeat=len(sites)))
    bonds = list(zip(range(len(sites)-1), range(1, len(sites))))
    if cycle:
        bonds.append((0, len(sites)-1))
    field = {x: 4**sum(x[i] == x[j] for i, j in bonds) for x in labels}
    law = {}
    for y in labels:
        law[tuple(zip(sites, y))] = sum(w * 3**sum(a == b for a, b in zip(x, y))
                                          for x, w in field.items())
    den = sum(law.values())
    return {x: F(w, den) for x, w in law.items()}


def conditional_row(law, site, hidden):
    size, ones = Counter(), Counter()
    for x, w in law.items():
        fixed = tuple((k, v) for k, v in x if k not in hidden)
        size[fixed] += w
        ones[fixed] += w*dict(x)[site]
    return {x: ones[x]/n for x, n in size.items()}


def transition_checks():
    n = 6
    group = [1, 4]
    law = coding_law(list(range(n)), True)
    keys = {}
    for i, site in enumerate(group):
        hidden = set(group[i:])
        box = [(site+u) % n for u in range(-2, 3)]
        open_law = coding_law(box, False)
        keys[site] = (hidden, box, conditional_row(law, site, hidden),
                      conditional_row(open_law, site, hidden))

    def rows(state, site):
        hidden, box, exact, local = keys[site]
        x = dict(state)
        a = tuple((k, x[k]) for k in range(n) if k not in hidden)
        b = tuple((k, x[k]) for k in box if k not in hidden)
        return exact[a], local[b]

    avg = [sum(w*abs(a-b) for x, w in law.items() for a, b in [rows(x, site)])
           for site in group]
    complete, output = F(0), Counter()
    for x, w in law.items():
        px, qx = Counter(), Counter()
        for outcome in product((0, 1), repeat=2):
            z = dict(x)
            p = q = F(1)
            for site, bit in zip(group, outcome):
                a, b = rows(z.items(), site)
                p *= a if bit else 1-a
                q *= b if bit else 1-b
                z[site] = bit
            y = tuple(z.items())
            px[y] = p
            qx[y] = q
            output[y] += w*p
        check("row sum", sum(px.values()) == sum(qx.values()) == 1)
        prior = sum(v for y, v in law.items() if all(y[k] == x[k] for k in set(range(n))-set(group)))
        for y, v in px.items():
            check("reveal", v*prior == law[y])
        complete += w*sum(abs(px[y]-qx[y]) for y in px)/2
    check("stationary exact", all(output[x] == p for x, p in law.items()))
    check("path bound", 0 < complete <= sum(avg))
    print(f"finite conditional refresh, TV={float(complete):.9g},"
          f" sum of averaged one-step TV={float(sum(avg)):.9g}")

    # Finite row witness.  V is spanned by uniform laws on disjoint columns.
    X = 24
    for rank in (1, 2, 3, 4, 6, 8, 12):
        for stay in (F(1, 3), F(3, 4), F(1)):
            same = stay + (1-stay)/X
            base = (1-stay)/X
            width = X//rank
            psi = [F(int(k < width), width) for k in range(X)]
            best = []
            for j in range(X):
                row = [same if i == j else base for i in range(X)]
                overlap = max(sum(min(row[i], psi[(i-shift) % X]) for i in range(X))
                              for shift in range(0, X, width))
                check("IN20 pair", overlap <= 1-same + F(rank, X))
                best.append(overlap)
            check("IN20 projection", float(sum(best)/X) <= float(1-same)+sqrt(rank/X)+1e-15)


def radial():
    # Real positive finite tables, recomputing the chain independently from
    # every adjacent pair.  The extra interaction bypasses the coded rings.
    for M in range(2, 7):
        for boost in (2, 7, 31):
            values = list(product((-1, 1), repeat=M+2))
            w = {}
            for x in values:
                weight = boost**sum(a == b for a, b in zip(x, x[1:]))
                w[x] = (101 if x[0] == x[-1] else 100)*weight
            mu = {x: F(y, sum(w.values())) for x, y in w.items()}

            def marg(p, group):
                m = Counter()
                for x, v in p.items():
                    m[tuple(x[i] for i in group)] += v
                return m

            pair = [marg(mu, (j, j+1)) for j in range(M+1)]
            single = [marg(mu, (j,)) for j in range(M+2)]
            nu = {}
            for x in values:
                v = pair[0][x[:2]]
                for j in range(1, M+1):
                    v *= pair[j][x[j:j+2]] / single[j][(x[j],)]
                nu[x] = v
            check("chain marginals", sum(nu.values()) == 1 and all(
                pair[j] == marg(nu, (j, j+1)) for j in range(M+1)))
            tv = sum(abs(nu[x]-mu[x]) for x in values)/2
            tails = F(0)
            for j in range(1, M+1):
                left = marg(mu, range(j+1))
                right = marg(mu, range(j, M+2))
                tails += sum(abs(mu[x]-left[x[:j+1]]*right[x[j:]]/single[j][(x[j],)])
                             for x in values)/2
            check("IN22", 0 < tv <= tails)
            f = {x: F(x[0]) for x in values}
            eta = sum(v*(x[0]-x[-1])**2 for x, v in mu.items())
            mean = [conditional(nu, f, set(range(M+2))-{j}) for j in range(1, M+1)]
            errors = []
            for j in range(M-1):
                diff = combination((1, mean[j]), (-1, mean[j+1]))
                e = inner(mu, diff, diff)
                check("IN23 pair", e == inner(nu, diff, diff))
                check("martingale", mean[j+1] == conditional(
                    nu, mean[j], set(range(M+2))-{j+2}))
                errors.append(e)
            check("IN23", sum(errors) == inner(nu, mean[0], mean[0])
                  -inner(nu, mean[-1], mean[-1]) <= eta+4*tv)
            H = combination(*[(F(1, M), a) for a in mean])
            for p in (mu, nu):
                total = F(0)
                for j in range(1, M+1):
                    residual = combination((1, H), (-1, conditional(p, H, {0, j, M+1})))
                    total += inner(p, residual, residual)
                check("IN25", total*M*M <= 2*sum(errors))
            odd = {j for j in range(1, M+1) if j % 2}
            both = combination((1, H), (-1, conditional(nu, H, {0, M+1} | odd)))
            check("parallel parity", inner(nu, both, both)*M*M <= 2*sum(errors))
    print("15 non-Markov ring tables, pair edges and both heat baths verified")


def joins():
    # WS posterior identity with unequal marginals, rational throughout.
    prior = [F(1, 5), F(1, 5), F(3, 10), F(3, 10)]
    channel = [[F(3, 5), F(1, 5), F(1, 5)], [F(1, 5), F(3, 5), F(1, 5)],
               [F(1, 4), F(1, 4), F(1, 2)], [F(1, 3)]*3]
    post = []
    for r in range(3):
        z = sum(prior[i]*channel[i][r] for i in range(4))
        post.append([prior[i]*channel[i][r]/z for i in range(4)])
    mean = [[sum(channel[u][r]*post[r][i] for r in range(3))
             for i in range(4)] for u in range(4)]
    gram = [[sum(prior[u]*mean[u][i]*mean[u][j] for u in range(4))
             for j in range(4)] for i in range(4)]
    for i in range(4):
        for j in range(4):
            rhs = sum(prior[i]*mean[i][u]*mean[u][j] for u in range(4))
            check("IN26 Gram", gram[i][j] == rhs)
    for x, y in product(mean, repeat=2):
        check("IN27 positive test", 0 <= sum(a*b for a, b in zip(x, y)) <= 1)
        # A projection off the all-ones image can have a negative pairing.
        score = sum((a-F(1, 4))*(b-F(1, 4)) for a, b in zip(x, y))
        check("IN27 signed test", -1 <= score <= 1)

    for M in range(2, 5):
        rows = list(product((0, 1), repeat=M))
        mu = {x: F((27 if x[0] == x[-1] else 26)*
                   9**sum(a == b for a, b in zip(x, x[1:]))) for x in rows}
        den = sum(mu.values())
        mu = {x: w/den for x, w in mu.items()}
        pair, single = [], []
        for j in range(M-1):
            ab, a = Counter(), Counter()
            for x, w in mu.items():
                ab[x[j:j+2]] += w
                a[x[j]] += w
            pair.append(ab)
            single.append(a)
        nu = {}
        for x in rows:
            prob = pair[0][x[:2]]
            for j in range(1, M-1):
                prob *= pair[j][x[j:j+2]]/single[j][x[j]]
            nu[x] = prob
        tv = sum(abs(mu[x]*mu[y]-nu[x]*nu[y]) for x in rows for y in rows)/2
        for switches in product((0, 1), repeat=M-1):
            if not any(switches):
                continue
            flips = [0]
            for bit in switches:
                flips.append(flips[-1] ^ bit)
            total, clipped, reverse_event, rare_wrong = F(0), F(0), F(0), F(0)
            for x, y in product(rows, repeat=2):
                source = (x, y)
                a, b = (tuple(source[f ^ side][j] for j, f in enumerate(flips))
                        for side in range(2))
                odds = F(1)
                for j in range(M-1):
                    if switches[j]:
                        odds *= pair[j][x[j:j+2]]*pair[j][y[j:j+2]]
                        odds /= pair[j][(x[j], y[j+1])]*pair[j][(y[j], x[j+1])]
                check("chain cross odds", odds == (nu[x]*nu[y])/(nu[a]*nu[b]))
                total += mu[a]*mu[b]
                if odds >= 30:
                    clipped += nu[a]*nu[b]
                    reverse_event += mu[a]*mu[b]
                    if mu[x]*mu[y] < 12*mu[a]*mu[b]:
                        rare_wrong += mu[x]*mu[y]
            check("IN29 exponential", total == 1 and clipped <= F(1, 30)
                  and reverse_event <= clipped+tv and rare_wrong <= 12*reverse_event)


def main():
    topology()
    sign_gas()
    activation()
    projections()
    geometry()
    transition_checks()
    radial()
    joins()
    print("PASS", sum(checks.values()), "checks across", len(checks), "groups")


if __name__ == "__main__":
    main()
