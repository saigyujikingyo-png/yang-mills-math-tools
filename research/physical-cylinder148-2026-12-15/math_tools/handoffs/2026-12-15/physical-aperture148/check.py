"""Cold finite checks for RT1–49. Python standard library, no external data."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import cos, exp, fsum, log, pi, prod, sin, sqrt, tanh
from random import Random

rng = Random(1482109)


def close(x, y, tol=2e-10):
    assert abs(x-y) <= tol * max(1.0, abs(x), abs(y)), (x, y)


def uniform(n):
    return [Q(1, n)] * n


def sample_weights(n):
    weights = [rng.randint(1, 100) for _ in range(n)]
    return [Q(w, sum(weights)) for w in weights]


def prob_matrix(a, b):
    return [sample_weights(b) for _ in range(a)]


def transpose(a):
    return list(map(list, zip(*a)))


def multiply(a, b):
    assert len(a[0]) == len(b)
    return [[sum(x*y for x, y in zip(u, v)) for v in transpose(b)] for u in a]


def unit(n):
    return [[Q(int(i == j)) for j in range(n)] for i in range(n)]


def product_matrix(*matrices):
    result = matrices[0]
    for mat in matrices[1:]:
        result = multiply(result, mat)
    return result


def power(a, n):
    result = unit(len(a))
    for _ in range(n):
        result = multiply(result, a)
    return result


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def move(weights, matrix):
    return multiply([weights], matrix)[0]


def reverse(weights, matrix):
    out = move(weights, matrix)
    return [[weights[i]*matrix[i][j]/out[j] for i in range(len(weights))]
            for j in range(len(out))]


def joint(weights, matrix):
    return [[z*p for p in row] for z, row in zip(weights, matrix)]


def values(a):
    return product(range(len(a)), range(len(a[0])))


def relative_entropy(a, b):
    return fsum(a[i][j]*log(a[i][j]/b[i][j]) for i, j in values(a))


def mutual(weights, matrix):
    out = move(weights, matrix)
    return relative_entropy(joint(weights, matrix),
                            joint(weights, [out]*len(weights)))


def alternate(q, r, m):
    return multiply(power(multiply(q, r), m-1), q)


def pair_bounds(weights, p, q, r, m):
    """Test both directed reference cycles, including incompatible trial kernels."""
    out = move(weights, p)
    back = reverse(weights, p)
    point = joint(weights, p)
    p_long = alternate(p, back, m)
    q_long, r_long = alternate(q, r, m), alternate(r, q, m)
    assert point == transpose(joint(out, back))
    assert joint(weights, p_long) == transpose(joint(out, alternate(back, p, m)))
    z = trace(power(multiply(p, back), m))
    zq = trace(power(multiply(q, r), m))
    assert zq == sum(q[i][j]*r_long[j][i] for i, j in values(p))
    assert zq == sum(r[j][i]*q_long[i][j] for i, j in values(p))
    assert z == sum(point[i][j]*p_long[i][j]/out[j] for i, j in values(p))
    ans = []
    for scheme in range(3):
        u, ak = {}, [[0.0]*len(out) for _ in weights]
        for i, j in values(p):
            ixy = log(point[i][j]/(weights[i]*out[j]))
            d = log(p[i][j]/q[i][j]) + log(back[j][i]/r[j][i])
            a = log(p[i][j]/q_long[i][j]) + log(back[j][i]/r_long[j][i])
            scores = [log(p_long[i][j]/out[j]),
                      ixy + ((2*m-1)*d-a)/2,
                      m*d + log(zq)]
            val = u[i, j] = scores[scheme]
            ak[i][j] = sqrt(p[i][j]*back[j][i])*exp(-val/(2*m))
            if scheme == 1:
                rp = q[i][j]*r_long[j][i]
                rm = r[j][i]*q_long[i][j]
                rhs = sqrt(q[i][j]*r[j][i])*(point[i][j]/sqrt(rp*rm))**(1/(2*m))
                close(ak[i][j], rhs)
        s = trace(power(multiply(ak, transpose(ak)), m))
        assert s <= 1 + 1e-10, (m, s)
        avg = fsum(point[i][j]*u[i, j] for i, j in values(p))
        assert avg >= -1e-10
        if scheme == 0:
            close(avg, mutual(weights, p)-relative_entropy(point, joint(weights, p_long)))
            assert avg <= log(z)+1e-10 and avg <= mutual(weights, p)+1e-10
        if m == 1 and scheme == 1:
            close(avg, mutual(weights, p))
        ans.append((u, avg))
    return ans


def paths():
    count = rows = wrong_direction = 0
    for size in range(1, 6):
        for trial in range(10):
            dims = [rng.randrange(2, 4) for _ in range(size+3)]
            if trial % 5 == 0:
                dims[1+trial % (size+1)] = 1
            p = [prob_matrix(a, b) for a, b in zip(dims, dims[1:])]
            marg = [sample_weights(dims[0])]
            for op in p:
                marg.append(move(marg[-1], op))
            q = [prob_matrix(len(op), len(op[0])) for op in p]
            r = [prob_matrix(len(op[0]), len(op)) for op in p]
            end = product_matrix(*p)
            mi = mutual(marg[0], end)
            path = []
            for state in product(*(range(n) for n in dims)):
                w = marg[0][state[0]]*prod(op[a][b] for op, a, b in zip(p, state, state[1:]))
                ell = log(end[state[0]][state[-1]] / marg[-1][state[-1]])
                path.append((state, w, ell))
            close(fsum(w*ell for _, w, ell in path), mi)
            for m in range(1, size+1):
                edge = {j: pair_bounds(marg[j], p[j], q[j], r[j], m)
                        for j in range(1, size+1)}
                for subset in combinations(range(1, size+1), m):
                    for mode in range(3):
                        score = {j: edge[j][mode][0] for j in subset}
                        bound = fsum(edge[j][mode][1] for j in subset)/m
                        assert mi <= bound+1e-10
                        moment = fsum(float(w)*exp(0.5*(ell - fsum(
                            score[j][s[j], s[j+1]] for j in subset)/m))
                            for s, w, ell in path)
                        assert moment <= 1+1e-10, (mode, subset, moment)
                        count += 1
                        rows += len(path)
            # RT32 from independently generated forward trials with shared marginals.
            marginal_q = sample_weights(dims[1])
            d0 = relative_entropy([marg[1]], [marginal_q])
            plus = minus = 0.
            for j in range(1, size+1):
                a, b = marg[j], marg[j+1]
                plus += relative_entropy(joint(a, p[j]), joint(a, q[j]))
                minus += relative_entropy(joint(b, reverse(a, p[j])),
                                          joint(b, reverse(marginal_q, q[j])))
                marginal_q = move(marginal_q, q[j])
            dn = relative_entropy([marg[-2]], [marginal_q])
            close(plus+minus, 2*minus+dn-d0)
            wrong_direction += abs(dn-d0) > 1e-6
    assert wrong_direction > 20
    # Adding an extra round trip to the prescribed 2m-1 transitions can fail.
    v = [[Q(5, 8), Q(3, 8)], [Q(3, 8), Q(5, 8)]]
    truth = mutual(uniform(2), power(v, 2))
    w = joint(uniform(2), v)
    bad = fsum(w[i][j]*log(2*power(v, 5)[i][j]) for i, j in values(v))
    assert truth > 4*bad > 0
    print(f"RT3–9,32  {count} path/mode choices, {rows} weighted paths, "
          f"{wrong_direction} nonzero endpoint differences; wrong length rejected")


def sweep(states, weight, order):
    k = unit(len(states))
    for coordinate in order:
        p = [[Q(int(s[:coordinate]+s[coordinate+1:] == t[:coordinate]+t[coordinate+1:]))
              * weight[j] for j, t in enumerate(states)] for s in states]
        p = [[z/sum(row) for z in row] for row in p]
        k = multiply(k, p)
    return k


def annealed(table, src, free):
    """Enumerate all forward and reversed paths, with one frozen or moving final sweep."""
    states = list(product(range(2), repeat=3))   # spare, target, unreported
    init = uniform(len(states))
    last = [table[src, y, z] for spare, y, z in states]
    first = [table[spare if free else src, y, z] for spare, y, z in states]
    p1 = sweep(states, first, [2, 0, 1])
    b1 = sweep(states, first, [1, 0, 2])
    p2 = unit(8) if free else sweep(states, last, [2, 0, 1])
    b2 = unit(8) if free else sweep(states, last, [1, 0, 2])
    assert b1 == reverse([v/sum(first) for v in first], p1)
    z = sum(last)/8
    target = [v/sum(last) for v in last]
    out = move(init, multiply(p1, p2))
    q = [sum(v for s, v in zip(states, out) if s[1] == y) for y in range(2)]
    p = [sum(v for s, v in zip(states, target) if s[1] == y) for y in range(2)]
    fw = dr = Q(0)
    reverse_wrong = [Q(0), Q(0)]
    log_forward = 0.
    log_backward = [0., 0.]
    reverse_mass = [Q(0), Q(0)]
    paths = 0
    for a, b, c in product(range(8), repeat=3):
        factor = first[a]*last[b]/first[b]
        e = init[a]*p1[a][b]*p2[b][c]
        f = target[c]*b2[c][b]*b1[b][a]
        assert e*factor == z*f
        fw += e*factor
        dr += f/factor
        j = states[c][1]
        reverse_wrong[j] += target[c]*p2[c][b]*p1[b][a]/factor
        log_forward += float(e)*log(factor)
        reverse_mass[j] += f/factor
        log_backward[j] += float(f)*log(factor)
        paths += e > 0
    assert fw == z and dr*z == 1
    assert [reverse_mass[y]*fw for y in range(2)] == q
    expected = [log_backward[y]/float(p[y])-log_forward for y in range(2)]
    for y in range(2):
        assert expected[y]+1e-10 >= log(p[y]/q[y])
    # Total mass alone survives reversing with the wrong (forward) sweeps.
    assert sum(reverse_wrong)*z == 1
    return p, q, expected, paths, [v*z for v in reverse_wrong] != q


def trial_paths():
    rng = Random(1482109)
    checks = bad = tests = 0
    for _ in range(12):
        t = {s: Q(rng.randint(1, 100)) for s in product(range(2), repeat=3)}
        src = [sum(v for s, v in t.items() if s[0] == i)/sum(t.values()) for i in range(2)]
        op = [[sum(t[i, j, h] for h in range(2))/(src[i]*sum(t.values()))
               for j in range(2)] for i in range(2)]
        out = move(src, op)
        costs, q = {}, {}
        for a in range(2):
            table = t if a == 0 else {(j, i, z): v for (i, j, z), v in t.items()}
            p = op if a == 0 else reverse(src, op)
            free_law = None
            for free in (False, True):
                q[a, free], costs[a, free] = [], []
                for x in range(2):
                    true, candidate, cost, n, wrong = annealed(table, x, free)
                    assert true == p[x]
                    if free:
                        assert free_law in (None, candidate)
                        free_law = candidate
                    q[a, free].append(candidate)
                    costs[a, free].append(cost)
                    checks += n
                    bad += wrong
        for m in (1, 2, 4):
            true_path = alternate(op, reverse(src, op), (m+1)//2) if m % 2 else power(
                multiply(op, reverse(src, op)), m//2)
            mi = mutual(src, true_path)
            charge = 0.
            for a in range(2):
                q_long = alternate(q[a, False], q[1-a, False], m)
                p = op if a == 0 else reverse(src, op)
                weights = src if a == 0 else out
                for x in range(2):
                    gain = [Q(rng.randint(1, 9), 3) for _ in range(2)]
                    c = sum(q_long[x][y]*gain[y] for y in range(2))
                    d = relative_entropy([p[x]], [q_long[x]])
                    assert sum(p[x][y]*log(gain[y]) for y in range(2))+1-float(c) <= d+1e-10
                    contrast = Q(0)
                    for y0, y1, y2 in product(range(2), repeat=3):
                        mass = p[x][y0]*q_long[x][y1]*q_long[x][y2]
                        ratio = 3*gain[y0]/(gain[y0]+gain[y1]+gain[y2])
                        contrast += mass*ratio*q_long[x][y0]/p[x][y0]
                        tests += 1
                    assert contrast == 1
                    for y in range(2):
                        charge += float(weights[x]*p[x][y])/2*(
                            costs[a, True][x][y]+(2*m-1)*costs[a, False][x][y]
                            - log(gain[y])-1+float(c))
            assert charge+1e-10 >= mi
    assert bad > 10
    print(f"RT10–16   {checks} exact paths, {bad} wrong reversals rejected, "
          f"{tests} contrastive outcomes")


def marginals(table):
    @lru_cache(None)
    def reduce(indices):
        mass = {}
        for s, w in table.items():
            key = tuple(s[i] for i in indices)
            mass[key] = mass.get(key, 0)+w
        return mass

    def total(state, indices):
        indices = tuple(sorted(set(indices)))
        return reduce(indices)[tuple(state[i] for i in indices)]

    def ratio(s, a, b, c=()):
        return total(s, a+b+c)*total(s, c)/(total(s, a+c)*total(s, b+c))

    def entropy(indices):
        return -fsum(w*log(w) for w in reduce(tuple(indices)).values())

    return total, ratio, entropy


def latent_windows():
    tests = 0
    # A genuine positive correlated latent vector, with conditionally local outputs.
    for n in (2, 3, 4, 5):
        latent = sample_weights(2**n)
        channel = [prob_matrix(2, 2) for _ in range(n)]
        states = list(product(range(2), repeat=n))
        table = {k+z: w*prod(a[x][y] for a, x, y in zip(channel, k, z))
                 for k, w in zip(states, latent) for z in states}
        _, ratio, h = marginals(table)
        k, z = tuple(range(n)), tuple(range(n, 2*n))
        hz = h(z)
        local = sum(h((u,))+h((v,))-h((u, v)) for u, v in zip(k, z))
        common = h(k)+hz-h(k+z)
        tc = sum(h((u,)) for u in z)-hz
        dtc = sum(h(tuple(u for u in z if u != v)) for v in z)-(n-1)*hz
        close(common, local-tc)
        assert common+1e-10 >= dtc
        tail = 0.
        for u in z[:-1]:
            v = z[-1]
            other = tuple(j for j in z if j != u and j != v)
            tail += fsum(p*log(ratio(s, (u,), (v,), other)) for s, p in table.items())
        assert dtc+1e-10 >= tail
        tests += len(table)
    print(f"RT20      {tests} joint latent/output assignments")


def localize():
    # C,Y,Z,J,J',Hi,R,Ho,S. All couplings are strictly positive.
    checks = 0
    for _ in range(4):
        parents = [(), (0,), (0, 1), (0, 2), (0, 2, 3), (0, 1), (0, 1, 5),
                   (0, 2, 3), (0, 2, 3, 7)]
        cp = [{s: sample_weights(2) for s in product(range(2), repeat=len(idx))}
              for idx in parents]
        table = {}
        for state in product(range(2), repeat=len(cp)):
            table[state] = prod(p[tuple(state[i] for i in idx)][v]
                                for p, idx, v in zip(cp, parents, state))
        assert sum(table.values()) == 1
        _, ratio, _ = marginals(table)
        for s in table:
            def r(a, b, c):
                return ratio(s, a, b, c)

            c = (0, 3)
            left, right = (5, 6), (7, 8)
            d = r((1,), (2,), c)
            b = r((6,), (8,), c+(5, 7))
            assert d == b*r((1,), (2,), c+right)*r((1,), right, c+left)*(
                r((5,), right, c)*r((6,), (7,), c+(5,)))
            after = r((1,), (2,), (0, 4))
            assert after == d*r((1,), (4,), c+(2,))/r((1,), (4,), c)*(
                r((1,), (3,), (0, 4)))
            checks += 1
    clipped = 0
    for size in range(1, 6):
        for y in product([-11, -3, -1, 0, 2, 4, 20], repeat=size):
            t, u = 5, 2
            assert min(t, sum(y)) <= sum(min(t+size*u, z)+max(0, -u-z) for z in y)
            clipped += 1
    print(f"RT21–23   {checks} rational density identities, {clipped} signed caps")


def step(vertex, axis, n, shift=1):
    return vertex[:axis]+((vertex[axis]+shift) % n,)+vertex[axis+1:]


def face(vertex, a, b, n):
    return ((vertex, a), (step(vertex, a, n), b),
            (step(vertex, b, n), a), (vertex, b))


def geometry():
    n = 16
    cells = list(product(range(n), repeat=4))
    # True positive-edge starting vertices. One source crosses the time seam.
    shape = ((15, 3, 7, 8), (2, 1, 4, 11))
    widths = ((1, 3, 7, 7), (1, 1, 1, 1))
    levels = {}
    for z, w in zip(shape, widths):
        dist = []
        for pos, width in zip(z, w):
            axis = [(pos+k) % n for k in range(width)]
            dist.append([min(min((i-j) % n, (j-i) % n) for j in axis) for i in range(n)])
        levels[z] = {x: max(t[i] for t, i in zip(dist, x)) for x in cells}
    counts = contact = 0
    for v in cells:
        for a, b in combinations(range(4), 2):
            for lev in levels.values():
                d = [lev[x] for x, _ in face(v, a, b, n)]
                assert max(d)-min(d) <= 1
                counts += 1
                if lev is levels[shape[1]]:
                    # At radius two, keep a deterministic subset in C.
                    moving = [z < 2 or (z == 2 and i % 2) for z, (_, i) in
                              zip(d, face(v, a, b, n))]
                    if any(moving) and not all(moving):
                        assert 1 <= min(d) <= 2 <= max(d) <= 3
                        contact += 1
    for n in (4, 8, 16, 32):
        # Cell coordinates are measured in units rho. Check both endpoints of
        # every local record, including an outward-pointing shell edge.
        b = 16*n
        assert 3*b+1 < 6*b-b//16
        assert 6*b+b//16+1 < 7*b
        assert 16*b-2 > 3*b
        assert (6*b-b//16)-(3*b+1) > 2*b
        assert 3*b+1 <= 7*b//2 and 4*b < 6*b-b//16
        assert 6*b+b//16 < 12*b
    print(f"RT2,21    {counts} plaquette/distance checks across periodic cuts")
    assert contact > 0
    print(f"RT48–49   {contact} exchange-boundary plaquettes, 4 gap geometries")


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(x):
    return x[0], -x[1], -x[2], -x[3]


one = (Q(1), Q(0), Q(0), Q(0))


def signed_basis(index, sign):
    return tuple(Q(sign*int(i == index)) for i in range(4))


def half(q):
    return tuple(Q(x, 2) for x in q)


def rotor():
    # Unit Hurwitz quaternions give noncommuting exact checks.
    group = [signed_basis(i, s) for i in range(4) for s in (-1, 1)]
    group.extend(half(v) for v in product((-1, 1), repeat=4))
    assert all(qmul(x, inv(x)) == one for x in group)
    assert len({qmul(x, y) for x in group for y in group}) == 24
    neighbors = (one, signed_basis(1, 1), signed_basis(1, -1),
                 half((-1, 1, 1, 1)), half((-1, -1, -1, -1)))
    assert all(sum(x) == 0 for x in zip(*neighbors))
    tested = seam = 0
    for n in (6, 7, 8):
        root = (n-1, 0, 0, 0)
        v = (root, 0)
        column = [((t, 0, 0, 0), 1) for t in range(n)]
        free = set(column+[v])
        incident = set()
        for vertex, axis in free:
            for j in range(4):
                if j != axis:
                    a, b = sorted((axis, j))
                    incident.add(face(vertex, a, b, n))
                    incident.add(face(step(vertex, j, n, -1), a, b, n))
        assert len(incident) == 5*n+5
        field = {}
        for t in range(n):
            for s in (-1, 1):
                field[step((t, 0, 0, 0), 3, n, s), 1] = signed_basis(0, -1)
        pairs = [(1, -1), (2, 1), (2, -1), (3, 1), (3, -1)]
        for (axis, sign), u in zip(pairs, neighbors):
            field[step(root, axis, n, sign), 0] = u
        for _ in range(32):
            row = [rng.choice(group) for _ in range(n)]
            field.update(zip(column, row))
            field[v] = rng.choice(group)
            raw = Q(0)
            for plaquette in incident:
                a, b, c, d = [field.get(e, one) for e in plaquette]
                raw += qmul(qmul(a, b), qmul(inv(c), inv(d)))[0]
            chain = sum(qmul(x, inv(y))[0] for x, y in zip(row, row[1:]))
            end = qmul(row[-1], inv(row[0]))
            assert raw == chain+qmul(end, inv(field[v]))[0]
            assert {qmul(end, inv(y)) for y in group} == set(group)
            tested += 1
            seam += len(incident)
    print(f"RT40      {tested} four-dimensional rotor actions, "
          f"{seam} incident plaquettes, {tested} seam permutations")


def bessel(j, t):
    # Positive power series, separate from the class-angle calculation.
    a = prod(t/(2*k) for k in range(1, j+1))
    terms = [a]
    for r in range(1, 160):
        a *= t*t/(4*r*(r+j))
        terms.append(a)
        if a < 1e-27*terms[0]:
            break
    return fsum(terms)


def spectral_checks():
    angles = [(i+0.5)*pi/1024 for i in range(1024)]
    heat = fisher = 0
    for t in (0.02, 0.2, 0.7, 1.0, 2.0, 5.0, 8.0, 16.0, 30.0, 60.0):
        mass = [2*sin(u)**2*exp(t*(cos(u)-1))/len(angles) for u in angles]
        z = fsum(mass)
        density = [w/z for w in mass]
        close(z, 2*bessel(1, t)*exp(-t)/t)
        # g(X)=exp(t*(Re X-1))/z on the unit 3-sphere.
        entropy = fsum(p*(t*(cos(u)-1)-log(z)) for p, u in zip(density, angles))
        info = t*t*fsum(p*sin(u)**2 for p, u in zip(density, angles))
        assert -1e-12 <= entropy <= info/4+1e-11
        close(info, 3*t*fsum(p*cos(u) for p, u in zip(density, angles)))
        fisher += 1
        last = 1.
        for k in range(1, 17):
            by_character = fsum(p*sin((k+1)*u)/sin(u)/(k+1)
                                for u, p in zip(angles, density))
            close(by_character, bessel(k+1, t)/bessel(1, t))
            ratio = bessel(k+1, t)/bessel(k, t)
            assert 0 < ratio < last < 1.001
            last = ratio
            heat += 1
    # Test the one-shell sweep upper against exact finite conditionals.
    sweep_checks = 0
    for _ in range(15):
        states = list(product(range(2), repeat=3))
        w = sample_weights(8)
        trial = sample_weights(4)
        p = sweep(states, w, [0, 1])
        assert move(w, p) == w
        target = [sum(w[2*x:2*x+2]) for x in range(4)]
        q = [[sum(row[2*x:2*x+2]) for x in range(4)] for row in p]
        price = sum(t*relative_entropy([row], [trial]) for t, row in zip(w, q))
        ref = relative_entropy([target], [trial])
        close(price, ref+mutual(w, q))
        sweep_checks += 1
    # A rectangular spectrum with a short width. The cost per transverse
    # area stays bounded while omitting the area factor does not.
    curves = 0
    for inv_d in (1, 2, 4, 8, 16, 32):
        z = 1/inv_d
        for k in (1, 2, 4, 8):
            scale = z/k
            bound = scale**(-2)+z*scale**(-3)
            total_sphere = total_abelian = total_gaussian = 0.
            for a in range(-4, 15):
                freq = 2.**a
                count = (1+int(z*freq))*(1+int(freq))**2
                prev = (1+int(z*freq/2))*(1+int(freq/2))**2
                if count == prev:
                    continue
                t = 2*scale*freq
                sphere = fsum((j+1)**2*exp(-t*j*(j+2)) for j in range(1, 160))
                abelian = 2*fsum(exp(-t*j*j) for j in range(1, 160))
                gauss = -log(1-exp(-t))
                total_sphere += (count-prev)*log(1+sphere)
                total_abelian += (count-prev)*log(1+abelian)
                total_gaussian += (count-prev)*gauss
            assert max(total_sphere, total_abelian, total_gaussian) < 5*bound
            curves += 1
    print(f"RT26–35   {heat} Wilson multipliers, {fisher} sphere Fisher checks, "
          f"{sweep_checks} outer sweeps, {curves} counting profiles")


def heat_products():
    # Independent class-angle integration of RT37 for exponential tilts.
    # Keeping t >= .2 avoids cancellation from the antipodal heat kernel.
    angles = [(i+0.5)*pi/1024 for i in range(1024)]
    haar = [2*sin(u)**2/len(angles) for u in angles]
    observed = 0
    for t in (0.2, 0.3, 0.6, 1.0, 2.0, 5.0):
        h = [fsum((j+1)*exp(-t*j*(j+2))*sin((j+1)*u)/sin(u) for j in range(50))
             for u in angles]
        assert min(h) > 0
        mass = [v*w for v, w in zip(haar, h)]
        close(fsum(mass), 1.)
        close(fsum(w*cos(u) for w, u in zip(mass, angles)), exp(-3*t))
        reverse_kl = -fsum(p*log(w) for p, w in zip(haar, h))
        assert reverse_kl+1e-11 >= 0.5*exp(-6*t)
        for alpha in (-12., -3., -0.25, 0., 0.75, 2., 8.):
            tilt = [w*exp(alpha*cos(u)) for w, u in zip(mass, angles)]
            z = fsum(tilt)
            kl = fsum(w*alpha*cos(u) for w, u in zip(tilt, angles))/z-log(z)
            fish = alpha**2*fsum(w*sin(u)**2 for w, u in zip(tilt, angles))/z
            assert -1e-10 <= kl <= (1-exp(-4*t))*fish/4+1e-10
            observed += 1
    # In the triangular map v_{j-1}=v_j eta_j, moving an increment rotates
    # the entire lower chain. Rational Cayley rotations avoid differencing error.
    group = [signed_basis(i, s) for i in range(4) for s in (-1, 1)]
    group.extend(half(v) for v in product((-1, 1), repeat=4))
    group += [(Q(3, 5), Q(4, 5), Q(0), Q(0)), (Q(0), Q(0), Q(3, 5), Q(4, 5))]
    tests = missed = 0
    for m in (1, 2, 3, 5):
        for _ in range(10):
            top = rng.choice(group)
            eta = [None]+[rng.choice(group) for _ in range(m)]

            def reconstruct(increments):
                v = [top]*(m+1)
                for j in range(m, 0, -1):
                    v[j-1] = qmul(v[j], increments[j])
                return v

            def energy(links):
                return sum((j+1)*links[j][0] for j in range(m))+sum(
                    (m-j+2)*qmul(links[j-1], inv(links[j]))[0] for j in range(1, m+1))

            v = reconstruct(eta)
            assert all(qmul(inv(v[j]), v[j-1]) == eta[j] for j in range(1, m+1))
            for i in range(1, m+1):
                for axis in range(1, 4):
                    a = signed_basis(axis, 1)
                    direction = qmul(qmul(v[i], a), inv(v[i]))
                    own = (m-i+2)*qmul(a, eta[i])[0]
                    got = own+sum((j+1)*qmul(direction, v[j])[0] for j in range(i))
                    # sin(theta)=4/5, cos(theta)=3/5.
                    r = (Q(3, 5),)+tuple(Q(4, 5)*z for z in a[1:])
                    history = []
                    for rot in (r, inv(r)):
                        changed = eta.copy()
                        changed[i] = qmul(rot, eta[i])
                        history.append(energy(reconstruct(changed)))
                    assert got == (history[0]-history[1])*Q(5, 8)
                    missed += got != own+i*qmul(direction, v[i-1])[0]
                    tests += 1
    assert missed > 50
    print(f"RT36–39   {observed} heat entropies, {tests} exact increment derivatives, "
          f"{missed} truncated derivatives rejected")


def local_replacements():
    # Three observed bits and an unrevealed bit. One trial share per joint law.
    checks = extra = 0
    for _ in range(3):
        states = list(product(range(2), repeat=4))
        p = dict(zip(states, sample_weights(16)))
        q = [sample_weights(2) for _ in range(3)]
        _, _, entropy = marginals(p)
        joint_kl = -entropy((0, 1, 2))-fsum(
            w*sum(log(q[i][s[i]]) for i in range(3)) for s, w in p.items())
        mi = entropy((0, 1, 2))+entropy((3,))-entropy((0, 1, 2, 3))
        for blocks in [((0, 1, 2),), ((0,), (1, 2)), ((0,), (1,), (2,))]:
            conditional_price = 0.
            dtc = entropy((0, 1, 2, 3))-entropy((3,))
            for block in blocks:
                others = tuple(i for i in range(4) if i not in block)
                dtc -= entropy((0, 1, 2, 3))-entropy(others)
                trials = list(product(range(2), repeat=len(block)))
                law = {v: prod(q[i][a] for i, a in zip(block, v)) for v in trials}
                for fixed in product(range(2), repeat=len(others)):
                    unnormalized = {tuple(s[i] for i in block): w for s, w in p.items()
                                    if tuple(s[i] for i in others) == fixed}
                    z = sum(unnormalized.values())
                    ratio = {v: unnormalized[v]/law[v] for v in trials}
                    assert sum(law[v]*ratio[v] for v in trials) == z
                    kl = fsum(unnormalized[v]/z*log(ratio[v]/z) for v in trials)
                    reverse_kl = -fsum(law[v]*log(ratio[v]/z) for v in trials)
                    conditional_price += float(z)*kl
                    last = float("inf")
                    for r in (1, 2, 3):
                        direct = permuted = 0.
                        for row in product(trials, repeat=r+1):
                            weight = unnormalized[row[0]]/z*prod(law[v] for v in row[1:])
                            data = [ratio[v] for v in row]
                            den = sum(data)
                            score = fsum(t/den*log(r*t/(den-t)) for t in data)
                            assert score >= -1e-11
                            if r == 1:
                                diff = log(data[0]/data[1])
                                close(score, diff*tanh(diff/2))
                                assert score <= min(abs(diff), diff**2/2)+1e-11
                            direct += weight*log(r*data[0]/(den-data[0]))
                            permuted += float(weight)*score
                            checks += 1
                        close(direct, permuted)
                        assert kl-1e-10 <= direct <= last+1e-10
                        if r == 1:
                            close(direct, kl+reverse_kl)
                        last = direct
            close(conditional_price, joint_kl+mi+dtc)
            extra += 1
    print(f"RT38a–c   {checks} replacement outcomes, {extra} exact charge decompositions")


def whole_belt():
    # R and S are both in the background left untouched by the replacement.
    # U=(R,S). Condition on X, but not on U, for the exponential identity.
    count = changed = pinned = 0
    for m in (1, 2, 3, 4):
        for _ in range(3):
            free = [prob_matrix(2, 2) for _ in range(m+2)]
            trial = [prob_matrix(2, 2) for _ in range(m)]
            pm, qm = [sample_weights(2)], [sample_weights(2)]
            for kernel in free:
                pm.append(move(pm[-1], kernel))
            for kernel in trial:
                qm.append(move(qm[-1], kernel))
            fake_back = [reverse(u, k) for u, k in zip(qm, trial)]
            truth_back = [reverse(u, k) for u, k in zip(pm[1:], free[1:-1])]
            mean_trace = fsum(log(trace(power(multiply(k, r), m)))
                              for k, r in zip(trial, fake_back))/m
            endpoint = product_matrix(*free)
            shells = list(product(range(2), repeat=m+1))
            sides = list(product(range(2), repeat=2))
            true, fake, full, ratio = {}, {}, {}, {}
            for x in shells:
                a = prod(k[i][j] for k, i, j in zip(free[1:], x, x[1:]))
                b = prod(k[i][j] for k, i, j in zip(trial, x, x[1:]))
                true[x], fake[x] = pm[1][x[0]]*a, qm[0][x[0]]*b
                rev = prod(t[j][i]/r[j][i] for t, r, i, j in
                           zip(truth_back, fake_back, x, x[1:]))
                left = pm[1][x[0]]/qm[0][x[0]]
                right = pm[-2][x[-1]]/qm[-1][x[-1]]
                assert a/b*rev*left*right == (true[x]/fake[x])**2
                for y in sides:
                    r, s = y
                    full[x, y] = pm[0][r]*free[0][r][x[0]]*a*free[-1][x[-1]][s]
                    ratio[x, y] = full[x, y]/fake[x]
                assert sum(full[x, y] for y in sides) == true[x]
            assert sum(true.values()) == sum(fake.values()) == 1
            joint_exp = cap = cap_score = 0.
            for x in shells:
                cond = Q(0)
                for y in sides:
                    r, s = y
                    obs = log(endpoint[r][s]/pm[-1][s])
                    fixed = Q(0)
                    for z in shells:
                        weight = full[x, y]*fake[z]
                        exponent = ratio[z, y]/ratio[x, y]
                        fixed += exponent*fake[z]
                        cond += exponent*weight
                        value = -log(exponent)
                        cost = value*tanh(value/2)
                        assert value-cost <= 2/exp(1)
                        joint_exp += weight*exp((obs-mean_trace-2*value)/4)
                        cap += weight*min(0.5, obs)
                        cap_score += weight*min(0.5, mean_trace+2*cost)
                        count += 1
                    pinned += fixed != fake[x]/true[x]
                assert cond == fake[x]
                changed += 1
            assert joint_exp <= 1+1e-10
            assert cap <= cap_score+4+4/exp(1)
    assert pinned > changed
    print(f"RT38d–g   {count} whole-belt outcomes, {changed} conditional identities, "
          f"{pinned} pinned-background substitutions rejected")


def gradual_belt():
    # Conditional paths use a mixture of retaining the previous hidden bit and
    # sampling from the interpolated law. Two paths share the same initial bit.
    paths = repeats = 0
    for _ in range(4):
        raw = [[rng.randint(1, 90) for _ in range(2)] for _ in range(2)]
        norm = [sum(row) for row in raw]
        p = [z/sum(norm) for z in norm]
        q = list(map(float, sample_weights(2)))
        low, high = sorted(p[i]/q[i] for i in range(2))
        for x in range(2):
            base = [u/norm[x] for u in raw[x]]
            osc = abs(log(raw[1][0]/raw[0][0])-log(raw[1][1]/raw[0][1]))
            for n in (1, 2, 3, 4):
                for stay in (0., .25, 1.):
                    data = [[], []]
                    for y in range(2):
                        delta = [log(a/b) for a, b in zip(raw[y], raw[x])]
                        expectation = jarzynski = 0.
                        for path in product(range(2), repeat=n):
                            mass = 1.
                            for t, (i, j) in enumerate(zip(path, path[1:]), 1):
                                tab = [v*exp(t*d/n) for v, d in zip(raw[x], delta)]
                                mass *= stay*int(i == j)+(1-stay)*tab[j]/sum(tab)
                            work = sum(delta[i] for i in path)/n
                            likelihood = exp(work)*q[x]/q[y]
                            expectation += mass*base[path[0]]*work
                            jarzynski += mass*base[path[0]]*exp(work)
                            data[path[0]].append((q[y]*mass, likelihood))
                            paths += 1
                        close(jarzynski, p[y]/p[x])
                        assert -1e-10 <= log(p[y]/p[x])-expectation <= (
                            osc**2/(8*n)+osc*stay+1e-10)
                    for r in (1, 2):
                        outcome = ratio = 0.
                        for a, law in zip(base, data):
                            close(sum(w for w, _ in law), 1.)
                            for sample in product(law, repeat=r):
                                weight = a*prod(w for w, _ in sample)
                                mean = sum(v for _, v in sample)/r
                                outcome -= weight*log(mean)
                                ratio += weight*mean
                                repeats += 1
                        close(ratio, q[x]/p[x])
                        gap = outcome-log(p[x]/q[x])
                        assert -1e-10 <= gap <= (osc**2/(8*n)+osc*stay+
                                                 (high-low)**2/(8*r*low**2)+1e-10)
    print(f"RT38h–i   {paths} interpolated paths, {repeats} shared-initial-state outcomes")


def mirror():
    # F, positive H,R,S,U, negative H',R',S',J. J is the mirror of U.
    tested = clipped = bad = transports = 0

    def swap(state, first, other):
        ans = list(state)
        if first:
            ans[2], ans[6] = ans[6], ans[2]
        if other:
            ans[4], ans[8] = ans[8], ans[4]
        return tuple(ans)

    for _ in range(4):
        wf = sample_weights(2)
        halves = {f: dict(zip(product(range(2), repeat=4), sample_weights(16)))
                  for f in range(2)}
        p = {s: wf[s[0]]*halves[s[0]][s[1:5]]*halves[s[0]][s[5:]]
             for s in product(range(2), repeat=9)}
        assert sum(p.values()) == 1
        marginal, ratio, _ = marginals(p)
        d1, df, dj = {}, {}, {}
        for s in p:
            df[s] = ratio(s, (2,), (3,), (1, 0))
            dj[s] = ratio(s, (2,), (3,), (1, 8))
            b = ratio(s, (2,), (0,), (1, 8))
            c = ratio(s, (2,), (0,), (1, 8, 3))
            assert dj[s] == df[s]*b/c
            d1[s] = log(b)
        eta = fsum(p[s]*d1[s] for s in p)
        averaged = {s: (p[s]+p[swap(s, False, True)])/2 for s in p}
        for rule in ("r", "ru", "unordered", "group"):
            density = averaged if rule == "group" else p
            identity = {}
            pinned = {}
            cost = {}
            for s in p:
                more = rule == "ru" or (rule == "unordered" and s[2] != s[6])
                s2 = swap(s, True, more)
                assert swap(s2, True, more) == s
                den = density[s2]
                if rule == "group":
                    assert density[s2] == density[swap(s, True, True)]
                delta = log(density[s]/den)
                cost[s] = delta*tanh(delta/2)
                close(cost[s], float((density[s]-den)/(density[s]+den))*delta)
                a = s[:2]
                identity[a] = identity.get(a, 0)+den*df[s]
                a = s[:2]+(s[3],)
                pinned[a] = pinned.get(a, 0)+den*df[s]
                tested += 1
            for a, w in identity.items():
                assert w == marginal(a, (0, 1))
            for a, w in pinned.items():
                bad += w != marginal((a[0], a[1], 0, a[2]), (0, 1, 3))
            for t in (0.1, 1., 4.):
                under_prior = fsum(p[s]*min(3*t, cost[s]) for s in p)
                under_average = fsum(density[s]*min(3*t, cost[s]) for s in p)
                close(under_prior, under_average)
                after = fsum(p[s]*min(2*t, log(df[s])) for s in p)
                before = fsum(p[s]*min(t, log(dj[s])) for s in p)
                assert before <= eta+after+exp(-t)+1e-11
                assert after <= under_average+exp(-t)+1e-11
                clipped += 1
        # Nontrivial invertible recoding using the two known bits. The
        # classifier reads K,R. Give it the exact marginal density ratio.
        pos = {}
        for s in p:
            a = marginal(s, (0, 1, 2))/marginal(s, (0, 1))
            key = s[:5]+(s[5], s[2] ^ s[1] ^ s[5])+s[7:]
            q = marginal(key, (0, 5, 6))/marginal(key, (0, 5))
            pos[s] = a/q
        changed, normal = {}, {}
        charge = raw = removed = cutoff = 0.
        for s in p:
            a = list(s)
            a[2], a[6] = s[6] ^ s[1] ^ s[5], s[2] ^ s[1] ^ s[5]
            y = tuple(a)
            k = (s[0], s[1], s[5])
            changed[k] = changed.get(k, 0)+p[y]*df[s]*pos[s]
            normal[k] = normal.get(k, 0)+p[s]*pos[y]
            odds = p[s]/p[y]
            logistic = odds/(1+odds)
            u, v = pos[s]/odds, pos[y]*odds

            def loss(z, t):
                return float(z)-1+min(t, -log(z))

            def combined(t):
                return float(logistic)*loss(u, t)+float(1-logistic)*loss(v, t)

            assert combined(3) >= -1e-11
            charge += p[s]*combined(float("inf"))
            raw += p[s]*log(odds)
            removed += p[s]*log(pos[s])
            cutoff += p[s]*(combined(3)-min(2, log(df[s])))
            transports += 1
        assert changed == normal
        close(charge, raw-removed)
        assert cutoff >= -exp(-1)-1e-11
    # Noisy bit test: raw swap is expensive, recoding kills the cost exactly.
    for eps in (Q(1, 4), Q(1, 16), Q(1, 512)):
        def mass(r, h):
            return (eps if r != h else 1-eps)/2
        tail = Q(0)
        for r, h, y, g in product(range(2), repeat=4):
            prob = mass(r, h)*mass(y, g)
            assert prob == mass(y ^ g ^ h, h)*mass(r ^ g ^ h, g)
            if prob/(mass(y, h)*mass(r, g)) == ((1-eps)/eps)**2:
                tail += prob
        assert tail == (1-eps)**2/2
    assert bad > 40
    print(f"RT41–45   {tested} mirror orientations, {clipped} capped comparisons, "
          f"{bad} extra endpoint pinnings rejected")
    print(f"RT46–47   {transports} recoded orientations, 3 noisy-bit controls")


def field_probes():
    eps = Q(1, 7)
    gram = erased = 0
    for p, n in ((2, 2), (3, 2), (5, 1)):
        states = list(product(range(p), repeat=n+1))
        size = p**(n+1)
        kernel = [[(eps+(1-eps)*p*int(
                    (a[-1]+b[-1]+sum(x*y for x, y in zip(a[:-1], b[:-1]))) % p == 0))/size
                   for b in states] for a in states]
        assert all(sum(row) == 1 for row in kernel)
        assert move(uniform(size), kernel) == uniform(size)
        ref = multiply(kernel, transpose(kernel))
        for i, j in values(ref):
            same = states[i][:-1] == states[j][:-1]
            expected = Q(1, size)+(1-eps)**2/p**n*same*(int(i == j)-Q(1, p))
            assert ref[i][j] == expected
            gram += 1
        assert trace(ref) == 1+(p-1)*(1-eps)**2
        good, bad = (1-eps)*p+eps, eps
        close(mutual(uniform(size), kernel), (good*log(good)+(p-1)*bad*log(bad))/p)
        # Fix the other windows and both endpoint letters. Vary one missing key.
        for other, a, b in product(range(p), repeat=3):
            total = sum(eps+(1-eps)*p*int((a+other+r-b) % p == 0) for r in range(p))
            assert total == p
            erased += 1
    for m in (1, 2, 4, 8, 12):
        t = Q(1, 2**m)
        info = ((1+t)*log(1+t)+(1-t)*log(1-t))/2
        assert 4**m*info >= 0.5-1e-9
    print(f"§8.3      {gram} rational Gram entries, {erased} missing-key sums")


def adversaries():
    # Many rare deterministic-looking directions make the trace deceptive.
    for m in (1, 2, 16, 128):
        theta = 1-1/(4*m)
        for v in (16, 64, 256):
            tiny = v**-2
            z = log(1+exp(v)*theta**(2*m))
            entropy = -(1-tiny)*log(1-tiny)-tiny*log(tiny)+tiny*v
            assert z >= v-log(2) and entropy < 2/v
    # Equal per-segment data are compatible with opposite global outcomes.
    for n in (2, 3, 4):
        states = list(product(range(n), repeat=2))
        ops = [[[Q(3*int(s[i] == t[i]), 4*n)+Q(1, 4*n*n) for t in states]
                for s in states] for i in range(2)]
        assert all(move(uniform(n*n), p) == uniform(n*n) for p in ops)
        assert multiply(*ops) == [uniform(n*n)]*(n*n)
        assert mutual(uniform(n*n), power(ops[0], 2)) > 0.05
        for m in (1, 2, 4):
            assert trace(power(ops[0], 2*m)) == trace(power(ops[1], 2*m))
    # A shared background cannot be replaced by independently redrawn ones.
    # Given H the bit R is uniform, and S=R xor H with 3/4 probability.
    joint_mass = {(h, x, y): Q(1+2*int(y == (h ^ x)), 16)
                  for h, x, y in product(range(2), repeat=3)}
    _, r, _ = marginals(joint_mass)
    assert all(r(key, (1,), (2,)) == 1 for key in joint_mass)
    assert fsum(w*log(r(key, (1,), (2,), (0,))) for key, w in joint_mass.items()) > 0.1
    print("Controls  rare states, incompatible directions and lost conditioning rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required. Do not use python -O.")
    paths()
    trial_paths()
    latent_windows()
    localize()
    geometry()
    rotor()
    spectral_checks()
    heat_products()
    local_replacements()
    whole_belt()
    gradual_belt()
    mirror()
    field_probes()
    adversaries()
    print("PASS: finite identities and numerical controls only.")

