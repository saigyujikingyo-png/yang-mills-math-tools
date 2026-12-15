"""Finite algebra and positive semigroup checks for the DB note. Standard library."""

from itertools import product
from math import cos, exp, factorial, isclose, log, pi, sqrt
from random import Random


def close(a, b, tol=2e-9):
    assert isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b)


def tr(a):
    return list(zip(*a))


def mm(a, b):
    bt = tr(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def dot(a, b):
    return sum(x*y for row, col in zip(a, b) for x, y in zip(row, col))


def norm4(a):
    g = mm(tr(a), a)
    return dot(g, g)**0.25


def scale(a, x):
    return [[v*x for v in row] for row in a]


def eig(a):
    """Jacobi diagonalization on a real symmetric matrix of size at most six."""
    x = [list(row) for row in a]
    n = len(a)
    for _ in range(800):
        p, q = max(((p, q) for p in range(n) for q in range(p)), key=lambda ij: abs(x[ij[0]][ij[1]]))
        if abs(x[p][q]) < 2e-14:
            return [x[i][i] for i in range(n)]
        t = (x[q][q]-x[p][p])/(2*x[p][q])
        u = (1 if t >= 0 else -1)/(abs(t)+sqrt(t*t+1))
        c, s = 1/sqrt(1+u*u), u/sqrt(1+u*u)
        a0, b0 = x[p][p], x[q][q]
        x[p][p], x[q][q] = a0-u*x[p][q], b0+u*x[p][q]
        x[p][q] = x[q][p] = 0
        for i in range(n):
            if i not in (p, q):
                a1, b1 = x[i][p], x[i][q]
                x[p][i] = x[i][p] = c*a1-s*b1
                x[q][i] = x[i][q] = s*a1+c*b1
    raise AssertionError("Jacobi iteration stalled")


def norm43(a):
    ev = eig(mm(a, tr(a)))
    assert min(ev) > -2e-10
    close(sum(ev), dot(a, a))
    return sum(max(0, z)**(2/3) for z in ev)**0.75


def prob(rng, n):
    raw = [rng.randint(1, 13) for _ in range(n)]
    return [x/sum(raw) for x in raw]


def matrix(rng, n, m):
    return [[rng.randint(1, 12)/31 for _ in range(m)] for _ in range(n)]


def side(rng, k):
    m = matrix(rng, 6, 4)
    # Two common endpoint records, two old middle values and three new ones.
    d = [[0.0]*4 for _ in range(6)]
    for a in range(2):
        fwd = [prob(rng, 3) for _ in range(2)]
        rev = [prob(rng, 2) for _ in range(3)]
        for u, v in product(range(2), range(3)):
            d[3*a+v][2*a+u] = sqrt(fwd[u][v]*rev[v][u])
    assert max(eig(mm(tr(d), d))) <= 1+2e-10
    md = mm(tr(d), m)
    g = mm(tr(k), k)
    scores, radii, laws = {}, {}, {}
    for a, j, l in product(range(2), range(4), range(4)):
        old = [k[x][j]*k[x][l] for x in range(2*a, 2*a+2)]
        new = [m[x][j]*m[x][l] for x in range(3*a, 3*a+3)]
        go, gn = sum(old), sum(new)
        u, v = [x/go for x in old], [x/gn for x in new]
        laws[a, j, l] = (go*g[j][l], u, v)
        for i, p in enumerate(u):
            x = 2*a+i
            r = sum(d[3*a+b][x]*sqrt(q) for b, q in enumerate(v))/sqrt(p)
            scores[x, j, l], radii[x, j, l] = r, gn/go
            assert md[x][j]*md[x][l]+1e-13 >= k[x][j]*k[x][l]*(gn/go)*r*r
    close(sum(p for p, _, _ in laws.values()), 1)
    weights = {(2*a+i, j, l): p*q
               for (a, j, l), (p, u, _) in laws.items() for i, q in enumerate(u)}
    assert sum(weights[key]*s*s for key, s in scores.items()) <= 1+1e-10
    return m, d, md, scores, radii, laws, weights


def mixed(k, rows, cols):
    m, d, md = rows[:3]
    bt, e, be = cols[:3]
    w = mm(m, mm(tr(k), tr(bt)))
    test = mm(mm(d, k), tr(e))
    assert norm4(test) <= 1+1e-9
    bound, paired = norm43(w), dot(w, test)
    direct = sum(k[i][j]*k[r][l]*md[r][j]*be[l][i]
                 for i, r, j, l in product(range(4), repeat=4))
    close(paired, direct)
    assert paired <= bound+1e-9
    return paired


def db12(k, rows, cols):
    # Four contractions may use different new-row and new-column operators.
    rhs = 1
    for r, c in product(rows, cols):
        rhs *= mixed(k, r, c)**0.25
    lhs = 0
    for i, r, j, l in product(range(4), repeat=4):
        term = k[i][j]*k[i][l]*k[r][j]*k[r][l]
        for side_data, key in zip(rows+cols, [(i, j, l), (r, j, l), (j, i, r), (l, i, r)]):
            term *= sqrt(side_data[3][key])*side_data[4][key]**0.25
        lhs += term
    assert lhs <= rhs+1e-9


def db13(a, b):
    weights = a[6]
    eta = 0.6
    lo, hi = 0.0, 1.0
    for _ in range(64):
        t = (lo+hi)/2
        slope = sum(w*(a[3][k]-b[3][k])/(eta+t*a[3][k]+(1-t)*b[3][k])
                    for k, w in weights.items())
        if slope > 0:
            lo = t
        else:
            hi = t
    rs = {k:t*a[3][k]+(1-t)*b[3][k] for k in weights}
    for d in (a, b):
        integral = sum(w*d[3][k]/(eta+rs[k]) for k, w in weights.items())
        assert integral <= 1+1e-10
        assert sum(w*d[3][k] for k, w in weights.items() if rs[k] <= eta) <= 2*eta+1e-10


def db18_19(rng, a):
    laws = a[5]
    event = lambda s, j, l, i: (s+j+l+i) % 3 != 0
    p = sum(w*x for (s, j, l), (w, u, _) in laws.items()
            for i, x in enumerate(u) if event(s, j, l, i))
    pairs, forward, reverse = {}, {}, {}
    for (s, j, l), (w, u, v) in laws.items():
        raw = [x if event(s, j, l, i) else 0 for i, x in enumerate(u)]
        acc = sum(raw)
        q = [x/acc for x in raw]
        coupling = [[x*y for y in v] for x in q]
        # Preserve both marginals while introducing conditional dependence.
        change = rng.random()*0.8*min(coupling[0][1], coupling[1][0])
        for i, b in product(range(2), repeat=2):
            coupling[i][b] += change if i == b else -change
        for i, b in product(range(2), range(3)):
            z = w*acc*coupling[i][b]/p
            if z == 0:
                continue
            pairs[s, j, l, i, b] = (z, q[i], v[b], w*raw[i], w*v[b], coupling[i][b])
            forward[s, i] = forward.get((s, i), 0)+z
            reverse[s, b] = reverse.get((s, b), 0)+z
    joint = {}
    for (s, j, l, i, b), (z, *rest) in pairs.items():
        joint[s, i, b] = joint.get((s, i, b), 0)+z
    close(sum(joint.values()), 1)
    affinity, paired, info = 0, 0, 0
    for (s, j, l, i, b), (z, q, v, old, new, val) in pairs.items():
        fwd = joint[s, i, b]/forward[s, i]
        rev = joint[s, i, b]/reverse[s, b]
        affinity += sqrt(old*fwd*new*rev)
        paired += old*sqrt(fwd*rev*v/laws[s, j, l][1][i])
        info += z*log(val*val/(q*v*fwd*rev))
    close(affinity, paired)
    assert info >= 2*log(p/affinity)-2e-9


def affine_test():
    prime = 331
    primitive = next(x for x in range(2, prime)
                     if len({pow(x, j, prime) for j in range(prime-1)}) == prime-1)
    generators = (primitive, pow(primitive, 17, prime))
    codes = {}
    for x, y in product(range(-8, 9), repeat=2):
        if abs(x)+abs(y) <= 8:
            u = pow(generators[0], x, prime)*pow(generators[1], y, prime) % prime
            assert u not in codes
            codes[u] = (x, y)
    assert len(codes) == 145
    q = 7
    checks = 0
    for u, v, x, y in product(range(1, q), range(1, q), range(q), range(q)):
        if u != v:
            assert sum((u*s+x-v*s-y) % q == 0 for s in range(q)) == 1
            checks += 1
    return len(codes), checks


def fast_kernel():
    q, jmax = 3, 1
    zmod = 2*jmax+1
    points = list(product(range(q), repeat=2))
    states = list(product(range(q), points, range(zmod)))
    n = len(states)

    def omega(a, b):
        return (a[0]*b[1]-a[1]*b[0]) % q

    for a, b in product(points, repeat=2):
        counts = [sum((omega(a, c)-omega(b, c)) % q == r for c in points)
                  for r in range(q)]
        assert counts == ([q*q, 0, 0] if a == b else [q]*q)
    jump = [[int(b != a and (y-x-omega(a, b)) % q == 0)
             for y, b, _ in states] for x, a, _ in states]
    assert jump == [list(row) for row in tr(jump)]
    deg = (q*q-1)*zmod
    assert all(sum(row) == deg for row in jump)
    move = [[int(a == b and (i-k) % zmod != 0 and y == x*2 % q)
             for y, b, k in states] for x, a, i in states]
    assert move == [list(row) for row in tr(move)]
    assert all(sum(row) == 2 for row in move)
    # Direct one-time exponential by uniformization and squaring.
    rate = 100*log(n)
    delta = (rate+1)/1024
    t = [[(rate*x/deg+y/2)/(1+rate) for x, y in zip(row1, row2)]
         for row1, row2 in zip(jump, move)]
    kernel = [[exp(-delta)*int(i == j) for j in range(n)] for i in range(n)]
    power = kernel
    for k in range(1, 17):
        power = scale(mm(power, t), delta/k)
        kernel = [[x+y for x, y in zip(row1, row2)] for row1, row2 in zip(kernel, power)]
    for _ in range(10):
        kernel = mm(kernel, kernel)
    assert max(abs(x-1/n) for row in kernel for x in row) < 2e-12
    return n


def peak(m, high):
    h = int(exp(m))
    z1, z2 = h-1+exp(1), h-1+exp(2)
    b = log(z1/z2)
    x = z1*exp(b)
    lo, hi = m-1, m+1
    for _ in range(90):
        t = (lo+hi)/2
        if exp(b*t)*(h-1+exp(t)) < 2*x:
            lo = t
        else:
            hi = t
    close(x, z2*exp(2*b))
    close(2*x, exp(b*t)*(h-1+exp(t)))
    # DB6--DB7 scalar tests on the ideal one-root trace.
    s, rho, kappa = t/2, 1/16, 3/4
    z = lambda w: h-1+exp(w)
    r = exp(-rho*t)*z(s+rho*t+kappa*s)/z(t)
    assert r <= exp(-rho*t)
    assert exp(-2*rho*t)*z(t+2*rho*t)/z(t) <= 1
    if high:
        assert z2*exp(t-2)/z(t) > 2
    return t-m


def zero_mass(v):
    x = sum(exp(-v)*(v/2)**(2*k)/factorial(k)**2 for k in range(28))
    y = sum(exp(-v*(1-cos(2*pi*j/2048))) for j in range(2048))/2048
    close(x, y)
    return x


def paired_marks():
    # q=3. Enumerate ASL(2,3), and a representative determinant -1 coset.
    q = 3
    pts = list(product(range(q), repeat=2))
    affine = {1: [], 2: []}
    for a, b, c, d, u, v in product(range(q), repeat=6):
        det = (a*d-b*c) % q
        if det:
            perm = [q*((a*x+b*y+u) % q)+(c*x+d*y+v) % q for x, y in pts]
            affine[det].append(perm)
    assert len(affine[1]) == len(affine[2]) == 216
    for i, j in product(range(9), repeat=2):
        counts = {}
        for p in affine[1]:
            target = p[i], p[j]
            counts[target] = counts.get(target, 0)+1
        assert len(counts) == (9 if i == j else 72)
        assert len(set(counts.values())) == 1
    for p, r in product(affine[1], affine[2]):
        assert sum(x == y for x, y in zip(p, r)) <= q
    for i, j in product(range(9), repeat=2):
        kept = sum(((mask >> i) & 1) == ((mask >> j) & 1) for mask in range(512))
        assert kept == (512 if i == j else 256)
    # Different small alphabet for enumerating the actual two-half coordinates.
    # Four marked transitions suffice to test the reordering at every word length.
    steps = [
        [[1, 0, 0], [0, 0, 1], [0, 1, 0]],
        [[1, 0, 0], [0, 0, 0], [0, 0, 1]],
        [[0, 1, 0], [1, 0, 0], [0, 0, 1]],
        [[1, 1, 1], [1, 1, 1], [1, 1, 1]],
    ]
    def tensor(f):
        return [[f[x][u]*f[y][v] for u, v in product(range(3), repeat=2)]
                for x, y in product(range(3), repeat=2)]
    def unit(n):
        return [[int(i == j) for i in range(n)] for j in range(n)]
    generator = [[sum(row) for row in zip(*rs)] for rs in zip(*map(tensor, steps))]
    power = unit(9)
    words = [unit(3)]
    for count in range(6):
        kmat = [[x for row in f for x in row] for f in words]
        gram = mm(tr(kmat), kmat)
        for x, y, u, v in product(range(3), repeat=4):
            assert gram[3*x+u][3*y+v] == power[3*x+y][3*u+v]
        if count != 5:
            words = [mm(w, f) for w in words for f in steps]
            power = mm(power, generator)
    return len(affine[1])*len(affine[2]), len(words)


def main():
    rng = Random(123)
    for _ in range(32):
        raw = matrix(rng, 4, 4)
        k = scale(raw, 1/norm4(raw))
        rows = [side(rng, k) for _ in range(2)]
        cols = [side(rng, tr(k)) for _ in range(2)]
        db12(k, rows, cols)
        db12(k, [rows[0]]*2, [cols[0]]*2)
        db13(*rows)
        db13(*cols)
        db18_19(rng, rows[0])
        db18_19(rng, cols[0])
    print("DB8--DB19   32 common and 32 mixed rectangle tests, 64 coupling tests")
    print("DB20, DB24  distinct slope codes and affine comparisons", *affine_test())
    print("DB22        symmetric jump process, states", fast_kernel())
    print("DB23        ideal center shifts", *("%.7g" % peak(m, True) for m in (8, 12, 16, 20)))
    z0, z1 = zero_mass(0.25), zero_mass(0.25+1/16)
    assert z0 > z1
    print("DB24        zero net count probabilities %.8f %.8f" % (z0, z1))
    print("DB28--DB30  affine comparisons and length-five marked words", *paired_marks())


if __name__ == "__main__":
    main()

