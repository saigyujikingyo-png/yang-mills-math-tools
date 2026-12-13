"""Independent finite checks for local-audit 92. Standard library, no input files."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import cos, factorial, log, pi, prod, sin, sqrt
from random import Random


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def neg(v):
    return tuple(-x for x in v)


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def transpose(A):
    return tuple(zip(*A))


def mv(A, x):
    return tuple(dot(row, x) for row in A)


def mm(A, B):
    columns = transpose(B)
    return tuple(tuple(dot(row, col) for col in columns) for row in A)


I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def inv3(A):
    a, b, c = A
    det = dot(a, cross(b, c))
    assert det
    return transpose(tuple(tuple(Q(x, det) for x in row)
                           for row in (cross(b, c), cross(c, a), cross(a, b))))


def det_integer(B):
    """Bareiss elimination, no modular reduction."""
    A = [list(row) for row in B]
    n = len(A)
    previous = sign = 1
    for j in range(n-1):
        k = next((i for i in range(j, n) if A[i][j]), None)
        if k is None:
            return 0
        if k != j:
            A[k], A[j] = A[j], A[k]
            sign = -sign
        p = A[j][j]
        for i in range(j+1, n):
            for l in range(j+1, n):
                v = p*A[i][l]-A[i][j]*A[j][l]
                assert v % previous == 0
                A[i][l] = v // previous
        previous = p
    return sign * A[-1][-1]


def quat(rng):
    xyz = [rng.randrange(-9, 10) for _ in range(3)]
    r2 = dot(xyz, xyz)
    return tuple(Q(x, 1+r2) for x in (1-r2, *(2*y for y in xyz)))


def cp(q):
    return (q[0], *neg(q[1:]))


def qm(*args):
    ans = (1, 0, 0, 0)
    for q in args:
        a, u = ans[0], ans[1:]
        b, v = q[0], q[1:]
        w = cross(u, v)
        ans = (a*b-dot(u, v), *(a*j+b*i+k for i, j, k in zip(u, v, w)))
    return ans


def adj(q):
    return transpose(tuple(qm(q, (0, *v), cp(q))[1:] for v in I3))


def shift(x, i, t=1):
    return tuple(((c+t) % 3) if j == i else c for j, c in enumerate(x))


def local_words():
    """Recover the transported SO(3) matrices from 25 scalar traces per site."""
    rng = Random(920025)
    dirs = range(3)
    sites = list(product(dirs, repeat=3))
    edges = list(product(sites, dirs))
    planes = list(combinations(dirs, 2))
    U = {e: quat(rng) for e in edges}
    gauge = {x: quat(rng) for x in sites}
    V = {}
    for x, i in edges:
        q = qm(gauge[x], U[x, i], cp(gauge[shift(x, i)]))
        V[x, i] = neg(q) if x[i] == 2 else q

    def report(field):
        loops = {}
        for x, (i, j) in product(sites, planes):
            p = qm(field[x, i], field[shift(x, i), j],
                   cp(field[shift(x, j), i]), cp(field[x, j]))
            loops[x, (i, j)] = p
        signals = {}
        frames = {}
        for x in sites:
            a, b, c = [loops[x, k] for k in planes]
            frames[x] = transpose((a[1:], b[1:], cross(a[1:], b[1:])))
            signals[x] = [a[0], b[0], c[0], qm(a, b)[0]]
            extra = [c]
            for i in dirs:
                y = shift(x, i, -1)
                u = field[y, i]
                extra.extend(qm(cp(u), loops[y, k], u) for k in planes if i in k)
            for p in extra:
                signals[x].extend((qm(a, p)[0], qm(b, p)[0], qm(a, b, p)[0]))
            assert len(signals[x]) == 25
        return signals, frames

    words, frames = report(U)
    assert words == report(V)[0]
    # Everything below, up to the marked comparison, uses only the 25 scalars.
    coords = {}
    gram = {}
    for x in sites:
        sa, sb, sc, sab = words[x][:4]
        aa, bb, ab = 1-sa*sa, 1-sb*sb, sa*sb-sab
        G = ((aa, ab, 0), (ab, bb, 0), (0, 0, aa*bb-ab*ab))
        assert G[2][2] > 0
        gram[x] = G
        inv = inv3(G)
        coords[x, x, planes[0]] = I3[0]
        coords[x, x, planes[1]] = I3[1]
        others = [(x, planes[2])]
        others.extend((shift(x, i, -1), k) for i in dirs for k in planes if i in k)
        for j, (y, k) in enumerate(others):
            sp = words[y][planes.index(k)]
            ap, bp, abp = words[x][4+3*j:7+3*j]
            h1, h2 = sa*sp-ap, sb*sp-bp
            h3 = sa*sb*sp-sa*h2-sb*h1-sp*ab-abp
            coords[x, y, k] = mv(inv, (h1, h2, h3))

    def common(t, x, axis):
        v, w = [coords[t, x, k] for k in planes if axis in k]
        G = gram[t]
        z = tuple(G[2][2]*x0 for x0 in mv(inv3(G), cross(v, w)))
        return transpose((v, w, z))

    for x, i in edges:
        y = shift(x, i)
        R = mm(common(x, x, i), inv3(common(y, x, i)))
        assert mm(mm(transpose(R), gram[x]), R) == gram[y]
        # Compare against original matrices only after completing reconstruction.
        assert mm(frames[x], R) == mm(adj(U[x, i]), frames[y])
    print("25 traces per vertex recovered all", len(edges), "framed links exactly on the 3^3 torus")
    # Rank with oriented face signs. Composite centers are handled by the path proof.
    index = {e: j for j, e in enumerate(edges)}

    def row(terms):
        r = [0] * len(edges)
        for edge, coeff in terms:
            r[index[edge]] += coeff
        return r

    faces = [row([((x, i), 1), ((shift(x, i), j), 1),
                  ((shift(x, j), i), -1), ((x, j), -1)])
             for x, (i, j) in product(sites, planes)]
    winds = [row([((x, i), 1) for x in sites if sum(x) == x[i]]) for i in dirs]
    gradients = [row([((x, i), int(x == y)-int(shift(x, i) == y)) for x, i in edges])
                 for y in sites]
    assert all(not dot(a, b) for a, b in product(gradients, faces+winds))

    def rank(rows, p):
        pivots = {}
        for u in rows:
            r = [b % p for b in u]
            for i in range(len(r)):
                if r[i] == 0:
                    continue
                if i in pivots:
                    r = [(x-r[i]*y) % p for x, y in zip(r, pivots[i])]
                else:
                    pivots[i] = [(x*pow(r[i], -1, p)) % p for x in r]
                    break
        return len(pivots)

    for p in (2, 3, 5, 7):
        assert tuple(rank(rows, p) for rows in (gradients, faces, faces+winds)) == (26, 52, 55)
    X, Y = ((1, 0, 0), (0, -1, 0), (0, 0, -1)), ((-1, 0, 0), (0, 1, 0), (0, 0, -1))
    assert mm(X, Y) == mm(Y, X) != I3
    assert all(mv(X, v) != v or mv(Y, v) != v for v in I3)
    print("Oriented center ranks (26,52,55) mod 2,3,5,7 and SO(3) discrete stabilizer checked")


def compositions(total, n):
    if n == 1:
        yield (total,)
    else:
        for x in range(total+1):
            for tail in compositions(total-x, n-1):
                yield (x, *tail)


def labels():
    # In one chart, a smooth unit-circle lift can be written rationally.
    # The test uses an uneven point and independent, linearly unbiased rounding.
    def lift(x):
        return (1-x*x)/(1+x*x), 2*x/(1+x*x)

    for j in range(1, 11):
        h = Q(1, 2**j)
        a = Q(1, 4)
        r = Q(3, 7)
        x = a+r*h
        assert (1-r)*a+r*(a+h) == x
        centered = tuple((1-r)*u+r*v-w for u, v, w in zip(lift(a), lift(a+h), lift(x)))
        assert dot(centered, centered) <= 4*h**4
    # Exact conditional-prefix fairness for tiny and large label masses.
    masses = [Q(1, 97), Q(1, 5), Q(7, 25)]
    masses.append(1-sum(masses))
    for k in range(1, 11):
        mismatches = 0
        for i in range(2**k):
            lo, hi = Q(i, 2**k), Q(i+1, 2**k)
            left = Q(0)
            intervals = []
            for p in masses:
                length = max(0, min(hi, left+p)-max(lo, left))
                intervals.append(length/p)
                left += p
            assert dot(intervals, masses) == hi-lo
            mismatches += sum(x > 0 for x in intervals) > 1
        assert mismatches <= len(masses)-1
    total = 0
    for z in range(2, 8):
        c = (z-1)*log(z/(z-1))
        for parts in compositions(12, z):
            v = [x/12 for x in parts]
            kl = sum(x*log(z*x) for x in v if x)
            chi = z*sum((x-1/z)**2 for x in v)
            assert kl <= c*chi + 1e-13
            total += 1
        assert abs(log(z/(z-1))-c/(z-1)) < 1e-14
    print("Rational chart rounding and dyadic fairness passed. Entropy grid (float)", total)


def gaussian():
    # Check the canceled reference coefficient over an exact rational grid.
    R = 32
    beta, alpha = 3, 4
    assert alpha-beta == Q(2*alpha*alpha, R)
    cases = 0
    for i, j, k in product(range(-4, 5), repeat=3):
        u, noise, l = Q(i, 4), Q(j, 7), Q(k, 2)
        lhs = (alpha*(u+noise)-beta*u)*l-Q(alpha**2, 2*R)*l*l
        rhs = alpha*noise*(l-2*u)-Q(alpha**2, 2*R)*(l-2*u)**2
        assert lhs-rhs == 2*alpha*noise*u+Q(2*alpha**2, R)*u*u
        cases += 1
    # xi, Omega <= 1/256, kappa=7/8. Use exp(t) <= 1/(1-t).
    cap, k = Q(1, 256), Q(7, 8)
    e = 1/(1-k*cap/2)
    w = Q(63, 50)
    assert (3+2*e)**2 < 4*(2+2*e)*w**2
    upper = Q(983, 1000)
    assert k*k*w < upper**2
    assert 1-upper-k*cap/2 > Q(1, 100)
    assert 1-k*k*w-cap**2-cap > Q(1, 100)
    assert Q(4*768, 15) / Q(22, 7)**2 > 20
    print("Gaussian reference identities", cases, "and rational complex-weight margin > 1/100")

def transfer():
    # Direct path enumeration, independently of transition-kernel identities.
    m = 8
    K = ((5, 2), (2, 4))
    norm = (9+sqrt(17))/2
    paths = list(product((0, 1), repeat=m))
    weights = {x: prod(K[x[i-1]][x[i]] for i in range(m)) for x in paths}
    Z = sum(weights.values())
    S = log(Z)-m*log(norm)
    powers = [((1, 0), (0, 1))]
    for _ in range(m):
        powers.append(mm(powers[-1], K))
    assert Z == sum(powers[m][j][j] for j in (0, 1))
    marginal = [powers[m][j][j]/Z for j in (0, 1)]
    A = [None]
    for t in range(1, m):
        A.append(sum(w/Z*log(powers[t][x[0]][x[t]] /
                            (norm**t*sqrt(marginal[x[0]]*marginal[x[t]])))
                     for x, w in weights.items()) - S)
    A.append(0)
    assert min(A[1:]) >= -1e-13
    assert all(A[i]+A[i+2] >= 2*A[i+1]-1e-13 for i in range(1, m-1))

    def endpoints(x, t):
        return x[t], x[m-t]

    errors = []
    for t in range(1, m//2+1):
        pair, joint = Counter(), Counter()
        for x, w in weights.items():
            pair[endpoints(x, t)] += w
            joint[x[0], endpoints(x, t)] += w
        info = sum(w/Z*log(w/(marginal[b]*pair[d])) for (b, d), w in joint.items())
        errors.append(abs(info-(S+2*A[t]-A[2*t])))
    assert max(errors) < 1e-12
    # A report equal to anchor with probability 3/4. Compute both projections directly.
    calls = 0
    for y in (0, 1):
        law = {x: w*(3 if x[0] == y else 1) for x, w in weights.items()}
        total = sum(law.values())
        mean = Q(sum(w*x[0] for x, w in law.items()), total)

        def project(fn, key):
            num, den = defaultdict(Q), Counter()
            for x, w in law.items():
                k0 = key(x)
                num[k0] += w*fn[x]
                den[k0] += w
            return {x: num[key(x)]/den[key(x)] for x in paths}

        raw = {x: x[0]-mean for x in paths}
        F = {}
        for t in range(1, m//2+1):
            F[t] = project(raw, lambda x: endpoints(x, t))
            assert F[t] == project(raw, lambda x: x[t:m-t+1])
        for t, u in combinations(F, 2):
            assert project(F[t], lambda x: x[u:m-u+1]) == F[u]
            assert sum(w*(F[t][x]-F[u][x])*F[u][x] for x, w in law.items()) == 0
            calls += 1
    print("Reverse projections exact", calls, "pair-entropy max absolute error (float)", f"{max(errors):.2e}")


def cube():
    # Signed proper rotations lift to SU(2). Work over Z with no finite-field ambiguity.
    rotations = []
    for p, signs in product(permutations(I3), product((-1, 1), repeat=3)):
        A = tuple(tuple(sign*x for x in row) for sign, row in zip(signs, p))
        if det_integer(A) == 1:
            rotations.append(A)
    assert len(rotations) == 24
    axes = (1, 2, 4, 8)  # bit masks on a single 4-dimensional cell
    triples = list(combinations(axes, 3))
    edges = [(x, i) for x in range(16) for i in axes if not x & i]
    moving = [(x, i) for x, i in edges if x.bit_count() in (1, 2)]
    assert len(moving) == 24
    rng = Random(92424)

    def direct(X):
        z = {}
        for i, j in combinations(axes, 2):
            for x in range(16):
                if x & (i | j):
                    continue
                top, right = mm(U[x, i], U[x | i, j]), mm(U[x, j], U[x | j, i])
                plaq = mm(top, transpose(right))
                via_i = add(X[x, i], mv(U[x, i], X[x | i, j]))
                via_j = add(X[x, j], mv(U[x, j], X[x | j, i]))
                curl = add(via_i, neg(mv(plaq, via_j)))
                z[x | i | j, i, j] = mv(transpose(top), curl)
                z[x | i | j, j, i] = neg(z[x | i | j, i, j])

        def part(i, j, k):
            return add(mv(transpose(U[i | j, k]), z[i | j, i, j]),
                       neg(z[i | j | k, i, j]))

        return tuple(c for i, j, k in triples for c in
                     add(part(i, j, k), part(j, k, i), part(k, i, j)))

    def local(X):
        w = {i: mv(transpose(U[0, i]), X[0, i]) for i in axes}

        def part(i, j, k):
            pair = add(mv(transpose(U[i, j]), w[i]), neg(mv(transpose(U[j, i]), w[j])))
            return mv(transpose(U[i | j, k]), pair)

        return tuple(c for i, j, k in triples for c in
                     add(part(i, j, k), part(j, k, i), part(k, i, j)))

    for trial in range(1, 201):
        U = {e: rng.choice(rotations) for e in edges}
        cols = []
        for i, basis in product(axes, I3):
            X = {e: basis if e == (0, i) else (0, 0, 0) for e in edges}
            cols.append(direct(X))
            assert cols[-1] == local(X)
        det = det_integer(transpose(cols))
        if det:
            break
    assert det
    for e, basis in product(edges, I3):
        X = {f: basis if f == e else (0, 0, 0) for f in edges}
        assert direct(X) == local(X)
        if e[0]:
            assert not any(direct(X))
    print("4D cell with signed integral rotations, trial", trial, "integer determinant", det,
          "full basis checks", 3*len(edges))


def negative():
    # Count walks by the number of cancelling +/- pairs on each axis.
    # No update of a sparse heat-kernel table is used.
    def visits(k, z):
        v = list(map(abs, z))
        extra = k-sum(v)
        if extra < 0 or extra % 2:
            return 0
        return sum(factorial(k)//prod(factorial(b)*factorial(a+b) for a, b in zip(v, pairs))
                   for pairs in compositions(extra//2, 4))

    def nearby(z, i, step=1):
        return tuple(t+step*(j == i) for j, t in enumerate(z))

    origin = (0,)*4
    positions = [z for z in product(range(-7, 8), repeat=4) if sum(map(abs, z)) <= 7]
    counts = [{z: visits(k, z) for z in positions} for k in range(6)]
    assert all(sum(c.values()) == 8**k for k, c in enumerate(counts))
    scale = 2*8**5
    weights = (1, 1, 1, 1, 1, Q(1, 2))
    a = {z: sum(int(Q(scale, 8**k)*w)*counts[k][z] for k, w in enumerate(weights))
         for z in positions}

    def q(z):
        return a.get(z, 0)

    def field(z, i):
        if i == 0:
            return q(z)-q(nearby(z, 1, -1))
        if i == 1:
            return q(nearby(z, 0, -1))-q(z)
        return 0

    def curl(z, i, j):
        return (field(z, i)+field(nearby(z, i), j) -
                field(nearby(z, j), i)-field(z, j))

    h = curl(origin, 0, 1)
    assert Q(h, scale) == Q(507, 128)
    for z in positions:
        assert sum(field(z, i)-field(nearby(z, i, -1), i) for i in range(4)) == 0
        if q(z):
            assert curl(z, 0, 1)
    hist = Counter(abs(curl(z, i, j)) for z, (i, j) in product(positions, combinations(range(4), 2)))
    assert max(hist) == h
    hist.pop(0, None)
    lo_s = hi_s = lo_h = hi_h = Q()
    for value, count in hist.items():
        f = Q(value, h)
        x = Q(66, 25)*f
        assert 0 < x*x < 12
        term = total = Q(1)
        for j in range(1, 12):
            term *= -x*x/((2*j-1)*(2*j))
            total += term
        lower = total
        upper = total-term*x*x/(23*24)
        assert lower < upper
        lo_s += count*(1-upper)
        hi_s += count*(1-lower)
        lo_h += count*f*f*lower
        hi_h += count*f*f*upper
    assert Q(53048, 10000) < lo_s < hi_s < Q(5305, 1000)
    assert Q(-35, 10000) < lo_h < hi_h < Q(-34, 10000)
    assert 4-Q(531, 100)*11/(3*Q(314, 100)**2) > Q(202, 100)
    print("Abelian template exact intervals 5.3048 < S < 5.305, -0.0035 < Hess < -0.0034")

def replicated_ring(n):
    """Enumerate genuine pairings and apply both checkerboard heat baths exactly."""
    from math import lcm
    kernel = ((7, 1), (1, 6))
    alphabet = tuple(product((0, 1), (0, 1), (1, -1)))
    single = tuple(x for x in alphabet if x[-1] == 1)

    def blocks(parity):
        return list(product(*(alphabet if i in (0, n) else single for i in range(parity, 2*n, 2))))

    even, odd = blocks(0), blocks(1)
    transition = {}
    for x, y in product(alphabet, repeat=2):
        a, b, sign = x
        c, d = y[:2] if sign == 1 else y[1::-1]
        transition[x, y] = kernel[a][c]*kernel[b][d]
    W = tuple(tuple(prod(transition[a[i], b[i]]*transition[b[i], a[(i+1) % n]]
                         for i in range(n)) for b in odd) for a in even)
    Wt = transpose(W)
    mass = [tuple(map(sum, W)), tuple(map(sum, Wt))]
    normal = sum(mass[0])
    assert normal == sum(mass[1])
    f = (0, tuple(a[0][-1] for a in even), 1)
    g = (n % 2, tuple(v[n//2][-1] for v in (even, odd)[n % 2]), 1)
    partitions = Counter()
    for i, row in enumerate(W):
        for j, wt in enumerate(row):
            partitions[f[1][i], g[1][(i, j)[n % 2]]] += wt
    power = ((1, 0), (0, 1))
    for _ in range(2*n):
        power = mm(power, kernel)
    short = power[0][0]+power[1][1]
    square = mm(power, power)
    long = square[0][0]+square[1][1]
    for a, b in product((1, -1), repeat=2):
        assert partitions[a, b] == (short**2 if a == b else long)
    p = Q(long, short**2)
    assert 0 < p < 1
    d = [lcm(*v) for v in mass]

    def heat(v, parity):
        # parity is retained, the other parity is exactly resampled.
        source, numer, den = v
        if source == parity:
            return v
        rows = (W, Wt)[parity]
        out = tuple(dot(row, numer)*(d[parity]//total) for row, total in zip(rows, mass[parity]))
        return parity, out, den*d[parity]

    def inner(u, v):
        p0, a, den_a = u
        q0, b, den_b = v
        assert p0 == q0
        return Q(sum(w*x*y for w, x, y in zip(mass[p0], a, b)), normal*den_a*den_b)

    def sum_vec(u, v):
        p0, a, den_a = u
        q0, b, den_b = v
        assert p0 == q0
        return p0, tuple(x*den_b+y*den_a for x, y in zip(a, b)), den_a*den_b

    baseline = (1-p)/(1+p)
    assert inner(f, heat(g, 0)) == baseline
    norm_u = 4/(1+p)
    for retained in (1, 0):
        # retained odd means EOE, retained even means OEO.
        if n % 2 and retained == 1:
            continue
        m = n//2 + (retained == 0)
        pa, pb = heat(f, retained), heat(g, retained)
        u0 = sum_vec(pa, pb)
        v = pb
        for j in range(1, m+1):
            v = heat(heat(v, 1-retained), retained)
            eq = inner(pa, v) == baseline
            assert eq == (j < m), (n, retained, j, eq)
        if m == 1:
            continue
        assert m in (2, 3)
        T = {2: 1, 3: 3}[m]  # cot^2(pi/(2m))
        q = Q(T, 1+T)
        moments = [Q(1)]
        v = u0
        for j in range(1, 7):
            v = heat(heat(v, 1-retained), retained)
            moment = inner(u0, v)/norm_u
            assert 0 <= moment <= moments[-1]
            moments.append(moment)
        # Full geometric series is bracketed by monotone spectral moments.
        partial = (1-q)*sum(q**j*x for j, x in enumerate(moments))
        lo = 1-partial-q**len(moments)*moments[-1]
        hi = 1-partial
        assert 0 < lo <= hi < p, (n, retained, lo, hi, p)
        report = 'OEO' if retained == 0 else 'EOE'
        print("Two replicas", 2*n, "segments", report, "first changed moment", m,
              "T", T, "exact brackets for 2*chi (decimal display)", f"{float(lo):.7f}",
              f"{float(hi):.7f}", "p", f"{float(p):.7f}")


def clocks():
    def cheb(m, t):
        p, q = 1, t
        for _ in range(1, m):
            p, q = q, 2*t*q-p
        return q

    # For the rational endpoints m=2,3, check division and bounds exactly.
    for m, lam in ((2, Q(1, 2)), (3, Q(3, 4))):
        T = lam/(1-lam)
        assert (1-cheb(m, 2*lam-1))/2 == 1
        assert cheb(m, 2*lam*(1+1/T)-1) == 1
        for i in range(201):
            x = Q(i, 200)
            A = (1-cheb(m, 2*lam*x-1))/2
            polynomial = x if m == 2 else (3*x-1)**2/4
            assert A == polynomial*(1+T*(1-x))
            assert 0 <= A <= 1
    for m in range(2, 129):
        lam = cos(pi/(2*m))**2
        T = lam/(1-lam)
        assert T >= (m*m-1)/3-1e-10
        points = [(1+cos(pi*j/m))/(2*lam) for j in range(1, m+1)]
        assert all(x > y for x, y in zip(points, points[1:]))
        for j, x in enumerate(points, 1):
            A = (1-cheb(m, 2*lam*x-1))/2
            assert abs(A-j % 2) < 1e-10
    assert 2**22 * 2 == 2**23
    assert 2**22 * 4 == 2**24
    assert 2**22 * 16 == 2**26
    assert 4*2**3 == 32
    print("Chebyshev division m=2,3 exact, alternating grids m=2..128 (float), thresholds passed")



def balanced_groups():
    # Exact atomic law on a three-coordinate chart. A cell may straddle atoms.
    dim = 3
    K = 512
    J = 3
    rng = Random(903)
    points = [tuple(Q(rng.randrange(257), 257) for _ in range(dim)) for _ in range(67)]
    counts = Counter(rng.randrange(len(points)) for _ in range(2*K))
    scale_moment = Q(0)
    notices = 0
    spread = 0
    for level in range(J, -1, -1):
        h = Q(1, 2**level)
        cells = defaultdict(list)
        for idx, count in counts.items():
            cells[tuple(t//h for t in points[idx])].extend([idx]*count)
        counts.clear()
        for key, records in cells.items():
            while len(records) >= 4*dim:
                group = records[-4*dim:]
                del records[-4*dim:]
                mean = tuple(sum(points[i][a] for i in group)/len(group) for a in range(dim))
                masses = defaultdict(Q)
                spread += len(set(group)) > 1
                for idx in group:
                    x = points[idx]
                    first = [Q() for _ in x]
                    total = Q()
                    for a, sign in product(range(dim), (-1, 1)):
                        prob = (1+sign*(x[a]-mean[a])/h)/(2*dim)
                        assert 0 <= prob <= 1
                        masses[a, sign] += prob/(2*K)
                        total += prob
                        for j in range(dim):
                            first[j] += prob*(mean[j]+sign*dim*h*(j == a))
                    assert total == 1 and tuple(first) == x
                assert all(m == Q(1, K) for m in masses.values())
                scale_moment += Q(2*dim, K)*h*h
                notices += 2*dim
            counts.update(records)
    residual = sum(counts.values())
    assert residual % 2 == 0 and residual < 4*dim
    assert notices+residual//2 == K and spread > 0
    scale_moment += Q(residual, 2*K)
    estimate = Q(1, 4**J) + Q(2*dim, K)*(1 + sum(Q(2**(dim*(j+1)), 4**j) for j in range(J)))
    assert scale_moment <= estimate
    print("Balanced chart", notices, "regular symbols,", residual//2, "exceptional,",
          spread, "nonconstant groups. Exact mean-square scale", scale_moment)


def center_information():
    """Finite strictly positive transition with a two-element center symmetry."""
    def entropy(ps):
        return -sum(p*log(p) for p in ps if p)

    def rel(p, q):
        return sum(x*log(x/y) for x, y in zip(p, q) if x)

    def mutual(matrix):
        px = [sum(row) for row in matrix]
        py = [sum(row) for row in transpose(matrix)]
        return sum(rel(row, [px[i]*y for y in py]) for i, row in enumerate(matrix))

    nodes = tuple(product(range(2), repeat=2))
    tol = 1e-11
    for k in (1000, 20, 4):
        e = Q(1, k)
        A = ((1-e, e), (e, 1-e))
        B = ((1-2*e, 0), (0, 0))
        eig = (1, 1-2*e, 1-2*e, 0)
        T = [[(A[i][j]+(-1)**(a+b)*B[i][j])/2 for j, b in nodes] for i, a in nodes]
        assert all(x > 0 for row in T for x in row)
        assert all(sum(row) == 1 for row in T)
        Z0 = 1+(1-2*e)**2
        Z = Z0+(1-2*e)**2
        r0 = Z0/Z
        assert sum(x*x for row in T for x in row) == Z
        joint = [[x*x/Z for x in row] for row in T]
        sym = [[(joint[i][j]+joint[i ^ 1][j])/2 for j in range(4)] for i in range(4)]
        info, bare = mutual(joint), mutual(sym)
        cost = sum(rel(joint[i], sym[i]) for i in range(4))
        assert abs(info-bare-cost) < tol
        H = entropy([x*x/Z for x in eig])
        Hc = 0.0
        for a, b in zip(A, B):
            neutral, charged = dot(a, a), dot(b, b)
            mass = neutral+charged
            Hc += mass/Z*entropy([neutral/mass, charged/mass])
        assert log(Z)-tol <= info <= H+tol
        assert log(Z)-Hc-tol <= bare <= H-Hc+tol
        assert -log(r0)-tol <= cost <= min(Hc, 2*(1-r0))+tol
        # Squared uniform Hellinger affinity, simplified before summation.
        assert sum((T[i][j]+T[i ^ 1][j])**2/(4*Z)
                   for i, j in product(range(4), repeat=2)) == r0
        if k == 1000:
            assert bare < log(Z0)-0.04
            assert cost > -log(r0)+0.04
            print("Strictly positive 4-state countercheck (float) I_sym, log Z0, cost, -log r0",
                  *(f"{x:.8f}" for x in (bare, log(Z0), cost, -log(r0))))
    tests = 0
    for h in range(2, 8):
        c = 2 if h == 2 else h*log(h-1)/(h-2)
        for parts in compositions(12, h):
            p = [x/12 for x in parts]
            affinity2 = sum(map(sqrt, p))**2/h
            kl = log(h)-entropy(p)
            assert -log(affinity2)-tol <= kl <= c*(1-affinity2)+tol
            tests += 1
        if h > 2:
            p = [(h-1)/h]+[1/(h*(h-1))]*(h-1)
            assert abs(log(h)-entropy(p)-c*(1-sum(map(sqrt, p))**2/h)) < tol
    print("Sector entropies and center-affinity grid (float)", tests, "passed")



def flag_checks():
    # Two exact conditional sweeps on a common extension, with prior weight w.
    # A full resampling in the field followed by a flag is a product of projections.
    # Its adjoint product reduces to a two-state matrix on flag functions.
    cases = 0
    for base, changed in (((3, 7, 1), (1, 1, 3)), ((21, 1, 1), (1, 1, 8)),
                          ((1, 1, 1), (1, 1, 1)), ((1, 19, 4), (3, 2, 1))):
        for w in (Q(1, 2), Q(1), Q(4)):
            ratio = Q(sum(changed), sum(base))
            chance_one = [w*v/(u+w*v) for u, v in zip(base, changed)]
            a = dot(base, chance_one)/sum(base)
            b = 1-dot(changed, chance_one)/sum(changed)
            assert a == w*ratio*b and 0 <= 1-a-b <= 1
            eta = Q()
            for _ in range(15):
                new = (1-eta)*a+eta*(1-b)
                assert eta <= new <= w*ratio/(1+w*ratio)
                assert new/(w*(1-new)) <= ratio
                eta = new
                cases += 1
    assert Q(7, 8)*(1-2*Q(6, 13))/(1-Q(6, 13)) == Q(1, 8)
    assert 7 < 2**3
    assert Q(1, 1+4) == Q(1, 5)
    assert Q(4, 4+4) == Q(1, 2)
    # A reversible deterministic exchange fails the positive-semidefinite bound.
    exchange = ((0, 1), (1, 0))
    assert mv(exchange, (1, -1)) == (-1, 1)
    assert exchange[0][1] > Q(1, 2)
    print("PSD flag bounds in exact arithmetic", cases, "and SU(2) 6/13 center threshold checked")



def extremal_filter():
    """Residue comparison with a different admissible multiplier, floating point."""
    from math import cosh, sinh
    N = 5000
    errors = []
    for y in (1., 2., 3., 4., 5.):
        if y < pi:
            w = sqrt(pi*pi-y*y)
            star, denom = -cos(w), sin(w)/w
        else:
            w = sqrt(y*y-pi*pi)
            star, denom = -cosh(w), sinh(w)/w
        # psi(z) = sinc(z/2)^2 has alpha=1/12; D''(0)=0.
        lhs = ((1-y*y/12)*(2*sinh(y/2)/y)**2-star)/(denom*y*y)
        partial = 0.
        for k in range(2, N+1):
            x = pi*sqrt(k*k-1)
            A = (1+x*x/12)*(2*sin(x/2)/x)**2
            signed = 1+(-1)**k*A
            assert -1e-14 <= signed <= 2+1e-14
            partial += 2*signed*(k*pi)**2/(x*x*(x*x+y*y))
        # Each omitted term is <= 64/(9*pi*pi*k^2).
        assert -1e-10 <= lhs-partial <= 64/(9*pi*pi*N)+1e-10
        errors.append(lhs-partial)
    print("Continuous-filter residue samples (float) N", N, "largest tail", f"{max(errors):.3e}")


def main():
    if not __debug__:
        raise SystemExit("Assertions must remain enabled.")
    local_words()
    labels()
    balanced_groups()
    center_information()
    flag_checks()
    gaussian()
    extremal_filter()
    transfer()
    cube()
    negative()
    clocks()
    for n in (2, 3, 4):
        replicated_ring(n)
    print("PASS. Finite checks only. No Wilson production estimate or Lean compilation.")


if __name__ == "__main__":
    main()

