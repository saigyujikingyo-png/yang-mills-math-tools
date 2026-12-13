"""Independent deterministic checks for physical-poweraudit94. Standard library, read only."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product, combinations
from math import (
    comb, cosh, e, erf, exp, factorial, lcm, log,
    pi, sin, sinh, sqrt,
)
from random import Random

ONE = (Q(1), Q(0), Q(0), Q(0))
UNITS = tuple(tuple(Q(i == j) for i in range(4)) for j in (1, 2, 3))


def neg(x):
    return tuple(-u for u in x)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def quat(x, y):
    a, b, c, d = x
    p, q, r, s = y
    return (a*p-b*q-c*r-d*s, a*q+b*p+c*s-d*r,
            a*r-b*s+c*p+d*q, a*s+b*r-c*q+d*p)


def qprod(seq):
    out = ONE
    for x in seq:
        out = quat(out, x)
    return out


def adj(x, v):
    return qprod((x, v, conj(x)))


def dot(x, y):
    return sum(u*v for u, v in zip(x, y))


def pos3(a):
    for i in range(3):
        assert a[i][i] >= 0
    for i, j in combinations(range(3), 2):
        assert a[i][j] == a[j][i]
        assert a[i][i]*a[j][j] >= a[i][j]**2
    assert sum(a[0][j]*(a[1][(j+1)%3]*a[2][(j+2)%3]
                         - a[2][(j+1)%3]*a[1][(j+2)%3]) for j in range(3)) >= 0


def check_op3(m, limit_sq):
    pos3([[limit_sq*(i == j)-dot(m[i], m[j]) for j in range(3)] for i in range(3)])


def gauge_blocks():
    """Use real rational unit quaternions. The normalized trace is the scalar part."""
    def unit(q, d):
        x = tuple(Q(i, d) for i in q)
        assert dot(x, x) == 1
        return x

    a = unit((1, 2, 2, 4), 5)
    b = unit((1, -2, 2, -4), 5)
    c = unit((2, 1, -4, 2), 5)
    d = unit((1, 1, 1, 1), 2)
    small = unit((399, 40, 0, 0), 401)
    raw_fields = ((a, a, a, a), (a, b, c, d), (ONE, ONE, small, ONE),
                  (ONE, ONE, neg(ONE), ONE), (d, c, b, a))
    corners = 0
    opposites = 0
    changed = 0
    for field, reverse in product(raw_fields, (False, True)):
        raw = field[::-1] if reverse else field
        sig = tuple(-v for v in (1, 1, -1, -1)[::-1]) if reverse else (1, 1, -1, -1)
        path = tuple(x if sign == 1 else conj(x) for x, sign in zip(raw, sig))
        p = qprod(path)
        l = 1-p[0]

        def mixed(i, j, X, Y):
            w = list(path)
            for index, V in ((i, X), (j, Y)):
                u = raw[index]
                w[index] = quat(V, u) if sig[index] == 1 else neg(quat(conj(u), V))
            return -qprod(w)[0]

        for f in range(4):
            incoming = (f-1) % 4
            P = qprod(path[f:]+path[:f])
            assert P[0] == p[0]
            residual = tuple(P[i]-ONE[i] for i in range(4))
            mat = []
            for X in UNITS:
                row = []
                for Y in UNITS:
                    Xv = X if sig[f] == 1 else neg(adj(conj(raw[f]), X))
                    Yv = Y if sig[incoming] == -1 else neg(adj(conj(raw[incoming]), Y))
                    hess = mixed(f, incoming, X, Y)
                    val = hess+dot(Xv, Yv)
                    assert val == qprod((Xv, residual, Yv))[0]
                    assert (not val) or l > 0
                    changed += val != 0
                    row.append(val)
                mat.append(row)
            check_op3(mat, 2*l)
            corners += 1
        for i in (0, 1):
            mat = [[mixed(i, i+2, X, Y) for Y in UNITS] for X in UNITS]
            check_op3(mat, Q(1))
            opposites += 1
    assert changed > 0
    print(f"SU2 exact corners={corners} opposite_pairs={opposites} nonzero_entries={changed}")


def geometry():
    n = 4
    points = tuple(product(range(n), repeat=4))

    def step(x, i, k=1):
        return x[:i]+((x[i]+k) % n,)+x[i+1:]

    def mid(e):
        x, i = e
        return tuple(2*t+(i == k) for k, t in enumerate(x))

    def disp(x, y):
        return tuple((v-u+n) % (2*n)-n for u, v in zip(x, y))

    faces = []
    edge_faces = Counter()
    cells = Counter()
    graph = defaultdict(dict)

    def join(e, f, tag):
        assert e != f and f not in graph[e]
        graph[e][f] = graph[f][e] = tag

    for x in points:
        for i in range(4):
            join((x, i), (step(x, i), i), -2)
        for i, j in combinations(range(4), 2):
            edges = ((x, i), (step(x, i), j), (step(x, j), i), (x, j))
            face_idx = len(faces)
            faces.append(edges)
            for k in range(4):
                join(edges[k], edges[(k+1)%4], face_idx)
                edge_faces[edges[k]] += 1
            for k in (0, 1):
                join(edges[k], edges[k+2], -1)
            rest = list({0, 1, 2, 3}-{i, j})
            for r, s in product((0, 1), repeat=2):
                cells[step(step(x, rest[0], -r), rest[1], -s)] += 1
    assert len(faces) == 6*n**4 and len(graph) == 4*n**4
    assert set(cells.values()) == {24}
    assert len(edge_faces) == len(graph) and set(edge_faces.values()) == {6}
    grad = (1, 2, 2, 4)
    for edge, row in graph.items():
        n0, n1, n2 = (sum(tag == -2 for tag in row.values()),
                      sum(tag == -1 for tag in row.values()),
                      sum(tag >= 0 for tag in row.values()))
        assert (n0, n1, n2) == (2, 6, 12)
        par = raw = 0
        for f, tag in row.items():
            delta = disp(mid(edge), mid(f))
            assert dot(delta, delta) == (4 if tag < 0 else 2)
            if tag < 0:
                par += dot(delta, grad)**2
            if tag != -2:
                raw += dot(delta, grad)**2
        assert par == 200 and raw == 300
    print(f"4-torus cells={len(cells)} faces={len(faces)} edges={len(graph)} "
          "adjacency=2+6+12 parallel_half_budget=1 raw_row=3")

    # Units are 1/10 for the distances. Use a linear parameter for one turning cost.
    psi = {edge: sum(abs(min(k, 2*n-k))*g for k, g in zip(mid(edge), grad))
           for edge in graph}
    idx = {edge: i for i, edge in enumerate(graph)}
    E = list(graph)
    eps = 5
    scale = 10000
    base = [psi[e]*scale for e in E]
    assert max(abs(psi[e]-psi[f]) for e in graph for f in graph[e]) <= 10
    first, second = 0, 19
    m = 3
    J = 12*m*2+3

    def iterate(h, allzero=False, rounds=J):
        rows = []
        for edge in E:
            r = []
            for f, tag in graph[edge].items():
                mult = 0 if tag == first or (allzero and tag >= 0) else (
                    h if tag == second else scale)
                r.append((idx[f], (eps+abs(psi[edge]-psi[f]))*mult))
            rows.append(r)
        dist = base[:]
        stable = None
        for iteration in range(rounds):
            new = [min(b, min(dist[i]+c for i, c in row)) for b, row in zip(base, rows)]
            if new == dist:
                stable = iteration
                break
            dist = new
        violations = sum(abs(dist[i]-dist[j]) > c for i, r in enumerate(rows) for j, c in r)
        return dist, stable, violations

    v, reached, bad = iterate(1250)
    assert bad == 0 and reached is not None and reached < J
    assert all(0 <= x <= b and b-x <= 10*J*scale for x, b in zip(v, base))
    modified = sum(x < b for x, b in zip(v, base))
    assert modified > 0
    w = iterate(1251)[0]
    dx = max(abs(x-y) for x, y in zip(v, w))
    assert 0 < dx <= 4*(eps+10)
    failed = iterate(0, True, 1)[2]
    assert failed > 0
    print(f"local paths J={J} stabilized={reached} modified={modified} "
          f"max_slope_units={dx} bad_shortcut_violations={failed}")


def chessboard():
    # One axis is enough to verify the combinatorial decrease including both seams.
    tested = 0
    for length in (4, 6, 8, 10):
        for bits in product((0, 1), repeat=length):
            def disagreements(s):
                return sum(s[i] != s[i-1] for i in range(len(s)))
            d = disagreements(bits)
            for j in range(length//2):
                rotated = bits[j:]+bits[:j]
                halves = (rotated[:length//2], rotated[length//2:])
                mean2 = sum(disagreements(h+h[::-1]) for h in halves)
                loss = sum(rotated[i] != rotated[i-1] for i in (0, length//2))
                assert mean2 == 2*(d-loss)
                tested += 1
    print(f"chessboard cuts={tested} simultaneous_face_tail_denominator=16")


def reflected_time():
    def sequence(offset, stride, p):
        if 2*stride == p:
            return [offset]
        return sequence(offset, 2*stride, p)+sequence(offset+stride, 2*stride, p)

    trees = 0
    for p in (2, 4, 8, 16, 32, 64, 128, 256):
        order = sequence(0, 1, p)
        assert sorted(order) == list(range(p//2))
        N = 20*p*p+2
        if p > 2:
            assert N % p != 0
        lines = [(2*j*N+p)//(2*p) for j in range(p)]
        active = set(range(p))
        for j in order:
            assert lines[j+p//2]-lines[j] == N//2
            active -= {j, j+p//2}
            active |= {(2*j-u) % p for u in active}
        assert not active
        if p <= 16:
            centers = tuple((2*j+1)*N//(2*p) for j in range(p))
            for flips in product((False, True), repeat=p//2):
                x = centers
                for depth, (j, flip) in enumerate(zip(order, flips), 1):
                    left = lines[j]+(N//2 if flip else 0)
                    chosen = tuple(y for y in x if (y-left) % N < N//2)
                    assert len(chosen) == p//2
                    x = chosen+tuple((2*left-y) % N for y in chosen)
                    assert all(min((y-line) % N, (line-y) % N) >= 2
                               for y in x for line in lines)
                    assert all(abs((2*p*y) % (2*N)-N) <= 2*p*(depth+1) for y in x)
                trees += 1
    print(f"dyadic seams p<=256 exact_rounded_branches={trees} remaining_units=0")


def matmult(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def transpose(a):
    return list(map(list, zip(*a)))


def add(a, b):
    return [[x+y for x, y in zip(r, s)] for r, s in zip(a, b)]


def tr(a):
    return sum(r[i] for i, r in enumerate(a))


def power(a, n):
    v = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        v = matmult(v, a)
    return v


def heat_matrix(n):
    r = Q(1, 2)**n
    return [[(1+r)/2, (1-r)/2], [(1-r)/2, (1+r)/2]]


def schatten():
    even = 0
    for n in (1, 2, 3):
        T = heat_matrix(n)
        for a in product((-1, 1), repeat=4):
            B = [[T[i][j]*a[2*i+j] for j in range(2)] for i in range(2)]
            for p in (2, 4, 6, 8, 10):
                lhs = tr(power(matmult(transpose(B), B), p//2))
                rhs = 1 + Q(1, 2)**(p*n)
                assert 0 <= lhs <= rhs
                even += 1
    A = [[int((i-j) % 5 in (1, 4)) for j in range(5)] for i in range(5)]
    T0 = [[7*int(i == j)+4*A[i][j] for j in range(5)] for i in range(5)]
    B = [[7*int(i == j)-4*A[i][j] for j in range(5)] for i in range(5)]
    epsilon = Q(1, 4096)
    T = [[v+epsilon for v in row] for row in T0]
    assert all(abs(B[i][j]) < T[i][j] for i, j in product(range(5), repeat=2))
    assert tr(power(T0, 3)) == tr(power(B, 3)) == 5075
    assert all(sum(r) == -1 for r in B)
    # A has nonconstant eigenvalues (-1 +/- sqrt(5))/2, each twice.
    assert 5**2 > 4*5
    assert tr(power(T, 3)) == 5075+((15+5*epsilon)**3-15**3)
    odd_gap = 5077-tr(power(T, 3))
    assert odd_gap > 1
    print(f"Schatten even_cases={even} odd_p3_exact_excess={odd_gap}")


def row_identity():
    R, w, t, r = 20, 2, 6, 1
    s = R-t
    z = lambda n: 1 + Q(1, 2)**n
    T = lambda n: [[1, 0], [0, Q(1, 2)**n]]
    b_mats = []
    for f, g in ((1, -1), (Q(1, 2), 1), (-1, Q(1, 3)), (1, 1)):
        M = [[Q(f+g, 2), Q(f-g, 2)], [Q(f-g, 2), Q(f+g, 2)]]
        b_mats.append(matmult(matmult(T(1), M), T(1)))
    n = len(b_mats)
    U = T(R//2-2*w)
    Qmat = [[0, 0], [0, 0]]
    kappa = [[Q(0), Q(0)], [Q(0), Q(0)]]
    for B in b_mats:
        Qmat = add(Qmat, matmult(matmult(transpose(B), U), B))
        B2 = matmult(B, transpose(B))
        row_cost = sum(Q(1, 2)**(R*i)*((2**(2*w*i))*B2[i][i])**2
                       for i in (0, 1))/z(R)
        row_bound = tr(power(matmult(U, B2), 2))/z(R)
        assert row_cost <= row_bound <= 1
        for i, j in product((0, 1), repeat=2):
            kappa[i][j] += Q(1, 2)**((R-2*w)*i)*B[i][j]**2/z(R)
    L = lambda fn: sum(kappa[i][j]*fn(i, j) for i, j in product((0, 1), repeat=2))
    total = L(lambda i, j: 1)
    plus = L(lambda i, j: Q(2)**((s*i-t*(j-i))//2))
    minus = L(lambda i, j: Q(1, 2)**((s*i)//2))
    moment = L(lambda i, j: Q(1, 2)**(r*(j-i)))
    assert plus == tr(matmult(Qmat, T(t//2)))/z(R)
    assert plus**2 <= tr(power(Qmat, 2))*z(t)/z(R)**2
    assert minus**2 <= n*n*z(2*R-t)/z(R)
    assert total <= n
    assert moment**3 <= plus*minus*total
    assert tr(power(Qmat, 2)) == sum(
        tr(matmult(matmult(U, matmult(B, transpose(C))), matmult(U, matmult(C, transpose(B)))))
        for B in b_mats for C in b_mats)
    print(f"ROW exact Tplus={plus} Tminus={minus} signed_frequency_moment={moment}")


def heat_bounds():
    # Elementary rational verification of the coefficient issue and a hyperbolic majorant.
    assert Q(27, 10)-2 > (Q(28, 10)-1)/72
    assert sum(Q(1, factorial(n)) for n in range(6)) > Q(27, 10)
    assert sum(Q(1, factorial(n)) for n in range(6))+Q(7, 6*factorial(6)) < Q(28, 10)
    cosh_one = sum(Q(1, factorial(2*j)) for j in range(4))+Q(90, 89*factorial(8))
    assert 24*(cosh_one-1) < 14
    for u in (-3, -1, 0, 0.1, 1, 3):
        for v in (-2, -0.5, 0, 2):
            assert (sinh(u)-sinh(v))**2 <= 2*(cosh(u-v)-1)*cosh(u)*cosh(v)+1e-10

    def simpson(f, a, b, n=8000):
        h = (b-a)/n
        return h/3 * (f(a)+f(b)+sum((4 if j%2 else 2)*f(a+j*h) for j in range(1, n)))

    max_residual = 0.0
    for z in (0.25, .75, 1.5, 2.5):
        # Integrate over the angle in a pair of independent radial Gaussian variables.
        def ray(u):
            return exp(-2*u*u) + sqrt(pi)*u*exp(-u*u)*erf(u)
        def angular(theta):
            r2 = 2*z*z/(1+sin(2*theta))
            return sin(2*theta)*(1+r2)*exp(-r2)
        max_residual = max(max_residual, abs(simpson(angular, 0, pi/2)-ray(z)))
        direct = 4/pi * simpson(lambda u: ray(u)/u, z, 10)
        e1 = simpson(lambda s: exp(-2*z*z*exp(s)), 0, log(60/(2*z*z)))
        closed = 1-erf(z)**2+2/pi*e1
        max_residual = max(max_residual, abs(direct-closed))
    assert max_residual < 5e-10
    print("HEAT ODE_72_division=excluded c(1)<=14 "
          f"Rayleigh_integral_max_residual={max_residual:.2e}")
    # The wavefront correction acts on the characteristic function of a
    # normalised Rayleigh excess. Verify its complex modulus, not just its sine.
    from math import cos
    for alpha in (0.003, 0.012, 0.1, 0.3, 1.0):
        def density(y):
            return (1+2*alpha*y)*exp(-y-alpha*y*y)
        assert abs(simpson(density, 0, 36)-1) < 1e-9
        assert simpson(lambda y: abs(density(y)-exp(-y)), 0, 36) <= 8*alpha/e**2
        for w in (0, .2, .8, 1, 4, 10):
            a = simpson(lambda y: cos(w*y)*density(y), 0, 36)-.5
            b = simpson(lambda y: sin(w*y)*density(y), 0, 36)
            assert sqrt(a*a+b*b) <= .5+8*alpha/e**2
            assert abs(abs(1/(1-1j*w)-.5)-.5) < 1e-14
    ratios = []
    for z in (1, 3, 8, 16):
        # Integrate in x=u**2-z**2 and y=(s/D-1/2)*2u to avoid underflow.
        def outer(x):
            u = sqrt(z*z+x)
            def inner(y):
                b = u-y
                psi = min(1.0, .5+4/(e*e*b*b)) if b > 0 else 1
                return (u+y)*exp(-y*y)*psi
            return (2/pi)*exp(-x)/(u*u)*(
                sqrt(pi/(2*e))*exp(-u*u)+simpson(inner, -u, u, 400))
        improved = simpson(outer, 0, 40, 400)
        previous = simpson(lambda x: (2/pi)*exp(-x)/(z*z+x)*(
            exp(-z*z-x)+sqrt(pi*(z*z+x))*erf(sqrt(z*z+x))), 0, 40, 400)
        assert 0.5 < improved/previous < 1
        ratios.append(improved/previous)
    assert ratios[-1] < .503 and all(a > b for a, b in zip(ratios, ratios[1:]))
    print("wavefront numerical H10/H7 z=1,3,8,16 "
          + ",".join(f"{v:.6f}" for v in ratios))


def product_spectra():
    M = 16
    vals = Counter({0: 1})
    ranks = []
    for k in range(1, 6):
        nxt = Counter()
        for mask, mult in vals.items():
            for i in range(M):
                nxt[mask ^ (1 << i)] += mult
        vals = nxt
        count = M**k
        hs2 = sum(m*m for m in vals.values())
        expected_rank = sum(comb(M, j) for j in range(k % 2, k+1, 2))
        assert len(vals) == expected_rank
        assert sum(vals.values()) == count
        assert count*count <= hs2*expected_rank
        avg = sum(m*Q(1, 2)**x.bit_count() for x, m in vals.items())/count
        assert avg >= Q(1, 2)**k
        ranks.append(expected_rank)
    # A positive reversible two-state heat kernel can violate a naked odd Jensen step.
    epsilon = Q(1, 1000)
    def odd(l):
        m = lambda n: (Q((-1)**n, 9)+Q(8, 9)*Q(1, 2)**n)
        return epsilon*m(2*l)+(1-epsilon)*m(l)**2
    assert odd(3) < odd(1)**3
    mixture = (Q(1, 2)**2+Q(1, 8)**2)/2
    avg_square = ((Q(1, 2)+Q(1, 8))/2)**2
    assert (mixture, avg_square, mixture-avg_square) == (Q(17, 128), Q(25, 256), Q(9, 256))
    print("ordered products exact ranks="+",".join(map(str, ranks))+
          f" odd_Jensen={odd(3)}<{odd(1)**3} hidden_rate_gap={mixture-avg_square}")


def gaussian():
    # Four lattice sites on each axis and a=m=1. Single-particle generating polynomial (1+z)^8.
    costs = (0, 2, 4, 2)
    spec = Counter(1+sum(v) for v in product(costs, repeat=4))
    assert all(spec[1+2*j] == comb(8, j) for j in range(9))
    coeff = [1]+[0]*8
    for val, mult in spec.items():
        for _ in range(mult):
            for i in range(val, len(coeff)):
                coeff[i] += coeff[i-val]
    assert coeff[:4] == [1, 1, 1, 9]
    # A rational decaying root exp(-alpha)=1/4 verifies the periodic Green kernel.
    for n in (4, 6, 8, 16):
        q = Q(1, 4)
        v = [(q**i+q**(n-i))/((1/q-q)*(1-q**n)) for i in range(n)]
        for i in range(n):
            assert (q+1/q)*v[i]-v[(i+1) % n]-v[i-1] == (i == 0)
    print("Gaussian OU exact level multiplicities 0..8="+",".join(map(str, coeff)))


def high_pass():
    tested = 0
    averaged = 0
    for p in (1, 2, 3, 4, 8, 16, 32, 64, 128, 240):
        nodes = [(4*j+1)**2 for j in range(p)]
        coeffs = []
        for x in nodes:
            num = den = 1
            for y in nodes:
                if x != y:
                    num *= y
                    den *= y-x
            coeffs.append(Q(num, den))
        assert sum(map(abs, coeffs)) < 4
        assert 1 <= coeffs[0] < 2
        tail = Q(1)
        for j in range(p):
            if j:
                tail *= Q(2*(p-j), 2*p+2*j-1)
            ratio = Q(comb(2*j, j), (4*j+1)*4**j)*tail
            assert abs(coeffs[j]/coeffs[0]) == ratio
            assert ((4*j+1)*ratio)**2*(j+1) <= 1
        common = lcm(*(x.denominator for x in coeffs))
        integers = [int(common*x) for x in coeffs]
        for k in range(p):
            assert sum(integers) == (common if k == 0 else 0)
            integers = [m*x for m, x in zip(integers, nodes)]
            tested += 1
        for families in (1, 2, 7, 32):
            side = {sign*(4*j+1)*2**ell: -coeffs[j]/(2*families)
                    for ell in range(families) for sign in (-1, 1) for j in range(p)}
            assert len(side) == 2*p*families
            assert sum(side.values()) == -1
            assert sum(x*x for x in side.values()) <= Q(16, families)
            assert (1+sum(x*x for x in side.values()))**4-1 <= (1+Q(16, families))**4-1
            averaged += 1
    assert Q(2, 2**20)/(Q(1, 256)-Q(2, 2**20)) == Q(1, 2047)
    print(f"filters exact even_moments={tested} largest_order=480 averaged_sets={averaged} "
          "coefficient_l1<5 remainder_ratio=1/2047")


def color_geometry():
    rng = Random(941314)
    m = 19
    k = 7
    ell = 1 << 60
    S = ell >> 20
    rho = S >> 20
    width = rho//256
    total = collisions = selected = 0

    def projections(v):
        return (v[0],)+tuple(v[0]+s*v[i] for i in (1, 2, 3) for s in (-1, 1))

    def table(prefix, xorder):
        out = list(prefix)
        seen = [{projections(u)[i] for u in out} for i in range(7)]
        for x in xorder:
            if len(out) == k:
                break
            if x in seen[0]:
                continue
            for _ in range(500):
                v = (x, rng.randrange(m), rng.randrange(m), rng.randrange(m))
                y = projections(v)
                if all(a not in used for a, used in zip(y, seen)):
                    out.append(v)
                    for a, used in zip(y, seen):
                        used.add(a)
                    break
        assert len(out) == k
        return out

    for trial in range(96):
        xs = list(range(m))
        rng.shuffle(xs)
        I = table([], xs)
        ys = list(range(m))
        if trial % 3:
            rng.shuffle(ys)
        else:
            ys = xs
        J = table(I[:trial % k], ys)
        U = I+J
        h = len(set(I)-set(J))
        if not h:
            continue
        graph = {v[0]: set() for v in U}
        for i, j in combinations(range(2*k), 2):
            a, b = U[i][0], U[j][0]
            if a == b:
                continue
            if any(x == y for x, y in zip(projections(U[i])[1:], projections(U[j])[1:])):
                graph[a].add(b)
                graph[b].add(a)
                collisions += 1
        assert max(map(len, graph.values())) <= 12
        colors = {}
        for u, neighbors in graph.items():
            used = {colors[v] for v in neighbors if v in colors}
            colors[u] = next(c for c in range(1, 14) if c not in used)
        assert all(colors[i] != colors[j] for i in graph for j in graph[i])
        chosen = defaultdict(list)
        for i, u in enumerate(I):
            if u in J:
                continue
            others = [v for v in J if v[0] == u[0]]
            assert len(others) <= 1
            vaxis = next(j for j in range(1, 4) if not others or others[0][j] != u[j])
            chosen[vaxis].append(i)
        v, target = max(chosen.items(), key=lambda pair: len(pair[1]))
        assert 3*len(target) >= h
        for step in (S, 3*S//2, 2*S):
            offsets = [0 if i in target else rng.randint(-width, width) for i in range(2*k)]
            for sign in (-1, 1):
                axis = [ell*(u[0]+sign*u[v])+colors[u[0]]*step+offsets[i]
                        for i, u in enumerate(U)]
                for i in target:
                    assert min(abs(axis[i]-axis[j]) for j in range(2*k) if i != j) >= S//2
                    selected += 1
        total += 1
    assert collisions and total
    print(f"4D colors exact tables={total} projection_conflicts={collisions} "
          f"isolated_direction_tests={selected}")


def close_pairs():
    # Both tables obey all ten separation requirements. Cross-table near misses
    # include nonintegral (in L units) sloping, x-only and all-axis collisions.
    rng = Random(941318)
    L = 1 << 76
    d0, d1 = L//256, L//1024
    S = d1 >> 20
    rho = S >> 24
    D = rho >> 8
    k = 9
    clust = hit = near = far = conflicts = evals = 0
    def coords(u):
        return u+tuple(u[0]+s*u[j] for j in (1, 2, 3) for s in (-1, 1))
    def valid(u, used):
        return all(min(abs(x-y) for x, y in zip(coords(u), coords(v))) >= L for v in used)
    for trial in range(64):
        I = []
        while len(I) < k:
            u = tuple(rng.randint(10, 210)*L*4 for _ in range(4))
            if valid(u, I):
                I.append(u)
        J = []
        for i, u in enumerate(I):
            while True:
                if i < 2:
                    v = tuple(x+rng.randint(-d0, d0) for x in u)
                elif i < 4:
                    v = (u[0]+rng.randint(-d1, d1),)+tuple(
                        rng.randint(1, 220)*4*L for _ in range(3))
                elif i < 7:
                    a = rng.randrange(1, 4)
                    sign = rng.choice((-1, 1))
                    v = [rng.randint(1, 220)*4*L for _ in range(4)]
                    v[a] = u[a]+sign*(u[0]-v[0])+rng.randint(-4*S, 4*S)
                    v = tuple(v)
                else:
                    v = tuple(rng.randint(1, 220)*4*L for _ in range(4))
                if valid(v, J):
                    J.append(v)
                    break
        U = I+J
        V = list(map(coords, U))
        mate = {i: j for i in range(k) for j in range(k, 2*k)
                if max(abs(x-y) for x, y in zip(U[i], U[j])) <= d0}
        near += len(mate)
        far += k-len(mate)
        groups = []
        seen = set()
        for i in range(2*k):
            if i in seen:
                continue
            group = [i]+[j for j in range(i+1, 2*k) if abs(U[i][0]-U[j][0]) <= d1]
            assert len(group) <= 2 and not seen.intersection(group)
            seen.update(group)
            groups.append(group)
        clust += len(groups)
        c = {}
        for group in groups:
            avoid = set()
            for i in group:
                for kproj in range(4, 10):
                    close = [j for j in c if abs(V[i][kproj]-V[j][kproj]) <= 32*S]
                    assert len(close) <= 1
                    for j in close:
                        diff = V[i][kproj]-V[j][kproj]
                        bad = [a for a in range(13) if abs(diff+(a-c[j])*S) <= S//4]
                        assert len(bad) <= 1
                        avoid.update(bad)
                        conflicts += 1
            assert len(avoid) <= 12
            color = min(set(range(13))-avoid)
            hit += color > 0
            c.update({i: color for i in group})
        for i, j in mate.items():
            side = [rng.randint(-D, D) for _ in U]
            moved = [(u[0]+side[l],)+u[1:] for l, u in enumerate(U)]
            ax = max(range(4), key=lambda a: abs(moved[i][a]-moved[j][a]))
            for l in (i, j):
                assert all(abs(moved[l][ax]-moved[t][ax]) >= L-d0-4*D
                           for t in range(2*k) if t not in (i, j))
        for i in range(k):
            if i in mate:
                continue
            partner = [j for j in range(k, 2*k) if abs(U[i][0]-U[j][0]) <= d1]
            a = next(a for a in (1, 2, 3) if not partner or
                     abs(U[i][a]-U[partner[0]][a]) >= d0)
            for s in (S, S+S//512, S+S//256):
                for b in (2*a+2, 2*a+3):
                    assert min(abs(V[i][b]-V[t][b]+(c[i]-c[t])*s)
                               for t in range(2*k) if t != i) >= S//8
                    evals += 1
    assert hit > 0 and conflicts > 0 and evals == 6*far
    print(f"close pairs exact clusters={clust} near={near} far={far} "
          f"near_collisions={conflicts} recolored={hit} isolation_tests={evals}")


def common_barrier():
    # Worst real parts of the holomorphic edge correction, using 2.7 < e < 2.8.
    L = 4096
    tests = 0
    for x in range(-2*L, 2*L+1):
        side = [sign for sign in (-1, 1) if abs(x+sign*L) <= 256]
        assert len(side) <= 1
        if not side:
            assert min(abs(x-L), abs(x+L)) > 128
        else:
            s = side[0]
            assert x+s*L+1024*(1-Q(10, 27)) > 384
            assert abs(x-s*L)-1024*(1+Q(11, 4)) > 128
            assert abs(x) >= 3840
        tests += 1
    assert sum(Q(1, factorial(n)) for n in range(6))+Q(7, 6*factorial(6)) < Q(11, 4)
    print(f"common shift exact real_edge_tests={tests} vertical_clearance>128B")


def balanced_endpoint():
    states = (1, -1)
    K = lambda n, x, y: (1+x*y*Q(1, 2)**n)/2
    Z = lambda n: 1+Q(1, 2)**n
    p = {x: 2*K(1, x, 1)*K(5, x, 1)/Z(6) for x in states}
    ell = {x: 2*K(3, x, 1)**2/Z(6) for x in states}
    r = {x: Z(2)/Z(6)*K(5, x, 1)/K(1, x, 1) for x in states}
    mat = {(x, y): Z(2)/Z(6)*K(4, x, y)*K(3, y, 1)/K(3, x, 1)
           for x in states for y in states}
    def apply(g):
        return {x: sum(mat[x, y]*g[y] for y in states) for x in states}
    mm = apply({x: Q(1) for x in states})
    assert (r[1], r[-1]) == (Q(11, 13), Q(31, 13))
    assert (mm[1], mm[-1]) == (Q(43, 39), Q(127, 91))
    assert sum(ell.values()) == sum(p.values()) == 1
    for x in states:
        for y in states:
            assert ell[x]*mat[x, y] == ell[y]*mat[y, x]
            via_conditional = sum(K(2, x, j)*K(1, j, 1)/K(3, x, 1)
                                  * r[j]*K(2, j, y)*K(3, y, 1)/K(5, j, 1) for j in states)
            assert via_conditional == mat[x, y]
    spectral = log(Z(2)/Z(6))-4*log(2)/65
    midpoint = sum(ell[x]*log(mm[x]) for x in states)
    contact = sum(p[x]*log(r[x]) for x in states)
    J = log(Z(2)*Z(10)/Z(6)**2)
    g = {x: 1.0 for x in states}
    values = []
    for rep in range(50):
        mg = apply(g)
        w = {x: mg[x]*g[x] for x in states}
        val = log(sum(ell[x]*w[x] for x in states))-2*sum(ell[x]*log(g[x]) for x in states)
        values.append(val)
        g = {x: g[x]/sqrt(w[x]) for x in states}
    assert max(abs(u-1) for u in w.values()) < 1e-13
    assert all(a+5e-15 >= b for a, b in zip(values, values[1:]))
    assert contact < spectral < values[-1] < values[1] < midpoint < J
    print("endpoint numerical contact={:.10f} spectral={:.10f} balanced={:.10f} "
          "one_step={:.10f} midpoint={:.10f} J={:.10f}".format(
              contact, spectral, values[-1], values[1], midpoint, J))


def cut_modes():
    # Exact unnormalised kernel with denominator den**(2*m) for a full box.
    num, den = 2, 5
    r = Q(num, den)
    redraws = 0
    for m in (1, 2, 3):
        half = range(1 << m)
        def kernel(x, y):
            n = (x ^ y).bit_count()
            return (den+num)**(m-n)*(den-num)**n
        total = 0
        for x, y, u, v in product(half, repeat=4):
            corners = ((x, u, 1), (x, v, -1), (y, u, -1), (y, v, 1))
            val = sum(i*j*kernel(xi, xj)*kernel(yi, yj)
                      for xi, yi, i in corners for xj, yj, j in corners)
            assert val >= 0
            total += val
            redraws += 1
        assert Q(total, 4*den**(2*m)*len(half)**4) == ((1+r)**m-1)**2
    # On 16 signs E_{alpha,side} retains exactly the Walsh supports on that side.
    boxes = [(sum(1 << b for b in range(16) if (b >> axis) & 1 == 0),
              sum(1 << b for b in range(16) if (b >> axis) & 1 == 1))
             for axis in range(4)]
    hist = Counter()
    for support in range(1 << 16):
        crossed = sum(bool(support & x and support & y) for x, y in boxes)
        hist[crossed, support.bit_count()] += 1
    for size in range(17):
        incl = sum((-2)**j*comb(4, j)*comb(2**(4-j), size) for j in range(5))
        assert hist[4, size] == (incl if size else 0)
        assert sum(hist[c, size] for c in range(5)) == comb(16, size)
    assert hist[4, 2] == 8
    exact = sum(hist[4, size]*r**size for size in range(17))
    assert exact == sum((-2)**j*comb(4, j)*((1+r)**(2**(4-j))-1) for j in range(5))
    print(f"cut modes exact redraws={redraws} Walsh_supports={1 << 16} "
          f"cross_all_at_degree2={hist[4, 2]} trace={exact}")


def three_cover():
    """Three states and exact transfer powers. Test asymmetric conditional orientations."""
    from functools import lru_cache
    states = tuple(range(3))
    pairs = list(product(states, repeat=2))
    quads = list(product(states, repeat=4))
    tri = list(product(states, repeat=3))
    @lru_cache(None)
    def K(t, i, j):
        assert t >= 0
        a = (1, 0, -1)
        b = (1, -2, 1)
        return Q(1, 3)+Q(3, 5)**t*a[i]*a[j]/2+Q(2, 5)**t*b[i]*b[j]/6
    Z = lambda t: 1+Q(3, 5)**t+Q(2, 5)**t
    R, l, tau = 20, 3, 1
    middle = R-2*l
    W = lambda t, i, j: (K(t+tau, i, j)+K(t-tau, i, j))/2
    J = lambda t, i, j: (K(t+tau, i, j)-K(t-tau, i, j))/(2*tau)
    phi = lambda t, i, j: tau*J(t, i, j)/W(t, i, j)
    As = {t: sum(J(t, i, j)**2*W(R-t, i, j)/W(t, i, j)
                 for i, j in pairs)/Z(R) for t in range(l, R-l+1)}
    assert all(As[t] >= As[t+1] for t in range(l, R-l))
    V = As[R//2]
    E = sum(J(l, i, j)**2 for i, j in pairs)/Z(R)
    assert E*4*tau*tau == (Z(2*l-2*tau)-2*Z(2*l)+Z(2*l+2*tau))/Z(R)
    assert V*4*tau*tau == (Z(R-2*tau)-2*Z(R)+Z(R+2*tau))/Z(R)
    def om(z, x, y):
        return K(l-tau, z, x)*K(middle, x, y)*K(l+tau, y, z)/Z(R)
    def delta(z, x, y):
        return phi(l, z, y)-phi(l, z, x)
    I = sum(om(*u)*delta(*u) for u in tri)
    assert I == 2*tau**2*(As[l]-V)
    assert sum(om(*u) for u in tri) == 1
    T = sum((om(z, x, y)-om(z, y, x))**2/(om(z, x, y)+om(z, y, x))
            for z, x, y in tri)/2
    # Solve the weighted three-node Laplacian with the last scalar fixed at zero.
    Tdiff = Q(0)
    for z in states:
        c = lambda x, y: om(z, x, y)+om(z, y, x)
        a, b, d = c(0, 1)+c(0, 2), -c(0, 1), c(1, 0)+c(1, 2)
        u, v = [sum(om(z, y, x)-om(z, x, y) for y in states) for x in (0, 1)]
        det = a*d-b*b
        assert det > 0
        Tdiff += (d*u*u-2*b*u*v+a*v*v)/det
    Tf = I*I/sum(om(*u)*delta(*u)**2 for u in tri)
    assert I <= 2*Tf and 0 < Tf <= Tdiff < T
    moves = 0
    centered = []
    for b, d in ((3, 3), (3, 5), (5, 11), (6, 7)):
        m = R-b-d
        for w in range(m+1):
            probs = []
            iv = TV = ex = er = av = Q(0)
            for z, x, u, y in quads:
                bridge = K(w, x, u)*K(m-w, y, z)/Z(R)
                p = K(b+tau, z, x)*K(d-tau, u, y)*bridge
                q = K(b-tau, z, x)*K(d+tau, u, y)*bridge
                if not p+q:
                    continue
                base = W(b, z, x)*W(d, u, y)*bridge
                gap = phi(b, z, x)-phi(d, u, y)
                assert p-q == 2*base*gap
                iv += base*gap**2
                TV += (p-q)**2/(2*(p+q))
                f = Q((1, 2, -3)[z]*(3, -2, 1)[y]+x-u, 11)
                ex += (p-q)*f/(2*tau)
                er += (p+q)*f*f/2
                av += (p+q)*f/2
                probs.append((p, q))
            assert sum(p for p, q in probs) == sum(q for p, q in probs) == 1
            assert iv == tau**2*(As[b]+As[d]-2*V)
            cd = 1+(2*d < R)
            assert iv <= cd*I/2
            assert ex*ex <= cd*Tdiff*(er-av*av+4*tau*tau*E)/tau**2
            assert TV <= 2*T
            if b == d == l:
                assert T <= TV
                centered.append(TV)
            moves += 1
    assert centered == centered[::-1]
    assert centered[0] == T < max(centered) == centered[middle//2]
    assert all(x <= y for x, y in zip(centered[:middle//2], centered[1:middle//2+1]))
    print("flip exact layouts={} Tphi<=Tdiff<Tfar Tfar={:.10f} "
          "max_equal_ratio={:.8f} X5,Y1,Y3,Z1=ok".format(moves, float(T), float(max(centered)/T)))

    # Check the sharper two-variable inequality in (Z2) for unrelated distributions
    # with matching mean, using only rational operations.
    support = (Q(1, 7), Q(1, 2), Q(3, 4), Q(1), Q(3), Q(8), Q(20))
    choices = []
    for a, b in product(support[:3], support[4:]):
        choices.append(((a, (b-1)/(b-a)), (b, (1-a)/(b-a))))
    h = lambda x, y: 2*x*y/(x+y)
    tests = 0
    for X, Y in product(choices, repeat=2):
        assert sum(x*p for x, p in X) == sum(y*q for y, q in Y) == 1
        bias = sum(p*q*(h(x, y)-h(x, 1)-h(1, y)+1) for x, p in X for y, q in Y)
        assert bias >= 0
        if X == Y:
            assert bias <= 1-sum(p*q*h(x, y) for x, p in X for y, q in Y)
        tests += 1
    print(f"bridge exact mean_matched_pairs={tests} nonnegative_bias=ok")
    for eps in (Q(1, 2), Q(1, 7), Q(1, 1024)):
        g = lambda x, y: (x-y)**2/(x+y)
        var = eps*g(eps, 1/eps)/(1+eps)**2
        ratio = (g(eps, 1)+eps*g(1/eps, 1))/(1+eps)/var
        assert ratio == 2*(1+eps*eps)/(1+eps)**2
    for ell, step in product(range(1, 7), repeat=2):
        r = 2*ell+3*step
        def exchanged(gap):
            tail = r-ell-gap
            def weight(z, x, y):
                return K(ell, z, x)*K(gap, x, y)*K(tail, z, y)/Z(r)
            return sum((weight(z, x, y)-weight(z, y, x))**2/
                       (weight(z, x, y)+weight(z, y, x)) for z, x, y in tri)/2
        assert exchanged(2*step) <= 4*exchanged(step)
        for z in states:
            assert sum(K(ell, z, i)*K(ell+2*step, z, i)**2/K(ell+step, z, i)
                       for i in states) <= K(r, z, z)
    print("bridge exact short_vs_far_layouts=36 conditional_ratio_limit=2")
    h = {s: sum(float(K(s, i, j)*K(R-s, i, j)/Z(R))*log(float(K(s, i, j)))
                for i, j in pairs) for s in range(1, R+1)}
    ns = 0
    for u in (1, 2, 3):
        ref = R//2-u
        def signweight(s, z, x, y, orientation):
            i, j = (x, y) if orientation else (y, x)
            return K(s, z, i)*K(s+2*u, z, j)/Z(R)
        def m(s, z, x, y):
            p, q = [signweight(s, z, x, y, a) for a in (0, 1)]
            return (p-q)/(p+q)
        def fair(s):
            return sum(K(R-2*s-2*u, x, y)*signweight(s, z, x, y, 0)*m(s,z,x,y)**2
                       for z, x, y in tri)
        for s in range(1, ref):
            mg = R-2*s-2*u
            js = sum(float(K(mg, x, y)*signweight(s, z, x, y, 0))
                     *log(1+float(m(s,z,x,y))) for z, x, y in tri)
            cost = h[s]-h[s+u]-h[ref]+h[ref+u]
            drop = h[s]-h[s+u]+h[R-s]-h[R-s-u]
            raw = fair(s)
            assert float(raw/2+raw**2/12) <= js+1e-13
            assert js <= cost+1e-13 and cost <= drop+1e-13
            diff = sum(signweight(s, z, x, y, 0)*K(1, x, v)*K(mg-2, v, w)*K(1, w, y)
                       *(m(s,z,x,y)-m(s+1,z,v,w))**2
                       for z, x, y, v, w in product(states, repeat=5))
            assert raw-fair(s+1) == diff >= 0
            ns += 1
    print(f"midpoint exact posterior_losses={ns} entropy_drop_numerical=ok")
    def measure_T(p, q):
        assert sum(p) == sum(q) == 1
        return sum((x-y)**2/(2*(x+y)) for x, y in zip(p, q))
    visits = 0
    for ell, shift in product((1, 3, 5), (2, 4, 6)):
        mid = (R-2*ell-shift)//2
        assert mid > 0 and 2*mid+2*ell+shift == R
        post = cond = Q(0)
        for z in states:
            x, y = [tuple(K(t, z, i) for i in states) for t in (ell, ell+shift)]
            px, py = [tuple(K(t+2*mid, z, i) for i in states) for t in (ell, ell+shift)]
            norm = lambda arr: tuple(v/sum(arr) for v in arr)
            density = lambda p, q: norm([u*v for u, v in zip(p, q)])
            zlaw = K(R, z, z)/Z(R)
            f = [x[i]*y[j]*K(2*mid, i, j)/K(R, z, z) for i, j in pairs]
            g = [y[i]*x[j]*K(2*mid, i, j)/K(R, z, z) for i, j in pairs]
            tz = measure_T(f, g)
            post += zlaw*tz
            cap1 = measure_T(density(x, px), density(y, px))
            cap2 = measure_T(density(x, py), density(y, py))
            assert tz <= 2*min(cap1, cap2)
            for v in states:
                bridge = tuple(K(mid, i, v) for i in states)
                endpoints = K(ell+mid, z, v)*K(ell+shift+mid, z, v)/Z(R)
                cond += endpoints*measure_T(density(x, bridge), density(y, bridge))
                visits += 1
        assert 0 < cond <= post <= 2*cond
    print(f"half bridges exact endpoint_pairs={visits} V1,V2=ok")


def local_prediction():
    rng = Random(941320)
    cases = 0
    for n in (1, 4, 8, 16, 25):
        ell = 3*n
        H = 4*(ell+3*n)+2*n
        size = 5
        raw = [[rng.choice((-1, 1)) for _ in range(8*H)] for _ in range(size)]
        for k in range(1, n+1):
            delta = Q(k, n)
            def value(i, t, mirror):
                return raw[i][(ell-t if mirror else t) % (8*H)]
            def V(i, t, mirror):
                return Q(sum(value(i, t+j, mirror) for j in range(n)), n)
            def W(i, t, sign, mirror):
                u = Q(sum(value(i, t+sign*j, mirror)-value(i, t+sign*(j+n), mirror)
                          for j in range(k)), 2*k)
                assert abs(u) <= 1
                if sign == 1:
                    assert 2*delta*u == V(i, t, mirror)-V(i, t+k, mirror)
                return u
            def read(t, mirror=False):
                x0 = x1 = z = Q(0)
                for i in range(size):
                    left = W(i, t, -1, mirror)
                    x0 += left*V(i, t+ell, mirror)/size
                    x1 += left*V(i, t+ell+k, mirror)/size
                    z += left*W(i, t+ell, 1, mirror)/size
                assert x0-x1 == 2*delta*z
                return x0, x1, z
            x0, x1, z = read(0)
            pred = 2*read(-H)[0]-read(-2*H)[0]
            assert pred-x1 == pred-x0+2*delta*z
            assert read(H)[2] == read(-H, True)[2]
            assert read(2*H)[2] == read(-2*H, True)[2]
            assert ell+2*n < H
            cases += 1
    print(f"local prediction exact time_steps={cases} signed_gate_difference=ok")
    bits = 0
    for a, e0, c in product((Q(1, 2), Q(1, 16), Q(1, 512)),
                            (Q(1, 2), Q(7, 8), Q(255, 256)), (Q(1, 4), Q(1, 128))):
        b = a*e0
        def weight(z, x, y):
            return (1+a*z*x)*(1+b*z*y)*(1+c*x*y)/(8*(1+a*b*c))
        states = list(product((-1, 1), repeat=3))
        raw = sum((weight(z,x,y)-weight(z,y,x))**2/(weight(z,x,y)+weight(z,y,x))
                  for z,x,y in states)/2
        assert raw == (1-c)*(a-b)**2/(2*(1+a*b*c)*(1-a*b))
        aff = sum(sqrt(weight(z,x,y)*weight(z,y,x)) for z,x,y in states)
        rs = sqrt((1+a)*(1-b))+sqrt((1-a)*(1+b))
        assert abs(1-aff-float((1-c)*(a-b)**2/(1+a*b*c))/rs**2) < 1e-14
        bits += 1
    print(f"local timing exact two_state_cases={bits} affinity_numerical=ok")


def continuous_flip():
    """A two-state semigroup checks the wavefront-independent time coefficients."""
    spins = (1, -1)
    K = lambda t, x, y: (1+x*y*exp(-t))/2
    L = lambda t, x, y: -x*y*exp(-t)/(1+x*y*exp(-t))
    R, l = 12, 2
    Z = 1+exp(-R)
    V = exp(-R)/Z
    A = lambda t: sum(K(t, x, y)*K(R-t, x, y)*L(t, x, y)**2
                      for x, y in product(spins, repeat=2))/Z
    def triple(z, x, y, p, h):
        return K(p, z, x)*K(h, x, y)*K(R-p-h, y, z)/Z
    def T(p, h):
        a = triple(1, 1, -1, p, h)
        b = triple(1, -1, 1, p, h)
        return 2*(a-b)**2/(a+b)
    def H2(p, h):
        a = triple(1, 1, -1, p, h)
        b = triple(1, -1, 1, p, h)
        return 4*(sqrt(a)-sqrt(b))**2
    def G(s):
        return sum(K(s, x, y)*K(R-s, x, y)*log(K(s, x, y)/K(R-s, x, y))/Z
                   for x, y in product(spins, repeat=2))-(R-2*s)*V
    ratios = []
    for n in (16, 64, 256, 1024):
        a = 1/n
        ratios.append(T(l-a, R-2*l)/(2*a*a*(A(l)-V)))
        D = sum(H2(l-1+j*a, 2*a) for j in range(n-1))/2
        Tsum = sum(T(l-1+j*a, a) for j in range(n))
        score = A(l)+A(R-l-1)-2*V
        assert score < Tsum and score < D < G(l-1)-G(l)
        # The propagated mixed numerator is the exact derivative.
        M = a**(-.25)
        r = .5
        def B(s, x, y):
            return sum(max(K(r, x, z), abs(L(r, x, z))*K(r, x, z)/M)
                       *K(s-r, z, y) for z in spins)
        def mass(s):
            return sum((K(s, x, y)*L(s, x, y))**2/B(s, x, y)*K(R-s, x, y)
                       for x, y in product(spins, repeat=2))/Z
        assert mass(R/2) <= V+1e-15
        assert all(mass(s) >= mass(s+.5)-1e-15 for s in (1, 1.5, 2, 3, 5, 7))
    assert abs(ratios[-1]-1) < 2e-6
    print("score numerical flip_limit={:.8f} score={:.8f} short_Tsum={:.8f} "
          "Hellinger_sum={:.8f} Gdrop={:.8f}".format(ratios[-1], score, Tsum, D, G(l-1)-G(l)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    gauge_blocks()
    geometry()
    chessboard()
    reflected_time()
    schatten()
    row_identity()
    heat_bounds()
    product_spectra()
    gaussian()
    high_pass()
    color_geometry()
    close_pairs()
    common_barrier()
    balanced_endpoint()
    cut_modes()
    three_cover()
    continuous_flip()
    local_prediction()
    print("all checks passed")
