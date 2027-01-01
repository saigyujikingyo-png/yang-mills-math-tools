"""WP. Exact checks only. No lattice simulation, no external dependencies."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt


def budget(V, beta, h, *, corner):
    """Upper bounds for (5) and (6), using exp(x) <= 1/(1-x).

    First return value bounds D(h,h) or D(h,0) replacement error.
    The second covers the corner square or the entire left strip.
    A None in the latter slot means this rational exp majorant is unavailable.
    The user must check the periods and geometry separately.
    """
    if (type(V) is not int or V < 1 or type(corner) is not bool
            or any(type(w) not in (int, str, Q) for w in (beta, h))):
        raise ValueError("positive integer V, rational beta and h, boolean corner")
    beta, h = Q(beta), Q(h)
    z = beta*h
    rho = 24*z
    if not (0 < h <= Q(1, 2) and 0 < rho <= Q(1, 2) and beta >= z+z*z/4):
        raise ValueError("outside WP hypotheses")
    count = 1+int(corner)
    delta2 = 2*V*rho**4
    signed = 2*count*delta2
    delta = count*2*V*rho**6
    if 4*delta >= 1:
        return signed, None

    def root_up(x):
        p, q = x.as_integer_ratio()
        k = isqrt(p*q)
        return Q(k+(k*k < p*q), q)

    v = h if corner else Q(1)
    M = 12*beta*V
    b = 14*V*rho**6
    first = 4*delta/(1-4*delta) * 2*M*root_up(h*v)
    second = count*b*root_up(2*M*v)/(1-delta)
    return signed, first+second+int(corner)*b*b


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def conj(a):
    w, x, y, z = a
    return w, -x, -y, -z


def mul(a, b):
    w, x, y, z = a
    t, i, j, k = b
    return (w*t-x*i-y*j-z*k, w*i+x*t+y*k-z*j,
            w*j+y*t+z*i-x*k, w*k+z*t+x*j-y*i)


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def tp(a):
    return tuple(zip(*a))


def mm(a, b):
    return tuple(tuple(dot(row, col) for col in tp(b)) for row in a)


def kron(a, b):
    return tuple(tuple(x*y for x in row for y in line)
                 for row in a for line in b)


def weights(terms):
    return tuple(tuple(sum(w*a[i][j] for w, a in terms) for j in range(4))
                 for i in range(4))


def check_purity():
    # Common Poisson marks truncated to 0..3, scalar normalizers omitted.
    T = ((5, 1), (1, 4))
    J = ((1, 0, 0, 0), (0, 0, 1, 0), (0, 1, 0, 0), (0, 0, 0, 1))

    def layers(q, diag):
        return [(q**k/factorial(k), ((diag*2**k, 1), (1, 3*2**k)))
                for k in range(4)]

    left = layers(Q(2, 11), 4)
    right = layers(Q(1, 7), 7)
    U = kron(T, T)
    X, Y = (weights([(w, kron(A, A)) for w, A in group])
            for group in (left, right))
    W = mm(mm(X, U), mm(Y, U))
    direct = crossed = plain = mass = Q(0)
    for (u, A), (v, B) in product(left, right):
        H = mm(mm(A, T), mm(B, T))
        a, b = tr(H)**2, tr(mm(H, H))
        assert 0 < b <= a
        direct += u*v*a
        crossed += u*v*b
        plain += u*v*b/a
        mass += u*v
    assert direct == tr(W) and crossed == tr(mm(W, J))
    assert crossed/direct != plain/mass
    print("common marks, 16 pairs, direct/crossed traces and purity bias OK")


def check_haar():
    # 24-cell. Divide by 2 to obtain a sphere quadrature through degree four.
    axes = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    pts = tuple(tuple(s*x for x in a) for a in axes for s in (-2, 2))
    pts += tuple(product((-1, 1), repeat=4))
    for i, j, k, l in product(range(4), repeat=4):
        pair = (i == j and k == l)+(i == k and j == l)+(i == l and j == k)
        assert sum(x[i]*x[j]*x[k]*x[l] for x in pts) == 16*pair
        assert sum(x[i]*x[j] for x in pts) == 24*(i == j)

    # Chosen endpoints are unit quaternions after division by 5.
    pool = ((3, 4, 0, 0), (2, -4, 2, 1), (4, -3, 0, 0), (1, 2, -2, 4),
            (0, 0, 3, -4), (-2, 1, 4, 2), (2, -1, -2, 4))
    assert all(dot(x, x) == 25 for x in pool)
    # Fixed link orientations. The last two edges are traversed backwards.
    edges = ((0, 1), (1, 2), (3, 2), (0, 3))
    blocks, tables, second = [], [], []
    fourth = Q(0)
    for j, (p, q) in enumerate(edges):
        u, v, w, z = (pool[(j*3+i) % len(pool)] for i in range(4))
        f1, f2 = Q(dot(u, v), 25), Q(dot(w, z), 25)

        def apply(r):
            a = mul(mul(u, r), conj(z))
            b = mul(mul(v, r), conj(w))
            return tuple(i+k for i, k in zip(a, b))

        A = tp(tuple(tuple(Q(i, 25) for i in apply(r)) for r in axes))
        B = mm(A, tp(A))
        t, d = tr(B), tr(mm(B, B))
        assert t == 8*(1+f1*f2)
        second.append((1+f1*f2)/4)
        fourth += 3*(t*t+2*d)/(24**3) - (t/16)**2/8
        blocks.append({p: B, q: mm(tp(A), A), "A": A})
        table = []
        for r in pts:
            row = []
            for s in pts:
                # Independent direct definition of both wrong connections.
                val = (dot(u, mul(mul(r, z), conj(s))) +
                       dot(w, mul(mul(conj(r), v), s)))
                assert val == dot(r, apply(s))
                row.append(val)  # 100 Y_e
            table.append(row)
        tables.append(table)

    adjacent = Q(0)
    for j in range(4):
        B, D = blocks[j-1][j], blocks[j][j]
        adjacent += (4*tr(mm(B, D))-tr(B)*tr(D))/(4*768)
    A, B, D, E = (block["A"] for block in blocks)
    loop = tr(mm(mm(A, B), mm(tp(D), tp(E))))/256
    assert adjacent and loop and loop != tr(mm(mm(A, B), mm(D, E)))/256
    fourth += adjacent+loop

    # Independent full tensor quadrature, no graph selection rules.
    ta, tb, tc, td = tables
    m2 = m4 = 0
    for i, j, k, l in product(range(24), repeat=4):
        value = ta[i][j]+tb[j][k]+tc[l][k]+td[i][l]
        m2 += value**2
        m4 += value**4
    p2 = Q(m2, 2*100**2*24**4)
    p4 = Q(m4, 24*100**4*24**4)-p2*p2/2
    assert p2 == sum(second) and p4 == fourth
    print("24^4 Haar rule on one square, p2 =", p2, "p4 =", p4)


def check_budget():
    vals = []
    for r in (120, 160):
        n = 2**r
        strip = budget(n**3, r, Q(1, n), corner=False)
        square = budget(n**3, r, Q(1, n), corner=True)
        assert 0 < square[1] < strip[1] and square[0] == 2*strip[0]
        assert strip[0] == Q(4*(24*r)**4, n)
        vals.append((strip[1], square[1]))
    assert vals[1][0] < vals[0][0]/2**16
    assert vals[1][1] < vals[0][1]/2**36
    assert budget(216, 1, "1/48", corner=True)[1] is None
    for bad in (0, Q(1, 47), 0.001):
        try:
            budget(216, 1, bad, corner=False)
        except ValueError:
            continue
        raise AssertionError("invalid h accepted")
    print("strip and square budgets, exact rational checks OK")


if __name__ == "__main__":
    check_haar()
    check_purity()
    check_budget()
