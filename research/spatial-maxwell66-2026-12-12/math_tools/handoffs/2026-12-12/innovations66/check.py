"""Finite checks of the 66th-round formulae. Standard library, no input or files."""
from itertools import product, permutations
from math import cos, sin, pi, sqrt, exp, log, prod, fsum
from random import Random


def close(x, y, tol=2e-10):
    assert abs(x - y) <= tol * (1 + abs(x) + abs(y)), (x, y)


def dot(x, y):
    return fsum(a * b for a, b in zip(x, y))


def transpose(a):
    return list(map(list, zip(*a)))


def matmul(a, b):
    bt = transpose(b)
    return [[dot(row, col) for col in bt] for row in a]


def eye(n):
    return [[float(i == j) for j in range(n)] for i in range(n)]


def matrix_close(a, b):
    assert len(a) == len(b) and len(a[0]) == len(b[0])
    for ra, rb in zip(a, b):
        for x, y in zip(ra, rb):
            close(x, y)


def add(a, b, scale=1.0):
    return [[x + scale * y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def inverse_det(a):
    n = len(a)
    rows = [ra[:] + ri for ra, ri in zip(a, eye(n))]
    det = 1.0
    for j in range(n):
        k = max(range(j, n), key=lambda h: abs(rows[h][j]))
        if k != j:
            det *= -1
            rows[k], rows[j] = rows[j], rows[k]
        h = rows[j][j]
        assert abs(h) > 1e-12
        det *= h
        rows[j] = [x / h for x in rows[j]]
        for i in range(n):
            if i != j:
                c = rows[i][j]
                rows[i] = [x - c * y for x, y in zip(rows[i], rows[j])]
    return [r[n:] for r in rows], det


def gram_rows(rows, g):
    basis, dual = [], []
    for row in rows:
        x = row[:]
        for y, gy in zip(basis, dual):
            c = dot(x, gy)
            x = [u - c * v for u, v in zip(x, y)]
        gx = [dot(r, x) for r in g]
        norm2 = dot(x, gx)
        if norm2 < 1e-15:
            continue
        basis.append([u / sqrt(norm2) for u in x])
        dual.append([u / sqrt(norm2) for u in gx])
    return basis


def shift(x, i, n, delta=1):
    return x[:i] + ((x[i] + delta) % n,) + x[i + 1:]


def periodic_green(n=10):
    points = list(product(range(n), repeat=4))
    lambdas = {x: sum(4 * sin(pi*k/n)**2 for k in x) for x in points}
    g = {x: 1 / h if h else 0.0 for x, h in lambdas.items()}
    table = [[cos(2*pi*k*j/n) / n for j in range(n)] for k in range(n)]
    # Each coordinate is separately even. Invert four one-dimensional transforms.
    for i in range(4):
        g = {x: fsum(table[x[i]][j] * g[x[:i] + (j,) + x[i+1:]]
                     for j in range(n)) for x in points}
    zero = (0,) * 4
    for x in points:
        lap = 8*g[x] - sum(g[shift(x, i, n, s)] for i in range(4) for s in (-1, 1))
        close(lap, int(x == zero) - 1/n**4)
    close(4*(g[zero] - g[(1, 0, 0, 0)]), 0.5*(1 - n**-4))
    def chi(x):
        r = max(min(k, n-k) for k in x)
        return max(0.0, min(1.0, (4-r)/2))
    b = {x: g[x]*chi(x) for x in points}
    # h=d* b for a single 01 plaquette component.
    h = {(x, 0): b[x]-b[shift(x, 1, n, -1)] for x in points}
    h.update({(x, 1): b[shift(x, 0, n, -1)]-b[x] for x in points})
    for x in points:
        close(sum(h[shift(x, j, n, -1), j]-h[x, j] for j in (0, 1)), 0)
    close(h[zero, 0]+h[shift(zero, 0, n), 1]-h[shift(zero, 1, n), 0]-h[zero, 1],
          0.5*(1 - n**-4))
    moment = []
    for depth in (1, 4, 16, 64, 4096):
        c, v = 0.0, 0.0
        for a in lambdas.values():
            if a:
                f = 1-(1-a/16)**depth
                c += 3*f*f/a/n**4
                v += 3*f**4/a/n**4
        assert v <= c + 1e-12
        moment.append((c, v))
    assert all(x[0] < y[0] and x[1] < y[1] for x, y in zip(moment, moment[1:]))
    close(moment[-1][1], 3*g[zero])
    print("periodic d*d and filters:", n, "G(0)", round(g[zero], 11),
          "c16,v16", *(round(v, 10) for v in moment[2]))
    return g


def free_box(g, n=10):
    vertices = list(product(range(2), repeat=4))
    edges = [(x, j) for x in vertices for j in range(4) if x[j] == 0]
    d0 = [[float(y == shift(x, j, 2)) - (y == x) for y in vertices] for x, j in edges]
    d = []
    for x, i in edges:
        for j in range(i+1, 4):
            if x[j] == 0:
                row = [0.0]*len(edges)
                for e, s in [((x, i), 1), ((shift(x, i, 2), j), 1),
                             ((shift(x, j, 2), i), -1), ((x, j), -1)]:
                    row[edges.index(e)] = s
                d.append(row)
    matrix_close(matmul(d, d0), [[0.0]*16 for _ in d])
    hodge = add(matmul(d0, transpose(d0)), matmul(transpose(d), d))
    h_inv, det = inverse_det(hodge)
    assert det > 0
    fill = matmul(d, h_inv)
    orth = matmul(transpose(d), fill)
    matrix_close(matmul(orth, orth), orth)
    matrix_close(orth, transpose(orth))
    gc = [[g[tuple((a-b)%n for a, b in zip(x, y))] if i == j else 0.0
           for y, j in edges] for x, i in edges]
    ft = gram_rows(d, gc)
    assert len(ft) == 17
    f = transpose(ft)
    h = matmul(gc, f)
    matrix_close(matmul(ft, h), eye(len(ft)))
    matrix_close(matmul(orth, f), f)
    gram_inv = inverse_det(matmul(ft, f))[0]
    a = matmul(f, gram_inv)
    matrix_close(matmul(a, transpose(a)), matmul(matmul(orth, gc), orth))
    for i, r in enumerate(h):
        assert dot(r, r) <= gc[i][i] + 1e-12
    # (53)-(55) on the same finite free cube. Conditional Gaussian KL
    # through a projection is bounded by the joint KL of the two channels.
    matrix_close(matmul(orth, h), a)
    matrix_close(matmul(transpose(a), d0), [[0.0]*len(vertices) for _ in ft])
    # Append a genuine exterior edge parallel to the second coordinate.
    # The fully symmetric 1-cell cube by itself has zero gradient loss.
    ext = (-1, 0, 0, 0)
    kernel = [g[tuple((a-b)%n for a, b in zip(ext, x))] if i == 1 else 0.0
              for x, i in edges]
    h = h + [[dot(kernel, j) for j in ft]]
    a = a + [[0.0]*len(ft)]
    weight = 0.09
    exact_gram, approx_gram = matmul(transpose(h), h), matmul(transpose(a), a)
    p1 = add(eye(len(ft)), exact_gram, weight)
    p2 = add(eye(len(ft)), approx_gram, weight)
    c1, det1 = inverse_det(p1)
    c2, det2 = inverse_det(p2)
    k1 = matmul(c1, transpose(h))
    k2 = matmul(c2, transpose(a))
    cx = add(eye(len(h)), matmul(h, transpose(h)), weight)
    shift_map = add(k1, k2, -1)
    delta_cov = matmul(matmul(shift_map, cx), transpose(shift_map))
    tr = lambda m: fsum(row[i] for i, row in enumerate(m))
    kl_post = (tr(matmul(p2, c1)) - len(ft) + log(det1/det2)
               + weight*tr(matmul(p2, delta_cov)))/2
    kl_joint = weight*sum(dot(row, row) for row in add(h, a, -1))/2
    assert 1e-8 < kl_post < kl_joint
    print("posterior vs joint KL:", round(kl_post, 10), round(kl_joint, 10))
    print("free cube: edges", len(edges), "plaquettes", len(d),
          "closed directions", len(ft), "trace", round(sum(orth[i][i] for i in range(32)), 9))


def central_transverse(k, wired):
    # P=I-grad Delta^+ grad*, one central edge on a side-(2k+1) box.
    length = 2 + 2*k
    terms = []
    if wired:
        for r in range(1, length-1):
            angle = pi*r/(length-1)
            a, b = (sqrt(2/(length-1))*sin(angle*x) for x in (k, k+1))
            terms.append((4*sin(angle/2)**2, a*a, (a-b)**2))
    else:
        for r in range(length):
            angle = pi*r/length
            a, b = (sqrt((2 if r else 1)/length)*cos(angle*(x+0.5)) for x in (k, k+1))
            terms.append((4*sin(angle/2)**2, a*a, (a-b)**2))
    ans = 1.0
    for a, b, c, d in product(terms, repeat=4):
        den = a[0]+b[0]+c[0]+d[0]
        if den > 1e-14:
            ans -= a[2]*b[1]*c[1]*d[1]/den
    return ans


def projection_sandwich():
    rows = [(central_transverse(k, False), central_transverse(k, True)) for k in range(7)]
    close(rows[0][0], 17/32)
    close(rows[0][1], 1)
    assert all(a < c < 0.75 < d < b for (a, b), (c, d) in zip(rows, rows[1:]))
    print("free/wired coarse diagonal:", *(tuple(round(x, 9) for x in p) for p in rows[::3]))


def wedge(u, v):
    return [u[(i+1)%3]*v[(i+2)%3]-u[(i+2)%3]*v[(i+1)%3] for i in range(3)]


def cubic_action(bs):
    flux = [sum(r) for r in zip(*bs)]
    return fsum(dot(flux, wedge(bs[i], bs[j])) for i in range(4) for j in range(i+1, 4))


def color_check():
    rng = Random(362001)
    mixed = 0.0
    for _ in range(80):
        b = [[rng.uniform(-1, 1) for _ in range(3)] for _ in range(4)]
        i = rng.randrange(3)
        h = [[(a == i)*rng.uniform(-1, 1) for a in range(3)] for _ in range(4)]
        for j in range(3):
            k = [[(a == j)*rng.uniform(-1, 1) for a in range(3)] for _ in range(4)]
            second = fsum(s*t*cubic_action(add(add(b, h, s), k, t))/4
                          for s, t in product((-1, 1), repeat=2))
            if j == i:
                close(second, 0.0)
            else:
                mixed = max(mixed, abs(second))
    assert mixed > 1.0
    print("same-color cubic Hessian vanishes, mixed max", round(mixed, 8))


def entropy_change():
    mean, sd = 0.28, 0.77
    dx = 0.001
    first = score = fisher = entropy = transported = 0.0
    for k in range(-10000, 10001):
        x = k*dx
        u, du = 0.2*sin(x), 0.2*cos(x)
        weight = exp(-((x-mean)/sd)**2/2)/(sqrt(2*pi)*sd)*dx
        rel = -log(sd) + 0.5*x*x - 0.5*((x-mean)/sd)**2
        drift = x-(x-mean)/(sd*sd)
        entropy += weight*rel
        first += weight*(x*u-du)
        score += weight*drift*u
        fisher += weight*drift*drift
        transported += weight*(rel+x*u+0.5*u*u-log(1+du))
    close(first, score)
    close(entropy, (sd**2 + mean**2 - 1 - log(sd**2))/2)
    assert entropy < fisher/2 and transported > 0
    print("Gaussian change of variable:", *(round(x, 9) for x in (entropy, first, transported)))


def matrix_cube_rotations():
    for p in permutations(range(3)):
        s = (-1)**sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3))
        for sign in product((-1, 1), repeat=3):
            if prod(sign) == s:
                yield [[float(sign[i]*(j == p[i])) for j in range(3)] for i in range(3)]


def likelihood():
    rotations = list(matrix_cube_rotations())
    assert len(rotations) == 24
    cross = [[0.4, 0.3, -1.4], [0.6, 2.1, -0.9], [0.0, 0.5, -1.8]]
    values = [sum(dot(a, b) for a, b in zip(cross, q)) for q in rotations]
    close(sum(values)/24, 0)
    close(sum(x*x for x in values)/24, sum(dot(x, x) for x in cross)/3)
    # Product of two Gaussian likelihoods under the independent density.
    corr = 0.63
    inv = []
    for r in rotations:
        cov = eye(6)
        for i, j in product(range(3), repeat=2):
            cov[3+i][j] = cov[j][3+i] = corr*r[i][j]
        p, det = inverse_det(cov)
        close(det, (1-corr**2)**3)
        inv.append(p)
    values = []
    for i, j in product(range(len(rotations)), repeat=2):
        twice = add(add(inv[i], inv[j]), eye(6), -1)
        m = inverse_det(twice)[1]**(-0.5)/(1-corr**2)**3
        d = inverse_det(add(eye(3), matmul(rotations[i], transpose(rotations[j])), -corr**2))[1]
        close(m, 1/d)
        if i == j:
            close(m, (1-corr**2)**-3)
        values.append(m)
    # Continuous SU(2) angle integral for the second moment of (36).
    n, kappa = 20000, 0.002
    angle = lambda j: pi*(j+0.5)/n
    val = fsum(2*sin(angle(j))**2*exp(kappa*(1+2*cos(2*angle(j)))) for j in range(n))/n
    coeff = (val-1)/kappa**2
    assert abs(coeff-0.5) < 0.0004
    print("mixed Gaussian likelihood second moment:", round(fsum(values)/len(values), 10),
          "SU(2) small-parameter coefficient:", round(coeff, 10))


def pairwise_variance():
    for n in range(2, 12):
        e = 0.012
        entries = [(v, 1-cos(e*sum(v))) for v in product((-1, 1), repeat=n)]
        p = 1/len(entries)
        mean = sum(y*p for _, y in entries)
        var = sum((y-mean)**2*p for _, y in entries)
        term = fsum(v[0]*v[1]*y*p for v, y in entries)
        close(term, sin(e)**2*cos(e)**(n-2))
        lower = n*(n-1)*term**2/2
        assert var >= lower*(1-1e-10)
    print("independent-link second-order projections, n=11", round(lower/e**4, 8), round(var/e**4, 8))


def quaternion_product(a, b):
    cross = wedge(a[1:], b[1:])
    return [a[0]*b[0]-dot(a[1:], b[1:])] + [
        a[0]*b[i+1]+b[0]*a[i+1]+cross[i] for i in range(3)]


def quaternion_exp(v):
    t = sqrt(dot(v, v))
    return [cos(t)] + [sin(t)*x/t if t else x for x in v]


def gauge_shift():
    rng = Random(34265)
    # In the basic SU(2) representation check the sign in (50) and
    # compare its second-order defect at three successive mesh widths.
    axis = lambda: [rng.uniform(-1, 1) for _ in range(3)]
    a, b, s = axis(), axis(), axis()
    errs = []
    for scale in (0.01, 0.005, 0.0025):
        left = quaternion_exp([-scale*x for x in a])
        right = quaternion_exp([scale*x for x in b])
        state = quaternion_product(quaternion_product(left, [1]+[scale*x for x in s]), right)
        tangent = [1]+[scale*(x+y-z) for x, y, z in zip(s, b, a)]
        errs.append(sqrt(sum((x-y)**2 for x, y in zip(state, tangent))))
    assert all(3.9 < x/y < 4.1 for x, y in zip(errs, errs[1:]))
    print("SU(2) frame change defect ratios:", *(round(x/y, 7) for x, y in zip(errs, errs[1:])))


def markov_layout():
    laws = []
    for layout in (-1, 1):
        law = {}
        for a, b, c in product((-1, 1), repeat=3):
            law[a,b,c] = (1+0.71*layout*a*b)*(1+0.45*b*c)/8
        laws.append(law)
    info = tc = response = 0.0
    for state in laws[0]:
        a, b = (law[state] for law in laws)
        p = (a+b)/2
        info += (a*log(a/p)+b*log(b/p))/2
        tc += (a*log(8*a)+b*log(8*b))/2
        response += p*((a-b)/(a+b))**2
    assert response < 2*info < 2*tc
    print("layout posterior, 2 I, 2 TC:", *(round(x, 10) for x in (response, 2*info, 2*tc)))


if __name__ == "__main__":
    free_box(periodic_green())
    projection_sandwich()
    color_check()
    entropy_change()
    likelihood()
    pairwise_variance()
    gauge_shift()
    markov_layout()
    print("All finite checks passed.")
