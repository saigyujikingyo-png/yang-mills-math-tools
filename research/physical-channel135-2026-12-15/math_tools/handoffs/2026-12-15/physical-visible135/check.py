"""Read-only finite checks for VI1–27. Python standard library only."""

from fractions import Fraction as Q
from itertools import product
from math import cosh, exp, fsum, isclose, log, log1p, pi, sqrt, tanh
from random import Random


def require(test, label):
    if not test:
        raise AssertionError(label)


def close(x, y, label):
    require(isclose(x, y, rel_tol=2e-11, abs_tol=2e-12), label)


def mat(n, elem):
    return [[elem(i, j) for j in range(n)] for i in range(n)]


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def mv(a, v):
    return [sum(x*y for x, y in zip(row, v)) for row in a]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def scale(a, c):
    return [[x*c for x in row] for row in a]


def combine(a, b, c=1):
    return mat(len(a), lambda i, j: a[i][j]+c*b[i][j])


def kernel_abs(a):
    return [[abs(x) for x in row] for row in a]


def sq(v):
    return fsum(x*x for x in v)


def rooted(a):
    z = tr(a)
    return [sqrt(row[i]/z) for i, row in enumerate(a)]


def positive_definite(a):
    """Exact positive pivots for a symmetric rational matrix."""
    a = [r[:] for r in a]
    for i, row in enumerate(a):
        require(row[i] > 0, "positive pivot")
        for j in range(i+1, len(a)):
            c = a[j][i]/row[i]
            for k in range(i+1, len(a)):
                a[j][k] -= c*row[k]


def cyc(a, t):
    i, j, k = t
    return a[i][j]*a[j][k]*a[k][i]


def table():
    """A positive transfer on three labels with a half-shift and a center bit."""
    # An energy filter with both signs on the odd block makes d change sign.
    vec = (1, 2, 3)
    st = list(product(range(3), range(2), range(2)))
    n = len(st)
    flip = [st.index((i, 1-u, z)) for i, u, z in st]
    center = [st.index((i, u, 1-z)) for i, u, z in st]

    def element(x, y):
        i, u, z = st[x]
        j, v, w = st[y]
        even = Q(i == j, 2)+Q(vec[i]*vec[j], 28)
        odd = Q(3, 10) if i == j else -Q(1, 40)
        return (even+(-1)**(u+v)*odd)*Q(7 if z == w else 1, 16)

    t = mat(n, element)
    require(min(map(min, t)) > 0, "positive entries")
    positive_definite(t)
    top = [vec[i] for i, u, z in st]
    require(mv(t, top) == top, "top normalization")
    for perm in (flip, center):
        require(t == mat(n, lambda i, j: t[perm[i]][perm[j]]), "equivariance")
    return st, t, flip, center


def odd_matrix(a, flip):
    return mat(len(a), lambda i, j: (a[i][j]-a[flip[i]][j])/2)


def center_cycle(a, t, center):
    # Only one of the three center generators acts nontrivially in this example.
    orbit = [(i, center[i]) for i in t]
    return sum(cyc(a, z) for z in product(*orbit))/8


def read_triangle(t, b, d, center, flip, ordinary):
    """Sum over independent two-element center and half-shift orbits exactly."""
    n = len(t)
    block = 4 if ordinary else 2
    representatives = list(range(0, n, block))
    all_data = []
    for p in product(representatives, repeat=3):
        even = center_cycle(b, p, center)
        odd = center_cycle(d, p, center)
        require(0 < even and abs(odd) <= even, "center majorant")
        if ordinary:
            avg = sum(cyc(t, z) for z in product(*[range(i, i+4) for i in p]))/64
            require(avg == even+odd, "VI9 exact expansion")
        # Only the odd projector has a separate half-shift symmetry per leg.
        shifted = ((flip[p[0]], center[p[1]], center[flip[p[2]]]) if ordinary
                   else tuple(center[i] for i in p))
        require(center_cycle(d, shifted, center) == odd, "odd cycle invariant")
        require(center_cycle(b, shifted, center) == even, "even cycle invariant")
        all_data.append((p, block**3*even, block**3*odd))
    m2 = tr(mm(d, d))
    m3 = tr(mm(mm(d, d), d))
    z = tr(mm(mm(b, b), b))
    require(sum(x for _, x, y in all_data) == z, "tr B^3")
    require(sum(y for _, x, y in all_data) == m3, "tr D^3")
    require(any(y > 0 for _, x, y in all_data), "positive signal")
    if ordinary:
        require(any(y < 0 for _, x, y in all_data), "signed density")
        require(sum(abs(y) for _, x, y in all_data) <= m2, "VI10")
        # Full F has 8 elements, but the effective group has only 2 here.
        delta = (m3/(16*m2))**3
        mass = sum(x+y for p, x, y in all_data if y > delta*x)
        require(m3/2 <= mass <= 2*m2/delta, "VI11")
        for group_mask in range(8):
            kept = {i for i in range(n) if (group_mask >> (i//4)) & 1}
            bad = sum(abs(y) for p, x, y in all_data if p[0] not in kept)
            budget = sum(x*x for i in range(n) if i not in kept for x in d[i])
            require(bad <= budget, "VI12 with restricted HS")
        weighted = sum((abs(float(y))**2*float(x))**(1/3) for _, x, y in all_data)
        require(weighted <= 8*float(m2), "VI10 fractional moment")
    return all_data


def rational_trials():
    st, t, flip, center = table()
    n = len(t)
    a = [mat(n, lambda i, j: Q(i == j)), t]
    for _ in range(2, 13):
        a.append(mm(a[-1], t))
    d1, d2 = odd_matrix(t, flip), odd_matrix(a[2], flip)
    b2 = combine(a[2], d2, -1)
    require(mm(d1, d1) == d2, "P_- T_1 squared")
    require(tr(mm(mm(d2, d2), d2)) == tr(odd_matrix(a[6], flip)), "odd heat")
    data = read_triangle(a[2], b2, d2, center, flip, True)
    # VI5 and VI6, using the nonconstant diagonal g of the actual circle.
    g1, g6 = rooted(t), rooted(a[6])
    n1 = kernel_abs(d1)
    d = sqrt(sq(mv(n1, g6)))
    gap = sqrt(sq([x-y for x, y in zip(g1, g6)]))
    arg = (tr(a[2])-2*tr(d2))/tr(t)
    require(d <= gap+sqrt(1-float(arg)**2)+1e-12, "VI5")
    raw, accepted = [Q(0)]*3, [Q(0)]*3
    for p, x, y in data:
        i = p[0]//4
        raw[i] += x+y
        accepted[i] += (x+y)*max(y/x, Q(0))
    require(sum(raw) == tr(a[6]), "ordinary first marginal")
    m3 = tr(odd_matrix(a[6], flip))
    d4 = odd_matrix(a[4], flip)
    require(m3 <= sum(accepted) <= 2*tr(d4), "VI25 signal mass")
    for j in range(3):
        upper = 2*sum(d4[i][i] for i in range(4*j, 4*j+4))
        require(accepted[j] <= upper, "VI26 marginal domination")
    aff = fsum(sqrt(x*y/(sum(raw)*sum(accepted))) for x, y in zip(raw, accepted))
    require(aff <= d*sqrt(2*tr(d2)/m3)+1e-12, "VI25 affinity")
    density2 = sum(y*y*sum(raw)/(x*sum(accepted)**2) for x, y in zip(raw, accepted))
    require(aff*aff*float(density2) >= 1-1e-12, "VI25 interpolation")
    rnorm = fsum(g6[i]*sqrt(sum(y*y for y in d2[i])) for i in range(n))
    require(rnorm <= d*sqrt(tr(d2))+1e-12, "VI27")
    n2 = mm(n1, n1)
    score = [x/y for x, y in zip(mv(n2, g6), g6)]
    require(max(score) > min(score), "nonconstant score")
    for zeta in [min(score)/2, fsum(score)/n, max(score)*2]:
        kept = {i for i, x in enumerate(score) if x > zeta}
        require(sq(g6[i] for i in kept)*zeta <= d*d+1e-12, "VI6 probability")
        hs2 = sum(x*x for i in range(n) if i not in kept for x in d2[i])
        require(float(hs2) <= zeta*float(tr(d2))+1e-12, "VI6 HS")
        for i in range(n):
            if i not in kept:
                row = fsum(float(n2[i][j])*g6[j] for j in range(n) if j not in kept)
                require(row <= zeta*g6[i]+1e-12, "VI6 Schur")
    # VI17. A relabeling of center bits makes a naive move of the reported
    # parity coordinate different from moving the field before reporting.
    perm = [st.index((i, u, z ^ ((i & 1) & u))) for i, u, z in st]
    wrong = mat(n, lambda i, j: t[perm[i]][perm[flip[j]]])
    moved = mat(n, lambda i, j: t[perm[i]][flip[perm[j]]])
    require(wrong != moved, "move first")
    tab = mat(n, lambda i, j: t[perm[i]][perm[j]])
    require(mm(tab, tab) == mat(n, lambda i, j: a[2][perm[i]][perm[j]]), "VI17 T")
    dtab = scale(mm(combine(tab, moved, -1), tab), Q(1, 2))
    require(dtab == mat(n, lambda i, j: d2[perm[i]][perm[j]]), "VI17 D")
    # VI22–23 for j=k=n_*=1. Separate actual ordinary lengths 2,3,4.
    alpha = tr(a[2])/tr(a[4])
    x = scale(a[2], alpha)
    x2 = mm(x, x)
    fminus, fplus = combine(x, x2, -1), combine(x, x2)
    polyd = scale(mm(fminus, fminus), 16)
    polyb = scale(mm(fplus, fplus), 16)
    require(all(abs(polyd[i][j]) <= polyb[i][j]
                for i in range(n) for j in range(n)), "VI23 kernel domination")
    filtered = read_triangle(polyb, polyb, polyd, center, flip, False)
    # For the ordinary mixture the density is p, with no extra d term.
    filtered_raw, filtered_accept = [Q(0)]*6, [Q(0)]*6
    for p, bcell, dcell in filtered:
        i = p[0]//2
        filtered_raw[i] += bcell
        filtered_accept[i] += max(Q(0), dcell)
    d_sq = mm(polyd, polyd)
    b_cube = mm(mm(polyb, polyb), polyb)
    op_b = 16*(alpha+alpha**2)**2
    top = [(1, 2, 3)[i] for i, u, z in st]
    require(mv(polyb, top) == [x*op_b for x in top], "filtered top")
    require(sum(filtered_accept) >= tr(mm(d_sq, polyd)), "filtered positive mass")
    for j in range(6):
        upper = op_b*(d_sq[2*j][2*j]+d_sq[2*j+1][2*j+1])
        require(filtered_accept[j] <= upper, "filtered marginal domination")
    g_b = rooted(b_cube)
    integral = fsum(g_b[i]*sqrt(d_sq[i][i]) for i in range(n))
    pnorm = sqrt(sq(mv(kernel_abs(fminus), g_b)))
    require(integral <= pnorm*16*sqrt(tr(mm(fminus, fminus)))+1e-12,
            "filtered row bound")
    aff_b = fsum(sqrt(x*y/(sum(filtered_raw)*sum(filtered_accept)))
                 for x, y in zip(filtered_raw, filtered_accept))
    require(aff_b <= integral*sqrt(op_b/sum(filtered_accept))+1e-12,
            "filtered affinity")
    # x^m = alpha^m T_(2m)
    xp = [a[0], x]
    for _ in range(2, 13):
        xp.append(mm(xp[-1], x))
    weights = {2: 16, 3: 32, 4: 16}
    for sgn, kernel in [(1, polyb), (-1, polyd)]:
        mix = sum(weights[i]*weights[j]*weights[k]*sgn**(i+j+k)*tr(xp[i+j+k])
                  for i, j, k in product(weights, repeat=3))
        require(mix == tr(mm(mm(kernel, kernel), kernel)), "ordinary 27 lengths")
    print(f"VI5–27   exact 12-state model, {len(data)} signed triangle orbits, "
          f"8 masks, 27 length triples, affinity {aff:.7f}")


def band_trials():
    """Two-state chain, r=2, l=1. The independent extension uses its top vector."""
    t = [[Q(17, 20), Q(3, 10)], [Q(3, 10), Q(2, 5)]]
    h = [2, 1]
    require(mv(t, h) == h, "band normalization")
    t2 = mm(t, t)
    t4 = mm(t2, t2)
    cells = list(product(range(2), repeat=2))
    nu = [h[x]*t[x][u]*h[u]/5 for x, u in cells]
    require(sum(nu) == 1, "band marginal")
    f = [[5*t[u][y]/(h[u]*h[y]) for y, v in cells] for x, u in cells]
    g = [[5*t2[x][y]/(h[x]*h[y]) for y, v in cells] for x, u in cells]
    dist = sum(nu[i]*nu[j]*(f[i][j]-g[i][j])**2
               for i, j in product(range(4), repeat=2))
    require(dist == tr(t2)-tr(t4) > 0, "VI21 HS")
    for edge in (f, g):
        weight = sum(nu[i]*nu[j]*nu[k]*cyc(edge, (i, j, k))
                     for i, j, k in product(range(4), repeat=3))
        require(weight == tr(mm(t4, t2)), "VI21 cyclic mass")
    print("VI21     two exact band laws, 64 triples each")


def cocycle_trials():
    """Verify center data and flat sign reconstruction on a periodic 4^3 graph."""
    rnd = Random(5135)
    vertices = list(product(range(4), repeat=3))
    edges = list(product(vertices, range(3)))
    origin = (0, 0, 0)

    def step(v, j):
        return tuple((a+(i == j)) % 4 for i, a in enumerate(v))

    def report(s):
        loops = []
        for j in range(3):
            x = origin
            sign = 1
            for _ in range(4):
                sign *= s[x, j]
                x = step(x, j)
            loops.append(sign)
        faces = [s[x, i]*s[step(x, i), j]*s[step(x, j), i]*s[x, j]
                 for x in vertices for i in range(3) for j in range(i+1, 3)]
        return loops, faces

    for trial in range(32):
        s = {e: rnd.choice((-1, 1)) for e in edges}
        gauge = {v: rnd.choice((-1, 1)) for v in vertices}
        z = [(-1)**((trial >> i) & 1) for i in range(3)]
        seam = {(v, i): (z[i] if v[i] == 3 else 1) for v, i in edges}
        new = {(v, i): s[v, i]*gauge[v]*gauge[step(v, i)]*seam[v, i]
               for v, i in edges}
        lo, fa = report(s)
        ln, fb = report(new)
        require(fa == fb and ln == [a*b for a, b in zip(lo, z)], "center report")
        root = {origin: 1}
        todo = [origin]
        while todo:
            v = todo.pop()
            for j in range(3):
                y = step(v, j)
                g = root[v]*s[v, j]*new[v, j]*seam[v, j]
                if y in root:
                    require(root[y] == g, "flatness consistency")
                else:
                    root[y] = g
                    todo.append(y)
        require(len(root) == len(vertices), "all vertices reached")
    print("VI15     32 signed-periodic reconstruction trials")


def theta(t):
    """sum exp(-t m^2), via the reciprocal series for small t."""
    if t < pi:
        return sqrt(pi/t)*theta(pi*pi/t)
    return 1+2*fsum(exp(-t*j*j) for j in range(1, 15))


def controls():
    # VI24 high-frequency leakage and the centered second order bulk term.
    for n in (100, 1000, 10000, 100000):
        for t in (1, 2, 4):
            lam = log(n)**2
            correction = n*(cosh(t/sqrt(n))-1)
            require(abs(correction-t*t/2) < t**4/n, "VI24 Taylor")
            upper = 2*n*cosh(t/sqrt(n))*exp(-t*lam)/(1-exp(-8*t*lam))
            odd = 2*n*cosh(t/sqrt(n))*fsum(exp(-t*lam*(2*k+1)**2)
                                          for k in range(15))
            require(0 < odd <= upper*(1+1e-12), "VI24 odd tail")
            require(odd < 1/n, "VI24 rare sector")
    c1, c3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    cap = (2*sqrt(c1*c3)/(c1+c3))**2
    require(0 < cap**3 < cap < 1, "compact U(1)")
    g = 1.06

    def photon(rho, ratio):
        return -6*fsum(log1p(-exp(-2*pi*rho*sqrt(sum((k*r)**2
                       for k, r in zip(index, ratio)))))
                       for index in product(range(-8, 9), repeat=len(ratio))
                       if any(index))

    for x, y, z in [(128, 128, 1), (128, 1, 2)]:
        traces = []
        for rho in (1, 2, 3):
            flux = fsum(3*log(theta(pi*rho*gg*l*l/(y*z)))
                        for gg in (g*g, 1/(g*g)) for l in (x, y, z))
            full = flux+photon(rho, [1, x/y, x/z])
            if x == y:
                target = 3*log(x/(rho*z))+photon(rho, [1, 1])
            else:
                target = photon(rho, [1])+fsum(3*log(theta(pi*rho*gg*ratio))
                       for gg in (g*g, 1/(g*g)) for ratio in (y/z, z/y))
            close(full, target, "Maxwell limit")
            traces.append(full)
        require(traces[0]+traces[2]-2*traces[1] > 0, "heat curvature")
    print("VI24     12 angular checks, U(1) bounds and both Maxwell limits")


if __name__ == "__main__":
    rational_trials()
    band_trials()
    cocycle_trials()
    controls()
