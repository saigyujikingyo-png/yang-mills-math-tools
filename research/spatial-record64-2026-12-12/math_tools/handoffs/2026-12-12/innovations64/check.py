"""Finite and algebraic checks for innovations64. Only the Python standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import cos, exp, factorial, fsum, isclose, pi, sin, sqrt, tanh
from random import Random


def close(x, y, eps=4e-11):
    assert isclose(x, y, abs_tol=eps, rel_tol=eps), (x, y)


def bessel_coefficients(lam):
    a, b = [Q(1)], [Q(0)]
    for n in range(1, 6):
        a.append(-a[-1] * Q(4 + 4 * lam - (2 * n - 1) ** 2, 8 * n))
        b.append(-a[-1] - sum(Q(k, n) * b[k] * a[n-k] for k in range(1, n)))
    return b


def bessel():
    b = [bessel_coefficients(lam) for lam in range(4)]
    m1, m2, m3 = [], [], []
    for z, a, b1, c in zip(*b):
        m1.append(a - z)
        m2.append(2*a - b1 - z)
        m3.append(3*a - 3*b1 + c - z)
    assert m1[:2] == [0, Q(1, 2)]
    assert m2[:4] == [0, 0, 0, Q(1, 12)]
    assert m3 == [0, 0, 0, 0, 0, Q(3, 40)]
    assert m2[3] - m1[1]/48 - m3[5]/16 > Q(1, 16)
    print("A6  first terms", m1[1], m2[3], m3[5])


def posterior_pair():
    g = [Q(3), Q(5), Q(8), Q(6)]
    f = [Q(1), Q(7), Q(4), Q(2)]
    r = [Q(1, 5), Q(-1, 2), Q(5, 8), Q(-2, 3)]
    n = len(f)
    rate = [[Q((i+j)**2 + 3, 7) for j in range(n)] for i in range(n)]
    def L(y):
        return [sum(rate[i][j]*(y[j]-y[i]) for j in range(n)) for i in range(n)]
    m = [fi*ri for fi, ri in zip(f, r)]
    rate_d = sum(gi*mi*mi/fi - 2*g0*ri*ti + g0*ri*ri*si
                 for gi, mi, fi, g0, ri, ti, si in zip(L(g), m, f, g, r, L(m), L(f)))
    rhs = sum(g[i]*rate[i][j]*f[j]*(r[i]-r[j])**2 for i, j in product(range(n), repeat=2))
    assert rhs == rate_d
    lower = sum(sqrt(g[i]*f[i]*g[j]*f[j])*float(rate[i][j]*(r[i]-r[j])**2)
                for i, j in product(range(n), repeat=2))
    assert 0 < lower < float(rhs)
    print("B3  derivative", rhs, "geometric bound", format(lower, ".10g"))


def matmul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def folded():
    k = [[4, 1], [1, 3]]
    powers = [[[1, 0], [0, 1]]]
    for _ in range(8):
        powers.append(matmul(k, powers[-1]))
    # Two bridges from 0 to 1, lengths 6 and 8, u=1 and v=3.
    def p(z, t):
        return powers[6-t][z[0]][1] * powers[8-t][z[1]][1]
    states = list(product(product(range(2), repeat=2), repeat=3))
    weights, ru, rv = {}, {}, {}
    for path in states:
        z = (0, 0)
        weight = 1
        for zz in path:
            weight *= k[z[0]][zz[0]]*k[z[1]][zz[1]]
            z = zz
        weights[path] = weight * (p(z, 3)+p(z[::-1], 3))
        for t, target in [(1, ru), (3, rv)]:
            z = path[t-1]
            target[path] = Q(p(z, t)-p(z[::-1], t), p(z, t)+p(z[::-1], t))
    z0 = sum(weights.values())
    assert z0 == 2*powers[6][0][1]*powers[8][0][1]
    def inner(u, v):
        return sum(weights[z]*u[z]*v[z] for z in states)/z0
    def project(u, bit):
        groups = defaultdict(lambda: [Q(0), Q(0)])
        for z in states:
            t = groups[z[bit::2]]
            t[0] += weights[z]*u[z]
            t[1] += weights[z]
        return {z: groups[z[bit::2]][0]/groups[z[bit::2]][1] for z in states}
    w = ru
    moments = []
    for _ in range(4):
        moments.append(inner(w, rv))
        a, b = project(w, 0), project(w, 1)
        w = {z: (a[z]+b[z])/2 for z in states}
    du = inner(ru, ru)
    assert moments[:3] == [du]*3
    assert 0 < moments[-1] < du < inner(rv, rv)
    print("D3  matched powers 0,1,2", du, "first unmatched", moments[-1])
    # Affinity of the two one-layer conditional laws.
    num = sum(k[0][x]*k[0][y]*sqrt(p((x, y), 1)*p((y, x), 1))
              for x, y in product(range(2), repeat=2))
    aff = num*2/z0
    assert 0 < aff < 1
    print("known-layout product check  affinity", format(aff, ".14f"))


def qmul(x, y):
    a, b, c, d = x
    u, v, w, z = y
    return (a*u-b*v-c*w-d*z, a*v+b*u+c*z-d*w,
            a*w-b*z+c*u+d*v, a*z+b*w-c*v+d*u)


unit = (1, 0, 0, 0)


def inv(q):
    return (q[0], -q[1], -q[2], -q[3])


def shift(x, j, k=1):
    return tuple(t + (k if j == i else 0) for i, t in enumerate(x))


def qdist(x, y):
    return sqrt(fsum((a-b)**2 for a, b in zip(x, y)))


def grid_test():
    rng = Random(18632)
    def random_q():
        x = [rng.gauss(0, 1) for _ in range(4)]
        norm = sqrt(sum(v*v for v in x))
        return tuple(v/norm for v in x)
    # Open box with two cells in every direction, unequal side lengths.
    widths = ((2, 3), (3, 4), (2, 4), (4, 3))
    shape = tuple(sum(g) for g in widths)
    nodes = list(product(*(range(n) for n in shape)))
    def root(x):
        return tuple(lo if a >= lo else 0 for a, (lo, _) in zip(x, widths))
    def offset(x):
        return tuple(a-b for a, b in zip(x, root(x)))
    edges = [(x, i) for x in nodes for i in range(4) if x[i]+1 < shape[i]]
    base = {e: random_q() for e in edges}
    axes = {}
    for x in nodes:
        t, q = root(x), unit
        for j, z in enumerate(offset(x)):
            for _ in range(z):
                q = qmul(q, base[t, j])
                t = shift(t, j)
        assert t == x
        axes[x] = q
    bonds = {(x, i): qmul(qmul(axes[x], base[x, i]), inv(axes[shift(x, i)]))
             for x, i in edges}
    def face(t, j, i):
        return qmul(qmul(bonds[t, j], bonds[shift(t, j), i]),
                    inv(qmul(bonds[t, i], bonds[shift(t, i), j])))
    trees, anchors, internal, crossing = 0, 0, 0, 0
    paths = Counter()
    for x, i in edges:
        loc = offset(x)
        is_crossing = root(shift(x, i)) != root(x)
        order = [j for j in range(4) if j != i] if is_crossing else list(range(i+1, 4))
        t = tuple(b if j in order else a for j, (a, b) in enumerate(zip(x, root(x))))
        if is_crossing:
            q = bonds[t, i]
            trial, y = unit, root(x)
            while y != shift(t, i):
                trial = qmul(trial, base[y, i])
                y = shift(y, i)
            assert qdist(q, trial) < 3e-14
            anchors += int(t == x)
            crossing += 1
        else:
            q = unit
            assert qdist(q, bonds[t, i]) < 3e-14
            trees += int(t == x)
            internal += 1
        for j in order:
            for _ in range(loc[j]):
                p = face(t, j, i)
                if is_crossing:
                    q = qmul(qmul(inv(bonds[t, j]), p), qmul(q, bonds[shift(t, i), j]))
                else:
                    paths[t, j, i] += 1
                    q = qmul(p, q)
                t = shift(t, j)
        assert t == x and qdist(q, bonds[x, i]) < 3e-14
    assert trees == len(nodes)-16 and anchors == 32
    assert max(paths.values()) <= 4**3
    print("F1  quaternion bonds", internal, crossing, "trees", trees, "anchors", anchors,
          "max interior reuse", max(paths.values()))


def hodge_test():
    # On the open double cell each boundary period is a closed loop.
    largest = 0
    for axis in range(4):
        shape = [3, 3, 3, 3]
        shape[axis] = 6
        def basis(n, i, k, along):
            if along:
                return sqrt(2/n)*sin(pi*k*(i+1)/n)
            return sqrt((2 if k else 1)/n)*cos(pi*k*(i+0.5)/n)
        def path(t):
            return [((tuple(t[:j])+(i,)+(0,)*(3-j)), j)
                    for j in range(4) for i in range(t[j])]
        x = [2, 2, 2, 2]
        y = x.copy()
        y[axis] = 0
        edges = [(t, j, 1) for t, j in path(x)] + [(tuple(x), axis, 1)]
        for t, j in path(y):
            edges.append((shift(t, axis, 3), j, -1))
        for i in range(3):
            edges.append((shift((0, 0, 0, 0), axis, i), axis, -1))
        div, vec = Counter(), Counter()
        for t, j, sg in edges:
            div[t] -= sg
            div[shift(t, j)] += sg
            vec[t, j] += sg
        assert all(not v for v in div.values())
        norm, energy = 0, 0
        for j in range(4):
            for k in product(*(range(int(l == j), n) for l, n in enumerate(shape))):
                c = 0
                for t, i, sg in edges:
                    if i != j:
                        continue
                    a = sg
                    for a0, nj in enumerate(shape):
                        a *= basis(nj, t[a0], k[a0], a0 == j)
                    c += a
                lam = sum(4*sin(pi*h/(2*n))**2 for h, n in zip(k, shape))
                norm += c*c
                energy += c*c/lam
        close(norm, sum(v*v for v in vec.values()))
        assert 0 < energy < 20*3
        largest = max(largest, energy)
    print("F2  four crossing directions, max inverse energy", format(largest, ".12f"))


def increment_test():
    # One ratio per input bit, exact rational values.
    bits = list(product(range(2), repeat=3))
    def w(x, y):
        return Q(10**6 + 521*sum((a+1)*(b+1) for a, b in zip(x, y)), 10**6)
    zero = (0, 0, 0)
    eps = Q(1, 32)
    ncases = 0
    for x, y in product(bits, repeat=2):
        z0 = zero
        out = w(x, zero)*w(zero, y)/w(zero, zero)
        for j in range(3):
            z1 = x[:j+1]+zero[j+1:]
            re = w(z1, y)*w(z0, zero)/(w(z0, y)*w(z1, zero))
            assert abs(re-1) <= eps/2
            out *= re
            value, total = 1-2*eps, 1-2*eps
            for k in range(18):
                ek = eps/(2**k)
                rn = re + (-1)**k*ek/4
                new = rn-ek
                inc = new-value
                assert 0 <= inc <= 4*ek
                total, value = total+inc, new
                ncases += 1
            assert total == value and 0 <= re-total <= 5*ek/4
            z0 = z1
        assert out == w(x, y)
    print("G2,G4  exact increments", ncases)


def deletion_test():
    # Kinetic overlap 4 or 1, constant-mode eigenvalue before Haar 5.
    bits = list(product(range(2), repeat=2))
    def kin(mask):
        def weight(x, y):
            ans = (2 if x[0] == x[1] else 1)*(2 if y[0] == y[1] else 1)
            for j in (0, 1):
                ans *= 5 if mask & (1 << j) else (8 if x[j] == y[j] else 2)
            return ans
        return [[weight(x, y) for y in bits] for x in bits]
    terms = list(map(kin, range(4)))
    assert matmul(terms[0], terms[1]) != matmul(terms[1], terms[0])
    for n in (3, 4, 5):
        def full(masks):
            out = terms[masks[0]]
            for mask in masks[1:]:
                out = matmul(out, terms[mask])
            return trace(out)
        ref = full([0]*n)
        assert all(0 <= full(masks) <= ref for masks in product(range(4), repeat=n))
    print("H3  noncommuting deletion patterns", sum(4**n for n in (3, 4, 5)))


def replica_test():
    # An exactly summed binary chain. Particle-specific bad marks change weights.
    m = 6
    k = [[7, 1], [1, 5]]
    marked = [[[7, 0], [0, 6]], [[1, 0], [0, 2]]]
    # The sum of the good and bad inserted diagonal matrices is 8I.
    def bridge(mask):
        out = k
        for bit in mask:
            out = matmul(matmul(out, marked[bit]), k)
        return out
    all_pairs = list(product(range(2), repeat=2))
    masks = list(product(range(2), repeat=m))
    q = {mask: bridge(mask) for mask in masks}
    masses = [sum(q[mask][u][v] for mask in masks) for u, v in all_pairs]
    z = sum(masses)
    tv = Q(sum(abs(z*masses[2*u+v]-sum(masses[2*u:2*u+2])*sum(masses[v::2]))
               for u, v in all_pairs), 2*z*z)
    gap = 3
    good = bridge([0]*gap)
    max_ratio = max(Q(good[x][y]*good[x1][y1], good[x][y1]*good[x1][y])
                    for (x, y), (x1, y1) in product(all_pairs, repeat=2))
    def gap_start(a, b):
        return next((i for i in range(m-gap+1)
                     if sum(a[i:i+gap])+sum(b[i:i+gap]) == 0), None)
    total_bad, total_diff, cuts = 0, 0, Counter()
    for a, b in product(masks, repeat=2):
        left = gap_start(a, b)
        if left is None:
            total_bad += sum(map(sum, q[a]))*sum(map(sum, q[b]))
            continue
        cuts[left] += 1
        c, d = b[:left]+a[left:], a[:left]+b[left:]
        assert gap_start(c, d) == left
        for (u, v), (w, x) in product(all_pairs, repeat=2):
            val = q[a][u][v]*q[b][w][x]
            other = q[c][w][v]*q[d][u][x]
            assert val * max_ratio.denominator <= other * max_ratio.numerator
            total_diff += abs(val-other)
    assert len(cuts) == m-gap+1
    bad = Q(total_bad, z*z)
    transfer = Q(total_diff, 2*z*z)
    assert 0 < tv <= bad+transfer <= bad+max_ratio-1
    print("H7  adaptive cuts", sorted(cuts.items()), "TV", format(float(tv), ".10g"),
          "exception", format(float(bad), ".10g"), "swap cost", format(float(transfer), ".10g"))


def center_test():
    # Cochains over F_2 on three spatial circles and one open interval.
    shape = (7, 8, 7, 5)
    pts = list(product(*(range(n) for n in shape)))
    def jump(x, j):
        y = list(x)
        y[j] = (y[j]+1) % shape[j]
        return tuple(y)
    def valid(x, j):
        return j != 3 or x[3] != shape[3]-1
    es = [(x, j) for x in pts for j in range(4) if valid(x, j)]
    fs = [(x, i, j) for x in pts for i, j in combinations(range(4), 2)
          if valid(x, i) and valid(x, j)]
    def curl(v):
        return {(x, i, j): v[x, i]^v[x, j]^v[jump(x, i), j]^v[jump(x, j), i]
                for x, i, j in fs}
    rng = Random(1212)
    for case in range(4):
        z = defaultdict(int)
        for x, j in es:
            if all(2 <= a <= 4 for a in x[:3]) and abs(x[3]-case) <= 1:
                z[x, j] = rng.getrandbits(1)
        om = curl(z)
        b = defaultdict(int)
        for (x, i, j), val in om.items():
            if i == 0:
                b[x[1:], j] ^= val
        def prim(rest):
            y, z0, t = rest
            return sum(b[(v, z0, t), 1] for v in range(y)) % 2
        first = defaultdict(int)
        for x, j in es:
            if j == 0:
                first[x, 0] = int(x[0] == 2)*prim(x[1:])
            else:
                assert b[x[1:], j] == (prim(x[1:]) ^ prim(jump(x, j)[1:]))
        c1 = curl(first)
        sol = defaultdict(int, first)
        for x, j in es:
            if j:
                for v in range(x[0]):
                    q = ((v,)+x[1:], 0, j)
                    sol[x, j] ^= om[q] ^ c1[q]
        assert curl(sol) == om
        for x, j in es:
            if sol[x, j]:
                assert all(1 <= a <= 5 for a in x[:3])
        for signs in product(range(2), repeat=3):
            fixed = defaultdict(int, sol)
            for x, j in es:
                if j < 3 and x[j] == 0:
                    fixed[x, j] ^= signs[j]
            assert curl(fixed) == om
            for j in range(3):
                zero = (0, 0, 0, 0)
                assert sum(fixed[shift(zero, j, k), j] for k in range(shape[j])) % 2 == signs[j]
    print("J3  open time cochains", len(es), len(fs), "trials", 4*8)


def shell_test():
    # The edge induced by each of the 16 vertex subsets of an elementary face.
    views = 0
    for v in product(range(2), repeat=4):
        mask = [v[j] & v[(j+1) % 4] for j in range(4)]
        mixed = 0 < sum(mask) < 4
        assert sum(x != y for x, y in zip(mask, mask[1:]+mask[:1])) == 2*mixed
        views += mixed
    rng = Random(38)
    def unit_q():
        v = [rng.gauss(0, 1) for _ in range(4)]
        r = sqrt(fsum(x*x for x in v))
        return tuple(x/r for x in v)
    for _ in range(40):
        x, g, h, xp = (unit_q() for _ in range(4))
        a, b = x, qmul(qmul(g, xp), inv(h))
        q = tuple((f+s)/2 for f, s in zip(a, b))
        y = tuple(rng.gauss(0, 1) for _ in a)
        close(qdist(a, b)**2/2+2*qdist(q, y)**2, qdist(a, y)**2+qdist(b, y)**2)
        close(qdist(qmul(qmul(inv(g), x), h), xp), qdist(a, b))
    print("N1  all vertex subsets 16 mixed", views, "quaternion faces 40")


def gaussian_test():
    # A stationary binary physical chain with one Gaussian bridge in each step.
    # F=X_0.  For s=j+t, h_s(y)=rho^j tanh(beta y/t).
    beta = 0.81
    rho = tanh(beta)
    signs = (-1, 1)
    def p(x, y):
        return (1+rho*x*y)/2
    dz = 1/160
    grid = [(i*dz, exp(-0.5*(i*dz)**2)*dz/sqrt(2*pi)) for i in range(-1600, 1601)]
    close(fsum(w for _, w in grid), 1.)
    def report(t, x, y, z):
        return (1-t)*x+t*y+sqrt(t*(1-t)/beta)*z
    def validation(t):
        v, vprime, dv = [], [], []
        for x, y in product(signs, repeat=2):
            for z, w in grid:
                wt = 0.5*p(x, y)*w
                r = report(t, x, y, z)
                h = tanh(beta*r/t)
                dr = y-x+(1-2*t)*z/(2*sqrt(beta*t*(1-t)))
                d_h = beta*(1-h*h)/t
                v.append(wt*h*h)
                dv.append(wt*d_h*d_h/beta)
                vprime.append(2*wt*h*d_h*(dr-r/t))
        close(fsum(vprime), -fsum(dv))
        return fsum(v)
    variances = [validation(t) for t in (0.17, 0.25, 0.5, 0.6, 0.88)]
    assert all(u > v for u, v in zip([1.]+variances, variances+[rho*rho]))
    vals = {}
    noise = 0.
    for x, y in product(signs, repeat=2):
        cm = []
        for z, w in grid:
            h = tanh(2*beta*report(0.5, x, y, z))
            he = [1., z]
            for m in range(1, 8):
                he.append(z*he[-1]-m*he[-2])
            cm.append(([w*h*a for a in he], w*h*h))
        moments = list(map(fsum, zip(*(v for v, _ in cm))))
        vals[x, y] = moments[0]
        var = fsum(s for _, s in cm)-moments[0]**2
        assert 0 < sum(moments[i]**2/factorial(i) for i in range(1, 9)) <= var + 1e-13
        noise += p(x, y)*var/2
    count = 6
    def inner(i, j):
        answer = 0.
        for path in product(signs, repeat=count+1):
            prob = 0.5
            for x, y in zip(path, path[1:]):
                prob *= p(x, y)
            answer += prob*vals[path[i], path[i+1]]*vals[path[j], path[j+1]]
        return answer*rho**(i+j)
    vs = [rho**(2*i)*variances[2] for i in range(count)]
    for i, j in combinations(range(count), 2):
        close(inner(i, j), vs[j])
    noise_all = 0.
    for i in range(count):
        close(vs[i]-inner(i, i), noise*rho**(2*i))
        noise_all += noise*rho**(2*i)
    assert 0 < noise_all <= vs[0]-vs[-1]
    print("M5,N4,P2  Hermite 8, layers", count, "variance sum", format(noise_all, ".12f"),
          "V(1/2)", format(variances[2], ".12f"))


def weighted_test():
    # P4-P6. Count all the weights with the right endpoint included in V_N.
    rng = Random(17203)
    total = 0
    for count in (2, 8, 17, 61, 144):
        for alpha in (0.031, 0.17, 0.45):
            masses = [rng.random() for _ in range(count+1)]
            b0 = 0.7/(alpha*alpha)
            weights = [(exp(alpha*(j+1))-exp(alpha*j))/alpha for j in range(count)]
            v = [fsum(masses[j:]) for j in range(count+1)]
            out = fsum(weights[i]*weights[j]*v[max(i, j)] for i, j in product(range(count), repeat=2))
            # Here V is constant on [j,j+1), hence the jump at j+1 is masses[j].
            other = fsum(masses[j]*((exp(alpha*(j+1))-1)/alpha)**2 for j in range(count))
            other += v[-1]*((exp(alpha*count)-1)/alpha)**2
            close(out, other)
            for j in range(count):
                e = exp(alpha*j)
                assert b0*e*e-((e-1)/alpha)**2 <= b0/(1-alpha*alpha*b0)
            total += 1
    assert 12*Q(2, 3)*Q(1, 2)**3 == 1
    print("P3-P6  weighted profiles", total, "time coefficient 1")

def start():
    u = Q(93672, 100000)
    d = (1-u*u)/(3+u*u)
    assert d == Q(19149319, 605850681)
    assert (1-3*d)/(1+d) == u*u
    print("K1  exact threshold", d, format(float(d), ".14f"))


if __name__ == "__main__":
    bessel()
    posterior_pair()
    folded()
    grid_test()
    hodge_test()
    increment_test()
    deletion_test()
    replica_test()
    center_test()
    start()
    shell_test()
    gaussian_test()
    weighted_test()
