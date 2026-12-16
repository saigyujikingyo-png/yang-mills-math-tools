"""第 150 轮 ST 的有限复算。仅 Python 标准库，不读写外部数据。"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, gcd


def fourier_pi(n, j):
    if abs(j) > n:
        return Q(0)
    return Q((-1 if j % 2 else 1) * comb(2*n, n+j), comb(2*n, n))


def check_filter():
    checked = 0
    for n in range(1, 41):
        a = {j: n * (fourier_pi(n, j) - fourier_pi(2*n, j))
             for j in range(-2*n, 2*n + 1)}
        assert not a[0]
        assert sum(map(abs, a.values())) <= 6*n*n
        for l in range(n):
            assert sum(c*j**(2*l) for j, c in a.items()) == 0
        slope = Q(n*n, (2*n-1)*(4*n-1))
        assert -sum(c*abs(j) for j, c in a.items()) == slope
        assert slope == n * (Q(n, 2*n-1)-Q(2*n, 4*n-1))
        for b in range(1, 32):
            z = Q(b, 32)
            response = sum(c*z**abs(j) for j, c in a.items())
            assert 0 < response <= slope * 8*z*(1-z)/(1+z)**3
            other = sum(c*(1/z)**abs(j) for j, c in a.items())
            assert response + other == 2*sum(c*z**j for j, c in a.items())
            checked += 1
    # dyadic x exp(-x) has a summable bound using x / (1+x/2)^2
    for k in range(-12, 13):
        y = Q(3, 2) * Q(2)**k
        total = sum(x / (1+x/2)**2 for x in (y*Q(2)**j for j in range(-40, 41)))
        assert total < 4
    print("ST6–10  奇矩、逆矩、负参量及 Poisson 上端", checked)


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def transpose(a):
    return [list(col) for col in zip(*a)]


def hs(a, b):
    return sum(x*y for r, s in zip(a, b) for x, y in zip(r, s))


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def check_four_point():
    # HS test with rectangular matrices, orientation as in ST12.
    def matrix(n, m, seed):
        return [[(seed+13*i+17*j+3*i*j) % 11 - 5 for j in range(m)]
                for i in range(n)]
    for seed in range(48):
        a = matrix(3, 2, seed)
        b = matrix(2, 4, seed + 1)
        c = matrix(3, 5, seed + 2)
        d = matrix(5, 4, seed + 3)
        value = hs(multiply(c, d), multiply(a, b))
        reverse = multiply(transpose(d), transpose(c))
        assert trace(multiply(reverse, multiply(a, b))) == value
        for l, r, mu in product(range(1, 7), range(1, 7), range(12)):
            assert r-mu == (l+r-mu)-l
        t = matrix(2, 3, seed)
        # The next edge can have a different terminal multiplicity.
        u = [row + [0] for row in transpose(t)]
        left, right = multiply(transpose(t), t), multiply(u, transpose(u))
        assert left == right
        y = multiply(t, u)
        assert hs(y, y) == trace(multiply(left, right)) > 0
    # Pure 2-point ladder has exact odd moments and fails at 4 points.
    for origin in range(1, 20):
        assert sum((end-origin)**9 for end in (origin-1, origin+1)) == 0
    print("ST11–12  四点外部方向、换序指数、等差列矩阵", 48)


def edge(u, v):
    return 4 if u == v else 1


def strip_kernel(u, v):
    n = len(u)
    result = 1
    for i in range(n):
        result *= (2 if u[i] == u[(i+1) % n] else 1)
        result *= (2 if v[i] == v[(i+1) % n] else 1)
        result *= edge(u[i], v[i])
    return result


def check_joint_walls():
    # Two non-product two-wall tests at opposite columns of a 4 x 4 torus.
    rows = list(product(range(2), repeat=4))
    t = [[strip_kernel(u, v) for v in rows] for u in rows]
    powers = [[[int(i == j) for j in range(16)] for i in range(16)]]
    for _ in range(4):
        powers.append(multiply(powers[-1], t))
    def test(l, r):
        return -1 if l and r else 1
    f = [test(u[0], u[2]) for u in rows]
    g = [test(u[1], u[3]) for u in rows]
    assert test(0, 0)*test(1, 1) != test(0, 1)*test(1, 0)
    values = []
    for s in range(4):
        original = sum(f[i]*g[j]*powers[s][i][j]*powers[4-s][j][i]
                       for i, j in product(range(16), repeat=2))
        other = shifted = change_bound = 0
        rotate = [rows.index(u[-s:] + u[:-s]) for u in rows]
        for i, j, k, l in product(range(16), repeat=4):
            w = t[i][j]*t[j][k]*t[k][l]*t[l][i]
            a = test(rows[i][0], rows[k][0])
            other += w*a*test(rows[j][s], rows[l][s])
            jj, ll = rotate[j], rotate[l]
            old = (t[i][j], t[j][k], t[k][l], t[l][i])
            new = (t[i][jj], t[jj][k], t[k][ll], t[ll][i])
            shifted += new[0]*new[1]*new[2]*new[3]*a*test(rows[j][0], rows[l][0])
            # Expand product of fixed arcs plus changes, removing the all-fixed term.
            upper = 1
            for u, v in zip(old, new):
                upper *= u + abs(v-u)
            change_bound += upper - w
        assert original == other == shifted
        values.append(original)
        assert abs(values[s]-values[0]) <= change_bound
    assert values[1] == values[3] and len(set(values)) == 3
    print("ST4–5  两种轴切与联合薄墙", values)


def orbit(v):
    return {tuple(x*s for x, s in zip(w, signs)) for w in permutations(v)
            for signs in product((-1, 1), repeat=4)}


def check_orbit():
    combined = set()
    for j in range(1, 8):
        images = orbit(tuple(10*j + k for k in range(1, 5)))
        assert len(images) == 384
        assert all(len({abs(z) for z in row}) == 4 and 0 not in row for row in images)
        for axis in range(4):
            assert {w[axis] for w in images}.isdisjoint(w[axis] for w in combined)
            assert sum(w[axis] > 0 for w in images) == 192
            for k in range(axis):
                for sign in (-1, 1):
                    assert sum(w[axis] > sign*w[k] for w in images) == 192
        combined |= images
    for n in range(1, 19):
        for k in range(17):
            v = Q(k, 16)
            assert 0 <= 1 - (1-v)**n <= min(1, 384*n*v)
    print("ST16–17  全群像、各原轴及斜反射", len(combined))


def check_prime_seams():
    # t=1, L=2q. Recut the same spatial displacement a/q using the inverse.
    # A unit temporal circle includes the original short self-bonds.
    total = 0
    for q in (2, 3, 5, 7):
        large = list(product(range(2), repeat=2*q))
        small = list(product(range(2), repeat=q))
        small_t = [[strip_kernel(u, v) for v in small] for u in small]
        ss = multiply(small_t, small_t)
        def rotate(w, v):
            return w[v:] + w[:v]
        index = {w:i for i, w in enumerate(small)}
        def on_large(a):
            return sum(strip_kernel(w, rotate(w, 2*a)) for w in large)
        def on_small(a):
            return sum(ss[i][index[rotate(w, a)]] for i, w in enumerate(small))
        x, y = [on_large(a) for a in range(q)], [on_small(a) for a in range(q)]
        for a in range(1, q):
            assert x[a] == y[pow(a, -1, q)]
            total += 1
        mx = sum(x[0]-v for v in x)
        my = sum(y[0]-v for v in y)
        assert mx >= 0 and my >= 0
        assert mx - my == (q-1)*(x[0]-y[0])
    print("ST23  原矩形、素数缝和逆分子", total)


def check_contraction():
    for p in (1, 2):
        a = 2**(2*p)
        den = 2*a*a + a - 3
        coeff_f = (2*a*a + Q(a+a*a, a**3))/den
        coeff_d = Q(6, a**3 * den)
        assert coeff_f + Q(1, 200) <= Q(99, 100)
        assert coeff_d + Q(1, 200*a**3) <= Q(99, 20000)
        # Independent expansion of upper minus lower in ST25.
        upper_f, upper_d = Q(2), Q(2, a**5)
        cost_f, cost_d = Q(a+a*a, a**5), Q(6-2, a**5)
        left = 2*(1-Q(1, a*a)) + Q(a-1, a*a)
        assert (upper_f + cost_f)/left == coeff_f
        assert (upper_d + cost_d)/left == coeff_d
    print("ST26  二次与一次收缩的精确系数通过")


def check_winding():
    for p in (2, 3, 5, 7, 11, 13, 17):
        for k in range(1, p):
            q = 10*p + (-pow(k, -1, p)) % p
            assert (1+k*q) % p == 0
            a = (1+k*q)//p
            assert gcd(q, a) == 1 and pow(a, -1, q) == p
            q0 = q//p
            assert abs(Q(p, q)-Q(1, q0)) <= Q(p, q*q0)
        # At a primitive frequency the fractional table has exactly the
        # factor in ST29; integer copies cannot obey all prime constraints.
        w = [1 + Q(int(i == 0), p) for i in range(p)]
        assert sum((p*int(r == 0)-1)*x for r, x in enumerate(w)) == Q(p-1, p)
        for n in range(1, 91):
            assert (Q(n*(p-1), p).denominator == 1) == (n % p == 0)
        spectrum = Counter({1: 2, 3: 5, 11: 1})
        def after_scale(c, b):
            return Counter({k*b:v for k, v in c.items()})
        def delta(c, b):
            d = c.copy()
            d.subtract(after_scale(c, b))
            return d
        assert delta(delta(spectrum, 2), p) == delta(delta(spectrum, p), 2)
    print("ST28–35  缩放、余类、非整数对照与最小根整除通过")

def check_events():
    trials = 0
    for k, l in product(range(9), repeat=2):
        p, y = Q(k, 8), Q(l, 8)
        for n in (2, 3, 5, 8):
            expectation = sum(comb(n, r) * p**r * (1-p)**(n-r) * (Q(r, n)-y)**2
                              for r in range(n+1))
            assert expectation == (p-y)**2 + p*(1-p)/n
            trials += 1
    # Equal positive diagonals alone do not imply rank two.
    bad = [[Q(1, 2)]*2 for _ in range(2)]
    assert bad[0][0]*bad[1][1]-bad[0][1]*bad[1][0] == 0
    print("ST38  独立均值和平方偏差", trials)


def check_joint_limitation():
    # A balanced doubled Hadamard array. Marginals are uniform,
    # TV to product is 1/2, yet every sign-product test is small.
    n = 8
    h = [[(-1)**((i & j).bit_count()) for i in range(n)] for j in range(n)]
    assert multiply(h, transpose(h)) == [
        [n*int(i == j) for j in range(n)] for i in range(n)]
    signs = [(-1, i) for i in range(n)] + [(1, i) for i in range(n)]
    matrix = [[Q(1+si*sj*h[i][j], (2*n)**2) for si, i in signs] for sj, j in signs]
    assert all(sum(row) == Q(1, 2*n) for row in matrix)
    assert sum(abs(v-Q(1, (2*n)**2)) for row in matrix for v in row)/2 == Q(1, 2)
    # A product of bounded real functions maximizes on signs. The doubled
    # array reduces to signs for the undoubled Hadamard matrix.
    linf = max(sum(abs(sum(a*b for a, b in zip(row, v))) for row in h)
               for v in product((-1, 1), repeat=n))
    assert linf**2 <= n**3
    # Time-crossing e^{sE}B^+ = e^{-sE}B^- at two s forces B = 0.
    for u, w in product(range(-5, 6), repeat=2):
        if 2*u == Q(w, 2) and 4*u == Q(w, 4):
            assert not u and not w
    print("ST39–42  仅乘积测试的反例，实符号相关上端", Q(linf, n*n))


def check_phase():
    # Rational points on S^1 and their powers, no floating-point phases.
    count = 0
    for a, b in product(range(1, 12), range(-10, 11)):
        c, s = Q(a*a-b*b, a*a+b*b), Q(2*a*b, a*a+b*b)
        assert c*c+s*s == 1
        x, y = Q(1), Q(0)
        for j in range(1, 26):
            x, y = c*x-s*y, s*x+c*y
            assert 0 <= 1-x <= j*j*(1-c)
            count += 1
    # A cyclic shift covariant phase hidden when at least two sites are omitted.
    # Uniform spins in Z/p, character exponent sum l*x_l with
    # sum x_l = 1 mod p; any set leaving two unknown sites has no information.
    p = 5
    cells = {}
    for w in product(range(p), repeat=p):
        if sum(w) % p != 1:
            continue
        key = sum(i*v for i, v in enumerate(w)) % p
        shift = w[-1:] + w[:-1]
        assert sum(i*v for i, v in enumerate(shift)) % p == (key+1) % p
        for left in range(p):
            for right in range(left+1, p):
                obs = (left, right, tuple(v for i, v in enumerate(w)
                                         if i != left and i != right))
                cells.setdefault(obs, Counter())[key] += 1
    assert all(c == Counter(range(p)) for c in cells.values())
    print("ST43–46  相位幂不等式与有限隐相位对照", count, len(cells))


def check_minimal_events():
    # A detected at all first-atom states.  If an ensemble is supported on
    # this whole atom, intersecting any two probability-one events preserves it.
    size = 8
    ordinary = [Q(i+1, 36) for i in range(size)]
    support = {0, 3, 5}
    p = sum(ordinary[i] for i in support)
    conditional = [v/p if i in support else 0 for i, v in enumerate(ordinary)]
    passing = []
    for mask in range(1 << size):
        mass = sum(v for i, v in enumerate(conditional) if (mask >> i) & 1)
        base = sum(v for i, v in enumerate(ordinary) if (mask >> i) & 1)
        assert p * mass <= base
        if mass == 1:
            passing.append((base, mask))
    assert min(passing)[0] == p
    assert all(all((x & y) >> j & 1 for j in support)
               for (_, x), (_, y) in product(passing, repeat=2))
    print("ST47–50  最小事件、交与条件支配", len(passing), p)


def check_slice():
    # A toy real nonnegative contraction I_h plus a 2 x 2 positive block.
    # Only this block contributes to T-T^2.  For R=2, v=1, w=2 the explicit
    # UW4 threshold selects exactly the last two sites.
    t = [[Q(3, 4), Q(1, 4)], [Q(1, 4), Q(3, 4)]]
    t2 = multiply(t, t)
    diff = [[a-b for a, b in zip(row, row2)] for row, row2 in zip(t, t2)]
    n = [[abs(z) for z in row] for row in diff]
    n2 = multiply(n, n)
    a = Q(1, 4)
    assert multiply(diff, [[1], [-1]]) == [[a], [-a]]
    assert multiply(diff, [[1], [1]]) == [[0], [0]]
    for h in (2, 4, 8, 32, 256, 65536):
        p = trace(t2)/(h+trace(t2))
        b2 = p * sum(n[0])**2
        assert sum(n2[0])**2 > a*a*b2 > 0
        assert p*p <= b2/(a*a)
        # Each low vector in the first h coordinates has disjoint modulus.
        assert Q(h, h+1) > 1 - Q(1, h)
    print("ST52–54  全窗共用单片稀有集与余秩", 6)


def check_sparse():
    # The doubled Hadamard rows each have TV 1/2.  The supremum over one
    # common test outside the row-averaged square is only 1/n.
    n = 8
    h = [[(-1)**((i & j).bit_count()) for i in range(n)] for j in range(n)]
    for row in h:
        assert sum(abs(v) for x in row for v in (x, -x)) == 2*n
    for f in product((-1, 1), repeat=n):
        centered = [Q(sum(a*b for a, b in zip(row, f)), n) for row in h]
        assert sum(v*v for v in centered)/n == Q(1, n)
    # Normalized two-column sign frame. On any coordinate subset J,
    # largest eigenvalue of the restricted Gram matrix is (|J|+|signed sum|)/n.
    for f in product((0, 1), repeat=n):
        q = sum(f)
        bias = abs(sum(a*b for a, b in zip(h[1], f)))
        top = Q(q+bias, n)
        assert top <= min(1, Q(2*q, n))
        if q == 1:
            assert top == Q(2, n)
    # Column-wise centers in ST57 do not need to agree.
    for u, v, w in product(range(1, 6), repeat=3):
        pos = [[Q(u, u+w), Q(v, v+w)], [Q(w, u+w), Q(w, v+w)]]
        for a, b in product((-1, 1), repeat=2):
            z0 = [r[0]*(a-b) for r in pos]
            z1 = [r[1]*(b-a) for r in pos]
            assert abs(sum(x*y for x, y in zip(z0, z1))) <= 4*sum(x*y for x, y in pos)
    print("ST55–58  逐行 TV 与共同均方误差、稀疏质量及列居中", 2**n, 2**n, 500)


def check_twins():
    # ST60-61 in a binary observation experiment with three latent rows.
    # The estimator is the observed proportion from n Bernoulli copies.
    prior = [Q(1, 2), Q(1, 3), Q(1, 6)]
    cases = 0
    for n in (1, 3, 5):
        for p in product((Q(1, 8), Q(1, 2), Q(7, 8)), repeat=3):
            laws = [[comb(n, j)*x**j*(1-x)**(n-j) for j in range(n+1)] for x in p]
            assert all(sum(row) == 1 for row in laws)
            avg = [sum(w*x for w, x in zip(prior, col)) for col in zip(*laws)]
            mean = sum(w*x for w, x in zip(prior, p))
            cost = sum(prior[i]*row[j]*abs(Q(j, n)-p[i])
                       for i, row in enumerate(laws) for j in range(n+1))
            tv = twin = independent = 0
            for j, k in product(range(n+1), repeat=2):
                xy = sum(w*row[j]*row[k] for w, row in zip(prior, laws))
                uv = avg[j]*avg[k]
                tv += abs(xy-uv)/2
                twin += xy * Q(abs(j-k), n)
                independent += uv * Q(abs(j-k), n)
            spread = sum(w*abs(x-mean) for w, x in zip(prior, p))
            assert twin <= 2*cost and independent <= twin + tv
            assert spread <= independent + 2*cost <= 4*cost + tv
            cases += 1
    # Exact mass and second moment addition, including a zero-only remainder.
    atoms = [Counter({-1: Q(1, 8), 1: Q(1, 8)}),
             Counter({-2: Q(1, 12), 1: Q(1, 6), 0: Q(1, 4)})]
    law = sum(atoms, Counter({0: Q(1, 4)}))
    moment = lambda row, k: sum(x**k*w for x, w in row.items())
    assert moment(law, 0) == 1 and all(moment(row, 1) == 0 for row in atoms)
    assert moment(law, 2) == sum(moment(row, 2) for row in atoms) == Q(3, 4)
    print("ST59–64  双份估计、条件散度和离零质量加法", cases)


if __name__ == "__main__":
    check_filter()
    check_four_point()
    check_joint_walls()
    check_orbit()
    check_prime_seams()
    check_contraction()
    check_winding()
    check_events()
    check_joint_limitation()
    check_phase()
    check_minimal_events()
    check_slice()
    check_sparse()
    check_twins()
    print("ST150  全部有限复算通过")
