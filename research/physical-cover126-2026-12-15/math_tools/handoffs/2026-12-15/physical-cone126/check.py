"""第126轮同槽斜切的有限反查。标准库，无文件写入。"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, lcm, log
from random import Random
import cmath

random = Random(1261415)


def distance(x, y, period):
    return min((x-y) % period, (y-x) % period)


def geometry():
    lifts = terms = 0
    for direct, p0, divisor, frac, ratio in product(
            (False, True), (3, 4, 16), (5, 19, 257),
            (Q(0), Q(1, 37), Q(1, 2), Q(36, 37), Q(1)),
            (Q(0), Q(1, 2), Q(1))):
        period = Q(p0)
        gap = period / divisor
        if direct:
            times = (p0, 16*p0)
            gap = min(gap, Q(1), period/16)
            exponents = (Q(1, 8),)
        else:
            times = (12*p0,)
            exponents = (Q(1, 4), Q(1, 32))
        for eps, time in product(exponents, times):
            time = Q(time)
            assert time % period == 0
            if direct:
                a, D = gap/8, gap/512
                c, origin, shift = gap/5, Q(0), time/4
                lo, hi = c-time/2, c
            else:
                a, D = gap*(Q(1, 2)-eps), eps*gap/64
                c, origin, shift = Q(0), 2*period, period
                lo, hi = c, c+time/2
            p, b = a*ratio, a*(1-ratio)
            length = frac*(period-2*gap)
            left = (Q(0), length)
            right = (length+gap, period-gap)
            assert (length*2 + 2*gap + (period-2*gap-length)*2
                    == 2*(period-gap))
            assert lo < origin-b <= origin+b < hi
            for s, sp, r in product((-8*D, a+8*D), (-8*D, a+8*D), (-8*D, 8*D)):
                assert lo < origin-s-p <= origin-s+p < hi
                assert lo < origin-sp-p <= origin-sp+p < hi
                # After a single x-cut shift only A,A' have been moved.
                strips = [(origin-s+shift, p), (2*c-origin+sp+shift, p),
                          (origin, b), (2*c-origin, b)]
                for (t1, w1), (t2, w2) in combinations(strips, 2):
                    assert distance(t1, t2, time)-w1-w2 > D
                for sig in (-1, 1):
                    # T=NP. Replace temporal lift by one near the same u slot.
                    d0 = origin-c if direct else Q(0)
                    A = (r-sig*d0+sig*s, r+sig*d0-sig*sp)
                    B = (-sig*d0, sig*d0)
                    x_a = (left[0]+min(A)-p, left[1]+max(A)+p)
                    x_b = (right[0]+min(B)-b, right[1]+max(B)+b)
                    assert x_b[0]-x_a[1] > 16*D
                    assert x_a[0]+period-x_b[1] > 16*D
                    terms += 1

            # Test moving both copies, leaving their joint internal kernel fixed.
            s, sp, r = a+2*D, -D, -3*D
            for sig, ds, mirror, x, tau in product(
                    (-1, 1), (D/2, -D/3), (False, True), left, (-p, p)):
                if mirror:
                    t = 2*c-origin+sp-tau
                    t1 = 2*c-origin+(sp-ds)-tau
                else:
                    t = origin-s+tau
                    t1 = origin-(s+ds)+tau
                y = x+r
                y1 = x+r+sig*ds
                u = y-sig*(t-c)
                u1 = y1-sig*(t1-c)
                assert (t1-t, y1-y) == (-ds, sig*ds)
                assert u1-u == 2*sig*ds
                for winding in (-2, 0, 3):
                    v0 = u+winding*period+2*sig*(t-c)
                    v1 = u1+winding*period+2*sig*(t1-c)
                    assert v0 == v1
                    # Adding time T changes u by -sig*T. Remove by x periods.
                    assert (-sig*time+sig*(time//period)*period,
                            sig*time+sig*(time//period)*period) == (0, 2*sig*time)
                    assert (v1-(y1+sig*(t1-c))) % period == 0
                    denominator = 2*lcm(*(z.denominator for z in
                                           (u, u1, v0, v1, t, t1, ds, period, time, c)))
                    assert (u*denominator) % 2 == (u1*denominator) % 2 == 0
                    assert (ds*denominator) % 1 == 0
                    lifts += 1
    print("CX7–13: %d envelope charts, %d exact lifts" % (terms, lifts))


def matrix_multiply(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def trace_product(*arrays):
    a = arrays[0]
    for b in arrays[1:]:
        a = matrix_multiply(a, b)
    return sum(a[i][i] for i in range(len(a)))


def matrix_add(arrays):
    return [[sum(a[i][j] for a in arrays) for j in range(4)] for i in range(4)]


def entry_error(a, b):
    return max(abs(a[i][j]-b[i][j]) for i in range(4) for j in range(4))


def heat():
    # Symmetric nearest-neighbour heat kernel on a four-site cycle.
    lam = (.125, -.875, -1.875, -.875)
    def W(t, order=0):
        roots = [v**order*cmath.exp(t*v) for v in lam]
        def value(d):
            return (roots[0]+roots[2]*(-1)**d+
                    (roots[1]+roots[3])*(1, 0, -1, 0)[d%4])/4
        return [[value(i-j) for j in range(4)] for i in range(4)]

    def report(width, i, j):
        left, middle, right = W(width/4), W(width/2), W(width/4)
        return [[left[x][i]*middle[i][j]*right[j][y]
                 for y in range(4)] for x in range(4)]

    def slot(width):
        out = [report(width, i, j) for i in range(4) for j in range(4)]
        assert entry_error(matrix_add(out), W(width)) < 1e-13
        assert all(min(z.real for row in a for z in row) >= 0 for a in out)
        # No EGE cancellation is available for this joint slot.
        assert min(sum(z.real for row in a for z in row) for a in out) > 1e-6
        return out

    def abs_op(t):
        return sum(abs(z) for z in W(t)[0])

    def trace_bound(t, degree):
        return sum(abs(v)**degree * cmath.exp(v*t.real).real for v in lam)

    def hs_first(t):
        return trace_bound(2*t, 2)**.5

    count = 0
    ga, gb = slot(.9), slot(1.2)
    J = [[int((i-j)%4 == 1) for j in range(4)] for i in range(4)]
    Z = trace_product(W(4), J).real
    assert Z > 0
    max_ratio = 0.
    for sig, z in product((-1, 1), (0j, .07+.06j, -.08+.04j)):
        u, v = .8-2*sig*z, 1.1+2*sig*z
        left, right = [W(u, i) for i in range(3)], [W(v, i) for i in range(3)]
        total = curvature = err = norm2 = 0.
        dz = .0008
        def perturbed(t):
            return W(u-2*sig*t), W(v+2*sig*t)
        pos, neg = perturbed(dz), perturbed(-dz)
        for G, V in product(ga, gb):
            def val(W1, W2):
                return trace_product(G, W1, V, W2, J)/Z
            base = val(left[0], right[0])
            second = 4*(val(left[2], right[0]) + val(left[0], right[2])
                        -2*val(left[1], right[1]))
            estimate = (val(*pos)+val(*neg)-2*base)/dz**2
            err = max(err, abs(estimate-second))
            total += base
            curvature += second
            norm2 += abs(second)
            count += 1
        assert abs(total-1) < 1e-11 and abs(curvature) < 1e-11
        assert err < 1e-6
        # Nuclear/op and HS/HS payments in CX14, tested after summing the table.
        bound = 4*cmath.exp(2.1*max(lam)).real/Z * (
            trace_bound(u, 2)*abs_op(v) + trace_bound(v, 2)*abs_op(u)
            +2*hs_first(u)*hs_first(v))
        assert 0 < norm2 <= bound
        for flat in (1, 7, 71, 1000):
            # Adding flat one-dimensional copies scales the second derivative.
            assert norm2*Z/(Z+flat) <= bound*Z/(Z+flat)
        max_ratio = max(max_ratio, norm2/bound)
    print("CX13–15: %d complex four-index entries, ratio <= %.6f" % (count, max_ratio))


def delta(values, k):
    return sum((-1)**(k-i)*comb(k, i)*values(i) for i in range(k+1))


def anti_difference():
    # Compare the shifted-binomial words, with both axes kept distinct.
    total = 0
    for k in range(1, 33):
        expanded = Counter()
        for i in range(k+1):
            for a, b in product(range(i+1), range(k-i+1)):
                expanded[a+b+i, a-i-b] += (
                    comb(k, i)*comb(i, a)*comb(k-i, b)*(-1)**(k-a-b))
        expected = {(2*i, 0): (-1)**(k-i)*comb(k, i) for i in range(k+1)}
        assert {z: v for z, v in expanded.items() if v} == expected
        total += len(expanded)
    print("CX16: %d two-direction words" % total)


def midpoint():
    count = 0
    for m in range(1, 14):
        # Check the identity on all kernel coefficients including nonsymmetric ones.
        lhs = Counter()
        for a, b in product(range(m+1), repeat=2):
            lhs[a+b, a-b] += (-1)**(a+b)*comb(m, a)*comb(m, b)
        rhs = Counter()
        for q in range(m+1):
            for k in range(2*(m-q)+1):
                for j in range(2*q+1):
                    rhs[q+k, j-q] += ((-1)**(q+k+j)*comb(m, q)
                                       *comb(2*(m-q), k)*comb(2*q, j))
        assert {z: v for z, v in lhs.items() if v} == {z: v for z, v in rhs.items() if v}
        for rep in range(6):
            w = Counter({i: random.randrange(10) for i in range(-4, 6)})
            f = {i: tuple(random.randrange(-5, 6) for _ in range(3))
                 for i in range(-4-2*m, 6+4*m)}
            def K(i, j):
                return sum(u*v for u, v in zip(f[i], f[j]))
            energy = sum(w[i]*sum(delta(lambda a: f[i+2*a][k], m)**2
                                  for k in range(3)) for i in w)
            center = 0
            bias = random.randrange(-1000, 1000)
            for c in range(min(w), max(w)+2*m+1):
                for q in range(m+1):
                    wu = delta(lambda k: w[c-q-k], 2*(m-q))
                    curv = delta(lambda k: K(c-q+k, c+q-k)-bias, 2*q)
                    center += (-1)**q*comb(m, q)*wu*curv
            assert center == energy >= 0
            count += 1
        assert delta(lambda j: (-1)**j, m)**2 == 4**m
        assert delta(lambda j: (-1)**(2*j), m)**2 == 0
    print("CX17: %d exact vector tables, 13 parity counterchecks" % count)


def window_and_interpolation():
    windows = tests = 0
    for m, n in product(range(2, 10), (1, 2, 7, 18)):
        w = Counter({0: 1})
        for _ in range(2*m):
            out = Counter()
            for i, v in w.items():
                for k in range(-n, n+1):
                    out[i+k] += v
            w = out
        norm = (2*n+1)**(2*m)
        assert sum(w.values()) == norm and w[0]*(4*m*n+1) >= norm
        for k in range(2*m+1):
            assert sum(abs(v) for v in w.values())*(2*n+1)**k <= norm*2**k
            w = Counter({i: w[i-1]-w[i] for i in range(min(w), max(w)+2)})
            windows += 1
    for m in range(2, 45):
        for k in range(1, 2*m+1):
            values = [random.randrange(-10000, 10001) for _ in range(k+m)]
            # Independent evaluation of the Lagrange weights at zero.
            coef = [(-1)**i * comb(k+i-1, i)*comb(k+m-1, k+i) for i in range(m)]
            assert sum(coef) == 1 and sum(abs(v) for v in coef) <= 32**m
            interp = sum(coef[i]*values[k+i] for i in range(m))
            rem = sum(comb(r+m-1, m-1)*delta(lambda j: values[r+j], m)
                      for r in range(k))
            assert values[0]-interp == (-1)**m*rem
            assert comb(k+m-1, m) <= 8**m
            tests += 1
    for exponent in range(24, 200):
        v = Q(1, 2**exponent)
        n = 1 << (exponent//2)
        assert (n+3)*v < 1
        assert Q(2, 2*n+1)**2+32*v <= 36*v
        assert 48**2*v < Q(1,4)
    print("CX18–23: %d convolution bounds, %d exact extrapolations" % (windows, tests))


def labels():
    # Independent outputs of the two bridges before selecting any signs.
    n = 0
    for classes in (2, 3, 7, 20):
        for _ in range(30):
            wall_count, size = 6, 9
            wall_j = [[random.randrange(1, 31) for _ in range(classes)]
                      for _ in range(wall_count)]
            wall = [sum(row) for row in wall_j]
            mass = sum(wall)
            table = [[random.randrange(-20, 21) for _ in range(size)]
                     for _ in range(wall_count)]
            M = [[sum(wall[i]*table[i][a]*table[i][b] for i in range(wall_count))
                  for b in range(size)] for a in range(size)]
            total = 0
            for j in range(classes):
                v = [sum(wall_j[i][j]*table[i][a] for i in range(wall_count))
                     for a in range(size)]
                f = [1 if x >= 0 else -1 for x in v]
                p = sum(wall_j[i][j] for i in range(wall_count))
                test = [sum(x*y for x, y in zip(row, f)) for row in table]
                assert sum(wall_j[i][j]*test[i] for i in range(wall_count)) == sum(map(abs, v))
                second = sum(wall[i]*test[i]**2 for i in range(wall_count))
                assert second == sum(M[a][b]*f[a]*f[b] for a, b in product(range(size), repeat=2))
                assert sum(map(abs, v))**2 <= p*second
                total += sum(map(abs, v))
            assert total**2 <= mass*classes*sum(abs(z) for row in M for z in row)
            n += 1
    print("CX20: %d joint label/bridge tables" % n)


def entropy(v):
    return -sum(p*log(p) for p in v if p > 0)


def conditional_entropy(data, y, z):
    joint, cond = Counter(), Counter()
    for row, weight in data.items():
        k = tuple(row[i] for i in z)
        joint[k+tuple(row[i] for i in y)] += weight
        cond[k] += weight
    return entropy(joint.values())-entropy(cond.values())


def two_lists():
    # U -> J may identify two inputs. Work only on a dominated sublaw.
    tested = 0
    for trial in range(8):
        m0 = 64
        number = m0+1
        prior = Q(1, number)
        phi = [i % m0 for i in range(number)]
        out = Counter(phi)
        dev = sum(abs(prior*out[j]-Q(1, m0)) for j in range(m0))/2
        def channel(n):
            rows = []
            for _ in range(number):
                row = [random.randrange(1, 8) for _ in range(n)]
                row[random.randrange(n)] += random.randrange(2, 180)
                rows.append([Q(x, sum(row)) for x in row])
            return rows

        na, nb = 7, 9
        A, B = channel(na), channel(nb)
        ma = [prior*sum(row[a] for row in A) for a in range(na)]
        mb = [prior*sum(row[b] for row in B) for b in range(nb)]
        nu, sub = {}, {}
        for j, a, b in product(range(number), range(na), range(nb)):
            row = (j, phi[j], a, b)
            nu[row] = prior*A[j][a]*B[j][b]
            sub[row] = nu[row]*Q(random.randrange(11), 10)
        alpha = sum(sub.values())
        assert sum(nu.values()) == 1 and 0 < alpha <= 1
        joint = defaultdict(Counter)
        for (_, v, a, b), mass in sub.items():
            joint[a,b][v] += mass
        for growth, k in product((1, 2, 3), (1, 2)):
            la = [{phi[j] for j in range(number) if A[j][a] > 2*growth*ma[a]}
                  for a in range(na)]
            lb = [{phi[j] for j in range(number) if B[j][b] > 2*growth*mb[b]}
                  for b in range(nb)]
            assert max(map(len, la+lb))*growth <= m0
            residual = bound = Q(0)
            for (a,b), table in joint.items():
                choice = [v for v, _ in table.most_common(k)]
                diff = set(choice) - la[a] - lb[b]
                residual += sum(table[v] for v in diff)
                bound += 4*growth**2*ma[a]*mb[b]*sum(prior*out[v] for v in choice)
            assert residual <= bound <= 4*growth**2*(Q(k, m0)+dev)
            tested += 1
        cond = {r: float(w/alpha) for r,w in sub.items()}
        def info(y, z, c=()):
            return conditional_entropy(cond, y, c)-conditional_entropy(cond, y, c+z)
        cmi = info((2,), (3,), (0,))
        undef = conditional_entropy(cond, (0,), (1,))
        assert cmi <= log(1/float(alpha))+1e-10
        assert (info((1,), (2,3)) <=
                info((1,), (2,))+info((1,), (3,))+undef+cmi+1e-10)
    print("CX24–27: %d exact list tests, 8 entropy comparisons" % tested)


def omitted_pairs():
    # Two endpoint rows with common parity; W can read that same parity.
    m = 3
    width = 2*m
    rows = list(product((0,1), repeat=width))
    samples = [(a+b, sum(a) % 2) for a in rows for b in rows if (sum(a)-sum(b)) % 2 == 0]
    assert len(samples) == 2**(2*width-1)
    checks = 0
    for i,j in product(range(m), range(m,2*m)):
        seen = defaultdict(Counter)
        conditional = defaultdict(Counter)
        for data, label in samples:
            mask = tuple(value for a, value in enumerate(data) if a%width not in (i,j))
            missing = tuple(value for a, value in enumerate(data) if a%width in (i,j))
            seen[mask][label] += 1
            conditional[mask,missing][label] += 1
        assert all(tab[0] == tab[1] and tab[0] > 0 for tab in seen.values())
        assert all(len(tab) == 1 for tab in conditional.values())
        # The pointwise likelihood ratio for W=label is exactly two.
        for (mask, missing), table in conditional.items():
            value, amt = next(iter(table.items()))
            assert amt*sum(seen[mask].values()) == 2*sum(table.values())*seen[mask][value]
            checks += 1
    # Enumerate all ways to buy binary windows. Every successful exact read
    # must hit each pair. With a missed pair the success probability is <=1/2.
    for choice in product((0,1), repeat=width):
        chosen = defaultdict(Counter)
        for data, label in samples:
            key = tuple(v for i,v in enumerate(data) if choice[i%width])
            chosen[key][label] += 1
        success = sum(max(tab.values()) for tab in chosen.values())
        if not min(choice[:m])+min(choice[m:]):
            assert 2*success == len(samples)
        if success == len(samples):
            assert sum(choice) >= m
    print("CX28–30: %d pointwise masked likelihoods, %d protocols" % (checks, 2**width))


def variable_periods():
    count = nonintegral = 0
    for P, N, frac in product((Q(4), Q(9,2), Q(16)), (1, 3, 9), (10, 31, 10001)):
        R = N*P
        g = P/frac
        D = R/1024
        a = R/8
        # Fix both actual arcs while changing the two x gaps independently of time.
        w1, w2, gap1, gap2 = (P-3*g)/7, 6*(P-3*g)/7, g, 2*g
        for y,z in product((Q(0), R/5, R, 2*R), repeat=2):
            Px, Pt = P+2*y, P+2*z
            T = 12*N*Pt
            t0 = 2*N*Pt
            assert Px == w1+w2+(gap1+y)+(gap2+y)
            assert Px-(w1+gap1+y+w2) == gap2+y
            assert 2*t0 == 4*N*Pt and T-2*t0 == 8*N*Pt
            assert 2*t0-R >= 3*R
            dz = g/(113*N)
            assert (4*N*(Pt+2*dz)-R)-(4*N*Pt-R) == 8*N*dz
            assert (8*N*(Pt+2*dz)-R)-(8*N*Pt-R) == 16*N*dz
            if y == z and y >= R:
                assert T % Px == t0 % Px == 0
                assert min(gap1+y, gap2+y)-2*a-16*D > 16*D
            if T % Px != 0:
                nonintegral += 1
            for s,sp in product((-8*D, a+8*D), repeat=2):
                time_centers = (3*N*Pt-s, -N*Pt+sp, t0, -t0)
                assert min(distance(x, x1, T) for x, x1 in combinations(time_centers, 2)) > 2*a
                assert abs(s)+a < R/2 and abs(sp)+a < R/2
                count += 1
    assert nonintegral
    print("CX32–38: %d independent shape charts, %d nonintegral ratios" % (count, nonintegral))


def interpolation_coefficients(target, nodes):
    weights = []
    for u in nodes:
        val = Q(1)
        for v in nodes:
            if u != v:
                val *= (target-v)/(u-v)
        weights.append(val)
    return weights


def diagonal_continuation():
    # Each rational function has modulus <= 1 when one variable lies on the
    # complex unit disc and the other stays in [-d,d].  No joint disc is needed.
    d = Q(1, 2**25)
    functions = (lambda x, y: 1/(3+x+y),
                 lambda x, y: (x-y)/(4+x-2*y),
                 lambda x, y: (d+x)/(5+x-3*y))
    count = 0
    for degree in range(2, 13):
        short = [d*i/(degree-1) for i in range(degree)]
        long = [d*i/(2*degree-1) for i in range(2*degree)]
        points = [-d, -d/2, -d/7, Q(0)] + long
        coeffs = {v: interpolation_coefficients(v, short) for v in points}
        one_axis = Q(2)*(1+32**degree)*(2*d/(1-d))**degree
        assert (1+32**(2*degree))*one_axis <= Q(1, 2**(4*degree))
        for func in functions:
            base = [[func(x,y) for y in short] for x in short]
            polynomial = {}
            for v in points:
                weights = coeffs[v]
                assert sum(abs(c) for c in weights) <= 32**degree
                value = sum(base[i][j]*a*b
                            for i,a in enumerate(weights) for j,b in enumerate(weights))
                assert abs(value-func(v,v)) <= one_axis
                polynomial[v] = value
            for target in points[:4]:
                weights = interpolation_coefficients(target, long)
                assert sum(abs(c) for c in weights) <= 32**(2*degree)
                assert sum(c*polynomial[u] for c,u in zip(weights, long)) == polynomial[target]
                maximum = max(abs(func(u,u)) for u in long)
                assert abs(func(target,target)) <= 32**(2*degree)*maximum + Q(1, 2**(4*degree))
                count += 1
    for power in range(28, 301):
        ell = power//14
        v = Q(1, 2**power)
        rhs = 32**(2*ell)*v + Q(1, 2**(4*ell))
        assert rhs**4 <= 32**4*v
    print("CX39–42: %d exact tensor extrapolations, 273 power checks" % count)



def squared_singular_values(matrix):
    # Jacobi rotations on the Gram matrix. No numerical package is needed.
    B = matrix_multiply(matrix, list(zip(*matrix)))
    n = len(B)
    scale = sum(B[i][i] for i in range(n))
    tol = max(1., scale)
    for _ in range(100*n*n):
        i, j = max(combinations(range(n), 2), key=lambda ab: abs(B[ab[0]][ab[1]]))
        if abs(B[i][j]) < 2e-14*tol:
            break
        tau = (B[j][j]-B[i][i])/(2*B[i][j])
        u = (1 if tau >= 0 else -1)/(abs(tau)+(1+tau*tau)**.5)
        c = (1+u*u)**(-.5)
        s = u*c
        new_i = B[i][i]-u*B[i][j]
        new_j = B[j][j]+u*B[i][j]
        for k in range(n):
            if k not in (i,j):
                vi, vj = B[k][i], B[k][j]
                B[i][k] = B[k][i] = c*vi-s*vj
                B[j][k] = B[k][j] = s*vi+c*vj
        B[i][j] = B[j][i] = 0.
        B[i][i], B[j][j] = new_i, new_j
    else:
        raise AssertionError("Jacobi did not converge")
    spectrum = [B[i][i] for i in range(n)]
    assert min(spectrum) >= -1e-11*tol
    assert abs(sum(spectrum)-scale) < 2e-12*tol
    return sorted((max(0., a) for a in spectrum), reverse=True)


def two_plane_spectra():
    # Nonuniform endpoint labels, unequal dimensions and a nonsymmetric channel.
    tests = diagonal = swap = 0
    for mark, factor in product(range(2, 6), (1, 7, 79, 997)):
        n, m = 2*mark, 3*mark
        pairs = list(product(range(n), range(m)))
        for repeat in range(3):
            classes = [random.randrange(1, 31) for _ in range(mark)]
            left = [random.randrange(1, 17) for _ in range(n)]
            right = [random.randrange(1, 19) for _ in range(m)]
            base = {(i,j): (classes[i%mark]*left[i]*right[j]*factor*(i%mark == j%mark)
                           + random.randrange(1,70)) for i,j in pairs}
            mass = sum(base.values())
            p = {key: Q(x,mass) for key,x in base.items()}
            p1 = [sum(p[i,j] for j in range(m)) for i in range(n)]
            p2 = [sum(p[i,j] for i in range(n)) for j in range(m)]
            q = [sum(p1[j::mark]) for j in range(mark)]
            r = [sum(p2[j::mark]) for j in range(mark)]
            d = [sum(p[i,j] for i,j in pairs if i%mark == j%mark == a)
                 for a in range(mark)]
            assert sum(q) == sum(r) == 1
            err = 1-sum(d)
            assert sum(q[a]-d[a]**2/r[a] for a in range(mark)) <= 2*err
            B = [[float(p[i,j])**.5 for j in range(m)] for i in range(n)]
            T = [[float(p[i,j])/(float(p1[i]*p2[j]))**.5 for j in range(m)]
                 for i in range(n)]
            D = {(i,j): d[i%mark]*p1[i]/q[i%mark]*p2[j]/r[j%mark]
                 if i%mark == j%mark else Q(0) for i,j in pairs}
            assert sum(D.values()) == 1-err
            D0 = [[float(D[i,j])**.5 for j in range(m)] for i in range(n)]
            eb, et, ed = map(squared_singular_values,(B,T,D0))
            assert abs(et[0]-1) < 1e-10 and abs(sum(eb)-1) < 1e-10
            assert sum(abs(a-b) for a,b in zip(ed,sorted(d,reverse=True))) < 1e-10
            assert sum(ed[mark:]) < 1e-10
            hs_gap = sum((B[i][j]-D0[i][j])**2 for i,j in pairs)
            eig_gap = sum((a**.5-b**.5)**2 for a,b in zip(eb, ed))
            assert eig_gap <= hs_gap+1e-10
            assert hs_gap <= float(sum(abs(p[k]-D[k]) for k in pairs))+1e-10
            target = sorted(q, reverse=True)+[0]*(n-mark)
            gap = sum((a**.5-float(b)**.5)**2 for a,b in zip(eb, target))
            assert gap <= 2*(hs_gap+float(err))+1e-9
            assert sum(abs(a-b) for a,b in zip(eb, target)) <= 2*gap**.5+1e-9
            for v, cap, rank in product((.01,.1,.5), (.02,.1,.3,.9), range(mark+1)):
                low = sum(float(x) for x in q if float(x) <= cap)
                Nv = sum(lam >= 1-v-1e-12 for lam in et)
                assert low <= min(1,Nv*cap)+2*float(err)/v+1e-10
                assert low <= sum(eb[rank:])+rank*cap+2*gap**.5+1e-10
                tests += 1

            # Condition on the first true sample only. The swapped ratio is
            # averaged over a second sample from the joint, not the product.
            for i,j in pairs[::3]:
                ilik = p[i,j]/(p1[i]*p2[j])
                labelled = sum(p[x,j] for x in range(i%mark,n,mark))
                residual = p[i,j]*q[i%mark]/(p1[i]*labelled)
                assert ilik == (1/q[i%mark])*(labelled/p2[j])*residual
                expected = sum(base[i,y]*base[x,j] for x,y in pairs)
                assert Q(expected,base[i,j]*mass) == 1/ilik
                swap += 1
            diagonal += 1
    print("CX48–58: %d spectra, %d rank checks, %d exact swap and chain identities" %
          (diagonal, tests, swap))


def two_plane_parity():
    # Place two omitted windows independently on each row. Unlike a matched
    # seam test this includes offsets only on one endpoint or on both.
    tested = 0
    for mark in (2,3):
        rows = list(product(range(mark),repeat=4))
        for a,b in product(product(range(2),range(2,4)), repeat=2):
            records = defaultdict(Counter)
            for u in rows:
                for v in rows:
                    if (sum(u)-sum(v))%mark:
                        continue
                    omit = tuple(u[i] for i in a)+tuple(v[j] for j in b)
                    C = tuple(u[i] for i in range(4) if i not in a)
                    C += tuple(v[i] for i in range(4) if i not in b)
                    records[C][omit] += 1
            assert len(records) == mark**4
            for C, omit in records.items():
                q = Counter()
                p1, p2 = Counter(), Counter()
                for vals, mass in omit.items():
                    J = (sum(C[:2])+sum(vals[:2]))%mark
                    assert J == (sum(C[2:])+sum(vals[2:]))%mark
                    q[J] += mass
                    p1[vals[:2]] += mass
                    p2[vals[2:]] += mass
                total = sum(omit.values())
                assert all(x*mark == total for x in q.values())
                assert all(total*x == mark*p1[w[:2]]*p2[w[2:]] for w,x in omit.items())
                tested += 1
            # One matrix from each off-centre choice is enough to check rank.
            B = [[(omit[x+y]/total)**.5 for y in p2] for x in p1]
            T = [[omit[x+y]/(p1[x]*p2[y])**.5 for y in p2] for x in p1]
            assert sum(abs(mark*x-1) for x in squared_singular_values(B)[:mark]) < 1e-10
            assert sum(abs(x-1) for x in squared_singular_values(T)[:mark]) < 1e-10
    print("CX43–56: %d independent seam records in two exact additive models" % tested)

def half_circle():
    # A strictly positive two-step bridge. Verify the factor two for the
    # two equal halves and the actual conditional measure on each complement.
    states = list(product((0,1), repeat=3))
    bridge = {x: [random.randrange(1,25) for _ in range(7)] for x in states}
    def K(x,y):
        return sum(a*b for a,b in zip(bridge[x],bridge[y]))
    weights = {(x,y): K(x,y)**2 for x,y in product(states,repeat=2)}
    Z = sum(weights.values())
    cases = chain = 0
    for px,py in product(range(3), repeat=2):
        marginal_sum = [0.,0.,0.,0.]
        absolute_sum = [0.,0.,0.,0.]
        for i,j in product(range(2),repeat=2):
            A = [x for x in states if x[px] == i]
            B = [y for y in states if y[py] == j]
            tot = sum(weights[x,y] for x,y in product(A,B))
            p = {(x,y): Q(weights[x,y],tot) for x,y in product(A,B)}
            tau = [[K(x,y)/(tot**.5) for y in B] for x in A]
            cc = squared_singular_values(tau)
            ranks = squared_singular_values([[K(x,y) for y in B] for x in A])
            for d in range(4):
                marginal_sum[d] += tot/Z*sum(cc[d:])
                absolute_sum[d] += sum(ranks[d:])/Z
            activeA = [k for k in range(3) if k!=px]
            activeB = [k for k in range(3) if k!=py]
            data = {tuple(x[k] for k in activeA)+tuple(y[k] for k in activeB):mass
                    for (x,y),mass in p.items()}
            I = (conditional_entropy(data,(0,1),())+
                 conditional_entropy(data,(2,3),())-entropy(data.values()))
            sum_ef = 0.
            for e,f in product(range(2),range(2,4)):
                given = tuple(range(e))+tuple(range(2,f))
                item = conditional_entropy(data,(e,),given)-conditional_entropy(data,(e,),given+(f,))
                chi = 0.
                tables = defaultdict(Counter)
                for record,mass in data.items():
                    tables[tuple(record[k] for k in given)][record[e],record[f]] += mass
                for J in tables.values():
                    R = [sum(J[x,y] for y in range(2)) for x in range(2)]
                    S = [sum(J[x,y] for x in range(2)) for y in range(2)]
                    block = sum(R)
                    chi += sum((J[x,y]-R[x]*S[y]/block)**2*block/(R[x]*S[y])
                               for x,y in product(range(2),repeat=2))
                assert -1e-12 <= item <= chi+1e-12
                sum_ef += item
                chain += 1
            assert abs(sum_ef-I) < 1e-11

            for x,y,u,v in product(A,B,A,B):
                assert p[x,y]*p[u,v]/(p[x,v]*p[u,y]) == Q(K(x,y)*K(u,v),K(x,v)*K(u,y))**2
                cases += 1
            x,u,y,v = A[1],A[-1],B[0],B[2]
            for a,b in product((Q(1,5), Q(3,4)), repeat=2):
                l = [(1-a)*p+a*q for p,q in zip(bridge[x],bridge[u])]
                r = [(1-b)*p+b*q for p,q in zip(bridge[y],bridge[v])]
                dl = [q-p for p,q in zip(bridge[x],bridge[u])]
                dr = [q-p for p,q in zip(bridge[y],bridge[v])]
                z = sum(p*q for p,q in zip(l,r))
                prob = [p*q/z for p,q in zip(l,r)]
                score_l = [p/q for p,q in zip(dl,l)]
                score_r = [p/q for p,q in zip(dr,r)]
                cov = (sum(p*q*t for p,q,t in zip(prob,score_l,score_r))
                       -sum(p*q for p,q in zip(prob,score_l))*sum(p*q for p,q in zip(prob,score_r)))
                # log of a bilinear form has mixed derivative = determinant / z^2.
                assert cov == (K(x,y)*K(u,v)-K(x,v)*K(u,y))/z**2
        assert max(abs(a-b) for a,b in zip(marginal_sum,absolute_sum))<1e-10
        assert abs(marginal_sum[0]-1.)<1e-10
    print("CX50,54,58–62: %d half-kernel ratios, %d edge pairs, 144 score checks" % (cases,chain))



def one_gap_obstruction():
    # For each readout pattern, all paths in a short arc are components
    # containing at most one type of fixed endpoint.
    patterns = 0
    for k in range(2, 9):
        for length in range(1, k+1):
            for flags in product((-1,0,1), repeat=length):
                parent = {(x,z):(x,z) for x,z in product(range(length+1),range(k+1))}
                def find(vertex):
                    if parent[vertex] != vertex:
                        parent[vertex] = find(parent[vertex])
                    return parent[vertex]
                coeff = Counter()
                for x,orient in enumerate(flags):
                    if not orient:
                        continue
                    i,j = (x,x+1) if orient>0 else (x+1,x)
                    for r in range(k):
                        parent[find((i,r))] = find((j,r+1))
                    coeff[j,x+1] += 1
                    coeff[i,x] -= 1
                if length < k:
                    low = {find((x,0)) for x in range(length+1)}
                    high = {find((x,k)) for x in range(length+1)}
                    assert low.isdisjoint(high)
                elif all(flags):
                    cancels = all(v==0 for (x,h),v in coeff.items() if 0<h<k)
                    assert cancels == (min(flags)==1)
                patterns += 1

    words = 0
    for q,k in ((2,2),(2,3),(3,2)):
        states = list(product(range(q),repeat=k-1))
        H = len(states)
        alphabet = list(product(range(q),repeat=k))
        binary = [1]*H
        reference = {}
        for mark in range(q):
            kernels = {obs:[[2]*H for _ in range(H)] for obs in alphabet}
            def obs(a,b):
                u,v = (0,)+states[a]+(mark,), (0,)+states[b]+(mark,)
                return tuple((v[r+1]-u[r])%q for r in range(k))
            for i,j in product(range(H),repeat=2):
                for letter in (obs(i,j),obs(j,i)):
                    kernels[letter][i][j] += len(alphabet)
            den = 4*H*len(alphabet)
            for i,j in product(range(H),repeat=2):
                assert all(K[i][j] == K[j][i] > 0 for K in kernels.values())
                assert sum(K[i][j] for K in kernels.values()) == den//H
            for length in range(1,k+1):
                V = Counter()
                mass = 0
                for word in product(alphabet,repeat=length):
                    row = binary[:]
                    for letter in word:
                        row = [sum(x*y for x,y in zip(row,col)) for col in kernels[letter]]
                    count = sum(row)
                    if length < k:
                        if not mark:
                            reference[word] = count
                        assert reference[word] == count
                    else:
                        key = sum(word[r][r] for r in range(k))%q
                        V[key] += count
                    mass += count
                    words += 1
                assert mass == H*den**length
                if length == k:
                    for value in range(q):
                        assert Q(V[value],mass) == Q(1,4**k)*(value==mark)+Q(4**k-1,q*4**k)
            for _ in range(20):
                # Two half words with random signed weights, reflected in reverse.
                G = [[0]*H for _ in range(H)]
                for a,b in product(alphabet,repeat=2):
                    K = matrix_multiply(kernels[a],kernels[b])
                    c = random.randrange(-5,6)
                    for i,j in product(range(H),repeat=2):
                        G[i][j] += c*K[i][j]
                reflected = trace_product(G, list(zip(*G)))
                assert reflected == sum(x*x for row in G for x in row) >= 0
    print("CX63–65: %d orientation patterns, %d exact words, 140 reflection tests" %
          (patterns, words))



def half_bridge_contraction():
    def heat_power(step):
        r = Q(1,2**step)
        return [[(1+r)/2,(1-r)/2],[(1-r)/2,(1+r)/2]]
    cases = 0
    for length in (3,6,9,12):
        full = heat_power(length)
        # F(T) = W(T/6-R/2) G W(T/3-R/2). Normalization is held fixed.
        for left, right, m in product(range(1,5),range(1,5),range(2,7)):
            slots = [[[Q(random.randrange(-8,9),8)*full[i][j] for j in range(2)]
                      for i in range(2)] for _ in range(m+1)]
            combined = [[delta(lambda k:slots[k][i][j],m) for j in range(2)] for i in range(2)]
            def bridge(l,r):
                return matrix_multiply(matrix_multiply(heat_power(l),combined),heat_power(r))
            small = bridge(left,right)
            large = bridge(left+2,right+4)
            assert large == matrix_multiply(matrix_multiply(heat_power(2),small),heat_power(4))
            norm = lambda v:sum(x*x for row in v for x in row)
            assert norm(large) <= norm(small)
            wall = heat_power(left+length+right)
            z = norm(wall)
            expected = sum(wall[i][j]**2/z*(small[i][j]/wall[i][j])**2
                           for i,j in product(range(2),repeat=2))
            assert z*expected == norm(small)
            cases += 1
    print("CX68–69: %d exact half-bridge norms and wall normalizations" % cases)


def slit_bound():
    # Re(primitive(t,z)) integrates log|t-z| on the slit, with the value
    # at t=z taken by continuity.
    def primitive(t,z):
        r = t-z
        if abs(r) < 1e-16:
            return 0.
        return (r*(cmath.log(r)-1)).real
    def integral(z):
        return primitive(1.75,z)-primitive(1.5,z)
    def H(z):
        return .5*(integral(-z)-integral(z)-z.real/10)
    checks = 0
    for i in range(257):
        y = -6+12*i/256
        boundary = 6*cmath.exp(1j*cmath.pi*(i/256-.5))
        slit = 1.5+i/1024
        assert abs(H(complex(0,y))) < 1e-12
        assert H(boundary) <= 2e-12
        assert 0 < H(complex(slit,0)) < 1
        checks += 3
    for k in range(1,36):
        ratio = Q(1,2**k)
        assert H(complex(float(ratio)/4,0)) >= float(ratio)/64
        checks += 1
    for den in (2,8,27,997,1111111):
        ratio = Q(1,den)
        for m in (2,3,7,17,999):
            n = 2**12*den*m
            M = 2**15*n
            for h in (ratio/(2**180*3*m),ratio/(2**180*2*m)):
                assert M*h <= Q(1,2**153)
                assert n*h >= Q(1,2**170)
                assert Q(1,64)*n*ratio >= 64*m
                assert n*ratio/2 >= 2048*m
                checks += 1
    # Direct tests of the Newton remainder powers with the chosen constants.
    assert (2**17 * 2 * 6)**2*2**80 <= 2**143
    print("CX70–74: %d slit and scale checks" % checks)


def central_stride():
    # y=sin(arcsin(x)/stride) solves
    # (1-x^2)y'' - x*y' + y/stride^2 = 0.
    checks = 0
    for stride,n in product((2,3,16,2**14),(5,8,13,19,28)):
        a = Q(1,stride)
        base = [Q(0)]*n
        base[1] = 2*a
        for j in range(1,n-2):
            base[j+2] = (j*j-a*a)*base[j]/((j+1)*(j+2))
        power = [Q(1)]+[Q(0)]*(n-1)
        for m in range(1,min(10,n)):
            power = [sum(power[k]*base[j-k] for k in range(j+1)) for j in range(n)]
            coarse, target = Counter(), Counter()
            for i in range(m+1):
                target[2*i-m] = (-1)**(m-i)*comb(m,i)
            for j,d in enumerate(power):
                if not d:
                    continue
                assert d > 0 and j>=m and (m-j)%2 == 0
                coeff = d*(-1 if ((j-m)//2)%2 else 1)/2**j
                for i in range(j+1):
                    coarse[(2*i-j)*stride] += coeff*(-1)**(j-i)*comb(j,i)
            assert sum(coarse.values()) == 0
            assert sum(abs(v) for v in coarse.values()) <= Q(4,stride)**m
            assert max(map(abs,coarse)) <= (n-1)*stride
            for deg in range(n):
                assert sum(v*i**deg for i,v in coarse.items()) == sum(
                    v*i**deg for i,v in target.items())
                checks += 1
            # A real sequence with arbitrary signs verifies that only the
            # polynomial, not the original data, obeys the stride identity.
            data = {i: random.randrange(-13,14) for i in set(coarse)|set(target)}
            observed = sum(v*data[i] for i,v in coarse.items())
            assert abs(observed) <= Q(4,stride)**m*13
    for m in range(2, 48):
        assert 2**(m+1)*Q(1,2**(2048*m))+Q(4,2**14)**m <= Q(1,2**(11*m))
    print("CX75–77: %d exact polynomial moments, 46 residual bounds" % checks)



def common_lists():
    # Enlarge each column only for constructing its union list.
    # Marginals within a selected pair are conditionally independent.
    m, cases = 64, 0
    for _ in range(5):
        k0 = 9
        A = []
        B = []
        for rows in (A,B):
            for j in range(m):
                vals = [random.randrange(1,4) for _ in range(k0)]
                vals[random.randrange(k0)] += random.randrange(10,300)
                rows.append([Q(v,sum(vals)) for v in vals])
        for degree in (1,2,3):
            big = [[set() for _ in range(k0)] for _ in range(2)]
            count = 0
            for h in range(4):
                # Several non-nested coarsenings of the very same large reports.
                maps = [tuple((u if (u+s+h)%4 else 0) for u in range(k0)) for s in (1,2)]
                cols = []
                for side,mat in enumerate((A,B)):
                    Y = [[sum(row[i] for i in range(k0) if maps[side][i] == z)
                          for z in range(k0)] for row in mat]
                    bar = [sum(row[z] for row in Y)/m for z in range(k0)]
                    lists = [{j for j in range(m) if Y[j][z] > 2*degree*bar[z]}
                             for z in range(k0)]
                    assert all(2*degree*len(L) <= m for L in lists)
                    for i in range(k0):
                        big[side][i].update(lists[maps[side][i]])
                    cols.append((Y,bar,lists))
                (p,p0,l),(q,q0,r) = cols
                verified = Q(0)
                for a,b in product(range(k0),repeat=2):
                    idx = max(range(m),key=lambda j:p[j][a]*q[j][b])
                    mass = p[idx][a]*q[idx][b]/m
                    if idx not in l[a] and idx not in r[b]:
                        assert mass <= 4*degree**2*p0[a]*q0[b]/m
                        verified += mass
                    count += 1
                assert verified <= Q(4*degree**2,m)
            assert all(2*degree*len(L) <= 4*m for side in big for L in side)
            cases += count
    print("CX79–81: %d common-column list comparisons" % cases)


def information_ratios():
    # Seven binary records: J,A,F0,F1,T,unused part of Y,extra variable.
    trials, points = 0, 0
    for _ in range(12):
        records = list(product((0,1),repeat=7))
        w = {key:random.randrange(1,127) for key in records}
        cache = {}
        def mass(mask,key):
            if mask not in cache:
                v = Counter()
                for row,u in w.items():
                    v[tuple(row[i] for i in mask)] += u
                cache[mask] = v
            return cache[mask][tuple(key[i] for i in mask)]
        J,A,F,G,T = ((i,) for i in range(5))
        Y = J+A+F+G+(5,)
        for x in records:
            def lik(left,right,c=()):
                return Q(mass(left+right+c,x)*mass(c,x),
                         mass(left+c,x)*mass(right+c,x))
            assert lik(J,A,F+G) == (
                lik(Y,T)*lik(J,A+F+G,T)/(lik(Y,T,J)*lik(J,T,A+F+G)*lik(J,F+G)))
            assert lik(J,A,F+G) == (
                lik(J+F,A+G)/(lik(F,G)*lik(J,G,F)*lik(F,A,G)))
            assert lik(J+F,A+G) == lik(Y,T)*lik(J+F,A+G,T)/(lik(Y,T,J+F)*lik(J+F,T,A+G))
            points += 1
        trials += 1
    print("CX84–87: %d nonuniform laws, %d exact pointwise factorizations" % (trials,3*points))


def true_tubes():
    # Exact short-wall cylinders with correlated exteriors and independent
    # interiors only after both endpoint pairs and all exterior data are given.
    cases = costs = gaps = 0
    for trial in range(8):
        walls = (0,1)
        endpoint = list(product(range(2),repeat=2))
        mid = range(3)
        K = {}
        approx = {}
        for side,w,leg in product(range(2),walls,range(2)):
            s = [random.randrange(1,5) for _ in range(2)]
            t = [random.randrange(1,6) for _ in mid]
            for a,u in product(range(2),mid):
                approx[side,w,leg,a,u] = s[a]*t[u]
                K[side,w,leg,a,u] = s[a]*t[u]+random.randrange(1,6)
        def raw(table,side,w,e,u):
            return table[side,w,0,e[0],u]*table[side,w,1,e[1],u]
        def partition(side,w,e):
            return sum(raw(K,side,w,e,u) for u in mid)
        pred = Counter()
        whole = Counter()
        zc = Counter()
        local = Counter()
        paired = Counter()
        for w,v,x in product(walls,walls,range(2)):
            C = (w,v,x)
            for e,f in product(endpoint,repeat=2):
                outside = random.randrange(1,41)+7*(e==f)
                for u,t in product(mid,repeat=2):
                    value = outside*raw(K,0,w,e,u)*raw(K,1,v,f,t)
                    whole[C,e,f,u,t] = value
                    zc[C] += value
                    paired[C,u,t] += value
                    for side,a,b,c in ((0,w,e,u),(1,v,f,t)):
                        pred[side,a,c] += value
                        local[side,a,b,c] += value
        for C,e,f,u,t in whole:
            w,v,x = C
            def probability(side,w,e,u):
                return Q(raw(K,side,w,e,u),partition(side,w,e))
            def predictor(side,w,u):
                return Q(pred[side,w,u],sum(pred[side,w,z] for z in mid))
            a = probability(0,w,e,u)
            b = probability(1,v,f,t)
            p = predictor(0,w,u)
            q = predictor(1,v,t)
            assert a*b == Q(whole[C,e,f,u,t],sum(whole[C,e,f,y,z] for y,z in product(mid,repeat=2)))
            joint = Q(paired[C,u,t],zc[C])
            assert (a/p)*(b/q)/(a*b/joint) == joint/(p*q)
            cases += 1
        for side,w,e in product(range(2),walls,endpoint):
            dens = [raw(K,side,w,e,u) for u in mid]
            rank = [raw(approx,side,w,e,u) for u in mid]
            Z = sum(dens)
            D = Q(sum(abs(x-y) for x,y in zip(dens,rank)), Z)
            L = [[K[side,w,leg,e[leg],u] for u in mid] for leg in range(2)]
            R = [[approx[side,w,leg,e[leg],u] for u in mid] for leg in range(2)]
            norm = lambda x:sum(v*v for v in x)**.5
            rel = [norm([x-y for x,y in zip(full,rep)])/norm(full) for full,rep in zip(L,R)]
            angle = Z/(norm(L[0])*norm(L[1]))
            assert 0 < angle <= 1+1e-12
            assert float(D) <= (sum(rel)+rel[0]*rel[1])/angle+1e-12
            for threshold in (1,3,7,13,51):
                ahead = sum(Q(y,Z) for y,q in zip(dens,rank) if Q(y,Z)>threshold*Q(q,sum(rank)))
                assert ahead <= min(1,D)+Q(4,threshold)
                costs += 1
            for u,v,f in product(mid,mid,endpoint):
                swapped = Q(local[side,w,e,u]*local[side,w,f,v],
                            local[side,w,e,v]*local[side,w,f,u])
                assert swapped == Q(raw(K,side,w,e,u)*raw(K,side,w,f,v),
                                    raw(K,side,w,e,v)*raw(K,side,w,f,u))
                gaps += 1
    print("CX88–99: %d conditional bridge entries, %d rank envelopes, %d internal swaps" %
          (cases,costs,gaps))



def gf2_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            j = row.bit_length()-1
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    return len(pivots)


def local_center_classes():
    # Build the actual elementary plaquettes of the two vertical collars,
    # adding either no horizontal crosspiece, the middle alone, or both ends.
    checks = 0
    for diameter, height, pad, y, z in ((4,4,1,3,3),(3,6,2,3,4),(6,4,2,5,5)):
        for bridges, cycles, components in (((),4,2),((height//2,),2,1),((0,height),3,1)):
            vertices = set()
            for t,x in product(range(height+1),range(-pad,diameter+pad+1)):
                if x<=0 or x>=diameter or t in bridges:
                    for a,b in product(range(y),range(z)):
                        vertices.add((t,x,a,b))
            def forward(p,d):
                v = list(p)
                v[d] += 1
                if d==2:
                    v[d] %= y
                if d==3:
                    v[d] %= z
                return tuple(v)
            edges = {}
            for p,d in product(sorted(vertices),range(4)):
                if forward(p,d) in vertices:
                    edges[p,d] = len(edges)
            faces = []
            for p in vertices:
                for d,e in combinations(range(4),2):
                    ring = ((p,d),(forward(p,d),e),(p,e),(forward(p,e),d))
                    if all(edge in edges for edge in ring):
                        faces.append(sum(1<<edges[edge] for edge in ring))
            gauge = {p:0 for p in vertices}
            for (p,d),j in edges.items():
                gauge[p] |= 1<<j
                gauge[forward(p,d)] |= 1<<j
            rank_g = gf2_rank(gauge.values())
            assert len(vertices)-rank_g == components
            assert len(edges)-gf2_rank(faces)-rank_g == cycles
            if len(bridges)==1:
                # For fixed wall values, the two constant center signs have
                # one global redundancy. It gives at most one extra bit.
                mask = 0
                for (p,d),j in edges.items():
                    if p[1] <= 0 and forward(p,d)[1] <= 0:
                        mask |= 1<<j
                    if p[1] >= diameter and forward(p,d)[1] >= diameter:
                        mask |= 1<<j
                active_gauge = [v for p,v in gauge.items() if 0<p[1]<diameter]
                remaining = len(edges)-gf2_rank(
                    faces+[1<<i for i in range(len(edges)) if (1<<i)&mask])-gf2_rank(active_gauge)
                assert remaining == 1
            checks += 1
    print("CX102–103: %d exact center quotients, 3 fixed-wall residual signs" % checks)


def orbit_likelihoods():
    # Eight choices of hidden wall/endpoint classes. The likelihood
    # loss is bounded by the mass of the sampled refinement, even for
    # correlated, nonuniform weights.
    count = 0
    for _ in range(4):
        rows = list(product(range(2),range(3),range(2),range(2),range(4),range(3)))
        masses = {x:random.randrange(1,101) for x in rows}
        marginal = {}
        def prob(cols,x):
            if cols not in marginal:
                tab = Counter()
                for p,wt in masses.items():
                    tab[tuple(p[j] for j in cols)] += wt
                marginal[cols] = tab
            return marginal[cols][tuple(x[j] for j in cols)]
        def ratio(A,B,x):
            return Q(prob(A+B,x),prob(B,x))
        # B=(B0, hidden bit), M=(M0, hidden class), E=(E0, hidden class).
        B0,B = (0,), (0,2)
        E0,E = (1,), (1,4)
        M0,M = (5,), (5,3)
        for x in rows:
            raw = ratio(M,B+E,x)/ratio(M,B,x)
            ring = ratio(M0,B0+E0,x)/ratio(M0,B0,x)
            mid = ratio((3,),B+E+M0,x)/ratio((3,),B+M0,x)
            high = ratio(M0,B+E,x)/ratio(M0,B0+E0,x)
            low = ratio(M0,B,x)/ratio(M0,B0,x)
            assert raw == ring*mid*high/low
            assert high*ratio((2,4),B0+E0,x)<=1
            assert mid*ratio((3,),B+M0,x)<=1
            count += 1
    print("CX104–105: %d exact orbit refinement identities" % count)


if __name__ == "__main__":
    geometry()
    heat()
    anti_difference()
    midpoint()
    window_and_interpolation()
    labels()
    two_lists()
    omitted_pairs()
    variable_periods()
    diagonal_continuation()
    two_plane_parity()
    two_plane_spectra()
    half_circle()
    one_gap_obstruction()
    half_bridge_contraction()
    slit_bound()
    central_stride()
    common_lists()
    information_ratios()
    true_tubes()
    local_center_classes()
    orbit_likelihoods()
