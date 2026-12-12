"""Offline finite checks for innovations65. Uses only the Python standard library."""

from fractions import Fraction
from itertools import product
from math import cos, exp, fsum, log, pi, sin, sqrt, tanh
from random import Random


def near(x, y, tol=2e-10):
    assert abs(x-y) < tol * (1 + abs(x) + abs(y)), (x, y)


def simpson_weight(i, n):
    return 1 if i == 0 or i == n else 2 if i % 2 == 0 else 4


def finite_filter():
    # Two spins, original weight exp(beta*x*y), sign orbit O=|x+y|.
    beta = 0.83
    rho = tanh(beta)
    p = (1+rho)/2
    n, m = 100, 540
    dt = beta/n
    dy = 24/m
    int_trace = int_h = int_cov = 0.0
    records = []
    for i in range(n+1):
        s = i*dt
        values = [0.0]*8
        for j in range(m+1):
            y = -12+j*dy
            # Observation normalized to sqrt(s) W + N(0,1).
            scale = sqrt(s)
            plus = (p/2)*exp(2*scale*y-2*s)
            minus = (p/2)*exp(-2*scale*y-2*s)
            same = plus+minus
            den = same+1-p
            w = simpson_weight(j, m)*dy/3 * exp(-y*y/2)/sqrt(2*pi)*den
            posterior = same/den
            other = (1-p)/den
            orbit_mean = 2*(plus-minus)/same
            trace = posterior*other*orbit_mean**2
            mutual = posterior*log(posterior/p)+other*log(other/(1-p))
            h_var = posterior*other
            h_cov_sq = (posterior*other*orbit_mean)**2
            var_w = 4*posterior-(posterior*orbit_mean)**2
            assert h_cov_sq <= h_var*trace+1e-13
            # U=x, V=y_spin. At s=beta their conditional means agree.
            mean_spin = (plus-minus)/den
            vals = (1, trace, mutual, h_var, h_cov_sq, var_w/4,
                    mean_spin*mean_spin, var_w*var_w/4)
            for k, v in enumerate(vals):
                values[k] += w*v
            if i == n:
                near((plus/den)*(minus/den), (other/2)**2)
                records.append((w, trace))
        near(values[0], 1)
        c = simpson_weight(i, n)*dt/3
        int_trace += c*values[1]
        int_h += c*values[4]
        int_cov += c*values[7]
    near(int_trace, 2*values[2], 4e-7)
    near(p*(1-p)-values[3], int_h, 4e-7)
    near(values[6], rho)
    near(values[5]/p, (1-rho)/(1+rho))
    near(p-values[5], int_cov, 4e-7)
    # The average of the highest delta mass agrees with the hinge formula.
    delta = 0.037
    rem = delta
    estimated = 0
    for mass, z in sorted(records, key=lambda record: -record[1]):
        take = min(rem, mass)
        estimated += take*z
        rem -= take
        if rem <= 0:
            threshold = z
            break
    near(estimated, delta*threshold + fsum(w*max(z-threshold, 0)
                                                 for w, z in records))
    print("A3-A8 C1", "active integral", round(int_trace, 10),
          "retained ratio", round(values[5]/p, 10))


def comparison():
    # Deterministic variance of a Gaussian signal, rank-one slow direction.
    for mass in (0.00025, 0.1, 1.8):
        for a in (0.01, 0.125, 0.25):
            beta = 1.2
            rho = exp(-mass*a)
            var = 2*rho/(beta*(1-rho))
            r = 1/(1+beta*var)
            near((1-r)/(1+r), rho)
            upper = 1.0
            for j in range(1, 6):
                upper *= ((1-r)/(1+r))**2
                near(upper, exp(-2*mass*a*j))
    # Rare Bernoulli witness in LIMITS.
    amplitude = 20
    p = amplitude**-4
    bound = p*amplitude**2/0.1
    err = exp(-amplitude**2/8)/(p*(1-p))
    assert bound < 0.026 and err < 1e-15
    # PSD upper estimators. W conditioned on p has two possible values.
    samples = [(0.1, 0, -2.), (0.2, 0, 0.), (0.3, 1, 3.), (0.4, 1, 2.)]
    avg = sum(v*w for w, p, v in samples)
    means = [sum(w*v for w, p, v in samples if p == i) /
             sum(w for w, p, v in samples if p == i) for i in (0, 1)]
    true = sum(w*(means[p]-avg)**2 for w, p, v in samples)
    for q in (-0.5, avg, 0.8):
        for steps in range(6):
            vals = [(w, (means[p]+0.5**steps*(v-means[p])-q)**2)
                    for w, p, v in samples]
            raw = sum(w*v for w, v in vals)
            for threshold in (0., 0.2, 1., 3., 6.):
                previous = float("inf")
                for outer in range(7):
                    estimate = sum(w*max(0., raw+0.75**outer*(v-raw)-threshold)
                                   for w, v in vals)
                    assert max(0., true-threshold) <= estimate+1e-13
                    assert estimate <= previous+1e-13
                    previous = estimate
    print("F1-F6", "rare upper tail cost", round(bound, 6),
          "actual retained fraction at most", format(err, ".6g"))


def matrix_product(a, b):
    return [[sum(u*v for u, v in zip(row, col))
             for col in zip(*b)] for row in a]


def mutual_conditioned(rows):
    def masses(transform):
        ans = {}
        for w, c, x, y in rows:
            key = transform(c, x, y)
            ans[key] = ans.get(key, 0)+w
        return ans
    p_c = masses(lambda c, x, y: c)
    p_x = masses(lambda c, x, y: (c, x))
    p_y = masses(lambda c, x, y: (c, y))
    p = masses(lambda c, x, y: (c, x, y))
    return fsum(v*log(v*p_c[c]/(p_x[c, x]*p_y[c, y]))
                for (c, x, y), v in p.items())


def true_bridge():
    # Nonuniform diagonal, positive definite symmetric stochastic T.
    size = 3
    states = range(size)
    transition = [[.75, .15, .1], [.15, .65, .2], [.1, .2, .7]]
    R, L = 18, 9
    h = 2
    kernels = [[[int(i == j) for j in states] for i in states]]
    for t in range(2*R):
        kernels.append(matrix_product(kernels[-1], transition))

    def trace(t):
        return sum(kernels[t][i][i] for i in states)

    z_r = trace(R)
    pi_r = [kernels[R][i][i]/z_r for i in states]

    def entropy(t):
        return sum(kernels[t][i][j]*kernels[R-t][j][i]/z_r *
                   log(kernels[t][i][j]/sqrt(pi_r[i]*pi_r[j]))
                   for i, j in product(states, repeat=2))

    def path(positions, lengths):
        assert sum(lengths) == R
        w = 1/z_r
        for x, y, d in zip(positions, positions[1:]+positions[:1], lengths):
            w *= kernels[d][x][y]
        return w

    # l,b,a,c,m,L all kept separate.
    rows = []
    for t0, x, z, zp, y, t1 in product(states, repeat=6):
        w = path((t0, x, z, zp, y, t1), (2, 2, 1, 2, 2, 9))
        rows.append((w, (t0, t1), (x, y), (z, zp)))
    near(sum(w for w, *_ in rows), 1)
    info = mutual_conditioned(rows)
    near(info, 2*entropy(2)+entropy(9)-entropy(5)-2*entropy(4))
    assert info < 4*(log(trace(4))-log(trace(18)))
    num = 0
    for d in range(1, R-1):
        rows = []
        for g, x, y, j in product(states, repeat=4):
            if d+2 == R and g != j:
                continue
            w = path((g, x, y, j), (1, d, 1, R-d-2))
            rows.append((w, (g, j), x, y))
        near(mutual_conditioned(rows), entropy(d)+entropy(d+2)-2*entropy(d+1))
        num += 1

    # U sees both endpoints of its own unit band.
    def probe(i, j):
        return [[0.25, -0.2, 1], [0.35, -0.5, -1.], [-0.75, 0.6, 0]][i][j]

    def f(t, z, x):
        return sum(kernels[1][z][i]*kernels[1][i][j]*probe(i, j) *
                   kernels[t-h][j][x] for i, j in product(states, repeat=2)
                   ) / kernels[t][z][x]

    for t in range(h+1, L):
        arm = 0
        diff = 0
        for z, x, y, a in product(states, repeat=4):
            w = path((z, x, a, y), (t, L-t, L-t, t))
            arm += w*(f(t, z, x)-f(L, z, a))**2
            diff += w*(f(t, z, x)-f(t, z, y))**2/2
        near(arm, diff)
        # Scalar data processing, C5.
        assert arm/2 <= entropy(t-h)+entropy(L)-entropy(t)-entropy(L-h)+1e-12
        for lam in (0.2, 1., trace(R)/trace(2*t)):
            def norm(b):
                u = R-2*t
                d = sqrt(fsum((kernels[u+b][i][j]-lam*kernels[b][i][j])**2
                              for i, j in product(states, repeat=2)))
                near(d*d, trace(2*u+2*b)-2*lam*trace(u+2*b)+lam**2*trace(2*b))
                return d
            bound = (sqrt(trace(2*t))*norm(t)+sqrt(trace(2*t+2*h))*norm(t-h))/z_r
            assert arm <= bound+1e-13
        time = 2*(t-h)
        J = log(trace(time)*trace(2*R-time)/z_r**2)
        assert arm <= 2*exp(J/2)*sqrt(2*(exp(J)-1))
    print("B2 C2-C5 G1-G3", "joint information", round(info, 11),
          "discrete curvatures", num)


def rare_colors():
    R, L, u, v = 4., 2., 0.75, 1.25
    results = []
    for k in (10, 22, 36):
        n = 2**k

        def diag(t):
            return exp(-t)+(1-exp(-t))/n

        def off(t):
            return (1-exp(-t))/n

        def trace(t):
            return 1+(n-1)*exp(-t)

        prob_same = n*diag(L)**2/trace(R)
        p = (n-1)*off(u)*diag(v-u)*off(L-v)/diag(L)
        q = (n-1)*off(u)*off(L-u)*off(v)*off(L-v)/diag(L)**2
        copies = int(n/sqrt(log(n)))
        info = copies*prob_same*(p*log(p/q)-p)
        cost = copies*log(trace(R-1)*trace(R+1)/trace(R)**2)
        results.append((info, cost))
    assert results[-1][0] > 2*results[0][0] and results[-1][1] < results[0][1]
    print("rare colors", [(round(a, 5), round(b, 5)) for a, b in results])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def scale(s, a):
    return tuple(s*x for x in a)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def unit(a):
    return scale(1/sqrt(dot(a, a)), a)


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0*b0-a1*b1-a2*b2-a3*b3,
            a1*b0+a0*b1+a2*b3-a3*b2,
            a2*b0+a0*b2+a3*b1-a1*b3,
            a3*b0+a0*b3+a1*b2-a2*b1)


def inverse(a):
    return (a[0], -a[1], -a[2], -a[3])


def rotate(q, a):
    return mul(mul(q, a), inverse(q))


def local_frames():
    rng = Random(20261212)

    def quat():
        return unit(tuple(rng.gauss(0, 1) for i in range(4)))

    def frame(a, b):
        i = unit(a[1:])
        j = unit(add(b[1:], scale(-dot(i, b[1:]), i)))
        return (i, j, cross(i, j))

    count = 0
    for _ in range(300):
        p, q, r, s, u = [quat() for k in range(5)]
        basis = frame(p, q)
        dst = frame(r, s)
        table = [p, q, mul(p, q)]
        # Obtain row coordinates solely from the three local real traces.
        pp = sqrt(1-p[0]**2)
        qq = (p[0]*q[0]-table[2][0])/pp
        qr = sqrt(1-q[0]**2-qq**2)
        rows = ((pp, 0., 0.), (qq, qr, 0.),
                (p[0]*qq+q[0]*pp, p[0]*qr, pp*qr))
        images = []
        for col in (r, s):
            row_values = []
            for a, row in zip(table, rows):
                trace = mul(mul(mul(a, u), col), inverse(u))[0]
                k = len(row_values)
                value = (a[0]*col[0]-trace-dot(row, row_values))/row[k]
                row_values.append(value)
            images.append((col[0], *row_values))
        observed = frame(*images)
        for j in range(3):
            exact = rotate(u, (0., *dst[j]))[1:]
            for i in range(3):
                near(observed[j][i], dot(exact, basis[i]), 3e-9)
                count += 1
        a, b = quat(), quat()
        near(dot(add(a, b), add(a, b)), 2+2*mul(a, inverse(b))[0])
    print("local quaternion frame entries", count)


def mod_two_dimension(periodic):
    # Boundary of the 4-box or the 3-torus. Rank of the face-edge matrix.
    dim = 3 if periodic else 4
    n = 3
    grid = range(n) if periodic else range(n+1)
    vertices = {x for x in product(grid, repeat=dim)
                if periodic or 0 in x or n in x}

    def shift(x, i):
        t = list(x)
        t[i] += 1
        if periodic:
            t[i] %= n
        return tuple(t)

    edges = {(x, i): 0 for x in vertices for i in range(dim)
             if shift(x, i) in vertices}
    for k, pair in enumerate(edges):
        edges[pair] = k
    pivots = {}
    for x in vertices:
        for i in range(dim):
            for j in range(i):
                cells = ((x, i), (x, j), (shift(x, i), j), (shift(x, j), i))
                if not all(c in edges for c in cells):
                    continue
                mask = sum(1 << edges[c] for c in cells)
                while mask:
                    idx = mask.bit_length()-1
                    if idx not in pivots:
                        pivots[idx] = mask
                        break
                    mask ^= pivots[idx]
    return len(edges)-len(pivots)-len(vertices)+1


def cluster_expansion():
    # Finite quaternion subgroup integrals. Three parallel edges,
    # the first retained and the two others marked by joint activity.
    group = [tuple(s*int(i == j) for i in range(4))
             for j in range(4) for s in (1, -1)]
    y = [(.3, -.4, .2, .1), (.2, .05, -.1, .3), (.11, .17, -.23, -.2)]
    flat = (2., 0., 0., 0.)
    c = [exp(-6*sqrt(dot(z, z))) for z in y]
    assert max(abs(sum(rotate(k, (0., .4, .3, -.2))[j] for k in group))
               for j in range(4)) < 1e-12

    def eval_pair(angle):
        w = [(1+cos((j+1)*angle), *(sin((j+1)*angle)*int(i == j)
                                         for i in range(3))) for j in range(3)]

        def prepare(ws):
            hist = []
            expectation = [0.]*4
            total = 0
            for k, z in product(group, repeat=2):
                paths = [mul(mul(k, f), inverse(z)) for f in ws]
                factors = [exp(dot(yy, t)) for yy, t in zip(y, paths)]
                hist.append((paths[0], factors))
                weight = factors[0]*factors[1]*factors[2]
                total += weight
                expectation = add(expectation, scale(weight, paths[0]))
            return hist, scale(1/total, expectation)

        a, up = prepare(w)
        b, low = prepare([flat]*3)
        masses = [0.]*4
        expected = [[0.]*4 for _ in range(4)]
        for (p, a_w), (q, b_w) in product(a, b):
            full = [x*t for x, t in zip(a_w, b_w)]
            diff = add(p, scale(-1, q))
            g, h = full[1]-c[1], full[2]-c[2]
            assert g >= 0 and h >= 0
            for mask, prob in enumerate((c[1]*c[2], g*c[2], c[1]*h, g*h)):
                mass = full[0]*prob
                masses[mask] += mass
                for j in range(4):
                    expected[mask][j] += mass*diff[j]
        for j in range(4):
            near(sum(row[j] for row in expected)/sum(masses), up[j]-low[j])
        return [scale(1/m, e) for m, e in zip(masses, expected)]

    zero = eval_pair(0.)
    pos = eval_pair(0.0005)
    neg = eval_pair(-0.0005)
    double = eval_pair(0.001)
    for mask in range(4):
        for j in range(4):
            near(zero[mask][j], 0)
            near(pos[mask][j], neg[mask][j], 1e-9)
            near(double[mask][j], 4*pos[mask][j], 3e-9)
    assert max(abs(z) for x in pos for z in x) > 1e-9
    print("D2-D8", "active branches", len(pos), "finite pair states", len(group)**4)


def single_edge():
    # Haar S^3 mean in a one-dimensional tilt. The cos(theta)
    # coordinate has density 2/pi sin(theta)^2 dtheta.
    def haar_mean(x):
        grid = [pi*i/240 for i in range(1, 240)]
        density = [sin(v)**2*exp(x*cos(v)) for v in grid]
        return sum(a*cos(t) for a, t in zip(density, grid))/sum(density)

    def scalar(r, t):
        norm = sqrt(2+2*cos(t))
        return norm*haar_mean(r*norm)

    for r in (.025, .05, .1):
        t = .002
        curvature = 2*(scalar(r, t)-scalar(r, 0))/t**2/r
        assert -.51 < curvature < -.48
    # The U(1) path response is a product under its three independent ratios.
    roots = [complex(cos(2*pi*i/17), sin(2*pi*i/17)) for i in range(17)]
    scales = [1.1, 1.3, 1.8]
    ratio = 1.
    for b in scales:
        ratio *= sum(z.real*exp(b*z.real) for z in roots)/sum(exp(b*z.real) for z in roots)
    total, num = 0., 0j
    for u, v, w in product(roots, repeat=3):
        density = exp(sum(b*z.real for b, z in zip(scales, (u, v, w))))
        total += density
        num += density*u*v*w
    near(num.real/total, ratio)
    near(num.imag, 0., 4e-9)
    print("E1 E4", "last normalized curvature", round(curvature, 8),
          "three-edge circular response", round(ratio, 8))


def bridge_coefficients():
    # Each row gives the integer table in BRIDGE. The comparison is rational.
    def bound(den, offsets, weights):
        n = len(weights)
        q = Fraction
        x = y = q(0)
        assert n == len(offsets)
        for i in range(n):
            d = q(offsets[i], den)
            w = q(n*weights[i], sum(weights))
            t = q(2*i+1, 4*n)
            t2 = t**2+q(1, 48*n**2)
            left = t2+(t-t2)*d
            right = 1-2*t+t2+(t-t2)/d
            x += w*w*(left+right)/n
            y += 16*w*w*left*right/(left+right)/n
        return x, y

    original = bound(100, [14, 14, 14, 16, 19, 31], [1]*6)
    improved = bound(1000,
        [318, 320, 322, 325, 328, 331, 335, 340, 345, 351, 357, 365,
         374, 385, 398, 414, 433, 458, 489, 529, 584, 659, 765, 911],
        [957, 878, 810, 750, 697, 650, 608, 570, 537, 507, 479, 455,
         433, 413, 395, 379, 364, 351, 340, 330, 322, 316, 311, 309])
    assert original[0] < Fraction(16246, 10000)
    assert original[1] < Fraction(16229, 10000)
    assert improved[0] < Fraction(126472, 100000)
    assert improved[1] < Fraction(126483, 100000)
    print("H2-H3", "unit and weighted",
          tuple(round(float(v), 12) for v in original+improved))


def sparse_moments():
    beta, theta = 1.3, 0.25
    small, full = exp(-2*theta*beta), exp(-2*beta)
    ratio = (1+small)/(1+full)
    assert (1-small) <= ratio*(1-full)
    spins = list(product((0, 1), repeat=2))
    magnetic = [1.0, .8, .7, .96]
    kernels = []
    for mask in range(4):
        kernel = []
        for i, x in enumerate(spins):
            row = []
            for j, y in enumerate(spins):
                val = magnetic[i]*magnetic[j]
                for k in range(2):
                    if x[k] != y[k]:
                        val *= small if mask & (1 << k) else full
                row.append(val)
            kernel.append(row)
        kernels.append(kernel)

    def matrix_trace(block):
        out = kernels[block[0]]
        for i in block[1:]:
            out = matrix_product(out, kernels[i])
        return sum(out[k][k] for k in range(4))

    assert matrix_product(kernels[1], kernels[2]) != matrix_product(kernels[2], kernels[1])
    base = matrix_trace([0]*4)
    count = 0
    for block in product(range(4), repeat=4):
        cost = sum(bin(v).count("1") for v in block)
        assert matrix_trace(block) <= base*ratio**cost+1e-11
        count += 1
    # Deterministic conversion of order statistics in J3.
    for n in (2, 7, 113, 1013):
        for u in (.5, 10., 100.):
            total = sum((log(2*n/j)+2+u/j)**2 for j in range(1, n+1))
            assert total < 40*n+4*u*u
    print("J1-J3", "noncommuting pressure blocks", count)


def main():
    finite_filter()
    comparison()
    true_bridge()
    rare_colors()
    local_frames()
    dims = mod_two_dimension(False), mod_two_dimension(True)
    assert dims == (0, 3)
    print("mod-two H1", dims)
    cluster_expansion()
    single_edge()
    bridge_coefficients()
    sparse_moments()


if __name__ == "__main__":
    main()
