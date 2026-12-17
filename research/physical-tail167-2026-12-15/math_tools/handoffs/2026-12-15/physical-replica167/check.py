"""RP167. Standalone checks. No network, no writes, no data imports."""

from fractions import Fraction as Q
from itertools import product
from math import comb, cos, exp, expm1, fsum, isclose, log, log1p, pi, sqrt
from random import Random


def close(x, y, tol=3e-10):
    assert isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y, tol)


def trans(a):
    return list(zip(*a))


def dot(x, y):
    return sum(u * v for u, v in zip(x, y))


def matmul(a, b):
    bt = trans(b)
    return [[dot(x, y) for y in bt] for x in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def power(a, k):
    b = identity(len(a))
    while k:
        if k & 1:
            b = matmul(b, a)
        a = matmul(a, a)
        k //= 2
    return b


def f(x):
    return x * x / (1 + sqrt(max(0.0, 1 - x * x)))


def entropy(x):
    if abs(x) >= 1:
        return log(2)
    return ((1 + x) * log1p(x) + (1 - x) * log1p(-x)) / 2


def scalar_checks():
    # The Jensen gap, including zeros, very unbalanced mixtures and x = y.
    def phi(x):
        return x * log(x) if x else 0

    count = 0
    for i, j in product(range(-20, 21), repeat=2):
        u, v = Q(i, 20), Q(j, 20)
        assert (u - v)**2 <= 2 * (1 - u * v) * (u**2 + v**2)
        x, y = abs(float(u)), abs(float(v))
        for s in (0, 1e-12, .003, .1, .5, .9, .999, 1):
            gap = s * phi(x*x) + (1-s)*phi(y*y) - phi(s*x*x + (1-s)*y*y)
            assert -1e-14 <= gap <= 9 * sqrt(s * (1-s)) * (x-y)**2 + 1e-14
            count += 1
        assert .5 * x*x <= f(x) + 1e-15 <= .5 * (x*x + x**4) + 2e-15
        for l in (-12, -1.2, -.5, 0., .3, 9):
            assert float(u)*l + 1 - sqrt(1 + l*l) <= f(x) + 1e-14
    print("RP4, RP8, RP9, RP35   scalar mixtures", count)


def dense_checks():
    # Integer symmetric diagonally dominant matrices with known Perron root.
    rng = Random(167)
    cases = terms = 0
    for n, rep in product(range(2, 5), range(3)):
        t = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i):
                t[i][j] = t[j][i] = rng.randrange(1, 9)
        root = (rep + 3) * max(map(sum, t))
        for i in range(n):
            t[i][i] = root - sum(t[i])
        for a, d in ((1, 1), (1, 2), (1, 3), (2, 7), (1, 32)):
            A, B = power(t, a), power(t, d)
            ZA = trace(matmul(A, A))
            ZB = trace(matmul(B, B))
            P = ZA * ZB
            AB = matmul(A, B)
            H = 1 - Q(trace(AB)**2, P)
            rho = Q(trace(matmul(AB, AB)), P)
            p, q = Q(root**(2*a), ZA), Q(root**(2*d), ZB)
            v = M = v2 = D = Q(0)
            w = info = peak = bath = 0.
            direct = [0] * 4
            for i, j, k, l in product(range(n), repeat=4):
                F = A[i][k] * B[j][l]
                G = B[i][k] * A[j][l]
                U = A[i][l] * B[j][k]
                V = B[i][l] * A[j][k]
                S = F*F + G*G + U*U + V*V
                R = F*F - G*G + U*U - V*V
                C = F*F + G*G - U*U - V*V
                v += Q(R**2, 4*P*S)
                v2 += Q((F*F-G*G)**2, 2*P*S)
                M += Q((F*F-G*G)**2, 2*P*(F*F+G*G))
                D += Q((F-G)**2*(U+V), P*(F+G))
                w += S/(4*P) * f(R/S)
                info += S/(4*P) * entropy(R/S)
                peak += (F*F+G*G)/(2*P)*entropy((F*F-G*G)/(F*F+G*G))
                bath += sqrt(1 - (C/S)**2) * S/(4*P)
                for k0, z in enumerate((F*G, F*U, F*V, G*V)):
                    direct[k0] += z
                terms += 1
            assert v == v2 and H <= M <= 2*H
            assert direct[0] == (1-H)*P and direct[1:] == [rho*P]*3
            assert 0 <= M - v <= 2*D
            if H:
                assert v >= H / (1 + D/(2*H))**2
            else:
                assert M == D == 0
            tol = 2e-12
            assert float(v)/2 - tol <= w <= float(H) + tol
            assert float(v)/2 - tol <= info <= log(2)*float(v) + tol
            assert -tol <= peak-info <= 9*sqrt(2)*float(D) + tol
            assert -tol <= float(H)-w <= 2*sqrt(2)*float(D) + tol
            assert -tol <= bath-float(rho) <= sqrt(2)*float(D) + tol
            if d >= 3*a:
                assert max(0, D/(8*H) - 6*p)**2 <= p*q
                assert H/841 <= v
                assert float(H/rho)/3364 <= w/bath + tol <= float(H/rho)+2*tol
            if a < d < 3*a:
                alpha = (d/a - 1)/2
                assert float(D) <= 8*((4+2/alpha)*float(p)+sqrt(float(p*q)))*float(H)
            cases += 1
    print("RP2–12  exact transfer cases, wall assignments", cases, terms)


def walsh(bits, gaps, t):
    # Heat kernel on a product of independent two-point spaces, counting measure.
    n = len(bits)
    out = []
    for x in bits:
        row = []
        for y in bits:
            val = 1 / n
            slope = 0.
            for j, g in enumerate(gaps):
                d = x[j]*y[j]*exp(-t*g)
                slope -= g*d/(1+d)
                val *= 1+d
            row.append((val, slope))
        out.append(row)
    return out


def binary_loss(eps, d):
    A = lambda x, y: (1 + eps*x*y)/(2*sqrt(1+eps**2))
    B = lambda x, y: (1 + eps**d*x*y)/(2*sqrt(1+eps**(2*d)))
    w = 0.
    for i, j, k, l in product((-1, 1), repeat=4):
        R, S = 0., 0.
        for x, xx, sign in ((i, j, 1), (j, i, -1)):
            for y, yy in ((k, l), (l, k)):
                v = (A(x, y)*B(xx, yy))**2
                R += sign*v
                S += v
        w += S/4 * f(R/S)
    H = (eps-eps**d)**2 / ((1+eps**2)*(1+eps**(2*d)))
    return H-w


def thermal(gaps, t):
    z = mu = var = 0.
    for g in gaps:
        y = exp(-g*t)
        z += log1p(y)
        mu -= g*y/(1+y)
        var += g*g*y/(1+y)**2
    return z, mu, var


def local_checks():
    for d in (3, 32):
        prev = 1.
        for n in (16, 64, 256, 4096, 65536):
            scaled = binary_loss(1/sqrt(n), d)*n
            assert abs(scaled-.5) < prev
            prev = abs(scaled-.5)
        close(scaled, .5, 6e-5)

    records = 0
    for gaps in ((.42,), (1.9,), (.32, 2.1), (1.4, 4.2)):
        bits = list(product((-1, 1), repeat=len(gaps)))
        n = len(bits)
        for t in (.625, .75, 1.):
            z, mu, var = thermal(gaps, t)
            z2, mu2, var2 = thermal(gaps, 2*t)
            X = exp(2*z-z2)
            K = walsh(bits, gaps, t/2)
            A = [[x[0]/exp(z/2) for x in row] for row in K]
            h = [[x[1]-mu for x in row] for row in K]
            states = list(product(range(n), repeat=4))
            D = V0 = L = 0.
            for i, j, k, l in states:
                F, U = A[i][k]*A[j][l], A[i][l]*A[j][k]
                g1, g2 = h[i][k]-h[j][l], h[i][l]-h[j][k]
                D += F*F*g1*g1
                L += F*U*g1*g1
                V0 += (F*F*g1 + U*U*g2)**2 / (2*(F*F+U*U))
            close(D, 2*var)
            assert D - L/2 <= V0 + 1e-10
            assert D/(1+L/D)**2 <= V0 + 1e-10
            d = (t-.5)/4
            bound = (thermal(gaps, t-2*d)[0] + thermal(gaps, 3*t)[0] -
                     2*z2 + 2*d*mu2)/(2*d*d)
            assert L <= 4/X * (var2+(mu2-mu)**2+bound) + 1e-10
            for ksize in (32, 128, 512, 2048, 8192):
                delta = 4/ksize
                B_raw = walsh(bits, gaps, t/2+delta/2)
                zplus = thermal(gaps, t+delta)[0]
                mid = thermal(gaps, t+delta/2)[0]
                B = [[x[0]/exp(zplus/2) for x in row] for row in B_raw]
                q = [[2/delta*(B_raw[i][j][0]/K[i][j][0]*exp(z-mid)-1)
                      for j in range(n)] for i in range(n)]
                eh = sum(A[i][j]**2*q[i][j] for i, j in product(range(n), repeat=2))
                eh2 = sum(A[i][j]**2*q[i][j]**2 for i, j in product(range(n), repeat=2))
                close(eh, 0, 5e-11)
                close(eh2, 4/delta**2*expm1(z+zplus-2*mid), 3e-8)
                H = -expm1(2*mid-z-zplus)
                v = w = I = M = fourth = bstar = 0.
                for i, j, k, l in states:
                    F, G = A[i][k]*B[j][l], B[i][k]*A[j][l]
                    U, W = A[i][l]*B[j][k], B[i][l]*A[j][k]
                    m, u = F*F+G*G, U*U+W*W
                    r = (F*F-G*G+U*U-W*W)/(m+u)
                    v += (m+u)/4 * r*r
                    w += (m+u)/4 * f(r)
                    I += (m+u)/4 * entropy(r)
                    M += (F*F-G*G)**2/(2*m)
                    fourth += ((F*F-G*G)/m)**4 * m/2
                    bstar += sqrt(m*u)/2
                assert fourth/delta**4 < 100.
                assert max(abs(4*H/delta**2-var), abs(2*M/delta**2-var),
                           abs(4*v/delta**2-V0), abs(8*w/delta**2-V0),
                           abs(8*I/delta**2-V0), abs(bstar-1/X)) < 8*delta
                records += 1
    print("RP14–20, RP35  increment tests and sharp block loss", records)


def base_spectrum(energy, t):
    # Energy and multiplicity. Accumulate variances around the mean.
    z = fsum(m*exp(-t*e) for e, m in energy)
    probs = [(e, m*exp(-t*e)/z) for e, m in energy]
    mu = fsum(p*e for e, p in probs)
    return log(z), -mu, fsum(p*(e-mu)**2 for e, p in probs)


def spike_checks():
    rng = Random(892)
    models = [[(0, 1), (peak, 2**p)] for peak in (7, 15, 27, 60, 125)
              for p in (3, 9, 22, 48, 100)]
    for _ in range(32):
        models.append([(0, 1)] + [(rng.random()*24+.001, 1 << rng.randrange(32))
                                  for _ in range(5)])
    for E in models:
        table = lambda x: base_spectrum(E, x)
        z = lambda x: table(x)[0]
        X = lambda x: exp(2*z(x)-z(2*x))
        F = lambda x: X(x)*table(x)[2]
        samples = [(.5 + j/512) for j in range(1, 257)]
        # Discrete checks at a maximum over the sampled times.
        M, t = max(((s-.5)**4*F(s), s) for s in samples)
        d = (t-.5)/4
        var = table(t)[2]
        delta = z(t)+z(3*t)-2*z(2*t)
        assert delta <= log1p(F(t)) + 2e-12
        if var > 1e-10:
            a = table(2*t)
            bracket = (a[2] + (a[1]-table(t)[1])**2
                       + (z(t-2*d)+z(3*t)-2*a[0]+2*d*a[1])/(2*d*d))
            ratio = 2*bracket/F(t)
            assert ratio <= 68+68/sqrt(M) + 1e-6, (M, ratio)
        c = z(1)-z(2)
        assert exp(c)*c*c <= F(1)*(1+5e-10) + 1e-10
        V = X(1)*sum(m*exp(-e-z(1))*(exp(c-e)-1)**2 for e, m in E)
        assert V <= exp(2*c)*F(1)*(1+5e-10) + 1e-10
        J2 = z(1)+z(32)-2*z(16.5)
        # Compare TD10 in logarithms to avoid overflow in a high spike.
        if V and J2 > 1e-12:
            assert log(J2*X(1)) <= 2*log(31/2)+29*log1p(sqrt(V))+log(V)+1e-9
        assert F(1) <= 16*M + 1e-10
        assert exp(3*z(1))*(-expm1(-c)) <= X(1)**3*sqrt(F(1))*(1+1e-8)+1e-9
    print("RP21–29  spectra with narrow peaks", len(models))


def linear_solve(a, b):
    # Several right-hand sides at once, exact rational arithmetic.
    n = len(a)
    rows = [list(map(Q, aa+bb)) for aa, bb in zip(a, b)]
    for i in range(n):
        pivot = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        scale = rows[i][i]
        rows[i] = [x/scale for x in rows[i]]
        for j in range(n):
            if i != j:
                t = rows[j][i]
                rows[j] = [x-t*y for x, y in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def reversible(kernel, weights):
    assert all(sum(row) == 1 and min(row) >= 0 for row in kernel)
    for i, row in enumerate(kernel):
        assert row[i] >= Q(1, 2)
        for j in range(len(row)):
            assert weights[i]*row[j] == weights[j]*kernel[j][i]


def trace_chain_checks(ring):
    # Small discrete models, all interior links updated one at a time.
    # A cycle with four distinguished points or a path with two.
    if ring:
        perms = [list(range(6))]
        for i, j in ((2, 3), (4, 5), (0, 1), (2, 3), (4, 5)):
            q = list(perms[-1])
            q[i], q[j] = q[j], q[i]
            perms.append(q)
        labels = {0: (1, 1), 2: (1, -1), 3: (-1, 1), 5: (-1, -1)}
        links = 1
    else:
        perms = [[0, 1, 2], [1, 0, 2], [1, 2, 0]]
        labels = {0: (1,), 2: (-1,)}
        links = 2
    N = len(perms)
    D = 1 << links
    dim = N * D
    ends = [i for i in range(dim) if i//D in labels]
    inside = [i for i in range(dim) if i not in ends]
    stationary = [0]*N
    endpoints = times = 0
    test_count = 0
    values = set()
    for w in product((0, 1), repeat=len(perms[0])):
        weights = []
        for perm in perms:
            b = [w[j] for j in perm]
            for z in range(D):
                u, v = z & 1, z >> 1
                wt = (2**(int(b[0] == u)+int(b[1] == v)+int(u == v))
                      * 3**(int(b[2] == u)+int(b[0] == b[1]))
                      * (1 + b[-1] + v))
                weights.append(wt)
        for i, wt in enumerate(weights):
            stationary[i//D] += wt
        P = [[Q(0)]*dim for _ in range(dim)]
        for i, wt in enumerate(weights):
            P[i][i] += Q(1, 2)
            for b in range(links):
                j = i ^ (1 << b)
                a = Q(weights[j], 4*links*(wt+weights[j]))
                P[i][j] += a
                P[i][i] += Q(1, 4*links) - a
            for shift in (-D, D):
                j = i+shift
                if ring:
                    j %= dim
                if 0 <= j < dim:
                    a = min(Q(1), Q(weights[j], wt))/8
                    P[i][j] += a
                    P[i][i] += Q(1, 8)-a
                else:
                    P[i][i] += Q(1, 8)
        reversible(P, weights)
        sub = [[int(i == j)-P[i][j] for j in inside] for i in inside]
        rhs = [[P[i][j] for j in ends]+[Q(1)] for i in inside]
        sol = linear_solve(sub, rhs)
        extra = matmul([[P[i][j] for j in inside] for i in ends], sol)
        trace_P = [[P[i][j]+a for j, a in zip(ends, row)] for i, row in zip(ends, extra)]
        masses = [weights[i] for i in ends]
        reversible(trace_P, masses)
        durations = [1+row[-1] for row in extra]
        assert dot(masses, durations) == sum(weights)
        times += dot(masses, durations)
        endpoints += sum(masses)
        values.add(Q(sum(weights), sum(masses)))
        for c in range(len(next(iter(labels.values())))):
            signs = [labels[i//D][c] for i in ends]
            oracle = Q(dot(masses, signs), sum(masses))
            pred = signs
            single = signs
            prev = Q(1)
            for _ in range(4):
                pred = [dot(row, pred) for row in trace_P]
                assert dot(masses, pred) == oracle*sum(masses)
                sq = dot(masses, [p*p for p in pred])/sum(masses)
                for _step in range(2):
                    single = [dot(row, single) for row in trace_P]
                ac = dot(masses, [x*y for x, y in zip(signs, single)])/sum(masses)
                assert ac == sq   # RP62
                assert oracle**2 <= sq <= prev
                prev = sq
                for n, p in enumerate(pred):
                    # Exact expectation for T0 = 4 conditionally iid return signs.
                    u = (p+1)/2
                    dist = [q*u**j*(1-u)**(4-j) for j, q in enumerate((1, 4, 6, 4, 1))]
                    assert sum(dist) == 1
                    mean = [Q(j-2, 2) for j in range(5)]
                    v = dot(dist, [(4*x*x-1)/3 for x in mean])
                    assert v == p**2
                    val = sum(float(wt)*f(float(x)) for x, wt in zip(mean, dist))
                    assert val >= f(float(p)) - 1e-13
                    test_count += 1
                assert (sum(wt*f(float(p)) for wt, p in zip(masses, pred)) /
                        sum(masses) >= f(float(oracle))-1e-14)
    assert len(set(stationary)) == 1
    assert Q(times, endpoints) == Q(N, len(labels))
    assert len(values) > 1
    print("RP30–36, RP62  exact", "cycle" if ring else "path",
          "return mean", Q(times, endpoints), "conditional checks", test_count)


def shift_checks():
    cases = 0
    for d in (2, 3, 4, 5, 8, 16):
        # Continuous-time nearest-neighbour walk on a cyclic group.
        omega = [1-cos(2*pi*i/d) for i in range(d)]
        energies = [.75*w for w in omega]
        q = exp(-min(energies[1:]))
        a1 = sum(w*exp(-e) for w, e in zip(omega, energies))
        c = min(omega[1:])
        for r in (2, 3, 6, 9, 21, 40, 64):
            vals = [exp(-r*e) for e in energies]
            b = sum(vals)
            b1 = sum(exp(-(r+1)*e) for e in energies)
            a = dot(vals, omega)
            a_next = sum(w*exp(-(r+1)*e) for w, e in zip(omega, energies))
            ratio = (a_next/b1)/(a/b)
            assert (c/a1)**(1/(r-1))*q**(r/(r-1)) <= ratio+1e-13
            assert ratio <= q*b/b1+1e-13
            assert q <= (a1/c)**(1/r)*ratio**(1-1/r)+1e-13
            assert b/b1 <= (sum(exp(-e) for e in energies)/b1)**(1/r)+1e-13
            k = [fsum(exp(-r*e/2)*cos(2*pi*m*x/d)
                      for m, e in enumerate(energies))/d for x in range(d)]
            # Sum the observed posterior directly using translation invariance.
            discr = 0.
            for x, p in enumerate(k):
                v = k[(x+1) % d]
                discr += d*(p*p+v*v)/(2*b)*f((p*p-v*v)/(p*p+v*v))
            close(discr, a/b, 2e-11)
            cases += 1
    for n in (2, 50, 1000000):
        q = Q(3, 4)
        h = lambda r: 2*q**r/(n+q**r)
        assert h(7)/h(6) >= q and n*h(7) >= q**7
        assert h(7) <= 2/n
    print("RP40–46  cyclic heat kernels and hidden-rank examples", cases)


def theta(s):
    if s < 1:
        return theta(1/s)/sqrt(s)
    return 1+2*fsum(exp(-pi*s*j*j) for j in range(1, 12))


def maxwell_log(x, y, z, rho):
    # Numerical diagnostic for the two orders of limits, g = 1.
    # Finite mode cutoff, not an infinite-series certification.
    t = rho*x
    flux = 6*sum(log(theta(t*l*l/(x*y*z))) for l in (x, y, z))
    osc = -6*fsum(log1p(-exp(-2*pi*t*sqrt((i/x)**2+(j/y)**2+(k/z)**2)))
                   for i, j, k in product(range(-7, 8), repeat=3)
                   if i or j or k)
    return flux+osc


def physics_diagnostics():
    ranks = []
    for x, y in ((24, 24), (48, 48), (24, 2), (48, 2)):
        z1, z2, z3 = [maxwell_log(x, y, 1., j) for j in (1, 2, 3)]
        ranks.append(2*z1-z2)
        assert z1+z3-2*z2 > (log(64/27) if x == y else 0.)
        assert exp(-log(2)*2*pi*y/(32*x)) > .5
    close(ranks[1]-ranks[0], 3*log(2), 1e-9)
    close(ranks[3], ranks[2], 1e-9)
    # Nontrivial finite thermal table and a pinned Ising chain in a finite box.
    for g in (.12, 2., 7.):
        assert thermal([g], 1)[2] > 0.
    rng = Random(209)
    beta_weight = Q(3, 2)
    pair = [[beta_weight**(i*j) for j in (-1, 1)] for i in (-1, 1)]
    for _ in range(80):
        a = identity(2)
        for j in range(7):
            h = rng.randrange(-6, 7)
            a = matmul(a, [[beta_weight**(-h), 0], [0, beta_weight**h]])
            if j < 6:
                a = matmul(a, pair)
        assert a[0][0]*a[1][1] > a[0][1]*a[1][0]
    print("Physical diagnostics: log-rank increments", *(f"{z:.9g}" for z in
          (ranks[1]-ranks[0], ranks[3]-ranks[2])))


def random_time_checks():
    # Sample the limiting estimators by computing both matchings, not their bound.
    # Hardys integral is computed by prefix quadrature on the same mesh.
    tests = 0
    for gaps in ((.025,), (.4,), (2.,), (4.,), (15.,), (.4, 2.)):
        bits = list(product((-1, 1), repeat=len(gaps)))
        states = list(product(range(len(bits)), repeat=4))
        z1, mu1, var1 = thermal(gaps, 1)
        X1 = exp(2*z1-thermal(gaps, 2)[0])
        count = 512
        step = .5/count
        P = [0.]
        values = []
        B = []
        R = []
        hp = []
        for j in range(1, count+1):
            u = j*step
            t = .5+u
            z, mu, var = thermal(gaps, t)
            xt = exp(2*z-thermal(gaps, 2*t)[0])
            a = walsh(bits, gaps, t/2)
            A = [[x[0]*exp(-z/2) for x in row] for row in a]
            P.append(X1*u**4*var)
            B.append(1/xt)
            v = 0.
            for i, j0, k, l in states:
                F, U = A[i][k]*A[j0][l], A[i][l]*A[j0][k]
                dh = a[i][k][1]-a[j0][l][1]
                dc = a[i][l][1]-a[j0][k][1]
                v += (F*F*dh+U*U*dc)**2/(2*(F*F+U*U))
            values.append(u**4*v)
            # Left endpoints for the integral on u/2 .. u.
            mid = (j+1)//2
            q = (fsum(P[mid:j]) + (P[j//2]/2 if j % 2 else 0))/j
            hp.append(q)
            R.append(4+48/sqrt(P[j])+128*q/P[j])
        total = fsum(P)/count
        raw = fsum(values)/count
        cost = fsum(values)/fsum(B)
        assert X1*raw <= cost+1e-12
        assert fsum(hp) <= (log(2)+.01)*fsum(P)
        low = fsum(2*p/(1+r)**2 for p, r in zip(P[1:], R))/count
        assert X1*raw >= low
        assert low >= total*min(1., total)/11000
        assert X1*raw <= 2*total+1e-12
        F1 = X1*var1
        assert F1 >= mu1**2
        assert F1 <= 128*exp(1)*total*(4+sqrt(F1)+128*total)
        # Signed threshold orientation, just to either side of the true average.
        for c in (.99*cost, 1.01*cost):
            assert (fsum(v-c*b for v, b in zip(values, B)) <= 0) == (c >= cost)
        tests += count
    print("RP47–53  sampled durations", tests)


def ising_torus(space, time, weight):
    # Ferromagnetic Ising on a 2D periodic torus. Integer normalization by
    # weight**(2*space*time) is the same before and after changing the axes.
    n = 1 << space

    def rotate(i, steps):
        return ((i << steps) | (i >> (space-steps))) & (n-1)

    half = [rotate(i, space//2) for i in range(n)]
    magnetic = [space//2 - (i ^ rotate(i, 1)).bit_count() for i in range(n)]
    T = [[weight**(3*space+magnetic[i]+magnetic[j]-2*(i ^ j).bit_count())
          for j in range(n)] for i in range(n)]
    if time == 2:
        z = sum(dot(row, row) for row in T)
        z_shift = sum(dot(row, T[half[i]]) for i, row in enumerate(T))
    else:
        M = power(T, time)
        z = trace(M)
        z_shift = sum(row[half[i]] for i, row in enumerate(M))
    return z, z_shift


def block_checks():
    for weight in (2, 3, 5):
        z, shift = ising_torus(8, 2, weight)
        z0, shift0 = ising_torus(4, 4, weight)
        assert z >= z0 >= shift0 == shift > 0
        assert z - z0 == (z-shift) - (z0-shift0)
    # Abstract histories in RP57. Test the telescoping identity exactly
    # both below and at the logarithmic threshold.
    G = 7
    ncases = 0
    for exponent in (1, 2):
        prefix = Q(0)
        rank = bound = Q(5)
        for n in range(2, 514):
            w = Q(1, G*n**exponent)
            nxt = bound/(1-G*w)
            rank_next = rank/(1-G*w) if n % 23 else max(Q(1), rank*Q(9, 10))
            assert rank_next-rank <= G*rank_next*w and rank_next <= nxt
            prefix += nxt*w
            bound, rank = nxt, rank_next
            assert G*prefix == bound-5
            assert bound == (5*n if exponent == 1 else Q(10*n, n+1))
            ncases += 1

    # Test the absorption in RP55 against its pessimistic lower density.
    estimates = 0
    for A in (1., 32.):
        C = (261*(A-.25)**2+48*A*A)**2
        assert C < (2**16 if A == 1 else 2**37)
        models = [(1., 1), (.03, 5000), (2., 64), (4., 2**18),
                  (9., 2**9), (13., 2**25)]
        for e, m in models:
            ngrid = 4096
            left = absorbed = raw = 0.
            # The variance and the earlier integral are exact two-level formulas.
            for i in range(ngrid):
                u = (A-.25)*(i+.5)/ngrid
                t = u+.25
                v = m*exp(-e*t)
                v0 = m*exp(-e*(t-u/2))
                var = e*e*v/(1+v)**2
                hk = e*(v0-v)/((1+v)*(1+v0)*u)
                R = 5+48*A*A/(u*u)+8*hk/var
                lo = 2*var/(R*R)
                assert u**4*var <= C*lo/2 + u**4*hk/32 + 1e-14
                left += u**4*var
                absorbed += u**4*hk/32
                raw += lo
                estimates += 1
            assert absorbed <= .51*left and left <= C*raw
            z = lambda x: log1p(m*exp(-e*x))
            if A == 1.:
                j = (z(.5)+z(1))/2-z(.75)
                assert j <= 2**21*raw/ngrid + 1e-10
                x = exp(2*z(1)-z(2))
                y = m*exp(-e)
                p = x*raw/ngrid
                assert x*e*e*y/(1+y)**2 <= 2**29*p+2**52*p*p + 1e-10
            else:
                j = (z(1)+z(32))/2-z(16.5)
                assert j <= 2**47*raw/ngrid + 1e-10
    print("RP54–61  exact half-shift pairs, recursions, absorption nodes",
          3, ncases, estimates)


def calibration_checks():
    # Test only the algebra of the rolling estimates. All inputs here are synthetic.
    rng = Random(624)
    rank = Q(3)
    lam = Q(1, 4)
    start = log(4)
    envelope = start
    terms = []
    count = 0
    for n in range(1, 65):
        shift = Q(rng.randrange(91, 100), 100)
        rank = max(Q(1), rank*Q(rng.randrange(92, 101), 100)/shift**2)
        lam *= shift**2
        assert lam*rank <= 1
        w = Q(1, 2**168)*lam**7
        fmax = 2**29*w/lam+2**52*(w/lam)**2
        assert fmax <= Q(1, 2**138)*lam**6
        assert fmax*rank**6 <= Q(1, 2**138)
        cost = log1p(sqrt(float(Q(1, n*n)/lam)))
        terms.append(cost)
        envelope = envelope/2+cost
        close(envelope, start/2**n+fsum(a/2**j for j, a in enumerate(reversed(terms))))
        count += 1
    print("RP63–65  rolling calibration layers", count)


def product_checks():
    # Critical square products, Abel summation and an equality case with
    # summable products. Fractions avoid a near-zero product underflow.
    prod = Q(1)
    values = []
    d = []
    total = Q(0)
    weighted = Q(0)
    abel = Q(0)
    for n in range(1, 513):
        prev = prod
        prod *= (1-Q(1, 2*n))**2
        assert prod == Q(comb(2*n, n), 4**n)**2
        assert 4*n*prod >= 1
        charge = Q(n % 7, n+3)
        d.append(charge)
        values.append(prev)
        total += charge
        weighted += prev*charge
        # Use the version with q_N D_{N-1} and the N-th difference included.
        abel += (prev-prod)*total
        assert weighted == abel + prod*total
        assert weighted >= 0
    assert sum(d[i]*values[i] for i in range(len(d))) == weighted
    q = lambda n: Q(2, (n+1)*(n+2))
    X = lambda n: (1+Q(2, n+1))/q(n)
    charge = Q(0)
    for n in range(1000):
        assert q(n+1)*X(n+1) == q(n)*(X(n)-1)
        assert X(n)-1 >= 1
        charge += q(n)
        assert q(n+1)*X(n+1)+charge == X(0)
        assert charge < 2
    # At dyadic exceptional indices the square product loses only (4/5)**2.
    assert all(2**j * Q(4, 5)**(2*j) >= 1 for j in range(100))
    print("RP66–73  exact Wallis, Abel and summable-product tests", 512, 1000)


def random_replicas():
    # Rational points of the unit semicircle make the affinity exact here.
    points = []
    for i in range(-12, 13):
        u = Q(i, 12)
        points.append((2*u/(1+u*u), 2*u*u/(1+u*u)))
    for x, fx in points:
        assert (1-fx)**2 == 1-x*x
        assert (1-fx)**2 >= max((1-x*x)**2, 1-x*x-x**4)
        for y, fy in points:
            c = (x*x+2*y*y)/3
            d = (x**4+2*y**4)/3
            assert (1-(fx+2*fy)/3)**2 >= max((1-c)**2, 1-c-d)
    ncases = 0
    for p in (1, 2, 3, 6, 12, 24, 64, 128):
        b = [Q(comb(2*j, j), 4**j) for j in range(p+1)]
        weights = [b[j-1]-b[j] for j in range(1, p)] + [b[p-1]]
        assert sum(weights) == 1
        assert b[p]*b[p]*(p+1) <= 1
        assert sum(2*j*a for j, a in enumerate(weights, 1)) == 4*p*b[p]
        for x, fx in points:
            poly = sum(a*x**(2*j) for j, a in enumerate(weights, 1))
            assert 0 <= poly-fx <= b[p]*x**(2*p) <= 2*b[p]*fx
            ncases += 1
    for q in range(3, 35):
        eps = Q(1, q)
        assert 1-(1+eps)*(1-2*eps) >= eps
        assert (1-4*eps*eps)**2 <= 1-4*eps*eps
    print("RP74–78  moment pairs, clipped power mixtures", len(points)**2, ncases)


def retained_loss():
    count = 0
    for alpha in (Q(1, 2), Q(1, 7), Q(1, 89)):
        for theta in (alpha/2, 3*alpha/4):
            B = lambda r: 1-theta+theta*r
            T = lambda s: s*s/B(s)
            for i, j in product(range(9), range(1, 9)):
                r, rn = Q(i, 8), Q(j, 8)
                rank = Q(13)
                d = rank*(alpha*(1-r)+Q(1, 13))
                xn = (rank-d)/rn**2
                y, yn = B(r)*rank, B(rn)*xn
                for k in range(j+1):
                    v = Q(k, 8)
                    assert 0 <= v*v <= T(v) <= T(rn) <= 1
                    assert T(v)*yn <= rn**2*xn <= y-(1-theta/alpha)*d
                    count += 1
            h = Q(1, 10**7)
            close(float((1-T(1-h))/h), float(2-theta), 2e-7)
    print("RP79–82  exact retained-loss comparisons", count)


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    scalar_checks()
    dense_checks()
    local_checks()
    spike_checks()
    trace_chain_checks(False)
    trace_chain_checks(True)
    shift_checks()
    random_time_checks()
    block_checks()
    calibration_checks()
    product_checks()
    random_replicas()
    retained_loss()
    physics_diagnostics()
    print("RP167 OK")


if __name__ == "__main__":
    main()
