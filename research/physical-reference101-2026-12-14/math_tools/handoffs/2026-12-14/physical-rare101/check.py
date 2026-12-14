"""Independent offline checks for R3--R25. Python 3.10+, NumPy, no writes."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import atanh, cosh, exp, fsum, log, log1p, prod, sqrt, tanh

import numpy as np

BITS = (0, 1)


def check_shifts():
    # Possible positions of a support of radius r on the torus. Endpoints
    # on the mirror plane are excluded, so this includes thin seam cases.
    count = 0
    for h, n_cells in ((5, 4), (7, 8), (9, 12), (13, 16)):
        radius = (h-1)//4
        d = []
        for x in range(h*n_cells):
            fits = [offset for offset in (0, h)
                    if radius < (x-offset) % (2*h) < 2*h-radius]
            assert fits
            d.append(fits[0])
        assert set(d) == {0, h}
        assert (n_cells//2) % 2 == 0
        assert (n_cells//4)**3 * 8 == (n_cells//2)**3
        # The cover and the eight choices are Cartesian products.
        count += len(d)**3
    return count


def trace(a):
    return int(np.trace(a))


def power(a, n):
    return np.linalg.matrix_power(a, n)


def check_chessboard():
    """Integer spatial ring with an orientation mark shared by insertion and test."""
    # Upon reversal, the two physical marks are exchanged. Local marks below
    # are recorded in the unreflected orientation of their own elementary cell.
    base0 = np.array([[4, 2], [1, 3]], dtype=object)
    base = [base0, base0.T]
    weight = [np.array([[3, 5], [2, 1]], dtype=object),
              np.array([[2, 1], [7, 4]], dtype=object)]
    tilt = [a*b for a, b in zip(base, weight)]
    plain, changed = sum(base), sum(tilt)
    assert np.array_equal(plain, plain.T)
    assert not np.array_equal(changed, changed.T)

    def double_cell(orientation, template):
        result = np.zeros((2, 2), dtype=object)
        for x, z, y, a, b in product(BITS, repeat=5):
            keep = (True, a ^ b ^ z, (x and not a), (x != y or z == b))
            if keep[template]:
                result[x, y] += (tilt[a][x, z]*tilt[b][y, z] if orientation == 0
                                 else tilt[a][z, x]*tilt[b][z, y])
        return result

    checks = 0
    for shift in BITS:
        matrices = [double_cell(shift, j) for j in range(4)]
        normal = changed @ changed.T if shift == 0 else changed.T @ changed
        assert np.array_equal(matrices[0], normal)
        for m in (2, 4, 6):
            whole = [trace(power(a @ a.T, m//2)) for a in matrices]
            assert whole[0] == trace(power(normal, m))
            for indices in product(range(len(matrices)), repeat=m):
                a = np.eye(2, dtype=object)
                for pos, j in enumerate(indices):
                    c = matrices[j]
                    a = a @ (c if pos % 2 == 0 else c.T)
                assert trace(a)**m <= prod(whole[j] for j in indices)
                checks += 1

    # Keeping the old seed posterior would already be wrong on one oriented cell.
    old = Fraction(base[0][0, 0], plain[0, 0])
    new = Fraction(tilt[0][0, 0], changed[0, 0])
    assert old == Fraction(1, 2) and new == Fraction(3, 5)
    return checks, old, new


def normalize(p):
    z = sum(p.values())
    return {k: Fraction(v, z) for k, v in p.items()}


def marginal(p, indices):
    result = defaultdict(Fraction)
    for key, value in p.items():
        result[tuple(key[i] for i in indices)] += value
    return result


def entropy(p, indices):
    return -fsum(float(x)*log(x) for x in marginal(p, indices).values() if x)


def kl(p, q):
    return fsum(float(x)*log(x/q[k]) for k, x in p.items() if x)


def info(p, left, right, given=()):
    return (entropy(p, left+given)+entropy(p, right+given)
            - entropy(p, left+right+given)-entropy(p, given))


def check_posterior_and_report():
    # A=(u,a), B=(v,b), actual endpoints X=x, Y=y; conditioning on a global
    # report can increase their excess dependence. K is the product lift.
    p, h, f = {}, {}, {}
    for u, a, v, b, x, y, w in product(BITS, repeat=7):
        report = w ^ a ^ b ^ x
        key = (u, a, v, b, x, y, report)
        p[key] = 1+5*(x == y)+3*(u == v)+u*y+4*w*v+2*a*b
        f[key] = 1+3*u+5*v+2*w+11*(u == v)
    p = normalize(p)
    q = normalize({k: v*f[k] for k, v in p.items()})
    for u, v in product(BITS, repeat=2):
        h[u, v] = Fraction(3 if u == v else 2, 10)
    a, b, x, y, l = (0, 1), (2, 3), (4,), (5,), (6,)
    difference = info(q, a+x, b+y, l)-info(q, a, b, l)
    plain = info(q, a+x, b+y)-info(q, a, b)
    assert 0 <= difference <= plain+2*entropy(q, l)
    ref, full = {}, {}
    qa, qb = marginal(q, a+l), marginal(q, b+l)
    qax, qby = marginal(q, a+x+l), marginal(q, b+y+l)
    ql = marginal(q, l)
    for u, c, v, d, i, j, t in q:
        ref[u, c, v, d, t] = ql[t,]*h[u, v]/4
        kx = qax[u, c, i, t]/qa[u, c, t]
        ky = qby[v, d, j, t]/qb[v, d, t]
        full[u, c, v, d, i, j, t] = ref[u, c, v, d, t]*kx*ky
    assert sum(full.values()) == sum(ref.values()) == 1
    residual = kl(q, full)-kl(marginal(q, a+b+l), ref)-difference
    assert abs(residual) < 1e-13
    # Forget auxiliary sides and retain the two labels u,v and the endpoints.
    pick = (0, 2, 4, 5, 6)
    assert kl(marginal(q, pick), marginal(full, pick)) <= kl(q, full)+1e-13
    # Cost of a fixed-report *subprobability*, averaged over reports.
    joint_cost = 0.
    for t in BITS:
        qt = {k: z/ql[t,] for k, z in q.items() if k[6] == t}
        pt = {k: z for k, z in p.items() if k[6] == t}
        joint_cost += float(ql[t,])*kl(qt, pt)
    assert abs(joint_cost-kl(q, p)-entropy(q, l)) < 2e-14
    # Nonlocal tilt depending only on the pinned coarse field cancels exactly
    # under an upstream-only exchange, even when the two exteriors differ.
    def weight(u, v, w):
        return 3+u+7*v+5*w+11*(v ^ w)*u

    tested = 0
    for u1, u2, v, w1, w2 in product(BITS, repeat=5):
        def swap_ratio(scale):
            def value(u, w):
                return weight(u, v, w)*scale(v, w)
            return Fraction(value(u1, w1)*value(u2, w2),
                            value(u1, w2)*value(u2, w1))
        assert swap_ratio(lambda v, w: 1) == swap_ratio(lambda v, w: 1+17*(v ^ w))
        tested += 1
    return abs(residual), tested


def check_cyclic_event():
    # A[u,x;v,y] = amplitude[u,v] times independent positive side factors.
    # Side factors squared, normalized inside each u or v, give the private kernels.
    amplitude = ((2, 1), (1, 3))
    left, right = ((0, 1), (0, 2), (1, 3), (1, 1)), ((0, 2), (1, 1), (1, 2))
    a = np.array([[amplitude[u][v]*x*y for v, y in right] for u, x in left],
                 dtype=object)
    count = 0
    for p in (2, 3, 4, 7):
        z = trace(power(a @ a.T, p))
        rest = a.T @ power(a @ a.T, p-1)
        # Enumerate every possible single-edge acceptance event including both
        # microscopic side coordinates. All traces below are Python integers.
        for bits in product(BITS, repeat=a.size):
            b = a*np.asarray(bits, dtype=object).reshape(a.shape)
            single = trace(b @ rest)
            every = trace(power(b @ b.T, p))
            assert every*z**(2*p-1) >= single**(2*p)
            count += 1
    return count


def check_codebook():
    # Conditional targets and independent-product proposals, two seed values.
    comp = [((8, 2), (3, 2)), ((2, 3), (2, 8))]
    ms, js = [], []
    for matrix in comp:
        m = normalize({(x, y): matrix[x][y] for x, y in product(BITS, repeat=2)})
        rows, cols = marginal(m, (0,)), marginal(m, (1,))
        ms.append(m)
        js.append({(x, y): rows[x,]*cols[y,] for x, y in m})
    ref = {k: (ms[0][k]+ms[1][k])/2 for k in ms[0]}
    cases = 0
    for n, a, b in product((1, 2, 3, 5, 8), (Fraction(5, 4), 2), (Fraction(5, 4), 2)):
        tail1 = sum(p/2 for m in ms for k, p in m.items() if p > a*ref[k])
        tail2 = sum(p/2 for m, j in zip(ms, js) for k, p in m.items() if p > b*j[k])
        error = Fraction()
        for seeds in product(BITS, repeat=n):
            for k in ref:
                proposal = sum(js[c][k] for c in seeds)/n
                kept = sum((ms[c][k] for c in seeds if ms[c][k] <= b*js[c][k]),
                           Fraction())/n
                assert kept <= b*proposal
                error += abs(kept-ref[k])/2**n
            cases += 1
        # Squared rational check of the one-norm truncation/variance bound.
        assert max(Fraction(), error-2*tail1-tail2)**2 <= Fraction(a, n)
    return cases


def log_cosh(x):
    return log(cosh(x))


def split(m, tau):
    left, right = 0., m
    for _ in range(80):
        a = (left+right)/2
        if tau*tanh(a) < tanh(m-a):
            left = a
        else:
            right = a
    return (left+right)/2


def check_asymmetric():
    # Solve the Gaussian support problem independently once with the hard
    # shared-rate cut and once with the soft multiplier from (D3).
    points = (0., .001, .08, .45, 1., 1.37, 3., 7.)
    count, worst = 0, 0.
    for z, tau in product((.02, .2, .7, 2., 8., float("inf")), (.1, .4, .7, 1., 2., 9.)):
        s = min(1., tau) if z == float("inf") else tanh(z-split(z, tau))
        assert 0. < s <= 1.
        for x in points:
            m = min(x, z)
            a = split(m, tau)
            u, v = x-a, m-a
            r = tanh(x)
            hp, hm = (1-tanh(a))*(1+r), (1+tanh(a))*(1-r)
            mp, mm = hm*exp(2*v), hm
            assert hp >= mp-2e-10
            assert abs((mp-mm)/(mp+mm)-tanh(v)) < 1e-12
            assert abs(.5*log(hp/mp)-(x-m)) < 1e-9
            assert abs(tanh(v)-tau*tanh(a)) < 2e-14
            primal = tau*log_cosh(a)+log_cosh(v)+s*(x-m)
            lo, hi = 0., x
            for _ in range(80):
                mid = (lo+hi)/2
                if min(s, tanh(mid)) < tau*tanh(x-mid):
                    lo = mid
                else:
                    hi = mid
            optimum = (lo+hi)/2
            cut = min(optimum, atanh(s)) if s < 1 else optimum
            dual = s*(optimum-cut)+log_cosh(cut)+tau*log_cosh(x-optimum)
            worst = max(worst, abs(primal-dual))
            if tau == 1.:
                assert abs(a-v) < 1e-12
            assert abs(log_cosh(a)-(-.5*log1p(-tanh(a)**2))) < 1e-9
            count += 1
    assert worst < 2e-12
    # At z = 1, each point of the curve is exposed by its own slope.
    pairs = {}
    for tau in (.02, .05, .2, .5, 1., 3., 10., 80.):
        d, i = 0., 0.
        for x in points:
            m = min(x, 1.)
            a = split(m, tau)
            d += log_cosh(a)
            i += log_cosh(m-a)
        pairs[tau] = d, i
    for tau, (d, i) in pairs.items():
        for other_d, other_i in pairs.values():
            assert tau*d+i <= tau*other_d+other_i+2e-12
    return count, worst


def check_posterior_events():
    # Arbitrary event in the *augmented* law. Posterior identity and change
    # of information-density means are tested even for events involving J.
    truth = normalize({(0, 0): 31, (0, 1): 7, (1, 0): 2, (1, 1): 16})
    mixture = normalize({(x, y, j): (3+j)*(1+(x == j)*7)*(1+(y == j)*5)
                         for x, y, j in product(BITS, repeat=3)})
    target = marginal(mixture, (0, 1))
    count = 0
    worst = 0.
    for scale in (Fraction(1, 3), Fraction(1), Fraction(7, 4)):
        common = {k: min(truth[k], scale*target[k]) for k in truth}
        mass = sum(common.values())
        nu = normalize({k: v*common[k[:2]]/target[k[:2]] for k, v in mixture.items()})
        assert marginal(nu, (0, 1)) == normalize(common)
        assert all(nu[k]*mass <= scale*mixture[k] for k in nu)
        for theta in (.125, .5, .8):
            z = fsum(float(truth[k])**(1-theta)*float(target[k])**theta for k in truth)
            midpoint = {k: float(truth[k])**(1-theta)*float(target[k])**theta/z
                        for k in truth}
            residual = (1-theta)*kl(midpoint, truth)+theta*kl(midpoint, target)+log(z)
            worst = max(worst, abs(residual))
        nxy = marginal(nu, (0, 1))
        nxj, nyj, nj = marginal(nu, (0, 2)), marginal(nu, (1, 2)), marginal(nu, (2,))
        for mask in product(BITS, repeat=len(nu)):
            event = {k: nu[k] for keep, k in zip(mask, nu) if keep}
            if not event:
                continue
            cost = -log(sum(event.values()))
            law = normalize(event)
            d = kl(marginal(law, (0, 1)), truth)
            i = info(law, (0,), (1,), (2,))
            w = info(law, (0, 1), (2,))
            assert d <= -log(mass)+cost+1e-13
            assert i <= kl(law, mixture)+1e-13 <= log(scale/mass)+cost+2e-13
            assert w <= log(2)+1e-13
            old = [0., 0., 0.]
            for (x, y, j), value in law.items():
                old[0] += float(value)*log(nxy[x, y]/truth[x, y])
                old[1] += float(value)*log(nu[x, y, j]*nj[j,]/(nxj[x, j]*nyj[y, j]))
                old[2] += float(value)*log(nu[x, y, j]/(nxy[x, y]*nj[j,]))
            assert all(abs(v-u) <= 4*cost+1e-13 for v, u in zip(old, (d, i, w)))
            count += 1
    assert worst < 2e-14
    return count, worst


def check_growth_powers():
    # Finite algebra only. The local estimate uses M^(1/6) for the bad
    # witnesses and M^(1/20) for the logarithm of the period parameter.
    assert Fraction(1, 20) < Fraction(1, 6) < Fraction(1, 5) < Fraction(1, 4)
    assert 67-Fraction(2000, 2) < 0
    count = 0
    for j, c0, p in product((3, 8, 23), (8, 32), (50, 1000)):
        alpha = j+10
        ch = 10*(p+c0+alpha+20)
        for t in (0, p, p+2, 2*p):
            assert 1+j+4-3*alpha < 0  # full-band low modes in (R13)
            assert 1+c0+4*t+alpha-ch < 0
            assert 1+j+3*t-3*ch < 0
            assert 1+j+3*t-ch < 0
            count += 1
    return count


def relative_spectrum(a, b):
    l = np.linalg.cholesky(b)
    m = np.linalg.solve(l, a)
    m = np.linalg.solve(l, m.T).T
    return np.linalg.eigvalsh((m+m.T)/2)


def check_gaussian():
    # Three checks share the same covariance data. The normalizing derivative
    # uses Gauss-Legendre quadrature, the edge law uses a dense inverse, and
    # the log-mgf uses the individual relative covariance eigenvalues.
    # Relative variances as small as 1e-3 make the integrand steep near s=0.
    # Apply s=x^4, including ds=4*x^3 dx, before the quadrature.
    grid, weights = np.polynomial.legendre.leggauss(64)
    grid, weights = (grid+1)/2, weights/2
    nodes, weights = grid**4, weights*(4*grid**3)
    max_integral, max_edge, count = 0., 0., 0
    for p, r in product((2, 3, 4, 6, 9), (0., .005, .23, .7, .96, .999)):
        eye = np.eye(p)
        shift = np.roll(eye, 1, axis=1)
        g0 = np.block([[eye, r*eye], [r*eye, eye]])
        g1 = np.block([[eye, r*shift], [r*shift.T, eye]])
        central = np.linalg.inv((np.linalg.inv(g0)+np.linalg.inv(g1))/2)
        edge = central[np.ix_([0, p], [0, p])]
        target = np.array([[1., r], [r, 1.]])
        all_values = []
        for j, h in product(range(p), BITS):
            ids = [j, p+(j+h) % p]
            max_edge = max(max_edge, np.max(np.abs(central[np.ix_(ids, ids)]-edge)))
        for ref in (g0, g1):
            vals = relative_spectrum(central, ref)
            all_values.append(vals)
            assert np.min(vals) > 0 and np.max(vals) <= 2+1e-10
        edge_vals = relative_spectrum(edge, target)
        all_values.append(edge_vals)
        for tau, z in product((.1, 1., 10.), (.7, 5.)):
            a = split(min(z, atanh(r)), tau)
            all_values.append(np.array([1-tanh(a), 1+tanh(a)]))
        for vals in all_values:
            delta = vals-1.
            assert np.all(vals > 0) and np.all(vals <= 2+1e-10)
            entropy = .5*np.sum(delta-np.log(vals))
            assert entropy >= -1e-13
            # In G-whitened coordinates H_s has precision 1-s+s/a_i.
            q = 1/vals-1
            derivative = -.5*np.sum(np.log(vals)+q/(1+np.outer(nodes, q)), axis=1)
            max_integral = max(max_integral, abs(weights@derivative))
            assert abs(-.5*np.sum(np.log(vals)+q/(1+q))-entropy) < 1e-11
            for theta in (-.5, -.25, .1, .45, .5):
                log_mgf = -.5*np.sum(theta*delta+np.log1p(-theta*delta))
                assert log_mgf <= 16*theta**2*entropy+1e-12
            count += 1
    assert max_integral < 2e-10 and max_edge < 2e-10
    return count, max_integral, max_edge


def negative_control():
    for n in (3, 9, 50, 250):
        epsilon = exp(-n)
        d = log(2)+(1-epsilon)*log1p(-epsilon)+epsilon*log(epsilon)
        assert 0. < d <= log(2)
        # Each law is near a different point mass.
        overlap = 2*epsilon
        assert abs(-log(overlap)-(n-log(2))) < 1e-12


if __name__ == "__main__":
    print("R4 spatial starts covered", check_shifts())
    print("R4 integer chessboards, old and tilted seed law", check_chessboard())
    print("R6, R15 and R16 KL residual, swaps", check_posterior_and_report())
    print("R19 rational codebooks", check_codebook())
    print("R20 exact event masks times cycle lengths", check_cyclic_event())
    print("R23 soft and hard support checks, maximum discrepancy", check_asymmetric())
    print("R24 and R25 conditional events, Gibbs residual", check_posterior_events())
    print("R13 and R26 exponent budgets", check_growth_powers())
    print("R9, R18 and cycle spectra count, quadrature and edge errors", check_gaussian())
    negative_control()
    print("KL negative control passed")
    print("PASS")
