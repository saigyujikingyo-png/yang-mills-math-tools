"""Independent finite checks for OB1-11. Python standard library, no file writes."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import exp, floor, fsum, log, log1p, pi, sqrt

ALPHA = pi / 12


def spin_partition():
    """All 2^16 colourings. Count edges in all four directions, then by layers."""
    spins = 2**16
    histogram = Counter()
    for assignment in range(spins):
        count = 0
        for axis in range(4):
            shift = 1 << axis
            mask = (spins - 1) // ((1 << shift) + 1)
            count += 2 * ((assignment ^ (assignment >> shift)) & mask).bit_count()
        histogram[count] += 1
    # A different oracle computes squared transfer entries for pairs of 8-site layers.
    internal = [sum(((a >> v) ^ (a >> (v ^ d))) & 1
                    for v in range(8) for d in (1, 2, 4))
                for a in range(256)]
    assert all(x % 2 == 0 for x in internal)
    trace_histogram = Counter()
    for a, b in product(range(256), repeat=2):
        h = (internal[a] + internal[b]) // 2 + (a ^ b).bit_count()
        trace_histogram[2 * h] += 1
    assert trace_histogram == histogram and histogram[0] == 2
    assert sum(histogram.values()) == spins
    for k in (1, 2, 3, 4):
        r = Fraction(1, 2**(k*k))
        z = sum(count * r**edges for edges, count in histogram.items())
        assert 2 < z <= 2 * (1 + r)**15
        assert z - 2 == sum(count * r**e for e, count in trace_histogram.items() if e)
    # Cycles with q>2 also retain all q copies. The two eigenvalues are explicit.
    cases = 0
    for q in (2, 3, 4):
        for length in range(2, 8):
            for k in (1, 2, 3):
                r = Fraction(1, 2**(k*k))
                hist = Counter(sum(a != b for a, b in zip(word, word[1:] + word[:1]))
                               for word in product(range(q), repeat=length))
                z = sum(n * r**d for d, n in hist.items())
                assert z == (1 + (q-1)*r)**length + (q-1)*(1-r)**length
                assert q <= z <= q*(1 + (q-1)*r)**(length-1)
                cases += 1
    print("spin: 65,536 configurations, 65,536 transfer pairs,", cases, "cycles")


def copy_spectrum():
    """Exact positive heat roots, including repeated vacuum and threshold equality."""
    cases = 0
    for n in range(2, 6):
        for tail in product((Fraction(1), Fraction(1, 2), Fraction(1, 4)), repeat=n-1):
            roots = (Fraction(1),) + tail

            def stats(r):
                a = sum(r)
                b = sum(w*w for w in r)
                scale = a/b
                y = [w*scale for w in r]
                h = [w for w in r if (w*scale)**2 >= scale]
                return (a*a/b, scale, sum(u*(u-1)**2 for u in y), len(h),
                        1/sum(w**13 for w in h), sum(u**13 for u in y))
            x, c, v, h, omega, f = stats(roots)
            for q in (2, 3, 7):
                assert stats(roots*q) == (q*x, c, q*v, q*h, omega/q, q*f)
                cases += 1
    print("copy: exact thermal and head tests", cases)


def wall_affinity():
    """Path powers versus closed walks. A sign-indefinite trial must fail."""
    def paths(kernel, length):
        result = [[0, 0], [0, 0]]
        for word in product(range(2), repeat=length+1):
            weight = 1
            for a, b in zip(word, word[1:]):
                weight *= kernel[a][b]
            result[word[0]][word[-1]] += weight
        return [u for row in result for u in row]

    count = 0
    for a, b, d in product(range(1, 6), repeat=3):
        if a*d <= b*b:
            continue
        w = ((a, b), (b, d))
        powers = {t: paths(w, t) for t in range(1, 6)}
        # Independent spectral recurrence, with trace 2 at time zero.
        z = [2, a+d]
        for _ in range(2, 11):
            z.append((a+d)*z[-1] - (a*d-b*b)*z[-2])
        for j, k in product(range(1, 6), repeat=2):
            u, v = powers[j], powers[k]
            assert sum(abs(x*y) for x, y in zip(u, v)) == z[j+k]
            assert sum(x*x for x in u) == z[2*j]
            assert z[j+k]**2 <= z[2*j]*z[2*k]
            count += 1
    # The signed matrix has positive leading minors 5, 24, 192. A[0,1]<0<A²[0,1].
    bad = ((5, -1, 4), (-1, 5, 4), (4, 4, 16))
    pairs = [(bad[i][j], sum(bad[i][k]*bad[k][j] for k in range(3)))
             for i, j in product(range(3), repeat=2)]
    assert sum(abs(x*y) for x, y in pairs) > sum(x*y for x, y in pairs)
    print("walls: exact positive-kernel times", count, "and one signed control")


def fermion(v):
    """log F(v), its first two derivatives, from the positive product directly."""
    values = [ALPHA*v]
    slopes = [ALPHA]
    curvatures = [0.0]
    for i in range(1 + int(60/(2*pi*v)) + 1):
        h = (2*i+1)*pi
        q = exp(-h*v)
        values.append(2*log1p(q))
        slopes.append(-2*h*q/(1+q))
        curvatures.append(2*h*h*q/(1+q)**2)
    return fsum(values), fsum(slopes), fsum(curvatures)


def partition(t, x, d, ell, switched=False):
    """Two separate products for N+F(tx)F(t/x)^2 exp(-dtx), N=exp(ell)."""
    g, h, k = fermion(t*x)
    if switched:
        # All three products in this branch use positive spectral powers of x.
        r, b, e = fermion(x/t)
        ux = t*h + 2*b/t - d*t
        uxx = t*t*k + 2*e/(t*t)
    else:
        r, b, e = fermion(t/x)
        ux = t*h - 2*t*b/(x*x) - d*t
        uxx = t*t*k + 2*t*t*e/x**4 + 4*t*b/x**3
    gap = fsum([g, 2*r, -d*t*x, -ell])
    p = 1/(1+exp(-gap)) if gap >= 0 else exp(gap)/(1+exp(gap))
    log_ratio = max(0.0, gap) + log1p(exp(-abs(gap)))
    return log_ratio, p*ux, p*uxx + p*(1-p)*ux*ux


def peak_example():
    """A family of fixed four-axis scalar spectra, no presumed rank-growth history."""
    max_err = 0.0
    cases = 0
    print("scalar: m, log2 N, EY, VarY, |2EY-EY+|, |2EY²-EY+²|, wall affinity")
    for m in (2, 3, 5):
        d = 3*ALPHA - 1/m
        for h in (48, 96, 192, 384):
            ell = h*log(2)
            t = m*ell
            plus = t + m*log(ell)
            tests = [1.0, 1+1/ell, 1-1/ell, 1-1/(2*ell), 1+1/t]
            for length in (t, plus):
                for x in tests:
                    direct = partition(length, x, d, ell)
                    swap = partition(length, x, d, ell, True)
                    for u, v in zip(direct, swap):
                        err = abs(u-v) / (1 + abs(u))
                        max_err = max(max_err, err)
                        assert err < 3e-10, (m, h, length, x, u, v)
                    cases += 1
            log_z, slope, var = partition(t, 1, d, ell, True)
            log_zp, sp, vp = partition(plus, 1, d, ell, True)
            assert abs(log_z-log(2)) < 1e-11
            assert abs(log_zp-log1p(ell)) < 1e-11
            mean, variance = slope/ell, var/(ell*ell)
            mean_p, variance_p = sp/ell, vp/(ell*ell)
            assert mean < -1/6 and variance >= mean**2 - 1e-10
            assert abs(mean + (ALPHA+d)*m/2) < 2e-10
            # The additive displacement of the longer t-axis gives a new shape.
            first_error = abs(2*mean-mean_p)
            second_error = abs(2*(variance+mean**2)-variance_p-mean_p**2)
            assert first_error < 4*m*log(ell)/ell
            assert second_error < 16*m*m*log(ell)/ell
            log_half = partition(t, 1-1/(2*ell), d, ell, True)[0]
            log_other = partition(t, 1-1/ell, d, ell, True)[0]
            affinity = exp(log_half - (log_z+log_other)/2)
            assert 0 < affinity < (1+exp(1/6))/sqrt(2*(1+exp(1/3)))
            print(m, h, *[f"{x:.7g}" for x in
                          (mean, variance, first_error, second_error, affinity)])
    print("four-axis product: comparisons", cases, "max scaled residual", max_err)


def crossing():
    """Move the common physical unit and the local clock before rounding both."""
    cases = 0
    worst = 0.0
    for m in (2, 3, 5, 8):
        for h in (16, 20, 24, 28, 32, 36):
            grid = 2**h
            ell = log(grid)
            # This position gives d(u) = 3 alpha - 1/m.
            center = sqrt(2)

            def loss(u):
                return (3*ALPHA - 1/m)*(u/center)**4

            def short(u):
                a = partition(1, 1, loss(u), ell)[0]
                b = partition(2, 1, loss(u), ell)[0]
                return ell + 2*a-b, a-b

            def criterion(u):
                length, _ = short(u)
                return ell + partition(m*length, 1, loss(u), ell)[0] - length - log(2)

            left, right = center-0.01, center+0.01
            assert criterion(left) > 0 > criterion(right)
            for _ in range(47):
                u = (left+right)/2
                if criterion(u) > 0:
                    left = u
                else:
                    right = u
            u = (left+right)/2
            length, _ = short(u)
            tau = m*length
            d = loss(u)
            # Differentiate the full criterion numerically, keeping its moving clock.
            step = 1e-6
            observed = (criterion(u*exp(step))-criterion(u*exp(-step)))/(2*step)
            dl = (short(u*exp(step))[0]-short(u*exp(-step))[0])/(2*step)
            dzdt = (partition(tau+step, 1, d, ell)[0] -
                    partition(tau-step, 1, d, ell)[0])/(2*step)
            dzdx = partition(tau, 1, d, ell, True)[1]
            expected = (tau+m*dl)*dzdt + 3*dzdx - dl
            err = abs(expected-observed)/(1+abs(observed))
            worst = max(worst, err)
            assert observed < 0 and err < 1e-7
            # A fixed admissible reference N, with local L = log N + O(1/N).
            v = round(u*grid)/grid
            t = floor(m*ell*grid)/grid
            length_v, b = short(v)
            log_z, slope, _ = partition(t, 1, loss(v), ell, True)
            log_f = t*b + ell + log_z - length_v
            assert abs(log_f-log(2)) < 20*t/grid
            assert slope/length_v < -1/6
            assert abs(slope-dzdx) < 20*t*t/grid
            cases += 1
    print("moving clock: dyadic crossings", cases, "max scaled residual", worst)

    # No scale loss: the local constants in OB1 and OB2 are equalities in the limit.
    # This control has m=4/pi fixed, outside the full peak hypotheses.
    for n in (32, 64, 128, 256, 512):
        ell = n*log(2)
        t = ell/(3*ALPHA)
        z, mean, var = partition(t, 1, 0, ell, True)
        assert abs(mean/ell + 1/6) < 1e-10
        assert abs(var/ell**2 - 1/36 - 2/(3*ell)) < 1e-10
        p = partition(t, 1-1/(2*ell), 0, ell, True)[0]
        q = partition(t, 1-1/ell, 0, ell, True)[0]
        exact_bound = (1+exp(1/6))/sqrt(2*(1+exp(1/3)))
        assert abs(exp(p-(z+q)/2) - exact_bound) < 1/ell
    print("scale-invariant equality control: 5 sizes")


def polynomial():
    """Construct OB8's test by exact coefficient convolution, then verify its bounds."""
    a = [1]
    cases = 0
    for k in range(1, 33):
        b = [0]*(len(a)+2)
        for i, coef in enumerate(a):
            for j, z in enumerate((8, 2, -1)):
                b[i+j] += z*coef
        a = b
        # 7.4 > exp(2), thus the rational weight bound is stricter.
        assert exp(2) < 7.4
        assert sum(abs(x)*Fraction(37, 5)**j for j, x in enumerate(a)) <= 81**k
        for q in range(0, 65):
            z = Fraction(q, 16)
            val = 0
            for x in reversed(a):
                val = val*z + x
            assert val == (9-(z-1)**2)**k
            assert 0 <= val <= 9**k
            cases += 1
    print("polynomial: rational cases", cases)


if __name__ == "__main__":
    spin_partition()
    copy_spectrum()
    wall_affinity()
    polynomial()
    crossing()
    peak_example()

