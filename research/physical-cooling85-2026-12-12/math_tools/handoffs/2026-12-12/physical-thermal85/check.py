"""Independent checks for the thermal pressure comparisons. Python 3, stdlib."""
from cmath import exp as cexp, phase, sqrt as csqrt
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, fsum, log, log1p, pi, prod
from pathlib import Path
import re


def root_interval(x, n, scale=10**28):
    assert x >= 0 and n > 0
    target = x.numerator * scale**n
    lo, hi = 0, scale
    while hi**n * x.denominator <= target:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**n * x.denominator <= target:
            lo = mid
        else:
            hi = mid
    return Q(lo, scale), Q(hi, scale)


def exp_interval(x, n=65):
    assert 0 <= x < n
    term, total = Q(1), Q(1)
    for k in range(1, n + 1):
        term *= x / k
        total += term
    tail = term * x / (n + 1) / (1 - x / (n + 2))
    return total, total + tail


def seed_checks():
    x0 = Q(39, 10)
    elo, ehi = exp_interval(x0)
    r = 1 / ehi
    rq_upper = root_interval(r**7, 4)[1]
    rho = Q(2025, 100000)
    assert 1 / elo < rho < Q(1, 16)
    rho34 = root_interval(rho**3, 4)[1]
    y = rho * rho34
    log_upper = rho - rho**2 / 2 + rho**3 / 3
    cost = 3 * (log_upper + x0 * y / (1 + y)) * (1 + rho) * (1 + y)
    cost /= rho * (1 - rho34)
    assert cost < Q("3.88866")
    assert x0 - cost * (1 + Q(1, 100000)) > Q(".011")
    assert exp_interval(cost / 100000)[1] / elo < rho
    print("certified 3 k(0.02025) upper", float(cost))
    for p0, b0, d0 in [(".55", "8", ".000011"),
                       (".60", "5.6", ".000043"),
                       (".70", "3.7", ".00017"),
                       (".80", "2.8", ".00040"),
                       (".90", "2.1", ".00080")]:
        p, b, d = map(Q, (p0, b0, d0))
        w, h = Q(7, 4) * b, Q(4, 3)
        K = w + w**2 * h + w**3 * h**2
        odds = (1 - p) / (p + root_interval(2 * p - 1, 2)[0])
        a = (1 + odds) * exp_interval(K * d)[1] - 1
        a_cold = root_interval(a**b.numerator, b.denominator)[1]
        # Fourth powers remove q = 7/4. Monotonicity permits using r < exp(-3.9).
        ratio = ((1 + a_cold) / (1 + r))**7 * (1 + rq_upper)**4
        assert ratio < 1
        print("T2", p0, b0, d0, "certified fourth-power ratio upper", float(ratio))


def angle_checks():
    # Eigenvalues of [[z+1,1],[1,2]] coalesce at 1+2i and 1-2i.
    count = 0
    for x, y, eta in product([.001, .12, .5, .99, 1, 1.01, 3, 18],
                              [-18, -3, -2, -1.999, -.03, 0, .01, 1.99, 2, 2.01, 7],
                              [.02, .4, 1, 2]):
        z = complex(x, y)
        gap = csqrt((z - 1)**2 + 4)
        energies = [(z + 3 + gap) / 2, (z + 3 - gap) / 2]
        lam = [cexp(-eta * e) for e in energies]
        assert abs(prod(lam) - cexp(-eta * (z + 3))) < 1e-12
        for value in lam:
            assert abs(value) < 1
            assert abs(phase(1 - value)) <= abs(phase(z)) + 1e-12
            count += 1
    print("complex branch angle checks", count)


def level_checks():
    # E/pi = a*x + b/x. The ordered spectra can cross while g/pi = c*(1/tau-1/x).
    coeffs = [(Q(i, 9), Q(j, 13)) for i in range(7) for j in range(11)]
    count = 0
    for tau, c in product([Q(1, 10), Q(1), Q(3)], [Q(0), Q(1, 6), Q(10)]):
        for u, v in combinations([Q(1, 8), Q(1, 2), Q(1), Q(13, 7), Q(10), Q(100)], 2):
            def levels(x):
                return sorted(a * x + b / x + c * (1 / tau - 1 / x)
                              for a, b in coeffs)
            for low, high in zip(levels(tau + u), levels(tau + v)):
                assert low * u <= high * v
                assert high * u <= low * v
                count += 1
    print("rational ordered root comparisons", count)


def thermal(v):
    # s(v), error from omitting higher terms bounded by the geometric tail.
    m = max(8, int(18 / v) + 1)
    assert 2 * exp(-pi * (2 * m + 1) * v) / (-exp(-2 * pi * v) + 1) < 1e-35
    return 2 * fsum(log1p(exp(-pi * (2 * k + 1) * v)) for k in range(m))


def table_checks():
    gamma = pi / 12
    count = 0
    for lengths in [(1., 2., 3., 4.), (.5, .3, 1.25, 8.), (8., 9., 11., 2.),
                    (123., .2, .75, 1.15), (1., 1., 1., 1.)]:
        total = prod(lengths)
        for model in ["single", "pair"]:
            for lam in ([.25, 1., 3.] if model == "single" else [1.]):
                if model == "single":
                    ratios = [lam * x**2 / total for x in lengths]
                else:
                    ratios = [(lengths[0] * x)**2 / total for x in lengths[1:]]
                expected = fsum(gamma * v + thermal(v) for v in ratios)
                for i, t in enumerate(lengths):
                    others = lengths[:i] + lengths[i+1:]
                    V = prod(others)
                    if model == "single":
                        c = [lam / V] + [V / (lam * x**2) for x in others]
                    else:
                        c = [x**2 / V for x in others]
                    actual = fsum(gamma * t * a + thermal(t * a) for a in c)
                    assert abs(actual - expected) < 1e-12 * (1 + expected)
                    count += 1
    for R in [8., 16., 32., 64.]:
        long_S = thermal(1 / R**2) + 3 * thermal(R**2)
        pair_S = 3 * thermal(1 / R)
        assert abs(long_S / R**2 - gamma * (1 - 1 / R**4)) < 1e-12
        assert abs(pair_S / R - 3 * gamma * (1 - 1 / R**2)) < 1e-11
    print("four-axis modular spectra", count, "plus two scaling identities")


def direct_gauge(t, x):
    # Z2, exp(-2 beta) = 1/3. Keep every positively oriented edge including loops.
    L = (t, x, 1, 1)
    sites = list(product(*(range(l) for l in L)))
    index = {site: i for i, site in enumerate(sites)}

    def advance(site, axis):
        temp = list(site)
        temp[axis] = (temp[axis] + 1) % L[axis]
        return index[tuple(temp)]

    masks = []
    for s, site in enumerate(sites):
        for i, j in combinations(range(4), 2):
            edges = [4*s+i, 4*advance(site, i)+j, 4*advance(site, j)+i, 4*s+j]
            mask = 0
            for e in edges:
                mask ^= 1 << e
            masks.append(mask)
    nfields = 2**(4 * len(sites))
    numerator = 0
    for u in range(nfields):
        minus = sum((u & f).bit_count() % 2 for f in masks)
        numerator += 3**(len(masks) - minus)
    return Q(numerator, nfields * 3**len(masks))


def ising_spectrum(x):
    # Integer matrix (18**x times the probability-Haar transfer), similar to symmetric.
    n = 2**x
    basis = range(n)
    boundaries = [(a ^ ((a >> 1) | ((a % 2) << (x-1)))).bit_count() for a in basis]
    K = [[3**(2*x - (a ^ b).bit_count() - boundaries[b]) for b in basis] for a in basis]
    scale = 18**x
    def multiply(v):
        return [sum(k * v[j] for j, k in enumerate(row)) for row in K]
    v = [1] * n
    for _ in range(65):
        v = multiply(v)
    ratios = [Q(a, b) for a, b in zip(multiply(v), v)]
    lo, hi = min(ratios), max(ratios)
    assert (hi - lo) / lo < Q(1, 10**17)
    power = [row[:] for row in K]
    trace = {}
    columns = list(zip(*K))
    for t in range(1, 8):
        trace[t] = sum(power[i][i] for i in basis)
        if t < 7:
            power = [[sum(a*b for a, b in zip(row, col)) for col in columns]
                     for row in power]
    # Each of the t*x vertices receives one uniform Ising spin.
    # K numerator carries 3**(2*x) per time step, so full scale = 2**x * 3**(2*x).
    assert scale == 2**x * 3**(2*x)
    return trace, lo, hi, scale


def wilson_checks():
    data = {x: ising_spectrum(x) for x in range(1, 7)}

    def partition(t, x):
        trace, _, _, scale = data[x]
        return (Q(2, 3)**(t*x) + Q(1, 3)**(t*x)) * Q(trace[t], scale**t)**2

    for t, x in [(1, 1), (1, 2), (2, 1), (2, 2)]:
        assert direct_gauge(t, x) == partition(t, x)
    for t, x in product(range(1, 7), repeat=2):
        assert partition(t, x) == partition(x, t)

    def interval(t, x):
        trace, lo, hi, _ = data[x]
        return tuple((1 + Q(1, 2)**(t*x)) * (trace[t]/r**t)**2 for r in (hi, lo))

    count = 0
    for t in range(1, 5):
        for x, y in combinations(range(t + 1, 7), 2):
            # X2 in multiplicative form, lower bound on the left, upper on the right.
            assert interval(t, x)[0]**(y - t) > interval(t, y)[1]**(x - t)
            count += 1
    print("finite Z2 checks: 4 complete Haar sums, 36 axis exchanges,", count, "X2 strict comparisons")


def plateau_checks():
    h = 36
    D = 2**h
    C0 = D**31
    A0 = Q(420 * 52**3, D**5)
    m0 = Q(1, D**36)
    assert A0**4 * 2**(17*(h-1)) < Q(1, 4)**4
    assert 3 * C0 * m0 < Q(1, 8)
    assert 4 * 24 * 3**2 * 2**(4*(h+1)) < 2**(8*h-2)
    assert 54 * (2*D)**2 <= D**3
    assert 36 * (1 + 2*D) + 8 * D**2 * 18 <= D**3
    assert 36**2 + Q(1, 6) * (2*D)**4 * 18**2 <= D**5
    assert 8 * D**29 <= D**30
    assert 4 * Q(69, 100) * (Q(69, 100)*Q(127, 128) - Q(1,128)) > 1
    assert exp_interval(Q(69, 100))[1] < 2

    def basis(z):
        return [2*z*(z-Q(3,2))*(z-2),
                -Q(8,3)*z*(z-1)*(z-2), z*(z-1)*(z-Q(3,2))]

    nodes = [Q(1), Q(3,2), Q(2)]
    for j in range(41):
        a = Q(40+j, 40)
        coeff = basis(2*a/D)
        diff = [v - a * u for u, v in zip(basis(Q(2,D)), coeff)]
        assert sum(map(abs, coeff)) <= Q(52,D)
        assert sum(map(abs, diff)) <= Q(420,D**2)
        for power in [1, 2, 3]:
            assert sum(r * (D*x)**power for r, x in zip(diff, nodes)) == (
                (2*a)**power - a*2**power)
    # Stress the four-axis calculation with a linear part much larger than the residue.
    def tensor(s):
        return prod(s) * (10**15 + sum(v*v - 2*v for v in s))

    a = Q(17, 10)
    s0 = [2*a, Q(3), Q(15, 4), Q(4)]
    weights = [basis(s/D) for s in s0]
    weights[0] = [v - a*u for v, u in zip(weights[0], basis(Q(2,D)))]
    value = 0
    for idx in product(range(3), repeat=4):
        lengths = [D*nodes[i] for i in idx]
        head = [D] + lengths[1:]
        value += prod(weights[j][i] for j, i in enumerate(idx)) * (
            tensor(lengths) - nodes[idx[0]] * tensor(head))
    assert value == tensor(s0) - a*tensor([2] + s0[1:])
    print("L3-L9 rational bounds, 41 slope eliminations and tensor cancellation")


def three_checks():
    from math import comb, factorial
    cases = [(Q(3,2), Q(33,20), 2, 2, 60, 19),
             (Q(2), Q(9,4), 3, 10, 128, 25),
             (Q(3), Q(13,4), 4, 51, 600, 35),
             (Q(4), Q(17,4), 5, 252, 3000, 44),
             (Q(5), Q(21,4), 6, 1265, 14000, 52)]
    for (base, W, h, target, B, J_digits), cube_digits in zip(cases, [26, 32, 42, 51, 60]):
        k = h - 1
        coeffs = [1] + [0]*h
        for i in range(1,h+1):
            for _ in range(k):
                for index in range(i,h+1):
                    coeffs[index] += coeffs[index-i]
        D = coeffs[h]
        assert D == target and base < W < h and h <= D <= 8**h
        C_f = comb(3*D-1,D) * max(2**D * (2*k)**h, h*(2*k)**(2*h-1))
        C_k = max((4*k)**h * C_f**3, 2**k * factorial(h))
        assert 2 * C_k * W**h * (W/h)**(h*(B-1)) <= factorial(h)
        J_upper = Q(1, 10**J_digits)
        d_sq = (Q(8,3)*(5+Q(16,3)*(base-1)))**2 * (base-1) * 2*J_upper
        w = 2*D*B
        omega = w + Q(2,3)*w**2 + Q(4,9)*w**3
        assert omega**2 * d_sq < ((W-base)/W)**2
        print("W6 exact check", "exp(H0)", str(base), "J0", "10^(-%d)" % J_digits,
              "D", D, "B", B, "rate times u above", float(Q(69,100*w)))

        cube_J = Q(1, 10**cube_digits)
        assert (35*base**3)**2 * 2*cube_J < 1
        upper = (408*13*base**3)**2 * 2*cube_J
        assert w**6 * upper < ((W-base)/W)**2
        print("G6 exact check", "exp(H0)", str(base), "J0", "10^(-%d)" % cube_digits)

    # W2 for nearly equal energies and for non-negligible tails.
    for n, a in product([2, 5, 11], [.001, .1, .7, 3.]):
        levels = [a*j for j in range(n)] + [50., 100.]
        def F(t):
            return log(fsum(exp(-t*e) for e in levels))
        H = 2*F(.5) - F(1.)
        J = F(.5)+F(1.5)-2*F(1.)
        mean = fsum(e*exp(-e-F(1.)) for e in levels)
        assert mean**2 < 4*(exp(H)-1)*(exp(J)-1) + 1e-14
    print("W2 finite spectra", 12)


def cube_checks():
    rho, r = Q(11,10), Q(6,5)
    assert (1 - 1/exp_interval(Q(1,2))[0])**2 > Q(1,7)
    assert (Q(4,3)*r**2 < 2 and Q(3,4)/r**2 > Q(1,2)
            and Q(3,4)*2*(1 + 1/r) < 3)
    assert rho**2 < 2 and rho + 3 < 5
    c = rho / (rho**2 - 1)
    assert c == Q(110,21) and 1+c+c**2 < 34
    assert 34*Q(4,3)*8 < 408 and (408*47)**2 * 2 < 2**32
    assert 2**(16+21+3) == 2**40
    # G2 vacuum-pair bound for exact rational powers, with and without ties.
    threshold = 1 / exp_interval(Q(1,2))[0]
    for n, a in product([1, 2, 5, 10], [Q(1), Q(9,10), Q(2,3), Q(1,2)]):
        weights = [a**j for j in range(n)] + [Q(1,10**9), Q(1,10**12)]
        A, B, C = (sum(w**p for w in weights) for p in range(1,4))
        pairs = sum(x*y*(x-y)**2 for x, y in combinations(weights, 2))
        eps, K = A*C/B**2 - 1, A**2/B
        assert pairs == eps*B**2 and A <= K and B <= K
        assert sum(w*(1-w)**2 for w in weights) <= pairs
        assert sum(w for w in weights if w < threshold) <= 7*K**2*eps
        loss = sum(1-w*w for w in weights if w >= threshold)
        assert loss**2 <= 36*K**3*eps
    print("G1-G5 coefficient and 16 rational spectrum checks")
    # E5 algebra on a finite two-root exponential sum. This test does not
    # use the infinite-dimensional FOUR spectrum.
    rates = [Q(2), Q(1,2)]
    a, b, c = (sum(w**p for w in rates) for p in (1,2,3))
    limit = a+c-2*b
    assert limit > 0
    for n in [10**3, 10**4, 10**5, 10**6]:
        eH = (n+a)**2/(n+b)
        eps = (n+a)*(n+c)/(n+b)**2 - 1
        assert eps == (n*limit + a*c-b*b)/(n+b)**2
        assert abs(eH*eps-limit) <= Q(100,n)
    print("E5 exact coefficient cancellation, 4 intercepts")


def pair_checks():
    from math import comb, factorial

    def log_up(x, n=45):
        assert x >= 1
        z = (x-1)/(x+1)
        return 2 * (sum(z**(2*i+1)/(2*i+1) for i in range(n)) +
                    z**(2*n+1)/((2*n+1)*(1-z*z)))

    cases = [(Q(2), 3, Q('2.43'), 185, 10, 400000),
             (Q(5,2), 3, Q('2.73'), 413, 10, 2400000),
             (Q(3), 4, Q('3.45'), 966, 51, 8500000),
             (Q(4), 5, Q('4.46'), 4972, 252, 120000000),
             (Q(5), 6, Q('5.47'), 26305, 1265, 1400000000)]
    for K, h, W, B, D, m in cases:
        a, k, L = Q(m*m, m*m-1), h-1, 2*(h+1)
        extra = Q(B,m)*a*(L-1+Q(1,B*B))*(1+a*L+(a*L)**2)
        assert K < W < h and extra*log_up(K) < (W-K)/W
        C_f = comb(D*(h+3),D) * max(2**D * (2*k)**h, h*(2*k)**(2*h-1))
        C_k = max((4*k)**h * C_f**3, 2**k * factorial(h))
        assert 2*C_k*W**h * (W/h)**(h*(B-1)) <= factorial(h)
        print("A4 certified", "purity", str(1/K), "aspect >=", m,
              "rate times X above", float(Q(69,100*k)))
    assert Q(69,100*1280*27) > Q(1,2**16)
    assert Q(69,100*2560*27) > Q(1,2**17)
    a = 1 / exp_interval(Q(4))[0]
    b = 1 / exp_interval(Q(39,10))[1]
    assert ((1+a)/(1+b))**7 * (1+root_interval(b**7,4)[1])**4 < 1
    p = Q(3,5)
    odds = (1-p)/(p+root_interval(2*p-1,2)[0])
    assert odds**32 * exp_interval(Q(4))[1]**7 < 1
    print("A2 constants and single-vacuum aspect 8 at purity 0.6")


def frozen_checks():
    # Exact accounting for an axis that stays fixed at a period t in (B4).
    # A synthetic two-term volume spectrum has Z(l) = 1 + 2**(-product(l)).
    count = 0
    for t, v, l in product([1, 2, 4], [4, 5], [1,2,3]):
        for Y in [v, 2*v]:
            volume = l*v**2*t*Y
            z1 = 1 + Q(1,2)**volume
            z2 = 1 + Q(1,2)**(2*volume)
            assert 1 <= z1*z1/z2 <= 4
            assert 1 <= z1 <= 2 and 1 <= z2 <= 2
            # Multiply the single-axis pressure costs by t*v**3.
            assert Q(t*v**3, volume) == Q(v, l*Y)
            count += 1
    assert sum(Q(1,8)**i for i in range(100)) < Q(8,7)
    for k in [1, 2, 3, 8]:
        for j in range(9):
            z = Q(j,8)
            assert z/(k+z) >= z/(2*k)
            if k == 1:
                assert 1+z <= 2
    print("B3-B6 volume factors and elementary trace inequalities", count)

    # B1 examples. The eight empty sectors have exponentially small
    # splittings. Truncate to the first even charge and first neutral mode.
    # The pressure ratio here uses exact powers of 2, with m=16 reduced units.
    for mu in range(8,17):
        m = 16
        t = 12
        vacuum = [Q(i,2**t) for i in range(8)]
        levels = sorted(e+i*2*mu+j*m for e in vacuum for i,j in product(range(2), repeat=2))
        assert levels[7] < 1 and levels[8] == m
        first_weight = Q(1,2)**(mu*t) + Q(1,2)**(m*t)
        assert 1 <= first_weight*2**(mu*t) <= 2
    print("B1 nine projected plus neutral threshold checks")


def count_checks():
    from math import comb
    # V distinct one-occupation sites of unit cost. This test is for the
    # count/pressure correspondence alone, with no four-axis hypothesis.
    for r in [2, 4, 8, 16]:
        V = r**3
        for j in range(1, min(V, 12)+1):
            n = sum(comb(V,i) for i in range(j+1))
            assert n <= (V+1)**j
            if j == 1:
                assert n == V+1 and V < n <= 2*V
        # With an even-occupation projection the threshold changes to 2.
        assert V**2 <= 4*(1+comb(V,2)) <= 4*V**2
        for a in [4,5]:
            v = Q(1,r**a)
            Z = (1+v)**V
            assert V*v <= Z-1 <= V*v / (1-V*v)
            even = (Z+(1-v)**V)/2
            assert comb(V,2)*v*v <= even-1 <= (V*v)**2 / (1-V*v)
    print("D1-D4 binomial counts and even-power bounds, 4 volumes")

    count = 0
    for t in [Q(2), Q(3), Q(15,7), Q(397,100)]:
        for ratio in [Q(1), Q(9,5), Q(2), Q(7,2), Q(4), Q(5001,3)]:
            r = t * ratio
            w = r
            n = 0
            while w > t:
                w /= 2
                n += 1
            assert t/2 < w <= t and w*2**n == r and 1 <= t/w < 2
            count += 1
    print("U1-U2 frozen dyadic coverage", count)
    assert Q(69,100*256) > Q("0.0026953")
    for k in range(1,128):
        losses = [(k+1-j)*(1 if j == 1 else 2) for j in range(1,k+1)]
        assert max(losses) == max(k,2*k-2)
    print("V2 integer envelopes for 127 rank budgets")


def text_checks():
    root = Path(__file__).resolve().parent
    tags = []
    for f in root.glob("*.md"):
        s = f.read_text()
        for a, b in [(r"\(", r"\)"), (r"\[", r"\]"), ("{", "}"),
                     (r"\begin{split}", r"\end{split}")]:
            assert s.count(a) == s.count(b), (f.name, a, b)
        for link in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)", s):
            ref = link.split("#")[0]
            if ref and not ref.startswith(("../", "https://")):
                assert (root / ref).is_file(), ref
        tags.extend(re.findall(r"\\tag\{([A-Z][0-9]+)\}", s))
    assert len(tags) == len(set(tags)), tags
    print("unique equation tags", len(tags))


if __name__ == "__main__":
    seed_checks()
    plateau_checks()
    three_checks()
    cube_checks()
    pair_checks()
    frozen_checks()
    count_checks()
    angle_checks()
    level_checks()
    table_checks()
    wilson_checks()
    text_checks()
