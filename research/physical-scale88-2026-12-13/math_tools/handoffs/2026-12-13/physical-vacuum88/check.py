#!/usr/bin/env python3
"""第 88 轮独立有限验算。只用 Python 标准库，不读取仓库、网络或实际提取数据。

python3 -I -B check.py
不能代替无限维定理、原格收敛或质量隙证明。
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, exp, factorial, log, pi, sin, sqrt
import cmath
from random import Random


def require(value, message):
    if not value:
        raise AssertionError(message)


def close(x, y, tol=2e-10):
    require(abs(x - y) <= tol * max(1.0, abs(x), abs(y)), (x, y, tol))


def mult(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def subtract(a, b):
    return [[x - y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def frob(a, b):
    return sum(x * y for ar, br in zip(a, b) for x, y in zip(ar, br))


def bracket(a, b):
    return subtract(mult(a, b), mult(b, a))


def symmetric(a, b, c, d, e, f):
    return [[a, d, e], [d, b, f], [e, f, c]]


def audit():
    L = [[0, -1, 0], [1, 0, 0], [0, 0, 0]]
    # Frobenius derivative on a whole basis, including all off-diagonal pairs.
    for i, j in product(range(6), repeat=2):
        x = [int(a == i) for a in range(6)]
        y = [int(a == j) for a in range(6)]
        a, b = symmetric(*x), symmetric(*y)
        d, e = bracket(a, L), bracket(b, L)
        rhs = (8*x[3]*y[3] + 2*(x[0]-x[1])*(y[0]-y[1])
               + 2*x[4]*y[4] + 2*x[5]*y[5])
        require(frob(d, e) == rhs == -frob(bracket(d, L), b), (i, j))
    require(3 * (F(8, 4) + 2 + F(4, 4)) == 15, "rotation 15")
    require(F(8, 15)**2 * 3**5 > 4**2, "mixed kernel comparison")
    # h=(4/5)log(11/5), verified without a floating logarithm.
    # y=(11/5)^(4/5) < 47/25 already yields (y+y^-1)/2 < 121/100.
    y = F(47, 25)
    require(F(11, 5)**4 < y**5 and (y + 1/y)/2 < F(121, 100), "angle")
    require(5 - 4*F(121, 100) == F(4, 25), "strict 7/5")
    require(2/F(3, 8) * (3-F(3, 16)) == 15, "square upper")
    for x, y in product(range(6), repeat=2):
        require(5*(4*x*x+16*y*y)-16*(x+y)**2 == 4*(x-4*y)**2,
                "square Cauchy")
    # Each fixed-R function is the Laplace transform of one positive atom.
    def model(R, r):
        return F(4 if R == 2 else 1, 2**r)
    for R, r in product(range(1, 6), repeat=2):
        require(model(R, r)**2 == model(R, r-1)*model(R, r+1), "fixed-R convex")
    require(model(2, 4)**2 > model(1, 2)*model(3, 6), "moving square nonconvex")
    # Lattice position perturbations break every coordinate tie.
    points = [(-1, 0, 0, 0), (1, 0, 0, 0), (-1, 2, 0, 0), (1, 2, 0, 0)]
    for r in range(5, 30):
        for axis in range(4):
            require(len({p[axis]+F(i, r) for i, p in enumerate(points)}) == 4,
                    "generic perturbation")


def noncommutative():
    # Exact matrix test of (T9). No canonical commutation relation.
    rnd = Random(88)
    for n in range(2, 9):
        for _ in range(10):
            a = [[0] + [rnd.randrange(-4, 5) for j in range(n-1)] for i in range(n)]
            b = [list(row) for row in zip(*a)]
            q = [[x+y for x, y in zip(ar, br)] for ar, br in zip(a, b)]
            c = bracket(a, b)
            q2 = mult(q, q)
            rhs = (3*mult(c, c)[0][0] + bracket(bracket(a, c), b)[0][0]
                   + 2*bracket(bracket(c, b), b)[0][0])
            require(q2[0][0] == c[0][0] and mult(q2, q2)[0][0] == rhs,
                    "fourth moment")
    # Independent formal Weyl recursion, distinct ordered labels.
    def gaussian(words):
        if not words:
            return Counter({(): 1})
        total = Counter()
        for j in range(1, len(words)):
            for rest, count in gaussian(words[1:j]+words[j+1:]).items():
                total[tuple(sorted(rest+((words[0], words[j]),)))] += count
        return total

    def normal(word):
        if not word:
            return Counter({(): 1})
        if word[0][0] == "+" or word[-1][0] == "-":
            return Counter()
        i = next(j for j in range(len(word)-1)
                 if word[j][0] == "-" and word[j+1][0] == "+")
        swapped = word[:i] + (word[i+1], word[i]) + word[i+2:]
        result = normal(swapped)
        pair = (word[i][1], word[i+1][1])
        for rest, count in normal(word[:i]+word[i+2:]).items():
            result[tuple(sorted(rest+(pair,)))] += count
        return result

    for n in range(1, 9):
        answer = Counter()
        for signs in product("+-", repeat=n):
            answer.update(normal(tuple(zip(signs, range(n)))))
        require(answer == gaussian(tuple(range(n))), ("ordered Wick", n))
        if n % 2 == 0:
            require(sum(answer.values()) == factorial(n)//(2**(n//2)*factorial(n//2)),
                    "pair count")


def dot(p, q):
    return p[0]*q[0]-sum(a*b for a, b in zip(p[1:], q[1:]))


def lin(a, p, b, q):
    return tuple(a*x+b*y for x, y in zip(p, q))


def null(k, px, py):
    up = (px*px+py*py)/k
    return ((k+up)/2, px, py, (up-k)/2)


def shell_symbols():
    n, m = (1, 0, 0, 1), (1, 0, 0, -1)
    e1, e2 = (0, 1, 0, 0), (0, 0, 1, 0)
    rnd = Random(12345678)
    for _ in range(350):
        k, l = (F(rnd.randint(1, 13), rnd.randint(1, 13)) for _ in range(2))
        a, b, c, d = (F(rnd.randrange(-9, 10), rnd.randrange(1, 7)) for _ in range(4))
        p, q = null(k, a, b), null(l, c, d)
        P = lin(1, p, 1, q)
        w = (l*a-k*c, l*b-k*d)
        v = lin(dot(P, n), e1, -dot(P, e1), n)
        u = lin(dot(P, n), e2, -dot(P, e2), n)
        require(dot(p, p) == dot(q, q) == dot(P, v) == dot(P, u) == dot(u, v) == 0,
                "two null shells and transverse symbols")
        require(dot(n, p) == k and dot(n, q) == l, "null coordinates")
        require(dot(P, P)*k*l == sum(x*x for x in w), "relative mass")
        require((dot(v, p), dot(u, p)) == tuple(-x for x in w), "curvature")
        require(dot(v, q) == w[0] and dot(u, q) == w[1], "curvature leg")
        # Pole support (l*y,-k*y) intersects the diagonal only at y=0.
        require(k*l > 0 and l+k > 0, "transverse support")
        R = F(rnd.randrange(1, 100), rnd.randrange(1, 10))
        V = lin(R/2, n, 1/(2*R), m)
        require(dot(V, V) == 1 and dot(V, n) == 1/R, "boost symbol")
    for K in range(1, 22):
        # R^4 from the two real boosts. u=R^2 z in (B12).
        require(4 - 2 + 4*(1-2) + 2*K*(2-2) + (1-2) == -3, "B12 exponent")
    a = F(1, 1000)
    require(1+4*a-a > 1+a+a and 2+16*a-(1+5*a)-a > 1+a+6*a+a,
            "Ward support and remote separation")
    require(6*a-4*a > 0 and 2+18*a < 2+20*a, "positive directional derivative")
    require((2- F(2, 3)) == F(4, 3), "longitudinal spin coefficient")


def gauss_integrate(f, a, b, n=6000):
    # Composite Simpson rule. These checks are numeric diagnostics only.
    step = (b-a)/n
    return (step/3)*(f(a)+f(b)+sum((4 if j % 2 else 2)*f(a+j*step)
                                   for j in range(1, n)))


def complex_kernels():
    # Angular average of exp(alpha*w3 + i*beta*w1) by sphere moments.
    # The exact series coefficient is (alpha^2-beta^2)^k/(2k+1)!.
    for alpha, beta in [(F(3, 2), F(1, 2)), (F(5), F(4)), (F(11, 4), F(1, 9)),
                        (F(1), F(1)), (F(11, 13), F(11, 13))]:
        for k in range(8):
            total = F(0)
            for j in range(k+1):
                # E(w3^(2j) w1^(2k-2j))=(2j-1)!!(2k-2j-1)!!/(2k+1)!!
                def odd(n):
                    return factorial(2*n)//(2**n*factorial(n))
                moment = F(odd(j)*odd(k-j), odd(k+1))
                total += (alpha**(2*j)*(-beta**2)**(k-j)*moment
                          / (factorial(2*j)*factorial(2*k-2*j)))
            if alpha == beta:
                require(total == int(k == 0) and 2*k*total == 0, "V5 termwise null kernel")
            require(total == (alpha**2-beta**2)**k/factorial(2*k+1),
                    "sphere analytic continuation")
    for t, ell, y, z in product((0.2, 2.0), (8.0, 16.0), (-1, 0, 1), (0, 1)):
        R = 10000
        A, B = (R**2+1)/2, (R**2-1)/2
        D = sqrt((B*t)**2-R**2*((ell+y)**2+z**2))
        d = (B**2*t-4*ell*R**2*(ell+y)/t)/D
        require(d <= B and B*t/2 <= D <= B*t, "C8 direction")
        for energy in (1/R**2, 0.1, 1.0):
            for fraction in (0.0, 0.5, 1.0):
                r = energy*fraction
                x = r*D
                lang = 0 if x == 0 else (1 + 2/(exp(2*x)-1) if x < 200 else 1)-1/x
                require(A*energy-r*d*lang > 0.01, "C8 positivity")
    # Rational Cauchy reproducer in (A3). Both frequency signs are essential.
    t, T, m = 1.5, 14.0, 14

    def rational(x):
        return -1/(2j*pi*(x+1j*t)*(1+1j*(x+1j*t)/T)**m)

    for energy in (-2, -1, -0.5, 0, 0.7, 2.0):
        result = gauss_integrate(lambda x: rational(x)*cmath.exp(-1j*energy*x),
                                 -180, 180, 36000)
        tail = 1 if energy >= 0 else exp(T*energy)*sum(
            (-T*energy)**j/factorial(j) for j in range(m))
        close(result, exp(-t*energy)*tail, 4e-11)
    # Heat representation of (H5), including the Fourier sign.
    for energy in (0.1, 1.5, 5.0):
        from math import erf
        expected = erf(energy/2)
        result = 2/pi*gauss_integrate(
            lambda x: exp(-x*x)*(sin(energy*x)/x if x else energy), 0, 10)
        close(result, expected)
    # Fresnel transform in (L4), approach from a genuinely convergent Gaussian.
    for h, b, p2 in product((0.7, 2.0, 4.0), (-1.5, 0.1, 3.0), (0.0, 0.5, 4.0)):
        z = 1e-13+1j*h/(4*b)
        value = (1j*h/(4*b*z))*cmath.exp(-p2/(4*z))
        close(value, cmath.exp(1j*b*p2/h), 2e-9)


def matching_and_scales():
    # Far pairs (0,1),(2,3) admit only a matching or isolated vertices.
    for xs in product(range(13), repeat=4):
        if abs(xs[0]-xs[1]) <= 4 or abs(xs[2]-xs[3]) <= 4:
            continue
        edges = {(i, j) for i in (0, 1) for j in (2, 3) if abs(xs[i]-xs[j]) <= 1}
        counts = Counter(i for edge in edges for i in edge)
        require(max(counts.values(), default=0) <= 1, "matching exclusion")
        if len(counts) == 4:
            require(edges in ({(0, 2), (1, 3)}, {(0, 3), (1, 2)}), "matching")
        else:
            require(len(edges) <= 1, "isolated vertices")
    # w=L/T^2. Compare the counting powers of T,L without the harmless R^eta.
    # Count near pairs M=(T/L)^2, and two-pair covariance sum order M log.
    w, M = (-2, 1), (2, -2)
    require(tuple(4*x+y for x, y in zip(w, M)) == (-6, 2), "M12")
    require(tuple(2*x+y for x, y in zip(w, M)) == (-2, 0), "M9")
    require(4-F(10000-1, 200) < 0, "fixed K in LOGPLANE")
    for alpha in (F(1, 100), F(1, 10), F(3, 7), F(2)):
        gain = alpha/2
        q = F(0)
        for _ in range(ceil(1/gain)):
            q = min(F(1), q+gain)
        require(q == 1, "M2 bootstrap")
        for n in (3, 5, 10, 17):
            theta = [F(n-j, n) for j in range(n)]
            p = [1-theta[j]+q*theta[j+1] for j in range(n-1)] + [1-theta[-1]]
            require(min(p) == 1-F(1, n), "mesh loss")
    for k in (2, 3, 10, 25):
        gamma = (1-F(1, k))/2
        require(1/(2*(1-gamma)) == F(k, k+1), "C15 and B2 exponents")
        for N in (10, 13, 16, 60):
            require(N*(1-gamma) > F(N-6, 2), "B2 dyadic sum")
    for a in (F(1, 2), F(1, 11), F(3, 7)):
        # Width exponents in W2 and the order of the two spectral limits.
        ep = a/12
        b = a/40
        require((3+ep)*(F(1, 2)+b) < F(3, 2)+a and
                6*(F(1, 2)+b) < 3+a, "W2")
    for lam in (F(101, 100), F(11, 10), F(2)):
        epsilon = (lam-1)/4
        N = 10+ceil(2/epsilon)
        require(2+(6-N)*epsilon < 0 and 2*lam+(4-N)*(lam-1) < 0,
                "E3 ultraviolet tail")
    # Real horizon support. A at a=0, B at (tau,ell) and b=tau/2.
    for tau, ell in product((F(1, 10), F(1, 3)), (F(3), F(7))):
        b, a = tau/2, tau/2
        for z in (F(-1, 2), F(0), F(1, 2)):
            require((ell-z)**2 > 4*b*a and a-(ell-z)**2/(4*b) < 0, "L4 support")


def beta_int(p, q):
    return F(factorial(p-1)*factorial(q-1), factorial(p+q-1))


def solve(m, b):
    # Exact Gauss-Jordan for small Hankel matrices.
    a = [list(row)+[rhs] for row, rhs in zip(m, b)]
    for j in range(len(a)):
        pivot = a[j][j]
        require(pivot > 0, "positive definite Gram")
        a[j] = [x/pivot for x in a[j]]
        for i in range(len(a)):
            if i != j:
                c = a[i][j]
                a[i] = [x-c*y for x, y in zip(a[i], a[j])]
    return [row[-1] for row in a]


def constants():
    # Factors of pi are printed separately. Two-body phase space and SO(3).
    angular = F(1, 15)
    density = F(1, 2)*F(1, 2)*F(1, 8)*4*F(1, 16)*angular
    require(density == F(1, 1920), "S5")
    require(density/3 == F(1, 5760), "S2")
    require(density*12/3 == F(1, 480), "free vector ratio")
    require(2*beta_int(6, 2)*density == F(1, 40320), "S1 N=8")
    require(density*factorial(4) == F(1, 80), "Xi")
    require(density*2*factorial(5) == F(1, 8), "V")
    # B(3,3/2)= integral of (1-y)^2 sqrt(y) from 0 to 1.
    b = sum(F((-1)**j*2*comb(2, j), 2*j+3) for j in range(3))
    require(b == F(16, 105) and 4*density*factorial(7)*b/4 == F(2, 5), "W")
    # LIFT (5) spin shear UV. Integrate h2(x) on [0,1].
    h2 = sum(F(c*2, 45*(2*j+3)) for j, c in enumerate((180, -240, 76)))
    require(density*factorial(7)*h2/4 == F(2, 3), "conformal scalar shear")
    require(12*F(2, 3) == 8 and 12*F(2, 5) == F(24, 5), "U1 ratio")
    # Optimizing the polynomial in S3 for N>10.
    result = {}
    for N in (8, 10, 11, 12, 16, 20, 32):
        d = (N-7)//4
        require(6+4*d < N <= 10+4*d, "strict degree")
        gram = [[2*density*beta_int(6+2*(i+j), N-6-2*(i+j)) for j in range(d+1)]
                for i in range(d+1)]
        inverse_col = solve(gram, [F(1)]+[F(0)]*d)
        minimum = 1/inverse_col[0]
        coeff = [x*minimum for x in inverse_col]
        check = sum(x*y*gram[i][j] for i, x in enumerate(coeff)
                    for j, y in enumerate(coeff))
        require(coeff[0] == 1 and 0 < check == minimum <= gram[0][0],
                "Christoffel bound")
        result[N] = minimum
    return result


def boost(p, factor):
    h, hb = p[0]-p[3], p[0]+p[3]
    return ((h/factor+hb*factor)/2, p[1], p[2], (hb*factor-h/factor)/2)


def null_rotation(p, v):
    h, hb = p[0]-p[3], p[0]+p[3]
    a, b = v
    hb += 2*(a*p[1]+b*p[2])+h*(a*a+b*b)
    return ((h+hb)/2, p[1]+h*a, p[2]+h*b, (hb-h)/2)


def representation_checks():
    # Dilation finite differences of (J3) with real positive sample points.
    for d in range(13):
        weights = [F((-1)**(d-j)*comb(d, j), factorial(d)) for j in range(d+1)]
        for i in range(d+1):
            require(sum(c*(j+1)**i for j, c in enumerate(weights)) == int(i == d),
                    "Taylor coefficient isolation")
    # The kinematic section works on massive and zero shells.
    rnd = Random(13588)
    n = tuple(map(F, (1, 0, 0, 1)))
    for _ in range(120):
        s, h, a, b, t = [F(rnd.randint(1, 12), rnd.randint(1, 8)) for j in range(5)]
        x, y = F(rnd.randrange(-6, 7)), F(rnd.randrange(-6, 7))
        base = ((1+s)/2, F(0), F(0), (s-1)/2)
        p = null_rotation(boost(base, 1/h), (x/h, y/h))
        require(dot(p, n) == h and p[1:3] == (x, y) and dot(p, p) == s, "section")
        require(boost(null_rotation(boost(p, 1/t), (a, b)), t)
                == null_rotation(p, (a*t, b*t)), "boost conjugation")
        require(null_rotation(n, (a, b)) == n, "fixed n")
        # Cartesian polarization frame for h>0.
        E = [(0, 1, 0, 0), (0, 0, 1, 0)]
        eps = [lin(1, e, -dot(p, e)/h, n) for e in E]
        for i, j in product(range(2), repeat=2):
            require(dot(p, eps[i]) == dot(n, eps[i]) == 0 and
                    dot(eps[i], eps[j]) == -int(i == j), "transverse frame")
    # Rank-two real rotation pair. J tensor J picks opposite helicities.
    for sign1, sign2 in product((-1, 1), repeat=2):
        require(F(1-sign1*sign2, 2) == int(sign1 != sign2), "J8")
    for j in range(1, 9):
        require((2*j in range(-2, 3)) == (j == 1), "spin-two weights")
        for d in (j, j+3):
            require(2*j+d-j == d+j, "real support after projection")


def photon_checks():
    axes = [(1, 0, 0), (0, 1, 0)]

    def quarter(v):
        return (-v[1], v[0], 0)

    def pair(x, y):
        return [[a*d+b*c for c, d in zip(x, y)] for a, b in zip(x, y)]

    norm2 = 0
    for a, b in product(axes, repeat=2):
        M = subtract(pair(a, b), pair(quarter(a), quarter(b)))
        require(sum(M[i][i] for i in range(3)) == 0 and frob(M, M) == 8,
                "Maxwell rest tensor")
        norm2 += frob(M, M)
    S = symmetric(-F(2, 3), -F(2, 3), F(4, 3), 0, 0, 0)
    require(norm2 == 32 and norm2/frob(S, S) == 12, "photon/scalar ratio")
    # Complex transverse axes without 1/sqrt(2) here. Two extra factors 2.
    plus, minus = (0, 1, 1j, 0), (0, 1, -1j, 0)
    n = (1, 0, 0, 1)
    for h, ell, x, y in product((1, 2, 3, 4), (1, 2, 4), range(-3, 4), range(-3, 4)):
        p, q = null(h, x, y), null(ell, 2, -1)
        P = lin(1, p, 1, q)
        v = lin(h+ell, plus, -dot(P, plus), n)
        a = lin(1, plus, -dot(p, plus)/h, n)
        b = lin(1, minus, -dot(q, minus)/ell, n)
        X = lin(dot(v, p), a, -dot(v, a), p)
        Y = lin(dot(v, q), b, -dot(v, b), q)
        W = ell*(x+1j*y)-h*(2-1j)
        close(dot(v, v), 0)
        close(dot(X, Y), -2*ell*W**2/h, 2e-9)


def variable_scales():
    # Inverse Taylor multiplier of (I4), arbitrary asymmetric moments.
    for n in (1, 2, 4, 8, 15):
        moments = [F(1, (k+1)*factorial(k)) for k in range(n+1)]
        q = [F(1)]
        for j in range(1, n+1):
            q.append(-sum(q[j-k]*moments[k] for k in range(1, j+1)))
        for j in range(n+1):
            require(sum(q[j-k]*moments[k] for k in range(j+1)) == int(j == 0),
                    "inverse smearing jet")
    # Work in logarithms. Vary the error allocation in (K9).
    for epsilon in (F(1), F(1, 10), F(1, 100)):
        K2 = 1+int(10000/epsilon)
        tau = epsilon/200
        require(4-(K2-1)*tau/2 <= -4, "isolated four point")
        require(-1+9*tau <= -1+epsilon/20 and -2+20*tau <= -2+epsilon/10,
                "near and far losses")
    for alpha in (F(1, 20), F(1, 2), F(9, 10)):
        gamma = (1+alpha)/2
        require(2*gamma-1 == alpha, "stretched-log exponent")
        a = 1+alpha
        # With optimal constant 1 choose a strict subcritical value.
        c, t, eps = F(9, 10), F(1), F(1, 20)
        require(c < (1-eps)*t and c*(1+eps)*t*gamma < a/2, "K7 barrier")
        for x in (10.0**30, 10.0**40):
            # log1p avoids loss of significance at small alpha.
            from math import expm1, log1p
            step = float(1+eps)*x**float(gamma-1)
            diff = -expm1(float(gamma)*log1p(-step))*x**float(1-gamma)
            require(abs(diff-float((1+eps)*gamma)) < 0.02, "K7 finite difference")
    for x in (1e4, 1e8, 1e12):
        w = 5000*log(x)
        if w > x/2:
            continue
        tau = w/200
        uL = w**3/x**2
        require(0 <= log(uL)+tau <= 2*tau, "K5 moving frequency")
        require(x**20 <= exp(tau), "K3 log powers")


def mixing_checks():
    # Dirac phases, one axis has small spectral weight, use exact Cauchy.
    rng = Random(991)
    for size in (2, 3, 7, 21, 100):
        for _ in range(40):
            a = [rng.randrange(1, 21) for j in range(size)]
            mu = [F(p, sum(a)) for p in a]
            b = [F(rng.randrange(1, 31), 30) for j in range(size)]
            b1 = sum(m*t for m, t in zip(mu, b))
            b2 = sum(m*t*t for m, t in zip(mu, b))
            G = [i for i, t in enumerate(b) if t >= F(1, 3)]
            p = sum(mu[i] for i in G)
            c = sum(mu[i]*b[i] for i in G)
            require(p*b2 >= c*c and b2 <= max(b)*b1, "Y1 Cauchy")
            require(b2 >= b1*b1, "phase variance")
    # Moving active set saturates the correction exactly.
    for n in (2, 3, 10, 100, 1000):
        b1, b2, mass = F(1, n), F(1, n), F(1, n)
        require(mass*b2/b1**2 == 1 and mass < 1, "moving phase correction")


def saturation_checks():
    # Positive spectral masses in (Z3) at radii R=t^2, using exact ratios.
    for t in (2, 4, 10, 32, 256, 4096):
        R = t*t
        mass = F(1, t**13)
        root_s = F(1, t**3)
        require(mass/root_s**4 == F(1, t), "Z3 local integrability")
        require(R**6*mass/(1+R*root_s)**8 < F(1, t), "Z3 F8 weight")
        require(R**5*mass/(2*root_s) == F(1, 2), "Z3 Euclidean enhancement")
        require(F(t**11, R**16) == F(1, t**21), "Z3 old peaks")
    for u, N, M, y in product((F(1, 3), F(1), F(7, 3)), (7, 8, 10),
                              (10, 11, 25), (F(0), F(1, 9), F(9), F(100))):
        require((1+y)**N/(1+u*y)**M <= max(1, u**(-N)), "Z2 dilate")


def vertical_checks():
    # Pythagorean parametrization ensures exact t^2+ell^2=1.
    from math import atan
    for n in (3, 7, 29, 70, 501, 5001, 100001):
        t = F(2*n, n*n+1)
        ell = F(n*n-1, n*n+1)
        ch, sh = 1/t, ell/t
        require(ch*ch-sh*sh == 1, "real boost")
        require((t*sh)**2-ell**2 == 0, "V5 sphere argument")
        require(t*2*sh**2*t-2*ell**2 == 0, "V5 angular derivative")
        require(t*ch == 1, "V5 exact energy")
        delta = F(1, 50)
        alpha = F(3, 4)
        require(alpha+12*delta < 1 and 5*delta > 4*delta*(1+delta),
                "V6 near geometry")
        if n >= 29:
            require(ell > alpha+11*delta, "V6 remote geometry")
        p = 2/pi*atan(float(delta/t))
        require(0 < p < 1 and 1-p <= float(2*t/delta)/pi,
                "Poisson weight defect")
        for E, r in [(F(1), F(0)), (F(3), F(2)), (F(5), F(5))]:
            for a in (F(-1), F(0), F(1)):
                require(0 <= t*(ch*E+sh*r*a) <= 2*E, "V4 uniform bound")


def main():
    audit()
    print("PASS  第 87 轮旋转、帽界、正方形非凸对照")
    noncommutative()
    print("PASS  四阶交换子恒等式与八阶内的有序 Wick 配对")
    shell_symbols()
    print("PASS  光锥坐标、双旋度、热核阶数与 Ward 几何")
    complex_kernels()
    print("PASS  球面解析核、有理 Cauchy 核、误差函数与 Fresnel 号")
    matching_and_scales()
    print("PASS  横向分块、两对匹配、尺度指数与视界支撑")
    representation_checks()
    photon_checks()
    print("PASS  轴上系数、零旋转、两体复极化和光子系数 12")
    variable_scales()
    mixing_checks()
    print("PASS  近似单位的逆、可变窗、伸缩指数和原混合四点修正")
    saturation_checks()
    print("PASS  饱和列的变尺度上界与零端反向对照")
    vertical_checks()
    print("PASS  复零向量球平均、切向导数、局域平台与 Poisson 权")
    values = constants()
    print("PASS  两体测度、自由标量系数、严格多项式阶与矩阵下界")
    for N, value in values.items():
        print(f"      N={N:2d}   π² × 下界 = {value}")
    print("以上为有限复算。未导入 Wilson 样本，未证明共同正隙。")


if __name__ == "__main__":
    main()

