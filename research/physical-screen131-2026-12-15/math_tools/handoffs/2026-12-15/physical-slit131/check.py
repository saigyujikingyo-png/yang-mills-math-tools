"""Offline finite tests for SL, SD, SX and SB. Python 3.10+, standard library.

All finite data are specified below. No file, network or random input is used.
The examples test steps of the argument, without asserting the Wilson hypotheses.
"""
import cmath
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import ceil, comb, exp, gcd, log, pi, sqrt


exact = Counter()
numeric = Counter()
residual = Counter()


def check(label, ok):
    if not ok:
        raise AssertionError(label)
    exact[label] += 1


def close(label, lhs, rhs, *, upper=False):
    diff = max(lhs - rhs, 0.0) if upper else abs(lhs - rhs)
    error = diff / max(1.0, abs(lhs), abs(rhs))
    if not error <= 2.0e-11:
        raise ArithmeticError((label, lhs, rhs, error))
    numeric[label] += 1
    residual[label] = max(residual[label], error)


def grid():
    # All positions in this routine are lattice indices, including both ends.
    for L, j0 in product(range(15, 34), range(2, 8)):
        modulus = 2 ** (j0 + 1)
        slope = 2 if L % 2 == 0 else 3
        stride = modulus // gcd(slope, modulus)
        roots = [y for y in range(3 * stride) if (L + slope*y) % modulus == 0]
        check("SL5 diagonal mesh", len(roots) == 3 and roots[1]-roots[0] == roots[2]-roots[1] == stride)
        if L % 2:
            check("SL5 odd obstruction", all((L + 2*y) % modulus for y in range(modulus)))
        for y in roots:
            X = L + slope*y
            check("SL5 even layers", X % modulus == 0 and (X // 2**j0) % 2 == 0)
            for bstar, p in product((4, 8, 14), (0, 1, 9, 100, 1000000)):
                g = (bstar+1+p)*X - bstar*L
                rate = slope*(bstar+1+p)
                # Multiply the radius inequality by 8*(bstar+1).
                check("SL6 disk independent of order",
                      (8*g-4*(1+p)*L)*(bstar+1) >= rate*L)

    # The doubled tangential coordinate avoids a fractional lattice.
    for X, p, q in product((8, 16, 24), range(3), range(3)):
        A = (2*4+2+p+q)*X

        def skew(x, t):
            turns, normal = divmod(x+t, X)
            return normal, (t-x+turns*X) % (2*A)

        vertices = {skew(x, t) for x, t in product(range(X), range(A))}
        check("SL5 quotient", len(vertices) == X*A and all((u-y2) % 2 == 0 for u, y2 in vertices))
        check("SL5 seam order", 2*A//gcd(X, 2*A) == 2*(10+p+q))
        for x, t in product((0, 1, X-1), (0, X-1, X, A-1)):
            check("SL5 periods", skew(x, t) == skew(x+X, t) == skew(x, t+A))
            # A single physical (1,1) move changes the lifted normal by 2.
            u, y2 = skew(x, t)
            m, unew = divmod(u+2, X)
            check("SL5 diagonal step", skew(x+1, t+1) == (unew, (y2+m*X) % (2*A)))
        check("SL5 wrong seam", (0, (-X) % (2*A)) != skew(X, 0))
        for v in (2*(X//4), 2*X):
            m = 2*A//v
            check("SL5 untwist", (-A+m*(v//2), A+m*(v//2)) == (0, 2*A))
            check("SL5 area", v*A == (v//2)*(2*A))

    # a=1/1024. w=2000 is far larger than the old d/2=258 ceiling.
    d, w, rho, bstar, R = 516, 2000, 4, 4, 524288
    for L in (2064, 2065):
        slope = 2 if L % 2 == 0 else 3
        y = next(i for i in range(R, R+64) if (L+slope*i) % 64 == 0)
        X = L+slope*y
        check("SL5 wide margin", 100*rho < min(d, L, 1024) and bstar*L > 4*w+24*rho
              and 2*w > d and R > 100*(L+w+1024))
        for p, q in product((0, 1, 6, 33), repeat=2):
            A, center = (2*bstar+2+p+q)*X, (bstar+1+p)*X
            check("SL5 centers", center % X == 0 and (A-center) % X == 0)
            check("SL5 fixed slots", (center-bstar*L)+(A-center-bstar*L)+2*bstar*L == A)
        for tau in (-w-2*rho, -w, -1, 0, 1, w, w+2*rho):
            lo, hi = w+3*rho-abs(tau), w+4*rho-abs(tau)
            for v in (-rho//2, 0, lo, hi, hi+rho//2):
                s = v if tau >= 0 else -v
                for r1, r2 in product((-1, 0, 1), repeat=2):
                    c1, c2 = tau+r1+s, -tau-r2+s
                    check("SL3 slot", max(abs(c1), abs(c2)) <= w+19*rho//4
                          and 2*max(abs(c1), abs(c2))+w < bstar*L)
                    if lo <= v <= hi:
                        check("SL3 exterior", 4*(abs(c1)-w) >= 11*rho)
                    for u, z in product((-2, 0, 2), repeat=2):
                        dx, dt = u+z, z
                        g1, g2 = d+y, L-3*d+(slope-1)*y
                        # U occupies [0,d], V occupies [d+g1,2d+g1].
                        left = g1 + min(c1, c2) + dx+dt - w
                        right = g2 - max(c1, c2) - dx-dt - w
                        check("SL5 projected gaps", min(g1+dx, g2-dx, left, right) > 2*rho)
                        check("SL5 projection estimate", min(left, right) >= d+y-w
                              -max(abs(tau+s), abs(tau-s))-rho//4-abs(u+2*z))
                        check("SL5 tangential coordinate", dt-dx == -u and dx+dt == u+2*z)
        check("SL5 old projection fails", d-w < 0 < d+y-w)


def matrix(n, f):
    return tuple(tuple(f(i, j) for j in range(n)) for i in range(n))


def transpose(a):
    return tuple(zip(*a))


def adjoint(a):
    return tuple(tuple(z.conjugate() for z in row) for row in transpose(a))


def matmul(a, b, *rest):
    cols = transpose(b)
    c = tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in cols) for row in a)
    return matmul(c, *rest) if rest else c


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def linear(terms):
    terms = list(terms)
    return matrix(len(terms[0][1]), lambda i, j: sum(c*m[i][j] for c, m in terms))


def cold():
    # Two slow groups on h labels, with exact lumping by pair type.
    for m in (3, 4, 6, 8, 10):
        h, T = 2**m, m*m
        slow = 1-Q(1, 2**T)

        def kernel(s, pair):
            block = Q(2, h) if pair != 2 else 0
            return Q(1, h) + slow**s*(block-Q(1, h)) + Q(1, 2)**s*(int(pair == 0)-block)

        rows = (h, h*(h//2-1), h*h//2)
        norm = 1 + slow**T + (h-2)*Q(1, 2)**T
        check("SL1 peak and tail", h*Q(1, 2)**m == 1 and h*Q(1, 2)**T <= Q(1, 2**m))
        check("SL2 diagonal", h*kernel(T, 0) == norm)
        for B in range(4):
            # g_a are normalized class indicators. Their mixture gives 1/h
            # on each same-class endpoint pair before multiplying by K_B.
            actual = [kernel(B, i)*kernel(T-B, i)/norm for i in range(3)]
            grouped = [kernel(B, i)/h if i < 2 else 0 for i in range(3)]
            error = sum(n*abs(x-y) for n, x, y in zip(rows, actual, grouped))
            check("SL2 total mass", sum(n*x for n, x in zip(rows, actual)) == 1)
            check("SL2 same label", sum(n*x for n, x in zip(rows, grouped)) == (1+slow**B)/2)
            check("SL2 group error", error <= 4*(T+h*2**B)*Q(1, 2**T))
            check("SL1 ordinary trace", h*2**B*kernel(B, 0) == h-2+2**B+(2*slow)**B)

        # Same spectrum I+(2^s-1)vv*, very different diagonal probabilities.
        def prob(s, v1sq):
            return (1+(2**s-1)*v1sq)/(h-1+2**s)

        check("AC2 same spectrum", prob(T, Q(1, h)) == prob(2, Q(1, h)) == Q(1, h))
        v1sq = 1-Q(1, h)
        check("AC2 rare set", prob(2, v1sq) <= Q(4, h) and prob(T, v1sq) >= 1-Q(2, h))


def multiply_poly(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def polynomial(n, cut):
    out = [0]*(n+1)
    for k in range(ceil(n*cut), n+1):
        for j in range(n-k+1):
            out[k+j] += comb(n, k)*comb(n-k, j)*(-1)**j
    return out


def evaluate(p, x):
    y = 0
    for c in reversed(p):
        y = c+x*y
    return y


HAD = matrix(4, lambda i, j: Q((-1)**((i & j).bit_count()), 2))


def spectral(values):
    return matrix(4, lambda i, j: sum(HAD[i][k]*values[k]*HAD[j][k] for k in range(4)))


def roots(alpha):
    return (Q(1), Q(15, 16), alpha, alpha*Q(15, 16))


@cache
def kernel(alpha, steps):
    if steps < 0:
        raise ValueError("negative real step")
    return spectral([(z/alpha)**steps for z in roots(alpha)])


@cache
def insertion(alpha, span, t, reverse=False):
    # W, before multiplying by the *original* scalar exp(-c_n b_0).
    # Read ordered endpoint pairs. Coincident observation times share one state.
    d, mid = (-1 if reverse else 1), span//2
    order = (mid-d, mid+d, mid+t-d, mid+t+d)
    times = sorted(set(order))
    mat = [[0]*4 for _ in range(4)]
    for states in product(range(4), repeat=len(times)):
        path = dict(zip(times, states))
        i, j, k, l = (path[s] for s in order)
        u, v = 4*i+j, 4*k+l
        value = Q(((u+2)*(v+3)+u+2*v) % 13-6, 6)
        for x, y in zip(times, times[1:]):
            value *= kernel(alpha, y-x)[path[x]][path[y]]
        mat[states[0]][states[-1]] += value
    return matmul(kernel(alpha, times[0]), mat, kernel(alpha, span-times[-1]))


def filters():
    L, bstar, alpha0 = 2, 8, Q(2, 3)
    b0, zstar, cut = bstar*L, alpha0**L, Q(7, 8)**L
    check("SL3 cut", zstar**3 < cut**8 < zstar**2 and
          [x**L >= cut for x in roots(alpha0)] == [True, True, False, False])
    for n in (1, 2, 3, 6, 12, 24):
        p = polynomial(n, cut)
        check("SL4 coefficients", sum(map(abs, p)) <= 3**n)
        for x in (Q(0), Q(1, 3), cut, Q(1), Q(7, 5), Q(4)):
            expected = sum(comb(n, j)*x**j*(1-x)**(n-j) for j in range(ceil(n*cut), n+1))
            check("SL4 polynomial", evaluate(p, x) == expected)
        coeff = multiply_poly([zstar**(j+3)*c for j, c in enumerate(p)], [1, -2, 1])
        check("SL4 double zero", sum(coeff) == sum((j+1)*c for j, c in enumerate(coeff)) == 0)
        for x in roots(alpha0):
            z, Z = x**L, (x/alpha0)**L
            check("SL4 origin", Z*evaluate(coeff, Z) == z*(z-zstar)**2*evaluate(p, z))
        for h in (8, 1024, 2**20):
            # One zero in the filter would leave a sqrt(h) absolute cost.
            check("SL4 cancel before absolute values",
                  h*abs(sum(coeff)) == 0 and h*sum(map(abs, coeff)) > 0)
    check("SL4 outside probability", evaluate(polynomial(2, cut), Q(2)) > 1)
    check("SL3 transpose needed", trace(matmul(((0, 1), (-1, 0)), ((0, 1), (-1, 0)))) == -2)
    close("SL3 conjugate needed", 1j*1j, -1)
    close("SL3 Hermitian square", 1j*(-1j), 1)

    weights = {-1: Q(1, 3), 0: -1, 1: Q(1, 2)}

    def B(alpha, span, tau, s, second):
        return linear((d, insertion(alpha, span, (-1 if second else 1)*(tau+r)+s, second))
                      for r, d in weights.items())

    for alpha, Pz in ((alpha0, L), (Q(3, 5), 4), (Q(4, 5), 5)):
        bz = bstar*Pz
        for t in range(-5, 6):
            G = insertion(alpha, bz, t)
            check("SL3 actual reflection", transpose(G) == insertion(alpha, bz, -t, True))
            check("SL3 real domination", all(abs(G[i][j]) <= kernel(alpha, bz)[i][j]
                                           for i, j in product(range(4), repeat=2)))
        for n in (1, 3, 5):
            p = polynomial(n, cut)
            coeff = multiply_poly([zstar**(j+3)*c for j, c in enumerate(p)], [1, -2, 1])
            Z = [(x/alpha)**Pz for x in roots(alpha)]
            f = [zstar**3*z*(z-1)**2*evaluate(p, zstar*z) for z in Z]
            filt = spectral(f)
            terms = [(c, (bstar+1+j)*Pz-b0) for j, c in enumerate(coeff) if c]
            check("SL4 operator expansion",
                  filt == linear((c, kernel(alpha, (1+j)*Pz)) for j, c in enumerate(coeff)))
            for tau, s in ((0, 0), (1, 2), (-1, -2)):
                left, right = (B(alpha, bz, tau, s, side) for side in (False, True))
                square = trace(matmul(left, filt, right, filt))
                fixed = [B(alpha, b0, tau, s, side) for side in (False, True)]
                expanded = sum(c*d*trace(matmul(fixed[0], kernel(alpha, a), fixed[1], kernel(alpha, b)))
                               for c, a in terms for d, b in terms)
                check("SL5 two fixed slots", square*alpha0**(2*b0) == expanded*alpha0**(2*b0))
                if s == 0:
                    h = matmul(HAD, left, HAD)
                    check("SL3 compressed square", square == sum(f[i]*f[j]*h[i][j]**2
                          for i, j in product(range(4), repeat=2)))
                    if alpha == alpha0:
                        F = [z*(z-zstar)**2 if z >= cut else Q(0)
                             for z in (x**L for x in roots(alpha0))]
                        exact_square = trace(matmul(left, spectral(F), right, spectral(F)))
                        floor = min(F[:2])**2*sum(h[i][j]**2 for i, j in product(range(2), repeat=2))
                        check("SL3 projection", exact_square >= floor > 0)
                        err = sum(abs(x-y) for x, y in zip(F, f))
                        check("SL3 replacement", abs(square-exact_square)*alpha0**(2*b0)
                              <= sum(map(abs, weights.values()))**2*err*(max(F)+max(f)))


def derivatives():
    # Real interval bounds from the endpoints of each exponential, used
    # independently of the Taylor formula for the shifted complex kernel.
    mu = [log(float(x) / 0.95) for x in (1.0, 0.98, 0.91, 0.98*0.91)]

    def heat(t):
        return [cmath.exp(t*x) for x in mu]

    def packed(values):
        return matrix(4, lambda i, j: sum(float(HAD[i][k]*HAD[j][k])*values[k]
                                          for k in range(4)))

    def shifted(g, step):
        base, moved = heat(g), heat(g+step)
        first = [step*x*z for x, z in zip(mu, base)]
        diff = [z-b for z, b in zip(moved, base)]
        rem = [z-b for z, b in zip(diff, first)]

        def bound(scale):
            return sum(x*x*max(exp(scale*g*x), exp(scale*(g+step.real)*x)) for x in mu)

        hs = sqrt(sum(abs(x)**2 for x in diff))
        trace_rem = sum(map(abs, rem))
        close("SL6 HS", hs, abs(step)*sqrt(bound(2)), upper=True)
        close("SL6 trace remainder", trace_rem, abs(step)**2*bound(1)/2, upper=True)
        return tuple(packed(m) for m in (base, moved, first, diff, rem)), hs, trace_rem

    u, v = 1.5, 2.5
    band1, band2 = packed(heat(u)), packed(heat(v))
    if min(z.real for mat in (band1, band2) for row in mat for z in row) < 0:
        raise ArithmeticError("positive real slot required")
    tests = [(i, j, k, l, band1[i][j]*band2[k][l]*(((3*i+j*k+4*l) % 9-4)/4))
             for i, j, k, l in product(range(4), repeat=4)]

    def reading(a, b):
        # A permutation at the final seam. Absolute values preserve its norm.
        return sum(c*a[j][k]*b[l][(i+1) % 4] for i, j, k, l, c in tests)

    for g in (0.5, 1, 4, 8, 16, 32, 96):
        r = 0.125
        diff = sum(a.real+b.real-2*c.real for a, b, c in zip(heat(g+r), heat(g-r), heat(g)))
        close("SL6 second difference", r*r*sum(x*x*exp(g*x) for x in mu), diff, upper=True)
    for p, q in product((0, 2, 5), repeat=2):
        for a, b in ((1, -1), (2, -2), (1, 2), (2*(9+p), 2*(9+q)), (3*(9+p), 3*(9+q))):
            for step in (-1/36, 1j/40, (3+4j)/200):
                g, h = 2*(1+p), 2*(1+q)
                (x0, x, dx, xd, xr), hx, rx = shifted(g, a*step)
                (y0, y, dy, yd, yr), hy, ry = shifted(h, b*step)
                rem = reading(x, y) - reading(x0, y0) - reading(dx, y0) - reading(x0, dy)
                cross, one, two = reading(xd, yd), reading(xr, y0), reading(x0, yr)
                C = exp((u+v)*max(mu))
                close("SL6 joint identity", rem, cross+one+two)
                close("SL6 two differences", abs(cross), C*hx*hy, upper=True)
                close("SL6 first gap", abs(one), C*rx*exp(h*max(mu)), upper=True)
                close("SL6 second gap", abs(two), C*ry*exp(g*max(mu)), upper=True)
                close("SL6 combined cost", abs(rem),
                      C*(hx*hy+rx*exp(h*max(mu))+ry*exp(g*max(mu))), upper=True)

    # lambda=+/-1/m on h=m^2 directions. The trace derivative cancels,
    # whereas an inserted sign picks up the full absolute sum.
    for m in (2, 4, 16, 128, 1024):
        h = m*m
        check("SL6 absolute derivative obstruction", h*Q(1, m*m) == 1 and h*Q(1, m) == m)
        close("SL6 signed secant", abs(m*(exp(1/m)-exp(-1/m))/2), 2, upper=True)
        close("SL6 absolute growth", m, m*(exp(1/m)+exp(-1/m))/2, upper=True)


def interpolation():
    # A nonuniform actual grid. The null vector is found by divided differences.
    for k in range(1, 19):
        nodes = [Q(2*i*i-k*k, 8*k*k) for i in range(k+1)]
        weights = []
        for x in nodes:
            row = Q(1)
            for y in nodes:
                if x != y:
                    row /= x-y
            weights.append(row)
        norm = sum(map(abs, weights))
        weights = [x/norm for x in weights]
        for j in range(k+1):
            moment = sum(a*x**j for a, x in zip(weights, nodes))
            check("SL7 exact moments", moment == (1/norm if j == k else 0))
        check("SL7 l1", sum(map(abs, weights)) == 1)
        rem = sum(a/(1-x) for a, x in zip(weights, nodes))
        check("SL7 analytic tail", 0 < rem <= Q(8, 7)*Q(1, 8)**k)

    # Chebyshev double majorant, half-disk harmonic measure, and dyadic propagation.
    sigma = Q(4, 3)
    ratio = sigma*sigma/2
    total = (1+ratio)/(1-ratio)**2
    check("SL7 double series", total == 153 and Q(3, 2)**2/2 > 1)
    for n in range(25):
        shell = sum(sigma**(j+k)/2**n for j, k in product(range(n+1), repeat=2) if max(j, k) == n)
        check("SL7 shell", shell <= (2*n+1)*ratio**n)
    for a, b in product(range(-16, 17), repeat=2):
        if a*a+b*b <= 16**2:
            x, y = Q(a, 64), Q(b, 64)
            check("SL7 harmonic measure", 2*abs(y)/(1-x*x-y*y) <= Q(8, 15) < 1)
    for j0 in (0, 3, 9, 100, 1000):
        theta = Q(1, 2**(j0+1))
        kappa_prime, cost, gamma = 2*theta, 37, Q(1, 7)
        delta = kappa_prime/(4*cost)
        exponent = min(kappa_prime/2, gamma*delta)
        for k in (1, 2, 11, 2**(j0+9), 2**(j0+16)):
            n = max(1, int(delta*k))
            check("SL7 order balance", cost*n-kappa_prime*k <= cost-exponent*k
                  and -gamma*n <= gamma-exponent*k)
        rho = Q(1, 2048)
        beta = rho*theta/4
        check("SD6 two scales", 2*beta*(1-theta)-(rho-beta)*theta <= -rho*theta/2)

    # Finite Blaschke powers on the unit disk. The maximum on a subdisk
    # with real center is attained at one of its real diameter endpoints.
    # Start with a real interval about 1/4 and move eight radii to zero.
    for a, m in product((Q(7, 32), Q(1, 4), Q(9, 32)), (1, 2, 4, 8, 16, 32)):
        def envelope(y, radius):
            return max(abs((x-a)/(1-a*x))**m for x in (y-radius, y+radius))

        y, r = Q(1, 4), Q(1, 32)
        delta = envelope(y, 4*r)
        check("SL8 initial disk", envelope(y, r)**2 <= delta < 1)
        for _ in range(8):
            check("SL8 three circles", envelope(y-r, r)**2 <= envelope(y, 2*r)**2
                  <= envelope(y, r)*envelope(y, 4*r) <= envelope(y, r))
            y -= r
        check("SL8 final exponent", y == 0 and (a**m)**(2**9) <= delta)

    # On the actual circle the centered inverse bound does not require
    # a shift generating the whole grid. Constants attain the bound.
    for n, d, z in product((4, 6, 9, 12), (1, 2, 3, 6), (Q(2), Q(4, 3), 1+Q(1, 1024))):
        gap = z+1/z-2

        def difference(f):
            return [f[(i+d) % n]+f[(i-d) % n]-(z+1/z)*f[i] for i in range(n)]

        for f in ([1]*n, [(-1)**i for i in range(n)], [(3*i+5*i*i) % 11-5 for i in range(n)]):
            v = f
            for m in range(1, 6):
                v = difference(v)
                check("SL8 inverse on grid", max(map(abs, v)) >= gap**m*max(map(abs, f)))
                if f == [1]*n:
                    check("SL8 sharp constant", v == [(-gap)**m]*n)


def orientations():
    # Actual cyclic shifts and complex directed readings. Even grids have a
    # second exterior root at Nyquist, so g_a need not be individually fixed.
    for n in (3, 4, 5, 6, 8):
        top = (0, n//2) if n % 2 == 0 else (0,)
        groups = len(top)
        alpha, slow = 0.62, 0.98

        def K(t):
            return matrix(n, lambda i, j: 1/n + slow**t*((groups if (i-j) % groups == 0 else 0)-1)/n
                          + alpha**t*(int(i == j)-(groups if (i-j) % groups == 0 else 0)/n))

        def character(p, v):
            return cmath.exp(2j*pi*((p*v) % n)/n)

        basis = matrix(n, lambda i, p: character(p, i)/sqrt(n))
        proj = matrix(n, lambda i, j: (groups/n if (i-j) % groups == 0 else 0.0))
        roots_n = [1 if i == 0 else (slow if i in top else alpha) for i in range(n)]
        w, slot = 2, 16
        base = K(w)
        a = matrix(n, lambda i, j: base[i][j]*complex((3*i+2*j+1) % 7-3, (i*i+3*j) % 5-2)/4)
        ad = adjoint(a)
        spec = matmul(adjoint(basis), a, basis)
        for i in range(n):
            close("SL9 positive control", sum(abs(a[i][j]) for j in range(n)), 1, upper=True)
            close("SL9 adjoint control", sum(abs(ad[i][j]) for j in range(n)), 1, upper=True)
        for v in range(n):
            reflected = matrix(n, lambda i, j: ad[(i+v) % n][(j+v) % n])
            moved = matmul(adjoint(basis), a, K(2), reflected, basis)
            for j, k in product(top, repeat=2):
                terms = [spec[j][i]*roots_n[i]**2*spec[k][i].conjugate() for i in range(n)]
                err = sum(terms)-character(k, v)*moved[j][k]
                close("SX4 right endpoint phase", err,
                      sum(terms[i]*(1-character(i, v)) for i in range(1, n)))
            for t in (-6, -3, 3, 6):
                s, outer = abs(t)-w, slot-w-abs(t)
                first, last = (a, reflected) if t > 0 else (reflected, a)
                direct = trace(matmul(proj, first, K(s), last, K(outer)))
                expected = 0j
                for i, j in product(range(n), top):
                    val, p = (spec[j][i], i-j) if t > 0 else (spec[i][j], j-i)
                    expected += roots_n[j]**outer*roots_n[i]**s*abs(val)**2*character(p, v)
                close("SD4 oriented spectrum", direct, expected)
                if v == 0:
                    close("SD4 positive mass", direct, abs(direct))

        # For a threshold sector, v=0 is the sum of squared norms.
        for col in (spec, adjoint(spec)):
            norm2 = sum(abs(col[i][j])**2 for i, j in product(range(n), top) if i not in top)
            response = [sum(abs(col[i][j])**2*character(i-j, v)
                            for i, j in product(range(n), top) if i not in top) for v in range(n)]
            close("SL9 zero displacement", response[0], norm2)
            close("SL9 nonzero differences", sum(response)/n, 0)


def spectrum():
    # A strict positive-kernel counterexample to obtaining AC6 from SL1 alone.
    # The h zero exponents are supplemented by log(2) and -j log(2), 1<=j<=m.
    for m in (4, 6, 8, 12, 18):
        h, T = 2**m, m*m
        masses = [(1-Q(1, h))*Q(1, 2**j)/(1-Q(1, 2**m)) for j in range(1, m+1)]
        check("AC6 rare pairs", sum(masses) == 1-Q(1, h))
        check("AC6 high response", sum(masses[1:]) == Q(1, 2)-Q(1, h))
        for s in (1, 2, 3, T):
            roots_s = [Q(1, 2**(s*j)) for j in range(1, m+1)]
            Z = h+2**s+sum(roots_s)
            prob = (2*m+(2**s-1)*sum(masses)+sum(roots_s)-m)/Z
            check("AC6 negative branches", sum((j+1)**2*x for j, x in enumerate(roots_s)) < 6)
            check("AC6 diagonal positivity", all(1+(2**s-1)*z/2+(x-1)/2 > 0 and
                  (2**s-1)*z/2-(x-1)/2 > 0 for x, z in zip(roots_s, masses)))
            if s == 2:
                check("AC6 ordinary rare", prob <= Q(m+4, h))
            if s == T:
                check("AC6 cold concentration", prob > 1-Q(2, h))

    # Recover each coefficient of the difference between two compact atomic
    # measures from the moments. Repeated zero is already combined.
    nodes = [Q(i, 7) for i in (-9, -5, -1, 0, 1, 4, 5, 8, 11)]
    signed = [Q(3*i % 7-2, 13) for i in range(len(nodes))]
    moments = [sum(z*x**j for z, x in zip(signed, nodes)) for j in range(len(nodes))]
    for i, x in enumerate(nodes):
        probe = [1]
        for y in nodes:
            if x != y:
                probe = multiply_poly(probe, [-y/(x-y), 1/(x-y)])
        check("SL9 moments determine weights", sum(c*m for c, m in zip(probe, moments)) == signed[i])
        check("SL9 Lagrange probes", all(evaluate(probe, y) == int(x == y) for y in nodes))


def conditional():
    # Two groups of four states. The eigenvalues on the group constant,
    # group contrast, and orthogonal complement are 1, slow, and fast.
    n = 8
    class_proj = matrix(n, lambda i, j: Q(int(i//4 == j//4), 4))
    for m in (3, 6, 9):
        slow, fast = 1-Q(1, 2**(2*m)), Q(1, 2**m)

        def K(s):
            return matrix(n, lambda i, j: Q(1, n) + slow**s*(class_proj[i][j]-Q(1, n))
                          + fast**s*(int(i == j)-class_proj[i][j]))

        def bundle(w, f):
            a = K(w)
            return [matrix(n, lambda i, j: a[i][j]*int(f(i, j) == l)) for l in range(3)]

        U = bundle(1, lambda i, j: (i+2*j+i*j) % 3)
        V = bundle(2, lambda i, j: (i*i+3*j+j*j) % 3)
        for a in (0, 1):
            g = tuple(Q(int(i//4 == a), 2) for i in range(n))
            gt = transpose((g,))

            def read(x):
                return matmul((g,), x, gt)[0][0]

            for s in (1, 2, 4):
                Kgap = K(s)
                for op in U + [transpose(x) for x in U]:
                    y = matmul(op, gt)
                    z = matmul(linear([(1, Kgap), (-1, class_proj)]), y)
                    check("SL10 fast tail", sum(row[0]**2 for row in z)
                          <= max(fast**s, 1-slow**s)**2*sum(row[0]**2 for row in y))
                left = [read(x)/read(K(1)) for x in U]
                right = [read(y)/read(K(2)) for y in V]
                joint = [[read(matmul(x, Kgap, y))/read(K(3+s)) for y in V] for x in U]
                check("SL11 true mass", sum(map(sum, joint)) == sum(left) == sum(right) == 1)
                error = sum(abs(joint[i][j]-left[i]*right[j]) for i, j in product(range(3), repeat=2))
                check("SL11 joint norm", error <= 16*(fast**s+1-slow**(3+s)))

    # Product-test norm by exhaustive sign search. The offered rank is an
    # upper bound from the displayed factorization, without a numerical SVD.
    for k, seed in product(range(1, 5), range(17)):
        a = [[((i+2)*(l+1)+seed*i) % 7-3 for l in range(k)] for i in range(4)]
        b = [[((j+1)*(l+3)+seed*l) % 9-4 for j in range(5)] for l in range(k)]
        d = matmul(a, b)
        test = max(sum(abs(sum(s*x for s, x in zip(sign, col))) for col in transpose(d))
                   for sign in product((-1, 1), repeat=4))
        check("SL11 rank and product norm", sum(sum(map(abs, row)) for row in d) <= k*test)


def add_shift(dst, src, multiplier, shift, n):
    """Exact addition of multiplier*z**shift*src modulo z**n-1."""
    for r, x in src.items():
        a = (r+shift) % n
        dst[a] = dst.get(a, 0) + multiplier*x
        if not dst[a]:
            del dst[a]


def add_product(dst, x, y, scale, n):
    for r, c in x.items():
        add_shift(dst, y, scale*c, r, n)


def characters():
    # Each coefficient is kept in Z[z]/(z^n-1). Exact reconstruction there
    # implies the identity at exp(2*pi*i/n), without using floating phases.
    for D, odd in product(range(1, 8), (0, 1)):
        k = 36*D
        n = 4*k+odd
        step = (n+k)//(2*k)
        chars = [0, n//2, 1, n-1, n//2+1, n-2, 2][:D]
        powers = [(step*p) % n for p in chars]
        check("SD3 actual positions", all(8*abs(2*((k+l)*step)-n) <= n for l in range(D)))
        if not odd and D >= 2:
            check("SD3 collision", powers[0] == powers[1] and chars[0] != chars[1])
        q = [{0: 1}]
        h = [{0: 1}] + [{} for _ in range(k-1)]
        for d, power in enumerate(powers, 1):
            q.append({})
            for j in range(d, 0, -1):
                add_shift(q[j], q[j-1], -1, -power, n)
            for j in range(1, k):
                add_shift(h[j], h[j-1], 1, -power, n)
                check("SD3 inverse coefficients", sum(h[j].values()) == comb(j+d-1, d-1))
        for j in (0, 1, k-1):
            part = {}
            for i in range(min(j, D)+1):
                add_product(part, q[i], h[j-i], 1, n)
            check("SD3 truncation", part == ({0: 1} if j == 0 else {}))
        b = [{} for _ in range(D)]
        for l in range(D):
            for i in range(l+1, D+1):
                add_product(b[l], q[i], h[k+l-i], -1, n)
        norm = sum(sum(map(abs, x.values())) for x in b)
        check("SD3 growth", norm <= 2**D*comb(k+D-1, D) <= 2**(k+2*D))
        for power in powers:
            value = {}
            for l, x in enumerate(b):
                add_shift(value, x, 1, power*(k+l), n)
            check("SD3 exact zero displacement", value == {0: 1})

    # Truncated power series for the separated-arc counterexample.
    # (sum c_j z^j)^4 = 1/(1-z) certifies the exponent 1/4.
    c = [Q(1)]
    for j in range(1, 97):
        c.append(c[-1]*Q(4*j-3, 4*j))
        check("SD7 positive coefficients", c[-1] >= Q(1, 4*j))
    square = multiply_poly(c, c)
    fourth = multiply_poly(square[:len(c)], square[:len(c)])
    check("SD7 series identity", fourth[:len(c)] == [1]*len(c))
    for bound in (8, 16, 32, 64):
        labels = {j-k for j, k in product(range(bound), repeat=2)
                  if j+k < bound and (j == k or (j-k) % 4)}
        check("SD7 linear many modes", len(labels) == 1+3*bound//2)
        check("SD7 no low aliasing", len({p % (2*bound+1) for p in labels}) == len(labels))
    # A signed alternating measure can continue past its convergence line.
    # For u=1/2, sum (-1)^j u^(2j+1) at one outer time equals 1/(2 cosh t).
    for u in (Q(1, 2), Q(1, 3), Q(1, 5)):
        check("SD7 signed counterexample", u/(1+u*u) == (1/u)/(1+(1/u)**2))
        check("SD7 divergent continuation", (1/u)**9 > (1/u)**7 > 1)


def slit():
    # An occupied arc wraps through the cut before alignment. Only after
    # increasing the common gap do the translated arcs become disjoint.
    for L in (17, 18, 33, 34):
        occupied = set(range(L-2))
        for shift in range(L):
            moved = {(x+shift) % L for x in occupied}
            check("SX4 large supports", len(occupied & moved) >= L-4)
            check("SX4 align a slit", {(x-shift) % L for x in moved} == occupied)
        for y in range(4*L, 8*L+1):
            X = L+y
            second = {(x+2*L) % X for x in occupied}
            check("SX4 auxiliary gaps", min(second)-max(occupied) >= L and
                  X+min(occupied)-max(second) >= L)

    # All powers are evaluated at positive rational ratios. This includes
    # a common shift root and arbitrarily close pairs of distinct roots.
    values = (Q(1, 4), Q(1, 2), Q(1), Q(2), Q(2)+Q(1, 2**20))
    for m, u, v in product((3, 4, 7), values, values):
        plus = [Q(1)]
        minus = [Q(1)]
        for _ in range(m):
            plus = multiply_poly(plus, [1, -u])
            minus = multiply_poly(minus, [-v, 1])
        for r in values:
            check("SX8 positive multiplier", evaluate(plus, r/u) == (1-r)**m)
            check("SX8 negative multiplier", evaluate(minus, v/r) == (v*(1/r-1))**m)
        # Factor each term through the appropriate m-th difference and
        # leave at most m-1 forward shifts. No division by 1-u*v is used.
        order = 2*m-1
        lhs = [Q(0)]*(order+1)
        for r in range(order+1):
            i, j = r, order-r
            if i >= m:
                p, i = plus, i-m
            else:
                p, j = minus, j-m
            check("SX10 residual order", i >= 0 and j >= 0 and i+j == m-1)
            for _ in range(i):
                p = multiply_poly(p, [1, -u])
            for _ in range(j):
                p = multiply_poly(p, [-v, 1])
            lhs = [x+comb(order, r)*u**(order-r)*y for x, y in zip(lhs, p)]
        check("SX10 identity", lhs == [(1-u*v)**order]+[0]*order)
        if u*v == 1:
            check("SX10 resonance", not any(lhs) and evaluate(plus, v) == evaluate(minus, v) == 0)

    # Positive four-state transfer with a resonant pair of external roots.
    z = [Q(2), Q(1), Q(1), Q(1, 2)]
    W = spectral(z)
    G = matrix(4, lambda i, j: W[i][j]*Q((2*i+3*j+i*j) % 9-4, 4))
    spec = matmul(HAD, G, HAD)
    check("SX12 resonance is present", min(map(min, W)) > 0 and spec[0][3] != 0 and z[0]*z[3] == 1)
    for m in (3, 4, 7):
        b = [x**12*(x-1)**(2*m) for x in z]
        n = 4*m-2
        target = sum(b[i]*b[j]*(z[i]*z[j]-1)**n*spec[i][j]**2
                     for i, j in product(range(4), repeat=2))
        result = 0
        for l in range(n+1):
            D = spectral([a*x**l for a, x in zip(b, z)])
            terms = [((-1)**p*comb(2*m, p), spectral([x**(12+l+p) for x in z]))
                     for p in range(2*m+1)]
            check("SX12 real powers", D == linear(terms))
            result += (-1)**l*comb(n, l)*trace(matmul(G, D, transpose(G), D))
        check("SX12 square trace", target == result and result > 0)
        for X, x in product(range(1, 10), (Q(0), Q(1, 4), Q(1), Q(2), Q(1)-Q(1, 2**14),
                                              Q(1)+Q(1, 2**14))):
            f, d = x**X*(x**X-1)**2, x*(x-1)**2
            check("SX13 weights", x**12*(x-1)**(2*m) <= 2**10*f*d)

    for alpha, theta, kappa in product((Q(1, 10000), Q(1, 7), Q(1)),
                                       (Q(1, 2**80), Q(1, 3)), (Q(1, 8), Q(1, 1024))):
        m = 3+ceil(12/(alpha*theta))
        sigma = kappa*alpha*theta/12
        check("SX15 rank exponent", (Q(6, m-2)+3*sigma/kappa)/theta < alpha)


def bridge():
    # A rank-two positive law with one signed product, plus a small
    # diagonal perturbation. The distinguished atom can have density > R.
    for n in (3, 5, 7, 12):
        q = [Q(1, 1+n*n)]+[Q(n*n, (1+n*n)*(n-1))]*(n-1)
        t = [n]+[-Q(1, n)]*(n-1)
        approx = matrix(n, lambda i, j: q[i]*q[j]*(1+t[i]*t[j]))
        check("SB3 signed factors", min(map(min, approx)) == 0 and list(map(sum, approx)) == q)
        for delta in (Q(0), Q(1, 50)):
            P = matrix(n, lambda i, j: (1-delta)*approx[i][j]+delta*int(i == j)*q[i])
            for R in (1, 2, 5, 12):
                discarded = sum(x for x, z in zip(q, t) if abs(z) > R)
                for test in (lambda i, j: i == j, lambda i, j: i+j == 0,
                             lambda i, j: 2*i+j < n, lambda i, j: i*j % 3 == 1):
                    edges = [(i, j) for i, j in product(range(n), repeat=2) if test(i, j)]
                    actual = sum(P[i][j] for i, j in edges)
                    ref = sum(q[i]*q[j] for i, j in edges)
                    check("SB3 density truncation", actual <= 2*delta+2*discarded+2*R*R*ref)

    # Conditional on a common label j, each report is a uniformly random
    # b-element set containing j. Two reports hide this property very well.
    for r in (2, 3, 4, 6, 9):
        h, b = r**3, r**2
        weight = [Q(comb(b, j)*comb(h-b, b-j), comb(h, b)) for j in range(b+1)]
        ratio = [Q(h*j, b*b) for j in range(b+1)]
        check("SB3 two-list law", sum(weight) == sum(p*z for p, z in zip(weight, ratio)) == 1)
        variance = sum(p*(z-1)**2 for p, z in zip(weight, ratio))
        norm = sum(p*abs(z-1) for p, z in zip(weight, ratio))
        check("SB3 two-list obstruction", norm**2 <= variance == Q((h-b)**2, b*b*(h-1)))
        check("SB6 four reports", h*Q(b, h)**4 == Q(1, r))

    # Exact fixed-class paths. Label kernel I+(2^t-1)11*/h and a pair of
    # signs with contrast 2^{-t}. A constrained segment has mass a(t).
    def B(t):
        return matrix(2, lambda i, j: (1+(-1)**(i+j)*Q(1, 2**t))/2)

    def average(a):
        return sum(map(sum, a))/2

    for h in (3, 5, 11):
        def a(t):
            return 1+Q(2**t-1, h)

        for k in (1, 2, 3, 4):
            check("SB7 Jensen", 1 <= a(2)**(2*k) <= a(4*k))
            check("SB9 slot survival", a(2)**(4*k)*a(3) <= a(8*k+3))
            # Signs recorded in adjacent slots. Replacing the separating
            # gaps by the exact projection gives an independent product.
            for s in (1, 2, 5):
                joint = {}
                for seq in product(range(2), repeat=k):
                    mass = Q(1, 2)
                    for i, j in zip(seq, seq[1:]):
                        mass *= B(2+s)[i][j]
                    joint[seq] = mass
                independent = Q(1, 2**k)
                error = sum(abs(x-independent) for x in joint.values())
                check("SB5 joint law", sum(joint.values()) == 1 and error <= (k-1)*Q(1, 2**(2+s)))
                check("SB5 class factor", a(2)**k*a(s)**(k-1) <= a(2*k+s*(k-1)))
            for j in range(h):
                # y is the exponentiated tilt. No floating logarithms.
                y = 1+Q(j+1, h)
                C = matrix(2, lambda x, z: B(2)[x][z]*y**int((x+2*z+j) % 3 == 0))
                centered = matmul(B(1), C, B(1))
                actual = average(matmul(*([C, B(2)]*k)))
                from_center = average(matmul(C, B(1), *([centered]*(k-1)), B(1)))
                check("SB8 moment product", actual == from_center)
                if k <= 3:
                    total = 0
                    for path in product(range(2), repeat=2*k+1):
                        z = Q(1, 2)
                        for i in range(2*k):
                            z *= (C if i % 2 == 0 else B(2))[path[i]][path[i+1]]
                        total += z
                    check("SB8 actual paths", total == actual)

    # A local bridge law. Y=(D,t) with wall D and one more visible bit t.
    # Given Y and E, the M-law depends on D and the endpoint pair only.
    for h in (5, 7, 11):
        paths = {}
        for D, t, i, j, x in product(range(2), range(2), range(h), range(h), range(h)):
            outside = 1+(i+2*j+3*D+4*t) % 7
            inside = 1+h*h*int(x == (j+D) % h)
            paths[D, t, i, j, x] = outside*inside
        for D, t in product(range(2), repeat=2):
            def marginal(bits):
                masses = [sum(paths[D, z, i, j, x] for z in bits for i, j in product(range(h), repeat=2))
                          for x in range(h)]
                return [Q(x, sum(masses)) for x in masses]

            proposals = [marginal((t,)), marginal((0, 1)), [Q(1, h)]*h,
                         [Q(int(x == t)) for x in range(h)]]
            for i, j in product(range(h), repeat=2):
                def row(z):
                    masses = [paths[D, z, i, j, x] for x in range(h)]
                    return [Q(a, sum(masses)) for a in masses]

                K = row(t)
                check("SB10 wall suffices", K == row(1-t) and sum(K) == 1)
                for psi, A, C in product(proposals, (2, 3), (2, 4)):
                    listed = {(x-D+t) % h for x in range(h) if psi[x]*h > A}
                    check("SB10 list size", len(listed)*A <= h)
                    early = (i+t) % h
                    if early not in listed:
                        bad = sum(K[x] for x in range(h)
                                  if (x-D+t) % h == early and K[x]*A*C < h*psi[x])
                        check("SB10 conditional error", bad*C <= 1)
                        if bad:
                            check("SB10 nonempty error", 0 < bad < 1)


def several_bridges():
    # Nested physical intervals and touching time intervals. For each i,
    # retain its outside, all three walls, and the previous central pieces.
    space = set(range(-24, 24))
    for i in range(1, 4):
        hidden = {x for x in space if abs(x) < 4*i}
        outside = space-hidden
        walls = {x for x in space if abs(x) in (4, 8, 12)}
        earlier = {x for x in space if abs(x) <= 4*(i-1)} if i > 1 else set()
        check("SB11 nested gap", set(range(4*i-3, 4*i)) <= space-outside-walls-earlier)
        check("SB11 adjacent slots", all(4*j+2 < 4*(i-1) for j in range(i-1)))
        if i > 1:
            check("SB11 equal slit obstruction", outside | hidden == space)

    # Three windows, each with bits for D,E,M. The walls/endpoints interact
    # across windows. The local inner bridge has weights 4 and 1.
    D, E, M = [[1 << (3*i+j) for i in range(3)] for j in range(3)]
    X = [d | e | m for d, e, m in zip(D, E, M)]
    states = range(1 << 9)

    def inside(s, i):
        return 1+3*int((s & X[i]).bit_count() % 2 == 0)

    def weight(s):
        links = (D[0] | D[2], E[0] | E[1], D[1] | E[2] | E[0])
        outer = 1+sum((i+1)*((s & pair).bit_count() % 2) for i, pair in enumerate(links))
        return outer*inside(s, 0)*inside(s, 1)*inside(s, 2)

    p = [weight(s) for s in states]

    def project(law, mask):
        table = Counter()
        for s in states:
            table[s & mask] += law[s]
        return table

    rows = [project(p, x) for x in X]
    ref = [rows[0][s & X[0]]*rows[1][s & X[1]]*rows[2][s & X[2]] for s in states]
    z = sum(p)
    check("SB13 product normalization", sum(ref) == z**3)

    @cache
    def marginal(which, mask):
        return project(p if which == 0 else ref, mask)

    for subset in range(1, 8):
        A = [i for i in range(3) if subset & (1 << i)]
        m, e, d = [sum(bits[i] for i in A) for bits in (M, E, D)]
        rest = sum(X)-sum(X[i] for i in A)
        for c in (d, sum(D), d | rest):
            for s in states:
                def mass(mask, source=0):
                    return marginal(source, mask)[mask & s]

                def ratio(mask):
                    return Q(mass(mask)*z*z, mass(mask, 1))

                truth = Q(mass(c | m | e)*mass(c), mass(c | m)*mass(c | e))
                via_chain, independent, past = Q(1), Q(1), c
                for i in A:
                    via_chain *= Q(inside(s, i)*mass(past), 5*mass(past | M[i]))
                    past |= M[i]
                    independent *= Q(mass(X[i])*mass(D[i]), mass(D[i] | M[i])*mass(D[i] | E[i]))
                check("SB12 conditional chain", truth == via_chain)
                check("SB14 four densities", truth == independent*ratio(c | m | e)*ratio(c)
                      / (ratio(c | m)*ratio(c | e)))


def ordinary():
    # W_t=I+(2^t-1)vv*. The ordinary projection consists of singleton
    # classes. There are only two kinds of diagonal atom, even at large h.
    for m in (3, 4, 6, 9, 12, 16):
        h, T, D = 2**m, m*m+8, 6
        for delta in (Q(0), Q(1, 2), 1-Q(1, h)):
            p = [(1-delta)/h+delta, (1-delta)/h]

            def diag(t, x):
                return 1+(2**t-1)*x

            def count(func):
                return func(p[0])+(h-1)*func(p[1])

            def law(t, x):
                return diag(t, x)/(h-1+2**t)

            def overlap(B):
                return count(lambda x: min(law(T, x), B*law(2, x)))

            check("SB17 overlap", overlap(1) == 1-count(lambda x: abs(law(T, x)-law(2, x)))/2)
            # On a 6-step ordinary circle, X_0=X_1=X_2 at a nonexceptional
            # atom has posterior/marginal ratio at least h/2.
            x = p[1]
            ratio = diag(1, x)**2/diag(2, x)/law(D, x)
            prob = (h-1)*diag(1, x)**2*law(D-2, x)
            check("SB17 ordinary bridge", ratio >= Q(h, 2) and prob >= overlap(1)-Q(64, h))
            for b in range(5):
                def ends(t, x):
                    return diag(b, x)*law(t-b, x)*Q(h-1+2**(t-b), h-1+2**t)

                off = (2**b-1)*(2**(D-b)-1)*(1-count(lambda x: x*x))/(h-1+2**D)
                norm = count(lambda x: abs(ends(D, x)-diag(b, x)/h))+off
                check("SB15 ordinary law", count(lambda x: ends(D, x))+off == 1)
                check("SB15 projection error", norm <= Q(2*(2**D-1), h))
                for B in (Q(1, 4), Q(1), Q(4)):
                    def sigma(x):
                        return min(x, B/h)*diag(b, x)

                    check("SB16 common mass", abs(count(sigma)-overlap(B))
                          <= (2**b+5)*B/h+Q(2*h, 2**T))
                    check("SB16 ordinary excess", count(lambda x: max(0, sigma(x)/B-ends(D, x))) <= norm)
                    check("SB16 cold excess", count(lambda x: max(0, sigma(x)/2**b-ends(T, x)))
                          <= Q(h-1, 2**T))


def main():
    for test in (grid, cold, filters, derivatives, interpolation, orientations,
                 spectrum, conditional, characters, slit, bridge, several_bridges, ordinary):
        test()
    for label in sorted(set(exact) | set(numeric)):
        print(f"{label:<37} exact={exact[label]:5d}  float={numeric[label]:4d}  "
              f"max_residual={residual[label]:.3e}")
    print(f"PASS  exact={exact.total()}  float={numeric.total()}  "
          f"max_residual={max(residual.values()):.3e}")


if __name__ == "__main__":
    main()
