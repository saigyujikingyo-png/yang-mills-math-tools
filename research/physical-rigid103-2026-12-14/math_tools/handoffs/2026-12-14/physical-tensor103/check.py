#!/usr/bin/env python3
"""Offline checks for the two-cut weighted square. No writes or network."""
from fractions import Fraction as F
from itertools import product
from math import atan, cos, exp, fsum, log, log1p, pi, sin, sinh, sqrt
from random import Random


def quadrature(n, lo, hi):
    """Gauss-Legendre, rounded doubles. Used only for floating crosschecks."""
    def legendre(x):
        a, b = 1., x
        for j in range(2, n+1):
            a, b = b, ((2*j-1)*x*b - (j-1)*a)/j
        return b, n*(a-x*b)/(1-x*x)
    result = []
    for i in range(n):
        x = cos(pi*(i+.75)/(n+.5))
        for _ in range(15):
            value, derivative = legendre(x)
            x -= value / derivative
            if abs(value) < 5e-16:
                break
        _, derivative = legendre(x)
        result.append(((hi+lo+(hi-lo)*x)/2,
                       (hi-lo)/((1-x*x)*derivative**2)))
    assert abs(fsum(w for _, w in result) - (hi-lo)) < 1e-11
    return result


def clip(M):
    t = exp(-M)
    p = 1-(4*atan(t)+t*log1p(t**-2)-log1p(t*t)/t)/pi
    q = 2/pi*atan(sinh(M))
    return p, q


def scalar_profile(theta, x):
    a, b = exp(theta), exp(-theta)
    u, v = 1+x, 1-x
    m = (a*u+b*v)/(a+b)
    return 2*((a*u*log(u/m) if u else 0.)+(b*v*log(v/m) if v else 0.))


def clipping():
    rows = 0
    for M in (.03, .5, 1., 2., 5., 8.):
        p, q = clip(M)
        previous = q
        quad = quadrature(192, -M, M)
        for i in range(1, 65):
            x = i/64.
            value = fsum(w*scalar_profile(t, x) for t, w in quad)
            value /= 4*pi*(1-sqrt(1-x*x))
            assert p-1e-9 <= value <= previous+1e-9 <= q+2e-9
            previous = value
            rows += 1
        assert abs(previous-p) < 1e-11
    print(f"prior clipping {rows} tests   M=5  P,Q={clip(5)}")


def mul(A, B):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*B)]
            for row in A]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def transpose(A):
    return [list(col) for col in zip(*A)]


def powers(A, n):
    powers_ = [[[int(i == j) for i in range(len(A))]
                for j in range(len(A))]]
    for _ in range(n):
        powers_.append(mul(powers_[-1], A))
    return powers_


def discrete_collar():
    """Bipartite positive transfer, both types of slices, (19) and (24)."""
    count = 0
    for R in ([[1, 2], [2, 1], [1, 1]], [[3, 1], [1, 4], [2, 1]],
              [[20, 1], [1, 19], [1, 2]], [[2, 1], [4, 2], [6, 3]]):
        T, H = mul(R, transpose(R)), mul(transpose(R), R)
        TT, HH = powers(T, 40), powers(H, 40)
        assert all(tr(TT[j]) == tr(HH[j]) for j in range(1, 41))
        lam = (tr(H) + sqrt((H[0][0]-H[1][1])**2+4*H[0][1]**2))/2
        def S(j):
            return log(tr(HH[j]))-j*log(lam)
        for b in range(4, 21):
            period = 2*b
            Z = tr(HH[period])
            u = [HH[period][i][i]/Z for i in range(2)]
            v = [TT[period][i][i]/Z for i in range(3)]
            h = [None]
            for j in range(1, period+1):
                h.append(sum(
                    HH[j][a][c]*HH[period-j][c][a]/Z
                    * (log(HH[j][a][c]/sqrt(u[a]*u[c]))-j*log(lam))
                    for a, c in product(range(2), repeat=2)))
                assert S(period)-2e-12 <= h[j] <= S(j)+2e-12
            assert all(h[j]-2*h[j+1]+h[j+2] >= -2e-12
                       for j in range(1, period-1))
            for j in range(period):
                L = mul(TT[j], R)
                U = mul(TT[period-1-j], R)
                ij = [(L[a][c]*U[a][c]/Z, v[a]*u[c])
                      for a, c in product(range(3), range(2))]
                assert abs(sum(p for p, _ in ij)-1) < 1e-12
                mi = sum(p*log(p/q) for p, q in ij)
                assert mi >= S(period)-1e-12
                count += 1
            c = b//2
            for d in range(1, b-c):
                val = 2*(h[b-d]-h[b])-h[2*b-2*d]+h[2*b]
                assert -1e-12 <= val <= 2*d/(b-c)*(S(c)-S(2*b))+1e-12
                # Independent check by the four-point joint law.
                def prob(a, x, y, z):
                    return F(HH[d][a][x]*HH[b-d][x][y]*
                             HH[b-d][y][z]*HH[d][z][a], Z)
                cmi = 0
                for a, x, y, z in product(range(2), repeat=4):
                    p = prob(a, x, y, z)
                    pa = F(HH[period][a][a], Z)
                    pxz = sum(prob(a, x, k, z) for k in range(2))
                    py = F(HH[b][a][y]**2, Z)
                    cmi += float(p)*log(p*pa/(pxz*py))
                assert abs(cmi-val) < 2e-12
                count += 1
    print(f"positive collar and cross-slice checks {count}")


def z2_law(b):
    # One periodic spatial link in two-dimensional Z_2 Wilson, beta=log 2.
    K = [[F(1), F(1, 4)], [F(1, 4), F(1)]]
    S = powers(K, 2*b)
    Z = tr(S[2*b])
    mass = [[F(0) for _ in range(3)] for _ in range(3)]
    for i, j, k, l in product(range(2), repeat=4):
        mass[i+j][k+l] += K[i][j]*S[b-1][j][k]*K[k][l]*S[b-1][l][i]/Z
    assert sum(map(sum, mass)) == 1
    values = (-2, 0, 2)
    table = [(float(mass[i][j]), i, j, values[i], values[j])
             for i, j in product(range(3), repeat=2)]
    a = sum(p*x*x for p, _, _, x, y in table)
    d = sum(p*x*y for p, _, _, x, y in table)
    fourth = sum(p*x*x*y*y for p, _, _, x, y in table)
    return table, a, d, fourth


def weighted_gram():
    """Noisy Wilson cuts. Numerical integration, independent rational traces."""
    beta = log(2.)
    p, q = 2, 64
    A, B = z2_law(p), z2_law(q)
    def trace(t):
        return F(5, 4)**t + F(3, 4)**t
    exact = sqrt(trace(p+q)**2/(trace(2*p)*trace(2*q)))
    theta = .8
    a, b = exp(theta), exp(-theta)
    def integrate(nodes, nsteps):
        grid = [(x, w*exp(-x*x/2)/sqrt(2*pi))
                for x, w in quadrature(nodes, -11., 11.)]
        def at(s):
            sq = sqrt(s)
            factors = [(w, (exp(-2*(s+sq*x)), 1., exp(-2*(s-sq*x))))
                       for x, w in grid]
            def one(tab, ny, nz):
                total = x1 = x2 = s1 = s2 = cross = 0.
                for c, i, j, x, y in tab:
                    w = c*ny[i]*nz[j]
                    total += w
                    x1 += w*x
                    x2 += w*y
                    s1 += w*x*x
                    s2 += w*y*y
                    cross += w*x*y
                m, n = x1/total, x2/total
                cov2 = ((s1/total-m*m)**2+(s2/total-n*n)**2
                        + 2*(cross/total-m*n)**2)
                return total, m, n, cov2
            aff = fd = fm = js = sumA = sumB = covA = 0.
            for w1, ny in factors:
                for w2, nz in factors:
                    w = w1*w2
                    P, m, n, v = one(A[0], ny, nz)
                    Q, r, t, _ = one(B[0], ny, nz)
                    root = sqrt(P*Q)
                    delta = (m-r)**2+(n-t)**2
                    aff += w*root
                    fd += w*root*delta/8
                    fm += w*P*Q*delta/(a*P+b*Q)
                    mix = (a*P+b*Q)/(a+b)
                    js += w*2*(a*P*log(P/mix)+b*Q*log(Q/mix))
                    sumA += w*P*(m*m+n*n)
                    sumB += w*Q*(r*r+t*t)
                    covA += w*P*v
            return aff, fd, fm, js, sumA, sumB, covA
        end = at(beta)
        sums_ = [0.]*len(end)
        for s, weight in quadrature(nsteps, 0., beta):
            for j, value in enumerate(at(s)):
                sums_[j] += weight*value
        return end, sums_
    end, vals = integrate(82, 34)
    err = [abs(end[0]-exact), abs(vals[1]-(1-exact)),
           abs(vals[2]-end[3]), abs(vals[6]-end[4])]
    assert max(err) < 3e-7, err
    # Terminal 2 x 2 Gram, phi=(1, Y1 Y2).
    def terminal_moments(law):
        _, _, d, fourth = law
        return beta*d, 1+2*beta*law[1]+beta**2*fourth
    u, v = terminal_moments(A)
    x, y = terminal_moments(B)
    r = sqrt((y-x*x)/(v-u*u))
    phi_upper = (1+r)/sqrt((v+y-2*u*x)/(v-u*u)+2*r)
    assert exact < phi_upper < 1
    # Common guide in the two symmetric/antisymmetric coordinates.
    def gram(law, d2):
        g = [law[1]+law[2], law[1]-law[2]]
        G = [beta**2/2+beta**3*x/3 for x in g]
        a = [beta**2*x/2 for x in g]
        c = [x/y for x, y in zip(a, G)]
        delta = d2-sum(x*y for x, y in zip(c, a))
        assert delta > 0
        return G, c, delta
    G, c, dp = gram(A, vals[4])
    H, d, dq = gram(B, vals[5])
    d_i = [sqrt(x*y)/(x+y) for x, y in zip(G, H)]
    z2 = [(x+y)*(u-v)**2 for x, y, u, v in zip(G, H, c, d)]
    bounds = []
    for M in (.02, .5, 1., 2.):
        part = 2*sinh(M)*(dp+dq)
        from_prediction = sum(a*v*atan(2*a*sinh(M)) for a, v in zip(d_i, z2))
        def profile(t):
            A, B = exp(t), exp(-t)
            return A*dp+B*dq + sum(
                X*Y*(u-v)**2/(A*X+B*Y) for X, Y, u, v in zip(G, H, c, d))
        direct = fsum(w*profile(t) for t, w in quadrature(64, -M, M))
        assert abs(part+from_prediction-direct) < 2e-12
        bounds.append(direct/(4*pi*clip(M)[0]))
    assert 1-exact < min(bounds) < 1
    print("Z2 Gaussian quadrature max residual %.3g" % max(err))
    print("Z2  lower %.10f   D %.10f   guide upper %.10f" %
          (1-phi_upper, 1-exact, min(bounds)))


def add(*v):
    return [sum(x) for x in zip(*v)]


def scale(t, x):
    return [t*a for a in x]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def quaternion(x, y):
    a, b, c, d = x
    u, v, w, z = y
    return [a*u-b*v-c*w-d*z, a*v+b*u+c*z-d*w,
            a*w-b*z+c*u+d*v, a*z+b*w-c*v+d*u]


def su2_witness():
    rng = Random(103)
    def point():
        a = [F(rng.randrange(-3, 4)) for _ in range(3)]
        r = dot(a, a)
        x = scale(1/(1+r), [1-r]+scale(2, a))
        assert dot(x, x) == 1
        return x
    beta = F(1, 512)
    basis = [[int(i == j) for i in range(4)] for j in range(1, 4)]
    for trial in range(48):
        x, z = point(), point()
        t = F(rng.randrange(0, 44), 1000)
        s = t*t
        assert s <= beta
        N = [F(rng.randrange(-7, 8), 3) for _ in range(4)]
        W = add(x, z)
        y = add(scale(t, W), N)
        lhs = add(W, scale(-t/2, y))
        rhs = [F(0)]*4
        for u, v in ((x, z), (z, x)):
            H = scale(beta, add(v, *(point() for _ in range(5))))
            field = add(H, scale(t, N))
            def project(w):
                return add(w, scale(-dot(w, u), u))
            for e in basis:
                du = quaternion(e, u)
                ddu = quaternion(e, du)
                dy = add(scale(dot(u, y), du), scale(dot(du, y), u))
                ddy = add(scale(dot(u, y), ddu), scale(dot(ddu, y), u),
                          scale(2*dot(du, y), du))
                va = add(scale(F(1, 3), du), scale(-t/24, dy))
                dva = add(scale(F(1, 3), ddu), scale(-t/24, ddy))
                lhs = add(lhs, dva, scale(dot(du, field), va))
            w = project(field)
            rhs = add(rhs, scale(F(1, 3), project(add(H, scale(-s, W)))),
                      scale(-t/24, add(scale(dot(u, y), w), scale(dot(y, w), u))))
        assert lhs == rhs
    upper = F(1, 256)
    root = F(1, 16)
    c_2 = 12*upper+16*root+5
    coordinate = (F(1, 3)+root*(2*root+2)/6+(6*upper+2*root)/3
                  + upper*c_2/12)
    assert coordinate < 1
    assert 12*(6+27*upper/2)/32**2 < F(1, 13)
    assert 4+c_2/12+F(12*512, 13**5) < F(23, 5)
    # log 2 = 2 atanh(1/3).
    assert 2*(F(1, 3)+F(1, 81)) > F(69, 100)
    V = 1024*4**3
    U = 3*V*F(23, 5)**2*beta**3/F(69, 100)
    assert U < F(45, 1000) and U/(1-U) < F(1, 20)
    print(f"SU2 angular polynomial 48 exact quaternion checks   D <= {U}   J <= {U/(1-U)}")


def fejer_and_cut():
    # U_{n-1}(sqrt(1-x/12))^2 recurrence for rational x.
    count = 0
    for i in range(41):
        x = 12*F(i, 40)
        y = 1-x/12
        p, q = F(0), F(1)
        for n in range(1, 34):
            v = q/n**2
            assert 0 <= v <= 1 and v*x <= F(12, n**2)
            if x == 0:
                assert v == 1
            else:
                g = (1-v**10)/x
                assert x*g == 1-v**10
            p, q = q, 2+(4*y-2)*q-p
            count += 1
    print(f"Fejer rational grid {count}")
    c, lam = F(1, 16), F(27, 100)
    assert c*(12+lam+1/lam) < 1 and 14*c < 1
    d = 15
    profile = [(lam**i+lam**(2*d+1-i))/(1+lam**(2*d+1))
               for i in range(2*d+2)]
    assert profile[0] == profile[-1] == 1
    for i in range(1, 2*d+1):
        assert profile[i] >= c*(12*profile[i]+profile[i+1]+profile[i-1])
    assert profile[d] == profile[d+1]
    J = 12*F(1, 8)*1024*64**3*profile[d]**2
    assert J < F(1, 10**8)
    print("SU2 collar  beta=1/8  l=64   J <= %.12g" % float(J))


def orbit_and_price():
    # A fixed-radius S^3 orbit tilted by a Gaussian report on its first axis.
    # Two independent endpoint SU2 rotations span the three tangent directions.
    worst = 0.
    for strength in (.1, 1., 2., 25., 100.):
        for z in (.05, .7, 1., 2., 3.):
            terms = []
            for j in range(512):
                t = pi*(j+.5)/512
                weight = sin(t)**2*exp(2*strength*z*(cos(t)-1))
                terms.append((cos(t), weight))
            mass = fsum(w for x, w in terms)
            mean = 2*fsum(w*x for x, w in terms)/mass
            tangent_cov = 4*fsum(w*(1-x*x) for x, w in terms)/(3*mass)
            worst = max(worst, abs(strength*tangent_cov*z-mean))
    assert worst < 1e-12
    for n in (4, 5, 6, 16, 32, 63):
        for k in range(n):
            v = [cos(pi*(i+.5)*k/n) for i in range(n)]
            for j in range(n):
                applied = 4*(2*v[j]-v[max(0, j-1)]-v[min(n-1, j+1)])
                spectrum = 16*sin(pi*k/(2*n))**2
                assert abs(applied-spectrum*v[j]) < 2e-12
    def cost(i, j):
        return F(1, i**3)+F(1, j**3)-F(1, (i+j)**3)
    for i, j, k, m in product(range(1, 11), repeat=4):
        v = cost(i, j)+cost(k, m)
        bound = F(240, (i+j+k+m)**3)
        assert v >= bound and ((v == bound) == (i == j == k == m))
    assert 2*cost(1, 1)*F(1, 360) == F(1, 96)
    print(f"SU2 orbit Ward max residual {worst:.3g}; price 10000 exact allocations")


def half_step_information():
    # Independent direct enumeration on the alternating open kernels of R.
    # Test (32)-(34), allowing unequal widths and a nonconstant ground vector.
    count = 0
    for R in ([[1, 3], [2, 1], [4, 1]], [[3, 1], [1, 3], [1, 1]]):
        T, H = mul(R, transpose(R)), mul(transpose(R), R)
        TT, HH = powers(T, 32), powers(H, 32)
        lam = (tr(H)+sqrt((H[0][0]-H[1][1])**2+4*H[0][1]**2))/2
        for b in (8, 12, 16):
            Z = tr(TT[2*b])
            def S(i):
                return log(tr(TT[i]))-i*log(lam)
            def info(r):
                return fsum(TT[r][i][j]*TT[2*b-r][j][i]/Z
                            * log(TT[r][i][j]*TT[2*b-r][j][i]*Z/
                                  (TT[2*b][i][i]*TT[2*b][j][j]))
                            for i, j in product(range(3), repeat=2))
            for left, right in ((2, 2), (2, 3), (3, 2)):
                list1 = mul(TT[left-1], R)
                list2 = mul(transpose(R), TT[right-1])
                gap = b+1-left-right
                weights = {}
                # E,A,F,E',B,F' in order around the true circle.
                for i, j, k, m in product(range(3), repeat=4):
                    for a, c in product(range(2), repeat=2):
                        val = (list1[i][a]*list2[a][j]*TT[gap][j][k]*
                               list1[k][c]*list2[c][m]*TT[gap][m][i])
                        weights[(i, a, j, k, c, m)] = val
                assert sum(weights.values()) == Z
                def ent(inds):
                    vals = {}
                    for state, wt in weights.items():
                        key = tuple(state[i] for i in inds)
                        vals[key] = vals.get(key, 0)+wt
                    return fsum(w/Z*log(Z/w) for w in vals.values())
                def mi(u, v, given=''):
                    u, v, g = (list(map(int, t)) for t in (u, v, given))
                    return ent(u+g)+ent(v+g)-ent(u+v+g)-ent(g)
                assert abs(mi('14', '0235') -
                           (mi('1', '02')+mi('4', '35')-mi('1', '4'))) < 1e-12
                assert abs(mi('1', '02')-(mi('1', '0')+mi('1', '2')
                           -info(left+right-1)+mi('0', '2', '1'))) < 1e-12
                for r, key in ((left, '0'), (right, '2')):
                    lo = info(r)-2/(b-b//2)*(S(b//2)-S(2*b))
                    hi = info(r-1)+S(2*b-r)-S(2*b)
                    assert lo-1e-12 <= mi('1', key) <= hi+1e-12
                count += 1
    print(f"two sleeves, direct entropy comparison {count} laws")


if __name__ == "__main__":
    assert __debug__
    clipping()
    discrete_collar()
    weighted_gram()
    su2_witness()
    fejer_and_cut()
    orbit_and_price()
    half_step_information()
