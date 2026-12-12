"""Finite offline checks. Only sampled_channel uses floating point arithmetic."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import cos, factorial, fsum, pi, sin, sqrt


def need(test, label):
    if not test:
        raise ArithmeticError(label)


def powers():
    r, d, sig, b = F(7, 15), F(99, 100), F(49, 50), F(1, 100)
    e, p, q, tang = F(2, 3), F(7, 10), F(47, 50), F(3, 1000)
    eta, v, alpha = F(2, 5), F(12, 25), F(1, 4)
    need(sig > 2*v > 2*r and q-2*r == F(1, 150), "W2 and O4")
    need(min(3*r/2, e+r/2, q-r/2, 2*e-r/2, 2*q-5*r/2) == p > e, "W7")
    need(e+tang/2 > e and 2*eta-tang > p, "centralizer")
    need(min(2*d-1-b, 2*d-sig-2*b, 3*d-2) == F(97, 100) > q, "O3")
    need(min(v, sig-v, F(97, 100)-r) > r, "O4 dropped angles")
    need(d-tang > 2*eta and eta > F(1, 4) and eta < e, "O6")
    need(2*(d-eta-tang) == F(587, 500) > p, "J3")
    need(min(3*alpha, 2*d-1-alpha, sig-F(1, 4)) == F(73, 100) > p, "C22")
    need(p-e == F(1, 30) and q-r/2 == F(53, 75) > p, "C21 and C25")
    u = F(1, 15)
    scaled = (d-5*u, d-2*u, d-u, 2*d-4*u, 3*d-2*u-2, 2*d-1-u/2,
              2*d-3*u, 2*eta-u, 2*(d-eta-u))
    expected = (F(197, 300), F(257, 300), F(277, 300), F(257, 150),
                F(251, 300), F(71, 75), F(89, 50), F(11, 15), F(157, 150))
    need(scaled == expected and scaled[0] > 0 and min(scaled[1:]) > p, "P8")
    need(e+u/2 == p == 2*eta-3*u/2 and d-u > 2*eta, "P9")
    print("powers", "endpoint", p, "scaled IMS", scaled[-1], "clock margin", p-e)


def chambers():
    # Differences alone determine all tests. Subtracting the mean gives
    # traceless lifts. Order is ascending and the first k form the lower block.
    m = 10
    f = [u*u*(3*m-2*u) for u in range(m+1)]
    w = [u*(m-u) for u in range(m+1)]

    def diam(x):
        return max((min(b-a, m-b+a) for a, b in combinations(x, 2)), default=0)

    def total(x):
        return 2*sum(f[b-a] for a, b in combinations(x, 2))

    def variance(x):
        return sum((a-b)**2 for a, b in combinations(x, 2))

    count = separated = centre = wall = 0
    for n in range(2, 8):
        for tail in combinations_with_replacement(range(m+1), n-1):
            x = (0,)+tail
            rho, base = diam(x), total(x)
            for k in range(1, n):
                lo, hi = x[:k], x[k:]
                q = 2*k*(n-k)
                d = max(diam(hi), diam(lo))
                gaps = [b-a for a in lo for b in hi]
                cross = 2*sum(f[t] for t in gaps)
                shifted = hi+tuple(a+m for a in lo)
                need(2*cross == base-total(shifted)+q*f[m], "W4 shift")
                need(0 <= cross <= q*f[m], "W4 endpoints")
                if not rho:
                    j = sum(a == 0 for a in x) % n
                    need(cross == 2*min(j, k)*min(n-j, n-k)*f[m], "centre")
                    centre += 1
                elif 4*d <= rho:
                    need(min(min(t, m-t) for t in gaps) >= rho-2*d, "cross gap")
                    need(hi[-1]-hi[0] <= d and lo[-1]-lo[0] <= d, "real spans")
                    separated += 1
                elif 0 in gaps or m in gaps:
                    need(d*4 > rho, "singular wall")
                    wall += 1
                rows = [[w[b-a] for b in hi] for a in lo]
                lines = rows+list(zip(*rows))
                need(sum(sum(row)**2+variance(row) for row in lines)
                     == n*sum(w[t]**2 for t in gaps), "root gradient")
                count += 1
    print("closed chambers", count, "separated", separated,
          "centres", centre, "walls", wall)


def spectrum_slots():
    # A second traceless block direction can occupy a slot not assigned
    # to the Q cross roots. Here both holonomies are diagonal.
    count = 0
    for n in range(3, 11):
        q, dim = 2*(n-1), n*n-1
        for m1, m2, cut in product((4, 7, 19), (4, 8, 15), (1, n-2)):
            x = [0]*(n-1)+[16]
            y = [0]*cut+[1]*(n-1-cut)+[3]
            pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
            first = [F((x[a]-x[b])**2, m1*m1) for a, b in pairs]
            second = [F((y[a]-y[b])**2, m2*m2) for a, b in pairs]
            low = sorted([0]*(n-1)+first)
            both = sorted([0]*(n-1)+[a+b for a, b in zip(first, second)])
            s = dim-q-1
            need(low[s] == 0 < low[s+1], "last free slot")
            need(both[s] >= min(F(256, m1*m1), F(1, m2*m2)), "extra slot")
            count += 1
    print("extra spectral slots", count)


def first_return():
    # Two wells and two exterior sites. Keep the full nonconstant similarity.
    a, b, c, d, e, f = (F(i, 100) for i in (60, 10, 20, 10, 65, 5))
    kernel = ((a, b, c, d), (b, a, d, c), (c, d, e, f), (d, c, f, e))
    need(all(sum(row) == 1 for row in kernel), "vacuum")

    def reduce_matrix(k):
        den = (1-k[2][2])*(1-k[3][3])-k[2][3]*k[3][2]
        inv = ((1-k[3][3], k[2][3]), (k[3][2], 1-k[2][2]))
        return [[k[i][j]+sum(k[i][s+2]*inv[s][t]*k[t+2][j]
                             for s, t in product(range(2), repeat=2))/den
                 for j in range(2)] for i in range(2)]

    ret = reduce_matrix(kernel)
    z = (c-d)/(1-e+f)
    v = (1, -1, z, -z)
    cost = sum(v[i]*(v[i]-sum(kernel[i][j]*v[j] for j in range(4)))
               for i in range(4))
    need(sum(ret[0]) == 1 and cost == 4*ret[0][1], "J5 trial energy")
    count = 0
    for w in product((1, 2, 3, 7), repeat=4):
        tilted = [[kernel[i][j]*w[i]/w[j] for j in range(4)] for i in range(4)]
        r = reduce_matrix(tilted)
        need(all(r[i][j] == ret[i][j]*w[i]/w[j]
                 for i, j in product(range(2), repeat=2)), "J6 similarity")
        count += 1
    print("tilted first returns", count, "trial form", cost)


def hyperbolic(x, first):
    # Bound the remaining hyperbolic Taylor tail by a geometric progression.
    x = F(x)
    exponents = list(range(first, 24, 2))
    lower = sum(x**j/factorial(j) for j in exponents)
    k = exponents[-1]+2
    ratio = x*x/((k+1)*(k+2))
    return lower, lower+x**k/factorial(k)/(1-ratio)


def constants():
    need(hyperbolic(F(4, 3), 0)[0] > 2, "turning point")
    need(hyperbolic(F(7, 8), 1)[1] < 1, "R cutoff")
    need(hyperbolic(3, 0)[0] > 10 and hyperbolic(4, 0)[1] < 28, "cosh")
    need(F(7, 5)**2 < 2 and F(12, 5)**8 > 1000, "lattice tail")
    need(F(16, 9)/4/(1-F(1, 27)) == F(6, 13) < F(1, 2), "H at cut")
    surplus = F(8, 11*29)*F(7, 4)-F(33, 32)*F(32, 999)
    need(surplus == F(14, 319)-F(33, 999) > F(1, 100), "C14")
    print("C14 surplus", surplus)


def sampled_channel():
    # Independent differentiation of the finite frequency sum, before
    # the auxiliary time integration in C9. No differentiation by stencils.
    count = 0
    minimum = float("inf")
    for m in range(4, 33):
        for mu, j in product((0, 0.01, 0.2, 1, 3, 7, 10), range(1, 16)):
            a = (mu/m)**2
            theta = pi*j/16
            phi = pi-theta
            terms = []
            for n in range(m):
                p = (2*pi*n+theta)/m
                energy = a+4*sin(p/2)**2
                denom = sqrt(energy*(energy+4))
                first = 2*sin(p)/(m*denom)
                second = (2*cos(p)/(m*m*denom)
                          -4*sin(p)**2*(energy+2)/(m*m*denom**3))
                terms.append((first+phi*second)/(4*phi**3))
            curvature = fsum(terms)
            need(curvature > 0, "positive channel curvature")
            if not mu:
                minimum = min(minimum, m**3*curvature)
            count += 1
    need(minimum > 1/(400*pi**3), "C8 sampled bound")
    print("sampled finite channels", count, "minimum zero-mode m^3 G''", minimum)


def turning_points():
    # Rescale the half-interval to [0,1]. F(x)=x+a*x^2 and X=t*(2-t).
    # Include rational turns with extremely small distance to the maximum.
    count = 0
    for b, a, root in product((F(1), F(1, 5), F(1, 10**18)),
                              (0, F(1, 5), 3), (F(1, 3), F(1, 100))):
        for s in range(101):
            dt = b*root**2*F(s, 50)
            t0, t = 1-b, 1-b+dt
            x0, x = t0*(2-t0), t*(2-t)
            y = (x-x0)*(1+a*(x+x0))
            need(y >= b*dt, "C18 integral")
            s2 = min(y, (y/(b*root))**2)
            need(0 <= s2 <= y, "C20 energy")
            if s2 < y:
                need(dt <= b*root**2 and y <= (b*root)**2, "C21 boundary")
            count += 1
    print("turning layers", count)


def check():
    powers()
    chambers()
    spectrum_slots()
    first_return()
    constants()
    sampled_channel()
    turning_points()
    print("small-coulomb78 checks passed")


if __name__ == "__main__":
    check()
