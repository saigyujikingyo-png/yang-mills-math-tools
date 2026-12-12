"""Offline exact checks for the weighted Wilson kernel and SU(N) branch formulas."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product


def need(test, topic):
    if not test:
        raise ArithmeticError(topic)


def powers():
    r, d, s = F(7, 15), F(99, 100), F(49, 50)
    e, p, q = F(2, 3), F(7, 10), F(47, 50)
    need(d > s > 2*r and q > 2*r and min(p, e) > r, "cutoff consistency")
    need(min(2*d, 4*d-2, 3*d-2, 4*d-s-2, 2*d-1, 2*d-s, d, s) > q, "Schur")
    need(s-F(1, 4) > p and F(3, 4) > p, "short and long heat integrals")
    need(min(F(3, 2)*r, e+r/2, q-r/2, 2*e-r/2, 2*q-F(5, 2)*r) >= p > e,
         "integrated remainder")
    need(q-r < e and d > F(4, 5) > p, "few active roots and cap")
    print("powers: inner", 3*r/2, "outer", q-r/2, "quadratic", 2*q-5*r/2)


def oscillator():
    # Prescribe exp(omega(f)) and solve for sigma, avoiding approximate roots.
    count = 0
    for num, den in product(range(2, 19), range(1, 13)):
        if num <= den:
            continue
        q = F(num, den)
        f = (q-1)**2/q
        m = (q-1/q)/2
        for j in (10, 100, 10000, 10**8):
            t = f*(1+F(1, j))
            if 4*m*m <= t*t:
                continue
            sigma = t*t/(m*m-t*t/4)-t
            k, b = m/t, f/t
            need(0 < sigma and k*k == 1/(t+sigma)+F(1, 4), "k")
            need((1-b)*(1+(t+f)/4) == sigma/(t+sigma), "magnetic slack")
            need(0 < t-f < sigma, "spectral loss")
            B = 1+m+f/2
            need(B == q and m*m == f+f*f/4, "matching oscillator")
            for v, zeta in [(F(-2), F(1, 7)), (F(8, 3), F(-5, 11))]:
                # Complete the square in the normalized step eta.
                # Only the extra exponential after integration is checked;
                # the square of the scalar Gaussian factor is exactly 1/q.
                lin = zeta-(f/2+m)*v
                exponent = -f*v*v/2 + lin*lin/(2*B)
                need(exponent == zeta*zeta/(2*B)-zeta*(B-1)*v/B, "tilted integral")
                need(zeta*(B-1)*v/B == zeta*t*(k+b/2)*v/B, "C zeta term")
            count += 1
    print("positive oscillator parameters", count)


def remove_common():
    lists = list(combinations_with_replacement(range(6), 4))
    def dist(a, b):
        return sum(abs(x-y) for x, y in zip(sorted(a), sorted(b)))
    count = 0
    for a, b in product(lists, repeat=2):
        c = (a[0], b[1], a[-1], b[-1])
        need(dist(a+c, b+c) == dist(a, b), "spectral removal")
        count += 1
    print("common spectral sublists", count)


def centre():
    # Integer angles mod m.  ell(t)+ell(m-t)=m^3.
    m = 12
    def ell(x):
        return x*x*(3*m-2*x)
    def potential(a):
        return 2*sum(ell(x-y) for j, x in enumerate(a) for y in a[:j])
    count = 0
    for N in range(2, 9):
        Q = 2*(N-1)
        for tail in combinations_with_replacement(range(m+1), N-1):
            a = (0,)+tail
            A = potential(a)
            if a[-1] == m:
                need(A >= Q*m**3, "affine wall")
            # All cyclic cuts, including repeated angles at the cut.
            for k in range(1, N):
                shift = a[k:]+tuple(t+m for t in a[:k])
                shared = potential(a[k:])+potential(a[:k])
                need(A+potential(shift) == 2*k*(N-k)*m**3+2*shared, "complement")
                need(2*k*(N-k) >= Q, "minimal centre")
            # For angles at circle distance >= 2, use the active-root graph.
            roots = [min(abs(x-y), m-abs(x-y)) for x in a for y in a]
            if sum(t >= 2 for t in roots) < Q:
                need(max(roots) < 2*N, "diameter")
            # Directed differences have frame bound 2N on trace-zero coordinates.
            mean = sum(a)
            v = [N*x-mean for x in a]
            need(sum((x-y)**2 for x in v for y in v) == 2*N*sum(x*x for x in v),
                 "root frame")
            count += 1
    print("SU(N) alcoves including degeneracies", count)


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def opposite(x):
    return (x[0], -x[1], -x[2], -x[3])


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def adjoint(u, x):
    return multiply(multiply(u, x), opposite(u))


def gauge_derivative():
    # One real plaquette, all four sites and links, unprojected Wilson law.
    U = [(F(3, 5), F(4, 5), 0, 0), (F(5, 13), 0, F(12, 13), 0),
         (F(7, 25), 0, 0, F(24, 25)), (1, 0, 0, 0)]
    v = [(0, 1, 2, -3), (0, 2, 0, -1), (0, 0, 1, 2), (0, 1, -1, 3)]
    count = 0
    for a, b, c, d in product(U, repeat=4):
        P = multiply(multiply(a, b), opposite(multiply(c, d)))
        s, u, w, t = v
        ab = add(sub(s, adjoint(a, u)), adjoint(a, sub(u, adjoint(b, t))))
        cd = add(sub(s, adjoint(c, w)), adjoint(c, sub(w, adjoint(d, t))))
        # C A in left coordinates, then convert to the ambient derivative.
        actual = multiply(sub(ab, adjoint(P, cd)), P)
        expected = sub(multiply(s, P), multiply(P, s))
        need(actual == expected, "true plaquette gauge derivative")
        count += 1
    print("quaternion plaquettes", count)


def check():
    powers()
    oscillator()
    remove_common()
    centre()
    gauge_derivative()
    print("small-coulomb77 checks passed")


if __name__ == "__main__":
    check()
