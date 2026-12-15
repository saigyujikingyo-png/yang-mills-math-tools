"""Finite arithmetic and numerical controls for the zero-row audit."""

from fractions import Fraction as Q
from math import comb, exp, expm1, fsum, log


def coverage(ends, u):
    return sum(b < u < a for a, b in ends)


def test_ranks_and_gaps():
    # Both tails grow on enlarging the truncation. An extra root stays at W=1.
    r = Q(3, 2)
    for n in (17, 27, 41):
        for x in (Q(1), Q(2), Q(4), Q(9, 2)):
            def row(z):
                return sorted([z*z*Q(2)**j for j in range(-n, n+1)] + [Q(1)])

            left = row(x)
            right = [v/r**2 for v in row(r*x)]
            ends = list(zip(left, right))
            assert all(a/r**2 <= b <= a for a, b in ends)
            # The sorted rank i+n, indexed from 0, lies between two
            # neighboring geometric roots regardless of the insertion.
            for i in range(-6, 7):
                assert x*x*Q(2)**(i-1) <= left[n+i] <= x*x*Q(2)**i
            for k in range(1, 320):
                u = Q(k, 83)
                if u in left or u in right:
                    continue
                rank_diff = (sum(b < u for b in right) - n) - (sum(a < u for a in left) - n)
                assert rank_diff == coverage(ends, u) == int(r**-2 < u < 1)
    # No upper endpoints in the gap gives increasing coverage. No lower
    # endpoints gives decreasing coverage. Repetitions count separately.
    upper_gap = [(Q(4), Q(5, 4)), (Q(5), Q(3, 2)), (Q(5), Q(3, 2))]
    lower_gap = [(Q(5, 4), Q(1, 2)), (Q(3, 2), Q(1, 2)), (Q(3, 2), Q(1, 2))]
    grid = [Q(k, 31) for k in range(32, 62)]
    for pairs, rev in ((upper_gap, False), (lower_gap, True)):
        counts = [coverage(pairs, u) for u in grid]
        assert counts == sorted(counts, reverse=rev) and max(counts) == 3


def test_m8():
    # Independent Simpson integration of a single spectral atom.
    for s in (1.25, 2.0, 4.0):
        for energy in (0.4, 1.25, 4.5):
            for y in (0.5, 1.0, 2.0):
                lo, hi = energy/s, energy
                h = (hi-lo)/1024
                integral = h/3 * fsum(
                    (1 if j in (0, 1024) else 4 if j % 2 else 2)
                    * (lo+j*h)*exp(-y*(lo+j*h)) for j in range(1025))
                rhs = ((1+y*lo)*exp(-y*lo) - (1+y*hi)*exp(-y*hi))/y**2
                assert abs(integral - rhs) < 2e-11


def beta_tail(s):
    # rho(s) = 30 (s-1)^2 (2-s)^2 on [1,2], C^1 across its endpoints.
    if s <= 1:
        return 1
    if s >= 2:
        return 0
    z = 2-s
    return z**3 * (10 - 15*z + 6*z*z)


def test_m11():
    c, scale = Q(1, 8), Q(9, 4)
    assert c * 2 * Q(15, 8) < 1
    assert beta_tail(Q(3, 2)) == Q(1, 2)
    # For psi = 1,u,u^2 the limit equals
    # c * (1 - scale^(-k-1)) / (k+1) * integral rho(E) E^(k+1) dE.
    targets = []
    for k in range(3):
        moment = sum(30*comb(k+1,j)*Q(2,(j+3)*(j+4)*(j+5)) for j in range(k+2))
        targets.append(float(c*(1-scale**(-k-1))*moment/(k+1)))
    for j in range(1, 160):
        for a in (Q(1), Q(3, 2), Q(10)):
            v = a*a/j
            w = v*(1+c*beta_tail(v)/j)
            v1 = a*a/(j+1)
            w1 = v1*(1+c*beta_tail(v1)/(j+1))
            b = v*(1+c*beta_tail(scale*v)/j)
            assert w1 < w and w/scale <= b <= w
    errors = []
    for x in (8, 32, 128):
        sums = [[] for _ in targets]
        for j in range(x*x//2, int(scale*x*x)+1):
            v = x*x/j
            a = v*(1+float(c)*beta_tail(v)/j)
            b = v*(1+float(c)*beta_tail(float(scale)*v)/j)
            width = float(c)*v/j*(beta_tail(v)-beta_tail(float(scale)*v))
            for idx, term in enumerate((width, width*(a+b)/2, width*(a*a+a*b+b*b)/3)):
                sums[idx].append(term)
        errors.append(max(abs(fsum(vals)-target) for vals, target in zip(sums, targets)))
    assert errors[0] > errors[1] > errors[2] and errors[-1] < 5e-6
    print("M11 compact profile, max moment errors", *(f"{v:.3g}" for v in errors))


def test_analytic_profile():
    # Positive-real individual branches, summable low spectrum, diffuse limit.
    a, scale = Q(1, 2), Q(4)
    for j in range(1, 101):
        for x in (Q(1), Q(7, 3), Q(32), Q(100)):
            s = x*x/(j*j)
            u = s*(1-a*(s/j)/(1+s/j))
            v = s*(1-a*(scale*s/j)/(1+scale*s/j))
            assert u/scale <= v <= u
            assert u-v == a*(scale-1)*s**2/j/((1+s/j)*(1+scale*s/j))
            w = x*x/(j+1)**2
            assert w*(1-a*w/(j+1+w)) < u
    for j in (1, 2, 9, 100):
        for z in (0.01+1j, 1+7j, 0.3-27j, 5+500j):
            e = z/j**2 * (0.5+0.5*j**3/(j**3+z*z))
            assert e.real > 0
    # Compact-window and heat tests. For the latter j > 40x contributes
    # <= a (scale-1) x^6 sum_{j>40x} j^-7 <= a (scale-1)/(6*40^6).
    errors = []
    for x in (64, 256, 1024, 4096):
        heat, window = [], []
        for j in range(1, 40*x+1):
            s = (x/j)**2
            b = s*(1-2*s/(j+4*s))
            width = 1.5*s*s/j/((1+s/j)*(1+4*s/j))
            window.append(max(0.0, min(2.0, b+width) - max(1.0, b)))
            # Integral of u*exp(-u) over [b,b+width], with cancellation removed.
            heat.append(exp(-b)*(-(1+b)*expm1(-width)-width*exp(-width)))
        errors.append((abs(fsum(heat)-1.5), abs(fsum(window)-1.125)))
    assert errors[-1][0] < 0.01 and errors[-1][1] < 0.01
    assert all(errors[-1][k] < errors[0][k]/20 for k in (0, 1))
    print("analytic profile, heat/window errors", *(f"{w:.3g}/{v:.3g}" for w, v in errors))


def poly_mul(p, q):
    result = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i+j] += a*b
    return result


def test_square():
    # Three real time readings at a single spatial shape.
    three = [8, -6, 1]
    assert [sum(c*2**(i*k) for i, c in enumerate(three)) for k in range(3)] == [3, 0, 0]
    assert poly_mul([1, -2, 1], [2, 1]) == [2, -3, 0, 1]
    coeff = poly_mul(poly_mul([1,-1], [2,-1]), [4,-1])
    assert coeff == [8, -14, 7, -1]
    assert all(sum(c*2**(i*k) for i, c in enumerate(coeff)) == 0 for k in range(3))
    assert poly_mul([0,1,-3,3,-1], [8,10,6,3,1]) == [0,8,-14,0,7,0,0,0,-1]
    # Telescoping (4 - T)^(-1), including the last endpoint.
    f = [Q(7*2**k - k*k) for k in range(24)]
    q = [2*x-y for x, y in zip(f, f[1:])]
    g = [4*x-y for x, y in zip(q, q[1:])]
    for n in range(1, len(g)+1):
        assert q[0] == sum(g[k]/4**(k+1) for k in range(n)) + q[n]/4**n
    for k in range(10, 21):
        assert g[k]-g[k+1] > 0 and -q[k] > k*log(2)


if __name__ == "__main__":
    test_ranks_and_gaps()
    test_m8()
    test_m11()
    test_analytic_profile()
    test_square()
    print("zero-row audit passed")
