"""Rational open-bridge certificate on the continuous SU(2) three-loop box.

Called by site_bound.py after the spectral and magnetic bounds are verified.
All checks affecting the result are integer or rational comparisons.
"""
from fractions import Fraction as F
from math import isqrt


def ceilq(x, scale=10**8):
    return F((x*scale).__ceil__(), scale)


def sqrt_up(x, scale=10**8):
    n = isqrt((x.numerator*scale**2)//x.denominator)
    y = F(n+1, scale)
    assert y*y > x and y >= 0
    return y


def certify(beta, V, spectral, lower_vacuum, upper_vacuum, base, bounds, tr, verbose):
    ratios, aa, ee = spectral
    a, e = aa[1], ee[1]
    m, M = V[(0, 0, 0)]
    r, R = V[(1, 0, 0)]
    # w = sqrt(V), u = (w, vacuum); E is the first non-vacuum root
    # in the centre-even subspace. Sectors sorted by number of odd centres.
    peaks = [base]*4
    for key, row in bounds.items():
        k = key.count("s")+key.count("v")
        peaks[k] = max(peaks[k], max(row))
        if key not in ("..s", ".ss"):
            continue
        assert all(x <= max(bounds["..."]) for x in row[1:])
    E = peaks[0]
    assert E == max(bounds["..."]) and E < lower_vacuum
    assert peaks[1] == max(bounds["..s"]) and peaks[2] == max(bounds[".ss"])
    assert all(max(t) <= E for key, t in bounds.items() if key not in ("..s", ".ss"))
    H = 3*m-4*R
    assert H > 0
    u2 = (m*m + 3*ratios[2][0]*H**2-E*M)/(upper_vacuum-E)
    assert 0 < u2 <= M
    a0, a1 = 1-R/m, 1-r/M
    variance = (V[(2, 0, 0)][1]+2*V[(1, 1, 0)][1])/(3*m)-(r/M)**2
    delta = sqrt_up((M/u2-1)*variance)
    Fmin = 1+beta**2*min(3*(a0-delta), 1-a1-delta)/2
    assert Fmin > 1
    cosh = (e+1/e)/2
    C = ceilq(upper_vacuum*(cosh*a)**3/(Fmin**2*u2), 1000)
    ev, one, two, three = [ceilq(x/lower_vacuum) for x in peaks]
    assert all(0 < x < 1 for x in (ev, one, two, three))
    assert one >= max(two, three, ev)
    def envelope(l):
        z, step = min((C*ev**(l-1)+(1+C*ev**(j-1))*(
                  3*one**(l-j)+3*two**(l-j)+three**(l-j)), j)
                  for j in range(1, l+1))
        return ceilq(z), step
    checks = {
        F('2.299188'): [(6, '.48'), (8, '.926'), (12, '.993')],
        F('2.510363'): [(10, '.69'), (12, '.926'), (16, '.988')]
    }
    if verbose:
        print("Open bridge beta", float(beta), "u^2 lower", float(u2),
              "centre constant upper", float(C), "F lower", float(Fmin))
    for t, floor in checks[beta]:
        A, j = envelope(2*t)
        B, k = envelope(4*t)
        assert B < 1
        hs = sqrt_up(3*one**(4*t)+3*two**(4*t)+(tr/lower_vacuum)*ev**(4*t-1))
        cap = (2+A/2)*one**(2*t)+(1+A)*hs/2
        if A < 1:
            cap = min(cap, (2+A)*one**(2*t)/(1-A))
        angle = 1-((1+B)/(1-B))**2*cap
        assert angle > F(floor), (beta, t, float(angle))
        if verbose:
            print("tau", t, "splits", j, k, "diagonal", float(A), float(B),
                  "HS", float(hs), "chi >", floor)

