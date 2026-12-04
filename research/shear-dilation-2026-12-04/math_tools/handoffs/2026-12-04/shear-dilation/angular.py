"""Shell-angle coefficients and rational Maxwell counterchecks at t=6."""
from fractions import Fraction as F


def log_bounds(ratio, terms=96):
    r = F(ratio)
    z = (r-1)/(r+1)
    assert 0 < z < 1
    lo = 2*sum((z**(2*i+1)/(2*i+1) for i in range(terms)), F())
    hi = lo+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return lo,hi


def coefficients(ratio):
    """Return intervals for cosh(mu), 3 c1 and c1/4 + 5 c2 for h=R=1."""
    r = F(ratio)
    lo, hi = log_bounds(r)
    ch, sh = (r+1/r)/2, (r-1/r)/2
    c1 = (sh/(2*hi),sh/(2*lo))
    c2 = ((lo*ch-sh)/(8*hi**3),(hi*ch-sh)/(8*lo**3))
    assert c2[0] > 0
    return (ch,ch), tuple(3*v for v in c1), tuple(c1[i]/4+5*c2[i] for i in (0,1))


def maxwell(ratio):
    def w(t,z):
        return F(1,(t*t+z*z)**4)
    def d(t,z):
        return w(t,z)-2*w(t+1,z)+w(t+2,z)
    d0 = d(6,0)
    pure = (d(5,0)+d(7,0))/(2*d0)
    q1 = 2*(1-d(6,1)/d0)
    q2 = 6-8*d(6,1)/d0+2*d(6,2)/d0
    ch, a, b = coefficients(ratio)
    prices = {"one_neighbour": F(0), "affine_two_offsets": q1/2-F(1,16), "second_neighbour": q2}
    assert 0 < prices["affine_two_offsets"] <= q1*q1 <= q2
    bands = {}
    for name,cost in prices.items():
        lo,hi = [pure-ch[i]-a[i]*q1-b[i]*cost for i in (1,0)]
        bands[name] = [float(lo),float(hi)]
        if ratio == F(39,10):
            target = {"one_neighbour": (".05031",".05033"), "affine_two_offsets": (".02432",".02435"), "second_neighbour": ("-.03006","-.03003")}[name]
        else:
            target = {"one_neighbour": (".01565",".01568"), "affine_two_offsets": ("-.01048","-.01045"), "second_neighbour": ("-.06516","-.06512")}[name]
        assert F(target[0]) < lo <= hi < F(target[1])
    # Expanded D(t) costs 4 individual bare points; Q1, Q2 cost 16,64.
    # This conservative upper bound does not use any cancellations.
    error_cost = 4*(1+ch[1])+16*a[1]+64*b[1]
    margin = -(pure-ch[0]-a[0]*q1-b[0]*q2)
    return dict(ratio=str(ratio), bands=bands, q1_over_d=float(q1),
                q2_over_d=float(q2), bare_abs_error_below=float(d0*margin/error_cost),
                bare_error_relative_to_d_below=float(margin/error_cost))


def certificate():
    # Directional moments under du, (1-u²)du and (1-u²)²du.
    for n in range(40):
        for j in range(3):
            moment = F(1)
            for i in range(n):
                moment *= F(2*i+1,2*i+2*j+3)
            assert moment <= F(1,2*n+1)
    return [maxwell(F(39,10)),maxwell(F(119,30))]
