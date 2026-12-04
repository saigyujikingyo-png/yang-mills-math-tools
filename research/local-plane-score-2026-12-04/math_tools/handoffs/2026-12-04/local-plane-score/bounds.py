"""Bounds on a signed entry of a positive Gram matrix with a separately capped diagonal."""
from fractions import Fraction as F
import math


def upper(b, d, c_lo, c_hi, cap):
    """Sharp relaxation using upper b,d, an enclosure of c, and X_11<=cap."""
    if min(b, d, cap) < 0 or c_lo > c_hi:
        raise ValueError("inconsistent squared norms or cross interval")
    radius = math.sqrt(b*d)
    low = max(-radius, c_lo)
    high = min(radius, c_hi)
    if low > high:
        raise ValueError("the estimated bound cannot contain a positive Gram matrix")
    if radius == 0 or cap == 0:
        return 0.
    a = min(cap, b)
    c = min(high, max(low, math.sqrt(a*d)))
    t = min(a, b*(1+c/radius)/2)
    return (t/b)*c + math.sqrt(max(0., d-c*c/b)*t*max(0., 1-t/b))


def signed(b, d, c_lo, c_hi, cap):
    return [-upper(b, d, -c_hi, -c_lo, cap), upper(b, d, c_lo, c_hi, cap)]


def fixtures():
    h = (1, 1, F(3,5))
    exact_ends = [F(-9,50), F(3,10)]
    count = 0
    for u in exact_ends:
        t = F(1,10)
        e = u*u/t
        assert (h[0]-t)*(h[1]-e) == (h[2]-u)**2
        assert 0 <= e <= h[1]
    actual = signed(1,1,.6,.6,.1)
    assert all(abs(a-float(e)) <= 1e-15 for a,e in zip(actual,exact_ends))
    # For each rational sign construct attainable rank-one pairs, and increase H diagonals.
    for i in range(1,8):
        for j in range(1,8):
            for k in range(-6,7):
                for n in (-3,0,4):
                    a,b,u,v = F(i,7),F(j,9),F(k,8),F(n,5)
                    t, x, e = a*a,a*u,u*u
                    b0, c0, d0 = t+b*b,x+b*v,e+v*v
                    assert t*e == x*x
                    assert (b0-t)*(d0-e) == (c0-x)**2
                    # Polynomial equivalent to the Schur bound at a fixed t.
                    assert (b0*x-t*c0)**2 == t*(b0-t)*(b0*d0-c0*c0)
                    lo,hi = signed(float(b0+F(1,19)), float(d0+F(1,23)),
                                   float(c0-F(1,100)),float(c0+F(1,70)),float(t))
                    assert lo-2e-14 <= x <= hi+2e-14
                    count += 1
    for h01 in (0,1,-1):
        l,u = signed(1,1,h01,h01,1)
        assert abs(l-(h01-1)/2)<1e-14 and abs(u-(h01+1)/2)<1e-14
    assert signed(0,1,0,0,0) == [0,0]
    # Two independent fair signs A,E. Full joint row and correct old conditional cross.
    fields = [(a,e) for a in (-1,1) for e in (-1,1)]
    def old_cross(shift):
        old = {}
        raw = F(0)
        for a,e in fields:
            f,g = a+e, a-2*e+shift*a
            raw += F(f*g,4)
            previous = old.get(a,(0,0))
            old[a]=(previous[0]+F(f,2),previous[1]+F(g,2))
        kept=sum(x*y/2 for x,y in old.values())
        return raw,kept
    assert old_cross(0)==(-1,1) and old_cross(3)==(2,4)
    assert old_cross(3)[0]-old_cross(3)[1]==old_cross(0)[0]-old_cross(0)[1]==-2
    # Diagnostics of the radius recurrence and the empirical, unnormalised Gram.
    error=F(7**96,math.factorial(49)**2)
    assert error<F(1,10**40)
    # A tangent average can vanish identically with full prediction at each separate site.
    alias = [[a,-a] for a in (-1,1)]
    assert all(sum(pair)==0 and sum(x*x for x in pair)==2 for pair in alias)
    # Frozen time polynomial on independent slow, fair signs; the fast readers are orthogonal.
    q=lambda t: (t-44*t*t+256*t**3)/256
    for j in range(1,65):
        lam=1-F(1,2**j)
        assert q(lam)>0 and sum((q(lam)*s)*x for s in (-1,1) for x in (-1,1))==0
    return {"sharp_example":[str(x) for x in exact_ends], "rational_comparisons":count, "independent_slow_modes_checked":64,
            "same_site_alias":[1,0],
            "old_shift_raw_static_residual":[[-1,1,-2],[2,4,-2]],
            "bessel_ratio_truncation_upper":float(error)}
