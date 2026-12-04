"""Exact transfer-polynomial certificates. All comparisons are rational."""
from sympy import Poly, Rational as Q, Symbol, diff, div, expand, gcdex

x = Symbol("x")
p = x**2 - 11*x/64 + Q(1,256)
b = x*p.subs(x,x**2)
G = expand(p**2 + b**2)
phi = expand(x**2*G)
g, J = Q(19,486), Q(379,2)
r = g/J
C = G.subs(x,1)
c = Q("0.00000001038224576")


def positive(poly):
    poly = Poly(poly, x, domain="QQ")
    assert poly.eval(0) > 0 and poly.eval(1) > 0
    assert poly.count_roots(0,1) == 0  # rational Sturm sequence


def certificate():
    positive(G-c)
    upper_quotient, remainder = div(C-G,1-x,x)
    assert remainder == 0
    positive(upper_quotient)
    assert G.subs(x,Q(26928564,10**9)) < Q("0.00000001038224578")
    a, bcoef, common = gcdex(p,b,x)
    assert common == 1 and expand(a*p+bcoef*b) == 1
    pr, slope = phi.subs(x,r), diff(phi,x).subs(x,r)
    tilt = x*(phi-pr)+(r**2-r*x)*slope
    tangent, rem = div(tilt,(x-r)**2,x)
    assert rem == 0 and slope > 0 and pr+r*slope > 0
    positive(tangent)
    # For all d >= 2 the reciprocal-variable supporting line is local at r^d.
    small = Q(1,1000)
    for checked in (diff(phi,x,2), 1/Q(50000)-G, 1/Q(25000)-expand(diff(phi,x)/x)):
        positive(checked.subs(x,small*x))
    assert 5*r**4/50000 < c*small**2 and 7*r**2 < 5
    optimum = g*pr
    previous = g*Q(349,640000)**2*r**4
    assert optimum > Q("2.4931171410185e-14") and optimum/previous > 1183800000
    return dict(frame_lo=str(c), frame_min_hi="0.00000001038224578", frame_hi=str(C),
                bezout=[str(a),str(bcoef)], d1_optimum=str(optimum),
                d1_decimal=float(optimum), improvement_over_previous=float(optimum/previous),
                cutoff_for_all_d=str(small), d2_optimum=float(g*phi.subs(x,r**2)),
                comparison_factor=float(c/C), common_root=str(common))
