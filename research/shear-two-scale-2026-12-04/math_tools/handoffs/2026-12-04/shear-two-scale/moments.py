"""Exact two-moment supporting line and dyadic frame for the original magnetic source."""
from fractions import Fraction as Q
import json
from math import comb

import sympy as sp


G = Q(19, 486)
J_INVERSE = Q(379, 2)
R = G / J_INVERSE
P0 = Q(1, 256)
CUT = Q(1, 512)
FLOOR = Q(1, 500_000_000_000)
KAPPA = Q(1, 100_000_000)
CONTACT = Q(6, 25)
DYADIC = Q(31, 250)


def p(t):
    return t**2 - Q(11, 64) * t + P0


def filters(t):
    return t**2 * p(t)**2 + t**4 * p(t**2)**2


def frame(t):
    return p(t)**2 + t**2 * (1 + t**2) * p(t**2)**2


def exact_floor(d, m):
    return G * sum(R**(2 * k) for k in range(m)) * filters(R**d)


def bernstein_min(poly, t, lo, hi):
    """Certify strict positivity on a closed interval by exact de Casteljau bisection."""
    algebraic = sp.Poly(poly.subs(t, lo + (hi-lo)*t), t)
    n = algebraic.degree()
    power = [Q(algebraic.nth(i)) for i in range(n+1)]
    values = [sum(power[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]

    def check(v, depth):
        if min(v) > 0:
            return 1, depth
        if depth >= 48 or v[0] <= 0 or v[-1] <= 0:
            raise ValueError(f"polynomial positivity certificate failed at depth {depth}")
        row = v
        left, right = [row[0]], [row[-1]]
        while len(row) > 1:
            row = [(a+b)/2 for a, b in zip(row, row[1:])]
            left.append(row[0])
            right.append(row[-1])
        a, h = check(left, depth+1)
        b, k = check(right[::-1], depth+1)
        return a+b, max(h,k)

    return check(values, 0)


def calculate(source):
    t = sp.Symbol("t")
    f = filters(t).expand()
    fp, fpp = sp.diff(f,t), sp.diff(f,t,2)
    polys = [(sp.cancel(fp/t), 0, CUT),
             (sp.cancel((fp+t*fpp)/t), 0, CUT),
             (f-FLOOR, CUT, 1),
             (frame(t)-KAPPA, 0, 1),
             (t*(p(t)**2-DYADIC)+CONTACT*(1-t-t**3), 0, 1)]
    cover = [bernstein_min(g,t,a,b) for g,a,b in polys]
    x = R**2
    ceiling = P0**2*((3+5*x)*x/(1-x)+2*x**2*(1+x)/(1-x)**2)
    assert R < CUT and x < Q(1,3) and ceiling < FLOOR
    assert p(CUT)>0 and 2*CUT<Q(11,64)
    # Upper bound for |p| on the unit interval, including the vertex.
    assert p(1) == Q(213,256) and abs(p(Q(11,128))) < p(1) and P0 < p(1)
    f1 = exact_floor(1, 1)
    old = G*Q(349,640000)**2*R**4
    assert f1 > Q("2.49311714e-14") and f1/old > 1_183_864_444
    assert exact_floor(2,1) == G*filters(R**2)
    beta = Q("2.299188")
    path = source / "math_tools/handoffs/2026-12-04/time42/report.json"
    parent = json.loads(path.read_text(), parse_float=Q)
    # Round the original binary64 reports outward before charging their upper endpoints.
    w = {k: parent[k]["W2_upper"] + Q(1,10**18) for k in ("4","6")}
    eta = {k: f1/(2*p(1)**2*beta**2*v) for k,v in w.items()}
    assert eta["4"]>Q("1.25523e-11") and eta["6"]>Q("1.37338e-11")
    assert sp.expand(filters(t) + (t**4 * p(t**2)**2) * t**2 - t**2*frame(t)) == 0
    assert sp.expand((1-t**2)*t**2*p(t)**2 + (1-t**4)*t**4*p(t**2)**2
                     - (1-t**2)*t**2*frame(t)) == 0
    def potential(s):
        return DYADIC*s**2-CONTACT*s*(1-s**2)
    slack = t*(1-t**2)*(t*(p(t)**2-DYADIC)+CONTACT*(1-t-t**3))
    assert sp.expand((1-t**2)*t**2*p(t)**2-potential(t)+potential(t*t)-slack) == 0
    measured = sp.Poly(65536*t**2*(1-t**2)*p(t)**2,t)
    assert [measured.nth(j) for j in range(2,9)] == [1,-88,2447,-22440,63088,22528,-65536]
    # Positive two-atom measures with both moment constraints exactly saturated.
    for low in (R/2, 3*R/4):
        for high in (2*R, CUT, Q(1,37), Q(1,7), Q(1,2), Q(999,1000)):
            w = (1/R-1/high)/(1/low-1/high)
            assert 0 < w < 1 and w/low+(1-w)/high == 1/R
            for d in (1,2,3,8):
                for m in (1,2,3,8):
                    def cost(s):
                        return filters(s**d)*(1-s**(2*m))/(1-s*s)
                    assert G*(w*cost(low)+(1-w)*cost(high)) >= exact_floor(d,m)
    lo,hi = Q(68,100),Q(69,100)
    cubic = lambda v: v+v**3-1
    for _ in range(70):
        mid = (lo+hi)/2
        if cubic(mid)>0:
            hi = mid
        else:
            lo = mid
    assert cubic(lo)<0<cubic(hi)
    ca,cb = p(lo)**2,p(hi)**2
    amin = 2*lo*p(lo)*(2*lo-Q(11,64))/(1+3*hi**2)
    amax = 2*hi*p(hi)*(2*hi-Q(11,64))/(1+3*lo**2)
    assert Q("0.1240465239400068")<ca<cb<Q("0.1240465239400069")
    assert Q("0.23919922912")<amin<amax<Q("0.23919922913")
    assert p(Q(1,4))>0 and 4*p(Q(11,128))+2*amin*(4**3-1)>0
    control = {}
    for n in (1,4,8,16,32,64):
        eigs = [1-Q(1,2**j) for j in range(1,n+1)]
        nu0 = sum((1-s*s)/j for j,s in enumerate(eigs,1))
        inv = sum((1-s*s)/(s*j) for j,s in enumerate(eigs,1))
        w2 = sum(s*s/j for j,s in enumerate(eigs,1))
        assert nu0 >= G and inv <= 4 and w2 >= sum(Q(1,4*j) for j in range(1,n+1))
        control[str(n)] = float(w2)
    return dict(supporting_line_partitions=cover, sharp_absolute=str(f1), at_one=float(f1),
                improvement_factor=float(f1/old), upper_intercept=float(ceiling),
                uncorrected_local_floor=str(KAPPA), contact_coefficient=str(CONTACT),
                dyadic_fraction=str(DYADIC), optimal_dyadic_coefficient_interval=[str(ca),str(cb)],
                fixed_box_relative={k:float(a) for k,a in eta.items()},
                beta_squared_W2_product_chains=control)
