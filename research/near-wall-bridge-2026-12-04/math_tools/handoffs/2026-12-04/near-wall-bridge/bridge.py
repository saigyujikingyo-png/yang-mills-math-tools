"""Finite-box, endpoint-centered bounds for exactly the original three source columns."""
from fractions import Fraction as F
import json

import sympy as sp
from matrix import DAY, SUP, calculate, gram_vertices, positive, root, s3_tail, tail


def shear_bridge(side, s, gram_floor):
    ell, r, z, y = s3_tail(side)
    assert 2*s >= ell
    sup_ratio = 12*side**3/gram_floor
    t = tail(side, 4*s)
    # Two standard irreducible components give a product at most y^2. For a
    # scalar and a standard component of weights x and v, x+2v <= r.
    # This also holds for spectral coincidences, counted with multiplicity.
    assert r*r/8 < y**(2*ell)
    joint = min(t, r*r*y**(4*s-2*ell))
    b = 2*y**(2*s) + sup_ratio*joint
    return 1-b-root(b*sup_ratio*t)


def vacuum_predict(s, sup, variance):
    z = s3_tail(4)[2]
    t = tail(4, 4*s)
    b = 2*z**(2*s)*variance + sup*sup*t
    return b + sup*root(b*t)


def periodic_readers(s, chart):
    t = tail(4, 4*s)
    h = tail(4, 2*(288-2*s))
    u = chart["reader_sup"]
    p = vacuum_predict(s, u, chart["wv"])
    period_cost = p + u*root(p*h) + u*u*root(t*h)
    margin = chart["heat"]/root(chart["d"]) - root(period_cost)
    return max(0,margin)**2/chart["w"]


def conditional_third(chart, rows):
    """Increment after the constant and both old reader coefficients may vary with the endpoints."""
    old_floor = F(3,20)
    for w in gram_vertices(rows,"W",("M","B")):
        old_error = 2*sum(u*u for u in SUP[:2])*tail(4,288)
        assert positive(w-sp.eye(2)*(old_floor+old_error))
    new_cost = (rows["W_QQ"]["hi"]+F(1,10**16))*(1+tail(4,288))
    supw = SUP[2] + root(sum(u*u for u in SUP[:2])*new_cost/old_floor)
    vsq = 1+sum(u*u for u in SUP[:2])
    price = 2*vsq*supw**2/old_floor + 16*supw**2*vsq**2/old_floor**2
    k = chart["vac"]/(chart["column_norm"]*root(chart["dv"]))
    def fraction(s):
        leakage = price*vacuum_predict(s,1,1)
        return max(0,k-root(leakage))**2/new_cost
    first = next(s for s in range(4,500) if fraction(s)>0)
    return dict(first=first, first_share=fraction(first), share_256=fraction(256),
                old_floor=old_floor, raw_response_norm=k, unconditional_cost=new_cost)


def results(charts=None):
    if charts is None:
        charts = calculate()
    with (DAY/"innovation41/report.json").open() as f:
        rows = json.load(f,parse_float=F)["boxes"]["4"]["rows"]
    out = {}
    for side, floor in ((4,max(z["absolute"] for z in charts.values())),
                        (6,F("9.40744e-19"))):
        first = next(s for s in range(4,145) if shear_bridge(side,s,floor)>F(1,4))
        out[str(side)] = dict(first=first, share=shear_bridge(side,first,floor),
                             previous=shear_bridge(side,first-1,floor),
                             share_64=shear_bridge(side,64,floor))
    for name, chart in charts.items():
        values = {s:periodic_readers(s,chart) for s in range(4,143)}
        first = next(s for s,x in values.items() if x>0)
        best = max(values,key=values.get)
        out["circle_"+name] = dict(first=first, first_share=values[first],
                                      best=best, best_share=values[best], share_80=values[80])
    out["endpoint_schur"] = conditional_third(charts["winding"],rows)
    return out


if __name__=="__main__":
    for name,a in results().items():
        print(name,{k:(float(v) if not isinstance(v,int) else v) for k,v in a.items()})
