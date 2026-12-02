"""Two-link Wilson conditional means, adjacent pairing bounds, and a signed thermal window."""
import argparse
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb
import json

from .dyadic_thermal_single_link import link_moments, shifted_budget
from .energy_range_loop_bound import links, round_up
from .shared_adjacent_heatbath import verify_cubic_decomposition
from .ward_overlap_attack.adjacent import grouped, link_faces
from .ward_overlap_attack.attack import ratio_bounds
from .ward_overlap_attack.indirect import reader


BETA = F("2.299188")
BOX = (4, 4, 4, 12)
ALPHA = F(2000033, 66000000)
GAMMA = F(1,100)
RAW = (3, -30, 83, -88, 32)


def pair_bounds(beta):
    h = F(49,16)
    _, a, _, b = link_moments(6*beta)
    small = link_moments((1+h)*beta)[1]
    large = a*(1-(h/(h+1))**2*(1-b)/2)
    # A negative axial conditional mean implies r² < 24 beta².
    assert F(49,10)**2 > 24
    negative = min(link_moments(4*beta)[1], link_moments(F(49,10)*beta)[1]*(1+b)/2)
    return max(small,large), negative


def face(plane, origin):
    i,j = (d+1 for d in plane)
    return {(tuple((x+y)%n for x,y,n in zip(p,origin,BOX)),axis)
            for p,axis in links((i,j,-i,-j),BOX)}


@cache
def geometry(key):
    a,b,dist = key
    raw = [d + int(j in a)-int(j in b) for j,d in enumerate(dist)]
    assert all(v%2 == 0 for v in raw)
    p = face(a,(0,0,0,0))
    q = face(b,tuple(v//2 for v in raw))
    if p==q:
        return None
    for left in combinations(sorted(p-q),2):
        il = [link_faces(edge,BOX) for edge in left]
        if len(il[0] & il[1]) != 1:
            continue
        for right in combinations(sorted(q-p),2):
            ir = [link_faces(edge,BOX) for edge in right]
            if len(ir[0] & ir[1]) == 1 and all(x.isdisjoint(y) for x in il for y in ir):
                return left,right
    raise ValueError(f"No two independent pairs for orbit {key}")


def adjacent_bounds():
    verify_cubic_decomposition()
    for channel in ("mixed","shear"):
        definition = reader(channel)
        assert all(sum(F(t["weight"]) for t in definition[side])==0 for side in ("left","right"))
    u,l = pair_bounds(BETA)
    center = F(293312,10_000_000)
    radius = max(u-center,l+center)
    second = shifted_budget(BETA,center)
    mixed, shear = (grouped(channel,BOX,1) for channel in ("mixed","shear"))
    orbit_keys = sorted(set(shear)|set(mixed))
    assert len(orbit_keys) == 156 and sum(geometry(k) is None for k in orbit_keys)==1
    scalar = {k:mixed.get(k,0)-shear.get(k,0) for k in orbit_keys}
    def bound(weight):
        coeffs = {k:shear.get(k,0)+weight*scalar[k] for k in orbit_keys}
        assert sum(coeffs.values()) == 0
        distinct = sum(abs(v) for k,v in coeffs.items() if geometry(k) is not None)
        square = sum(max(v,0) for k,v in coeffs.items() if geometry(k) is None)
        return distinct * radius**2 + square * second
    # W_E + weight W_scalar dominates W_E for nonnegative weights.
    breaks = {-F(shear.get(k,0))/scalar[k] for k in orbit_keys if scalar[k]}
    admissible = sorted({F(0)} | {t for t in breaks if t >= 0})
    assert admissible == [0,F(1,4)] and bound(1)>bound(F(1,4))
    weight = min(admissible,key=bound)
    assert weight == F(1,4)
    report = {"beta":str(BETA), "periods":BOX,
              "positive_conditional_upper":str(u),"minus_mean_upper":str(l),
              "center":str(center),"absolute_centered_conditional_upper":str(radius),
              "centered_square_upper":str(second), "scalar_weight":str(weight),
              "orbit_count":len(orbit_keys),"distinct_pairs_certified":155, "amplitudes":{}}
    for label,t in (("mixed",F(1)),("shear_alone",F(0)),("shear_via_scalar",weight)):
        cap = bound(t)
        report["amplitudes"][label] = {"W1_upper":str(cap),"L_upper":str(ALPHA*cap),
                                       "L_upper_round_up":round_up(ALPHA*cap)}
    return report


def linear_substitution(poly, start, end):
    return {j: sum(c*comb(i,j)*start**(i-j)*(end-start)**j
                   for i,c in poly.items() if i>=j) for j in range(max(poly)+1)}


def upper_on(poly, start, end, depth=3):
    changed = linear_substitution(poly,start,end)
    return ratio_bounds(tuple(changed.items()),((0,F(1)),),depth)[0]


def gauge_time_weights(poly):
    # q_j(v)=x^j+x^-j, v=x+1/x-2. W(k)/W(1) has kernel q_(6-k)/q_5.
    basis = [[F(2)], [F(2),F(1)]]
    for j in range(2,6):
        last, before = basis[-1], basis[-2]
        next_row = [F(0)] * (j+1)
        for i,c in enumerate(last):
            next_row[i] += 2*c
            next_row[i+1] += c
        for i,c in enumerate(before):
            next_row[i] -= c
        basis.append(next_row)
    residual = [poly.get(i,F(0)) for i in range(6)]
    weights = {}
    for j in range(5,-1,-1):
        c = residual[j]/basis[j][-1]
        if c:
            weights[6-j] = c
        for i,b in enumerate(basis[j]):
            residual[i] -= c*b
    assert not any(residual)
    return weights


def thermal_window():
    # On [1/4,2/5] the variable v runs backwards from 9/4 to 9/10.
    low, high = F(9,10), F(9,4)
    n = {1:F(11,6),2:-F(37,12),3:-F(1,2),4:F(1,4)}
    d = dict(enumerate(map(F,(2,25,50,35,10,1))))
    assert gauge_time_weights(d) == {1:F(1)}
    assert gauge_time_weights(n) == {k:F(c,12) for k,c in enumerate(RAW,2)}
    # Recover the reference global alpha bound without assuming a selected spectrum.
    q = {i:ALPHA*d[i]-n.get(i,0) for i in d}
    t = F(31,280)
    val = sum(c*t**i for i,c in q.items())
    slope = sum(i*c*t**(i-1) for i,c in q.items() if i)
    assert min(q[i] for i in range(2,6))>0 and 4*q[2]*val > slope**2
    sign_margin = -upper_on({i:n.get(i,0)+GAMMA*c for i,c in d.items()},low,high)
    assert sign_margin > 0
    # f/d minorizes the indicator. Outside the window the factors give f<=0.
    f = {1:-450*low*high,2:450*(low+high),3:F(-450)}
    indicator_margin = -upper_on({i:f.get(i,0)-d[i] for i in d},low,high)
    assert indicator_margin > 0
    weights = gauge_time_weights(f)
    threshold = ALPHA/(ALPHA+GAMMA)
    def ratio(poly, v):
        return sum(c*v**i for i,c in poly.items())/sum(c*v**i for i,c in d.items())
    center, outside = F(4,3), F(81,736)  # x=1/3, 23/32, respectively.
    assert ratio(f,center) > threshold and ratio(n,center) < -GAMMA
    assert ratio(f,outside) < 0 < ratio(n,outside)
    lo,hi = F(1,4),F(2,5)
    midpoint = (lo+hi)/2
    width = (hi-lo)**2/4
    short = {1:-lo*hi/width,2:(lo+hi)/width,3:-1/width}
    def short_value(x):
        return sum(v*(x**(k-1)+x**(11-k))/(1+x**10) for k,v in short.items())
    # (x-lo)(hi-x) is at most width everywhere and nonpositive outside the band.
    # Its reflected value at 1/x is also nonpositive throughout (0,1].
    assert threshold < short_value(F(1,3)) <= 1 and short_value(F(23,32)) < 0
    assert sum(map(abs,short.values())) < sum(map(abs,weights.values()))/80
    # Direct comparison of the actual signed multiplier with the three-time
    # quadratic residual. All coefficients below are in x, on [0,1].
    weight = F(13,6)
    allowance = F(53,2000)
    den_x = {0:F(1),10:F(1)}
    def paired_coefficients(coefficients):
        poly = {}
        for k,c in coefficients.items():
            for i in (k-1,11-k):
                poly[i] = poly.get(i,F(0)) + c
        return poly
    num_x = paired_coefficients({k:F(c,12) for k,c in enumerate(RAW,2)})
    residual_x = paired_coefficients({1:midpoint**2,2:-2*midpoint,3:F(1)})
    certificate = {i:residual_x.get(i,0)-weight*num_x.get(i,0)-allowance*den_x.get(i,0)
                   for i in range(11)}
    margin = -upper_on({i:-c for i,c in certificate.items()},F(0),F(1),depth=7)
    assert margin > 0
    def at(poly,x):
        return sum(c*x**i for i,c in poly.items())/(1+x**10)
    x1,x2 = F(3,16),F(39,80)
    r1,r2 = at(num_x,x1),at(num_x,x2)
    assert r1 < 0 < r2
    w = r2/(r2-r1)
    ceiling = w*at(residual_x,x1)+(1-w)*at(residual_x,x2)
    assert w*r1+(1-w)*r2 == 0
    assert allowance < ceiling < F(26524,1_000_000)
    return {"window_x":["1/4","2/5"],"window_v":[str(low),str(high)],
            "global_upper":str(ALPHA),"inside_upper":str(-GAMMA),
            "mass_threshold":str(threshold),"short_reader":{k:str(v) for k,v in short.items()},
            "midpoint":str(midpoint),"width_squared":str(width),
            "allowed_normalized_residual":str((1-threshold)*width),
            "direct_residual_allowance":str(allowance),"signed_multiplier":str(weight),
            "direct_polynomial_margin":str(margin),"opposing_atoms":[str(x1),str(x2)],
            "first_atom_probability":str(w),"threshold_ceiling_at_this_midpoint":str(ceiling),
            "short_reader_at_one_third":str(short_value(F(1,3))),
            "long_reader":{k:str(v) for k,v in weights.items()},
            "band_sign_margin":str(sign_margin),"indicator_polynomial_margin":str(indicator_margin),
            "favorable_atom_reader":str(ratio(f,center)),"positive_atom_r":str(ratio(n,outside))}


def moment_twins():
    """Two exact positive thermal measures for nearby, deliberately rational calibration moments."""
    def kernel(x,k):
        return (x**(k-1)+x**(11-k))/(1+x**10)
    def determinant(rows):
        a,b,c = rows
        return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
                +a[2]*(b[0]*c[1]-b[1]*c[0]))
    cases = []
    inputs = (F(1),F(1,40),F(1,72))
    for support in ((F(1,1024),F(5,16),F(63,64)),(F(1,1024),F(1,32),F(13,16))):
        matrix = [[kernel(x,k) for x in support] for k in (1,2,3)]
        den = determinant(matrix)
        weights = []
        for i in range(3):
            trial = [[inputs[r] if j==i else matrix[r][j] for j in range(3)] for r in range(3)]
            weights.append(determinant(trial)/den)
        assert min(weights) > 0 and sum(weights)==1
        moments = [sum(w*kernel(x,k) for w,x in zip(weights,support)) for k in range(1,7)]
        assert tuple(moments[:3]) == inputs
        signed = sum(F(v,12)*m for v,m in zip(RAW,moments[1:]))
        cases.append({"atoms":list(map(str,support)),"weights":list(map(str,weights)),
                      "W_over_W1":list(map(str,moments)),"L_over_W1":str(signed)})
    assert F(cases[0]["L_over_W1"])<0<F(cases[1]["L_over_W1"])
    diff = [abs(F(a)-F(b)) for a,b in zip(cases[0]["W_over_W1"],cases[1]["W_over_W1"])]
    assert max(diff)==diff[4]
    return {"calibration":list(map(str,inputs)),"thermal_measures":cases,
            "fifth_lag_separation":str(diff[4])}


def adjacent_dyadic(value):
    """Return the nearer of the two powers of two surrounding a positive rational."""
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    low = F(2)**exponent
    if low > value:
        low /= 2
    assert low <= value <= 2*low
    return low if value <= 3*low/2 else 2*low


def dyadic_ruler(p,q):
    """Use p=C(s)/C(0), q=C(2s)/C(0) for the same positive vacuum source."""
    if not (0 < p <= 1 and p*p <= q <= p):
        raise ValueError("Expected positive normalized vacuum moments with p² <= q <= p <= 1")
    optimum = p/q
    y = adjacent_dyadic(optimum)
    carried = 2*y*p-y*y*q
    assert carried == p*p/q-q*(y-optimum)**2
    assert carried >= F(8,9)*p*p/q
    return {"dyadic_ruler":str(y),"certified_score_for_exact_inputs":str(carried),
            "optimal_score":str(p*p/q),"retained_fraction":str(carried*q/(p*p))}


def bounded_ruler(upper_start, lower_middle, upper_end):
    """Apply three certified, commonly normalized, unnormalized vacuum correlator bounds."""
    if min(upper_start, lower_middle, upper_end) <= 0:
        raise ValueError("Three positive bounds are needed")
    if lower_middle > upper_start or lower_middle**2 > upper_start*upper_end:
        raise ValueError("The bounds are inconsistent with a positive vacuum spectrum")
    # If the last upper bound exceeds the middle lower bound, take y=1
    # and use 2*C(s)-C(2s) >= C(s) for the whole positive vacuum spectrum.
    cap_at_corner = min(upper_end, lower_middle)
    y = adjacent_dyadic(lower_middle / cap_at_corner)
    lower = (2*y*lower_middle - y*y*cap_at_corner) / upper_start
    ideal = lower_middle**2 / (upper_start*cap_at_corner)
    assert 1 >= ideal >= lower >= F(8,9)*ideal > 0
    return {"dyadic_ruler": str(y), "normalized_score_lower": str(lower),
            "overlap_ratio_upper_from_linear_row": str(1/lower),
            "overlap_ratio_upper_from_three_bounds": str(1/ideal)}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--json",action="store_true")
    inputs = cli.add_mutually_exclusive_group()
    inputs.add_argument("--vacuum-moments",nargs=2,type=F,metavar=("P","Q"),
                        help="two normalized rational vacuum moments at s and 2s")
    inputs.add_argument("--vacuum-bounds", nargs=3, type=F, metavar=("UPPER_START","LOWER_MIDDLE","UPPER_END"),
                        help="positive simultaneous unnormalized bounds at zero, s, and 2s")
    args=cli.parse_args()
    if args.vacuum_bounds:
        print(json.dumps(bounded_ruler(*args.vacuum_bounds),indent=2))
        return
    if args.vacuum_moments:
        print(json.dumps(dyadic_ruler(*args.vacuum_moments),indent=2))
        return
    bounds=adjacent_bounds()
    w=thermal_window()
    if args.json:
        assert F(dyadic_ruler(F(1,2),F(1,3))["retained_fraction"]) == F(8,9)
        print(json.dumps({"two_link":bounds,"spectral_window":w,"opposite_shapes":moment_twins(),
                          "dyadic_equality_example":dyadic_ruler(F(1,2),F(1,3))},indent=2))
    else:
        print("conditional mean bracket", -float(F(bounds["minus_mean_upper"])),
              float(F(bounds["positive_conditional_upper"])))
        for name,row in bounds["amplitudes"].items():
            print(name, "L <=",row["L_upper_round_up"])
        print("negative window",w["window_x"],"needed fraction",w["mass_threshold"],
              "direct three-time allowance",w["direct_residual_allowance"],
              "two-atom ceiling",float(F(w["threshold_ceiling_at_this_midpoint"])))


if __name__=="__main__":
    main()
