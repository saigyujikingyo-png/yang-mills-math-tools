"""Certified ordinary Wilson seed thresholds with one shared centre twist."""

import argparse
from decimal import Decimal
from functools import lru_cache
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t as student

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scalar.mixed_paired_fractional_scale import Interval as I, cost, integer_certificate, odds, purity
from scalar.mixed_paired_kernel_midpoint import bessel

HALF = Decimal(".5")
ONE = Decimal(1)
SEEDS = {3: ".95127", 6: ".94636", 12: ".94418"}
ADDITIONAL_SEEDS = {7: ".94571", 8: ".94524", 9: ".94488", 18: ".94354",
                    24: ".94323", 30: ".94306", 60: ".94276"}
HERE = Path(__file__).resolve().parent


def positive_power(x, exponent):
    if x.low == x.high == 0:
        return I(0)
    return x.power(exponent)


def binary_moment(p, order):
    """Minimum of the power sum on the high-purity branch."""
    if p == HALF:
        return 2 * I(HALF).power(order)
    if p == ONE:
        return I(1)
    root = (2 * I(p) - 1).sqrt()
    return ((1 + root) / 2).power(order) + ((1 - root) / 2).power(order)


def inverse_moment(target, order):
    """Enclose the monotone inverse, clipped at purity 1/2."""
    lo, hi = HALF, ONE
    if binary_moment(lo, order).low >= target.high:
        return I(lo)
    for _ in range(108):
        mid = (lo + hi) / 2
        val = binary_moment(mid, order)
        if val.high < target.low:
            lo = mid
        elif val.low > target.high:
            hi = mid
        else:
            # In case the exact inverse is a dyadic midpoint, keep both sides.
            left, right = (lo + mid) / 2, (mid + hi) / 2
            if binary_moment(left, order).high < target.low:
                lo = left
            if binary_moment(right, order).low > target.high:
                hi = right
    return I(lo, hi)


@lru_cache(maxsize=None)
def reference_seed(n):
    """A certified ordinary seed; uses an integer certificate or its direct tail."""
    if n < 1:
        raise ValueError("n must be positive")
    if n in SEEDS:
        return Decimal(SEEDS[n])
    if n in ADDITIONAL_SEEDS:
        return Decimal(ADDITIONAL_SEEDS[n])
    for candidate in (".9425", ".943", ".944", ".945", ".946", ".947", ".948", ".95",
                      ".955", ".96", ".965", ".97", ".98", ".99", ".995", ".999", ".9999"):
        r = odds(I(candidate))
        rho = r * (I(4) / n).exp()
        if rho.high >= Decimal(".125"):
            continue
        c = 3 * cost(rho)
        if c.high < 4 and (-r.ln()).low > (c * (1 + I(1) / n)).high:
            return Decimal(candidate)
    raise ArithmeticError("no direct integer-tail certificate")


@lru_cache(maxsize=None)
def post_first_target(n, step):
    if not isinstance(n, int) or not isinstance(step, int) or n < 1 or step < 1:
        raise ValueError("n and step must be positive integers")
    b = I(n + step) / n
    if step == 1:
        return binary_moment(reference_seed(n), 2*b), "continue_known_integer_step"
    # Work backwards from a certified ordinary seed on the enlarged cube.
    new_seed = reference_seed(n + step)
    before_cooling = purity(odds(I(new_seed)).power(1/b))
    last_spatial = inverse_moment(before_cooling, 2*b)
    return inverse_moment(last_spatial, 2*b), "restart_at_enlarged_cube"


def upper_float(number):
    return math.nextafter(float(number), math.inf)


def lower_float(number):
    return math.nextafter(float(number), -math.inf)


def seed_threshold(n, a_upper, step=1):
    """Sufficient p for one corrected axis; actual centre expectation <= a_upper.

    The first time length grows from n to n+step after all three spatial axes.
    A strict p above required_p with the same transfer and beta suffices. Outputs
    include the separate corrected entry even when the ordinary seed is easier.
    """
    target, route = post_first_target(n, step)
    a = Decimal(str(a_upper))
    if not a.is_finite() or not 0 <= a <= 1:
        raise ValueError("a_upper must lie in [0,1]")
    b = I(n + step) / n
    plus, minus = (1+a)/2, (1-a)/2
    sector = positive_power(I(plus), b) + positive_power(I(minus), b)
    inverse = inverse_moment(target * sector * sector, 2*b)
    cap = (1+a*a)/2
    ordinary = reference_seed(n)
    threshold = min(ordinary, inverse.high)
    best = purity(odds(target).power(1/b))
    floor = target.power(1/b)
    measured_best = None
    crude_floor = (target * I(2).power(2-2*b)).power(1/b)
    if crude_floor.low > HALF and target.low > odds(target).power((b-1)/b).high:
        s0 = (1/target.sqrt()-1).power(1/b)
        exact_floor = 1/(1+s0).power(2)
        measured_best=[lower_float(exact_floor.low),upper_float(exact_floor.high)]
    return dict(n=n, step=step, ratio=(n+step)/n, post_first_target=upper_float(target.high),
                route=route, ordinary_seed=float(ordinary), enlarged_seed=float(reference_seed(n+step)),
                corrected_required_p=upper_float(inverse.high), required_p=upper_float(threshold),
                physical_p_cap=min(1.0,upper_float(cap)), physical_p_cap_exact=str(cap),
                corrected_feasible=bool(inverse.high < cap),
                feasible=bool(threshold < cap), best_feasible_infimum=[lower_float(best.low),upper_float(best.high)],
                best_with_measured_first_moment_infimum=measured_best,
                floor_all_time_moments_no_side=[lower_float(floor.low),upper_float(floor.high)])


def two_purities(n, p_lower, q_lower, a_upper, step=1):
    """Use n, 2n and 4n on the original space, including p_lower <= 1/2."""
    p,q,a=(Decimal(str(v)) for v in (p_lower,q_lower,a_upper))
    if not all(x.is_finite() and 0<=x<=1 for x in (p,q,a)):
        raise ValueError("all three bounds must be in [0,1]")
    if p>(1+a*a)/2:
        raise ValueError("the purity lower bound and twist upper bound are incompatible")
    target,_=post_first_target(n,step)
    b=I(n+step)/n
    head=(1+(2*I(q)-1).sqrt())/2 if q>HALF else I(q)
    sector=positive_power(I((1+a)/2),b)+positive_power(I((1-a)/2),b)
    ground=positive_power(I(p)*head,b) if p and q else I(0)
    moment=ground
    if p>=HALF:
        moment=I(max(moment.low,binary_moment(p,2*b).low))
    if n+step==2*n:   # the fourth ordinary moment is directly available.
        moment=I(max(moment.low,(I(p)*I(p)*q).low))
    result=moment/(sector*sector)
    return dict(first_purity_lower=lower_float(result.low),required_first_purity=upper_float(target.high),
                certified=bool(result.low>target.high))


def diffuse_example():
    """Exact N-fold character multiplicities; no dense 2N by 2N matrix is needed."""
    from fractions import Fraction as F
    n=10**9
    tiny=F(1,100*n)
    q0=F(3,5)-tiny
    even=tiny/(n-1)
    odd=F(2,5*n)
    p=q0*q0+(n-1)*even**2+n*odd**2
    q=(q0**4+(n-1)*even**4+n*odd**4)/p**2
    assert p>F(36,100) and q>F(99999999,10**8) and q0>F(1,2)
    result=two_purities(1,".36",".99999999",".2",19)
    assert result["certified"] and .99939<result["first_purity_lower"]<.99941
    return dict(odd_multiplicity=n,p=float(p),q=float(q),centre_expectation=.2,
                one_step_entry_lower=float((2*q0-1)/(2*n)),test=result)


def archived_center():
    """Recover a one-plane twist ratio from published three-bit circle summaries."""
    archive = json.loads((HERE/"mixed_paired_half_box_data/analysis.json").read_text())
    out = {}
    for n, data in archive["circles"].items():
        x = np.array([data["readings"][key]["mean"] for key in ("f","C1","C2","C3")])
        ratio = (1+x[1]-x[2]-x[3])/(8*x[0])
        grad = np.array([-ratio/x[0],1/(8*x[0]),-1/(8*x[0]),-1/(8*x[0])])
        estimates = {key:float(np.sqrt(grad@np.asarray(mat)[:4,:4]@grad))
                     for key,mat in data["covariance_of_mean"].items()}
        se = max(estimates.values())
        counts = np.asarray(data["label_counts_0_to_7"])
        raw_ratio = float(sum(counts[i] for i in (1,2,4))/(3*counts[0]))
        assert abs(raw_ratio-ratio)<.005
        out[n] = dict(ratio=ratio,working_se=se,working_se_components=estimates,
                      raw_label_ratio=raw_ratio,working_three_upper=float(min(1,ratio+student.ppf(1-.05/3,15)*se)))
    return out


def group_example():
    """A nondegenerate positive Z2 x Z2 convolution realizing p=.93, a=.95."""
    q, odd = .975,.025
    extra=1e-4
    deficit=.93-(odd-extra)**2-extra**2
    even0=(q+math.sqrt(2*deficit-q*q))/2
    w=np.array([even0,q-even0,odd-extra,extra])
    char=np.array([[(-1)**((i&j).bit_count()) for j in range(4)] for i in range(4)])/2
    # This positive kernel is T^n. Its positive one-step convolution root also exists here.
    root=char@np.diag(w**(1/6))@char.T
    kernel=np.linalg.matrix_power(root,6)
    assert root.min()>0 and np.all(w>0) and np.allclose(np.linalg.eigvalsh(kernel),np.sort(w))
    assert abs(w@w-.93)<1e-14 and abs(w[:2].sum()-w[2:].sum()-.95)<1e-14
    return dict(weights=w.tolist(),one_step_minimum=float(root.min()))


def compact_wilson(beta=36,cutoff=34):
    """Interval character sum for the periodic 6 x 12 SU(2) Wilson lattice in 2D."""
    if beta <= 0 or beta%2 or beta >= 2*(cutoff+2):
        raise ValueError("the interval Bessel kernel requires an even positive beta and a geometric tail")
    coeff=[bessel(d,beta) for d in range(1,cutoff+2)]
    spectrum=[(x/coeff[0]).power(72) for x in coeff]
    spectrum[0]=I(1)
    ratio=(I(beta)/(2*(cutoff+2))).power(72)
    tail=spectrum[-1]/(1-ratio)
    z=sum(spectrum[:-1],I(0))+I(0,tail.high)
    z2=sum((v*v for v in spectrum[:-1]),I(0))+I(0,(tail*tail).high)
    signed=sum(((-1)**j*v for j,v in enumerate(spectrum[:-1])),I(0))+I(-tail.high,tail.high)
    p=z2/(z*z); a=signed/z
    answer=seed_threshold(6,upper_float(a.high))
    assert p.low>Decimal(str(answer["corrected_required_p"])) and p.high<Decimal(".94636")
    def trace(exponent):
        v=[(x/coeff[0]).power(exponent) for x in coeff]
        v[0]=I(1)
        remainder=v[-1]/(1-(I(beta)/(2*(cutoff+2))).power(exponent))
        return sum(v[:-1],I(0))+I(0,remainder.high)
    exact_first=trace(168)/trace(84).power(2)
    b=I(7)/6
    sector=((1+a)/2).power(b)+((1-a)/2).power(b)
    comparison=binary_moment(p.low,2*b)/sector.power(2)
    assert comparison.high<exact_first.low and comparison.low>post_first_target(6,1)[0].high
    return dict(beta=beta,cutoff=cutoff,p=[lower_float(p.low),upper_float(p.high)],
                a=[lower_float(a.low),upper_float(a.high)],required_p=answer["corrected_required_p"],
                first_axis_comparison=lower_float(comparison.low),actual_enlarged_2d=lower_float(exact_first.low))


def hot_exclusion():
    """Uniform in the first ratio b; this bounds the certificate, not the actual purity."""
    h=I(".786107")/I(".9595").power(2)
    t=odds(I(".94"))
    rows=[]
    for left,right in (("1","1.25"),("1.25","2"),("2",None)):
        upper=h.power(I(left).power(3))
        lower=purity(t.power(1/I(right))) if right else I(HALF)
        assert upper.high<lower.low
        rows.append(dict(left=left,right=right,certificate_at_most=upper_float(upper.high),
                         required_at_least=lower_float(lower.low)))
    return rows


def check():
    one=seed_threshold(6,.95)
    assert .92183056 < one["corrected_required_p"] < .92183057 and one["corrected_feasible"]
    base=seed_threshold(6,.5)
    assert not base["feasible"] and .90182575<base["best_feasible_infimum"][0]<.90182576
    assert seed_threshold(6,.5,24)["corrected_feasible"]
    extra={str(n): dict(seed=s,endpoint=256,
                       mass_times_an_lower=lower_float(integer_certificate(n,I(s),256)[1].low))
           for n,s in ADDITIONAL_SEEDS.items()}
    physical={}
    for box,n in (("hot6",6),("cold6",6),("cold12",12)):
        path=HERE/"mixed_paired_endpoint_measure_data"/(box+"_results.json")
        twist=json.loads(path.read_text())["twist"]
        a=twist["affinity_upper_1"]
        # Preserve the reported conservative three-decimal hot endpoint.
        a_bound=1. if a["working95"][1]>=1 else math.ceil(1000*a["working95"][1])/1000
        physical[box]=dict(a_reading=a,p_upper_reading=twist["upper_winding"],
                           threshold=seed_threshold(n,a_bound))
    results={"adjacent_n6":[seed_threshold(6,a) for a in (.5,.75,.9,.95,.99,1)],
             "finite_n6":{str(step):[seed_threshold(6,a,step) for a in (.5,.75,.9,.95,.99)]
                          for step in (2,3,6,12,18,24,54)},
             "group_example":group_example(),"diffuse_three_circle_example":diffuse_example(),
             "compact_SU2_2D":compact_wilson(),
             "archived_single_plane":archived_center(),"ordinary_reference_seeds":extra,
             "winding_endpoint_archives":physical,"hot6_all_finite_ratios":hot_exclusion()}
    return results


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n",type=int)
    parser.add_argument("--a-upper",type=str)
    parser.add_argument("--step",type=int,default=1)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if (args.n is None) != (args.a_upper is None):
        parser.error("--n and --a-upper must be supplied together")
    result=check() if args.n is None else seed_threshold(args.n,args.a_upper,args.step)
    report=json.dumps(result,indent=2)+"\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report,end="")
