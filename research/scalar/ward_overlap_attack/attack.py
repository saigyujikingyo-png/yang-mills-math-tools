"""Evaluate fixed-source Ward overlap rows on the three frozen Wilson archives.

Run with python3 -B -m scalar.ward_overlap_attack.attack. Archive and
deterministic results have distinct fields. Only the explicit plaquette reader
is used for Wilson-field estimates.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import comb
from pathlib import Path
import json

import numpy as np
from scipy.stats import t as student
from scipy.stats import f as fisher

from scalar.energy_range_loop_bound import bessel_upper, round_up
from scalar.rest_diagonal_archive import ARCHIVE, BASELINE, LENGTHS, check_orientation, diagonal
from scalar.rest_variance_endpoints import expand_raw


HERE = Path(__file__).resolve().parent
D = F(3, 2)
P = 5
EPS = F(1, 2**24)


def rational_map(row):
    return {str(key): str(val) for key, val in sorted(row.items()) if val}


def compact(row):
    return {key: val for key, val in sorted(row.items()) if val}


def harmonic(k):
    return sum((F(1, i) for i in range(1, k+1)), F())


def weight(j, budget):
    return (j+1) * (harmonic(j+1) if budget == "harmonic" else F(1))


def budget_cap(j, kind, budget):
    if kind == "overlap":
        return D * 2**(P*j) * weight(j, budget)
    return F(2**P) * weight(j+1, budget)/weight(j, budget)


def ruler_set(j, kind, cap):
    s = 2**j
    result = defaultdict(list)
    for d in (2, 4, 8):
        result[F(1, d)**s].append(f"one exponential 1/{d} per ell")
    safe = F(1, 2)
    while not guarded(kind, cap, safe):
        safe /= 2
    result[safe].append("largest protected inverse power of two ≤ 1/2")
    return result


def guarded(kind, cap, z):
    if kind == "overlap":
        return cap*z <= 1 and z+1/(cap*z) >= 2
    return cap*z**3 <= 1 and 2*z+1/(cap*z*z) >= 3


def signed_row(s, kind, cap, z):
    if kind == "overlap":
        return {1: z, 1+s: F(-2), 1+2*s: 1/(cap*z)}
    return {1+s: 2*z, 1+2*s: F(-3), 1+4*s: 1/(cap*z*z)}


def centered_row(row, circumference):
    result = defaultdict(F)
    for physical_t, value in row.items():
        # Raw times t+1,t+2,t+3. Their center lies at t+2.
        paired_t = min(physical_t, circumference-4-physical_t)
        result[paired_t] += value
    return compact(result)


def zero_control_W(k, q=F(1,4), epsilon=EPS):
    # Continuous mass density EPS*m^3 exp(-m)/6 plus one atom of mass log(4).
    return q**k + epsilon/F((1+k)**4)


def control_C(t, circumference=None, q=F(1,4), epsilon=EPS):
    def reading(k):
        forward = zero_control_W(k,q,epsilon)
        return forward + (zero_control_W(circumference-k,q,epsilon) if circumference else 0)
    return reading(t+1)-2*reading(t+2)+reading(t+3)


def controls(row, s, kind, cap, circumference=None):
    values = {t:control_C(t, circumference) for t in row}
    signed = sum(c*values[t] for t,c in row.items())
    if kind == "overlap":
        ratio = values[1]*values[1+2*s]/values[1+s]**2
    else:
        ratio = values[1+s]**2*values[1+4*s]/values[1+2*s]**3
    return {"signed_exact":str(signed), "signed":float(signed), "linear_pass":signed<=0,
            "ratio_exact":str(ratio), "ratio":float(ratio), "product_pass":ratio<=cap}


def split_bernstein(coefficients):
    left, right = [], []
    layer = list(coefficients)
    while layer:
        left.append(layer[0])
        right.append(layer[-1])
        layer = [(x+y)/2 for x,y in zip(layer, layer[1:])]
    return left, right[::-1]


@cache
def bernstein_monomial(d, k, depth):
    # Exact Bernstein coefficients of x^k on a uniform dyadic subdivision.
    assert 0 <= k <= d
    cells = [[F(comb(i,k),comb(d,k)) if i>=k else F(0) for i in range(d+1)]]
    for _ in range(depth):
        cells = [half for cell in cells for half in split_bernstein(cell)]
    return tuple(value for cell in cells for value in cell)


def poly_at(p, x):
    return sum(v*x**k for k,v in p.items())


@cache
def ratio_bounds(numerator_tuple, denominator_tuple, depth=4):
    numerator, denominator = dict(numerator_tuple),dict(denominator_tuple)
    d = max([*numerator,*denominator,0])
    size = 2**depth*(d+1)
    def coefficients(poly):
        table = [F()] * size
        for k,v in poly.items():
            for pos,a in enumerate(bernstein_monomial(d, k, depth)):
                table[pos] += v*a
        return table
    top, bottom = coefficients(numerator),coefficients(denominator)
    assert min(bottom)>0
    ratios = [x/y for x,y in zip(top,bottom)]
    upper_pos = max(range(size),key=ratios.__getitem__)
    upper = ratios[upper_pos]
    xs = [F(i,64) for i in range(1,64)] + [F(1,2**14),1-F(1,2**14)]
    x = max(xs, key=lambda x:poly_at(numerator,x)/poly_at(denominator,x))
    witness = poly_at(numerator,x)/poly_at(denominator,x)
    assert witness <= upper
    return upper, upper_pos//(d+1), upper_pos%(d+1), min(ratios), x, witness


def as_ratio(num, den):
    return ratio_bounds(tuple(compact(num).items()),tuple(compact(den).items()))


def vacuum_bound(row, s):
    # X=exp(-s m). Remove C(t0) without removing its mass tilt.
    num = {(t-1)//s:c for t,c in row.items()}
    u,cell,degree,_,x,v = as_ratio(num,{0:F(1)})
    return {"upper_per_C_t0_exact":str(u),"upper_per_C_t0":float(u),
            "bernstein_cell_of_16":cell,"bernstein_index":degree,
            "positive_atom_X":str(x),"atom_value_per_C_t0_exact":str(v),
            "positive_spectrum_alone_certifies":u<=0}


def read_archive(length):
    step = 2 if length == 24 else 1
    n = length//step
    chains, manifest = [], []
    for chain in range(12):
        name = f"L{length}_chain{chain:02d}.npz"
        with np.load(ARCHIVE/name) as ar, np.load(BASELINE/name) as baseline:
            faces = baseline["faces"]
            digest = sha256(faces.tobytes()).hexdigest()
            error = float(ar["reference_error"])
            if digest != str(ar["reference_sha256"]) or error >= 5e-13:
                raise ValueError(f"mismatched Wilson face records for {name}")
            parts = ar["parts"]
            manifest.append({"name":name, "baseline_faces_sha256":digest,
                             "parts_sha256":sha256(parts.tobytes()).hexdigest(),
                             "reference_error":error, "configurations":len(faces)})
            field = diagonal(parts,faces,step)
        diff = field-np.roll(field,-step,axis=-1)
        # Minus sign is the time reflection of the outgoing first difference.
        c = [-n**3*np.mean(diff*np.roll(diff,-(t+2)*step,axis=-1)) for t in range(n-3)]
        raw = [n**3*np.mean(field*np.roll(field,-k*step,axis=-1)) for k in range(n)]
        for t,v in enumerate(c):
            np.testing.assert_allclose(v,raw[t+1]-2*raw[t+2]+raw[t+3],atol=2e-14)
            np.testing.assert_allclose(v,c[n-4-t],atol=2e-14)
        chains.append(c)
    return np.array(chains), manifest


def wilson_amplitude(n, step, beta):
    a = bessel_upper(6*beta)
    # 2 spatial links on separate squares for step 1. For a 2x2 square use
    # all four parallel spatial edges on each square (eight globally).
    selected = 2 if step == 1 else 8
    box = F(16*n**3)
    nonconstant = 11 if step == 1 else 12
    sd = box * nonconstant*beta/6
    heat = box*a**selected
    return {"beta":str(beta),"absolute_weight_squared_times_volume":str(box),
            "heatbath_R1_upper":str(a),"selected_independent_edges":selected,
            "one_root_SD_nonconstant_terms":nonconstant,
            "W2_SD_box_exact":str(sd),"W2_two_reader_heat_exact":str(heat),
            "W2_best_exact":str(min(box,sd,heat))}


def thermal_bound(row, raw, n, amplitude):
    # Pair the two positive thermal orientations at x and x^-1. W(2)
    # carries the weight 1+x^(N-4), as D itself has temporal width ell.
    num, reduced = defaultdict(F), defaultdict(F)
    for k,v in raw.items():
        for exponent in (k-2,n-k-2):
            assert exponent >= 0
            num[exponent] += v
    for t,v in row.items():
        for exponent in (t-1,n-t-5):
            assert exponent >= 0
            reduced[exponent] += v
    denom = {0:F(1),n-4:F(1)}
    num, reduced = compact(num),compact(reduced)
    check = defaultdict(F)
    for power,value in reduced.items():
        for shift,factor in ((0,1),(1,-2),(2,1)):
            check[power+shift] += factor*value
    assert compact(check) == num
    u,cell,index,_,x,v = as_ratio(num, denom)
    _,_,_,reduced_lo,_,_ = as_ratio(reduced,{0:F(1)})
    # Fitting a uniformly strict Q>0 is stronger than needed. A monomial
    # factor is strictly positive on (0,1), and is removed before testing.
    if reduced:
        lo = min(reduced)
        shifted = {k-lo:v for k,v in reduced.items()}
        _,_,_,strict_lo,_,_ = as_ratio(shifted,{0:F(1)})
    else:
        strict_lo = F(0)
    box = F(amplitude["absolute_weight_squared_times_volume"])
    sd = F(amplitude["W2_SD_box_exact"])
    heat = F(amplitude["W2_two_reader_heat_exact"])
    # If u < 0, W(2) >= 0 alone gives the absolute upper zero.
    positive_u = max(F(0),u)
    best = positive_u*min(box,sd,heat)
    return {"paired_numerator":rational_map(num),"positive_denominator":rational_map(denom),
            "after_removing_one_minus_x_squared":rational_map(reduced),
            "upper_per_W2_exact":str(u),"upper_per_W2":float(u),
            "upper_bernstein_cell_of_16":cell,"upper_bernstein_index":index,
            "positive_thermal_pair_x":str(x), "witness_per_W2_exact":str(v),
            "after_difference_reduced_lower_exact":str(reduced_lo),
            "after_removing_initial_monomial_lower_exact":str(strict_lo),
            "strictly_opposite_for_nonzero_energy_difference_weight":strict_lo>0,
            "nonnegative_for_every_thermal_spectrum":reduced_lo>=0,
            "SD_plus_transfer_upper_round_up":round_up(positive_u*sd),
            "heatbath_plus_transfer_upper_round_up":round_up(positive_u*heat),
            "best_upper_exact":str(best),"best_upper_round_up":round_up(best),
            "required_nonpositive_certified":best<=0}


def estimates(values, critical):
    mean = float(values.mean())
    error = float(values.std(ddof=1)/np.sqrt(len(values)))
    return {"mean":mean,"whole_chain_se":error,"working_lower":mean-critical*error,
            "working_upper":mean+critical*error,"positive_chain_count":int((values>0).sum())}


def all_rulers(chains, times):
    values = chains[:,times]
    samples,dimension = values.shape
    covariance = np.cov(values,rowvar=False,ddof=1)
    mean = values.mean(axis=0)
    eigenvalues = np.linalg.eigvalsh(covariance)
    assert min(eigenvalues)>0
    score = float(np.sqrt(samples*mean@np.linalg.solve(covariance,mean)))
    cutoff = float(np.sqrt(dimension*(samples-1)/(samples-dimension)
                    *fisher.ppf(1-0.05/len(LENGTHS),dimension,samples-dimension)))
    return {"folded_C_times":times,"mean":mean.tolist(),"between_chain_covariance":covariance.tolist(),
            "largest_absolute_studentized_linear_combination":score,
            "joint_Hotelling_working_cutoff":cutoff,"origin_strictly_interior":score<cutoff,
            "all_nonzero_linear_rows_have_positive_joint_working_upper":score<cutoff,
            "working_model":"independent multivariate normal whole-chain means, three-box Bonferroni"}


def gapless_tail():
    result = []
    for j in range(9):
        s = 2**j
        vals = {k:control_C(1+k*s) for k in (0,1,2,4)}
        ratios = {"overlap":vals[0]*vals[2]/vals[1]**2,
                  "curvature":vals[1]**2*vals[4]/vals[2]**3}
        line = {"j":j,"s":s}
        for kind,r in ratios.items():
            line[kind] = {"ratio_exact":str(r),"ratio":float(r)}
            for budget in ("linear","harmonic"):
                cap = budget_cap(j,kind,budget)
                line[kind][budget] = {"cap":str(cap),"passes":r<=cap}
        result.append(line)
    return result


def anchored_control():
    q,epsilon = F(1,128), F(1,2**200)
    def c(t):
        return control_C(t,None,q,epsilon)
    anchor_ratio = c(1)/c(2)
    assert anchor_ratio > 104
    levels = []
    for j in range(6):
        s = 2**j
        level = {"j":j,"z":str(q**s)}
        for kind in ("overlap","curvature"):
            cap = budget_cap(j,kind,"linear")
            row = signed_row(s,kind,cap,q**s)
            sign = sum(v*c(t) for t,v in row.items())
            ratio = c(1)*c(1+2*s)/c(1+s)**2 if kind=="overlap" else c(1+s)**2*c(1+4*s)/c(1+2*s)**3
            level[kind] = {"cap":str(cap), "signed_exact":str(sign), "linear_pass":sign<=0,
                           "ratio_exact":str(ratio), "ratio":float(ratio), "product_pass":ratio<=cap}
        levels.append(level)
    assert all(r[k]["linear_pass"] for r in levels[:3] for k in ("overlap","curvature"))
    assert not levels[3]["curvature"]["product_pass"]
    return {"q":str(q),"epsilon":str(epsilon),"C1_over_C2_exact":str(anchor_ratio),
            "strictly_exceeds_104":True,"levels":levels}


def planned_rows():
    for length in LENGTHS:
        step = 2 if length==24 else 1
        n = length//step
        for j in range(3):
            s = 2**j
            for kind in ("overlap","curvature"):
                for budget in ("linear","harmonic"):
                    cap = budget_cap(j,kind,budget)
                    # At j=0 both global budgets coincide. One row covers both.
                    if kind == "overlap" and j == 0 and budget=="harmonic":
                        continue
                    for z,names in ruler_set(j,kind,cap).items():
                        row = signed_row(s,kind,cap,z)
                        raw = {int(k):v for k,v in expand_raw(row,1,F(1)).items()}
                        assert sum(raw.values()) == 0
                        earliest,latest = min(raw),max(raw)
                        free = (earliest-1,n-latest-1)
                        yield {"id":f"L{length}-j{j}-{kind}-{budget}-z{z}",
                               "length":length,"native_links_per_ell":step,"circumference_ell":n,
                               "j":j,"s_ell":s,"kind":kind,"budget":budget,"cap":str(cap),
                               "also_harmonic_global_budget":kind=="overlap" and j==0,
                               "z":str(z),"ruler":names,"guarded_against_X_ge_1":guarded(kind,cap,z),
                               "C_coefficients":rational_map(row),"raw_W_coefficients":rational_map(raw),
                               "first_last_raw_W_ell":[earliest,latest],
                               "two_minimum_free_arcs_ell":list(free),
                               "all_raw_no_later_than_half_circle":2*latest<=n,
                               "last_center_no_later_than_half_circle":2*(max(row)+2)<=n,
                               "two_strictly_free_arcs":min(free)>0}, row, raw


def main():
    check_orientation()
    plans = list(planned_rows())
    retained = sum(line["two_strictly_free_arcs"] for line,_,_ in plans)
    critical = float(student.ppf(1-0.05/(2*retained),11))
    source_records, archives = {},{}
    for length in LENGTHS:
        chains,manifest = read_archive(length)
        step = 2 if length==24 else 1
        n = length//step
        beta = F("2.510363") if length==24 else F("2.299188")
        sections = {str(t):{"chain_values":list(chains[:,t]),
                            "mean":float(chains[:,t].mean()),
                            "whole_chain_se":float(chains[:,t].std(ddof=1)/np.sqrt(12))}
                    for t in range(n-3)}
        archives[length] = chains
        valid_times = sorted({t for line,row,_ in plans
                              if line["length"]==length and line["two_strictly_free_arcs"]
                              for t in centered_row(row,n)})
        source_records[str(length)] = {"source_files":manifest,"raw_C_readings":sections,
             "beta":str(beta),"N_ell":n,"native_links_per_ell":step,
             "configurations":sum(x["configurations"] for x in manifest),
             "all_rulers_on_these_times":all_rulers(chains,valid_times),
             "deterministic_W2_amplitudes":wilson_amplitude(n,step,beta)}
    output = []
    for line,row,raw in plans:
        length = line["length"]
        n = line["circumference_ell"]
        s,kind,cap = line["s_ell"],line["kind"],F(line["cap"])
        line["original_input"] = "Ward D=J44-J11; actual R_ell loop coefficients unavailable"
        line["bare_field"] = f"L{length}: original native zero-spatial-momentum diagonal plaquette archive"
        line["exact_Ward_vacuum_upper"] = vacuum_bound(row,s)
        line["gapless_control_vacuum"] = controls(row,s,kind,cap)
        line["unbounded_propagation"] = False
        if line["two_strictly_free_arcs"]:
            line["thermal_folded_C_coefficients"] = rational_map(centered_row(row,n))
            line["gapless_control_two_arc"] = controls(row,s,kind,cap,n)
            amp = source_records[str(length)]["deterministic_W2_amplitudes"]
            line["full_bare_Wilson_certificate"] = thermal_bound(row,raw,n,amp)
            vals = sum(float(c)*archives[length][:,t] for t,c in row.items())
            est = estimates(vals,critical)
            line["measured_signed_row"] = est
            line["failure_reason"] = ("thermal row has the opposite strict sign whenever the filtered "
                "reader has nonzero difference spectrum" if
                line["full_bare_Wilson_certificate"]["strictly_opposite_for_nonzero_energy_difference_weight"]
                else "positive deterministic loop upper; thermal sign unresolved")
            if est["working_upper"]>=0:
                line["failure_reason"] += "; joint working upper does not pass"
            else:
                line["failure_reason"] += "; regression working upper passes without a deterministic sign"
        else:
            line["full_bare_Wilson_certificate"] = None
            line["measured_signed_row"] = None
            line["failure_reason"] = "the raw insertion touches, wraps or overlaps its partner on at least one arc"
        output.append(line)
    payload = {"frozen":{"b_over_ell":1,"n":1,"t0_over_ell":1,"s0_over_ell":1,
                         "p":P,"D":str(D),"j":[0,1,2],"ell_approx":"1/(4 Tc)"},
               "field":"sum_{j=2,3} [F_4j(t) - (F_1j(t)+F_1j(t+ell))/2], F=1-P",
               "normalization":"N^3 times the correlation of native full-space averages; axis averaged",
               "original_field_limit":"refine at each fixed physical R and separation, original box limit, then R to infinity",
               "gapless_control":{"W(k)":"(1/4)^k + epsilon/(1+k)^4","epsilon":str(EPS),
                   "two_arc":"W(k)+W(N-k)","mass_support_infimum":0,
                   "dyadic_vacuum_products_through_j8":gapless_tail(),
                   "additional_104_anchor_gapless_control":anchored_control()},
               "statistical_family":{"retained_distinct_geometry_budget_ruler_rows":retained,
                    "two_sided_bonferroni_t11":critical,
                    "scope":"whole-chain working intervals, including duplicate numerical hypotheses conservatively"},
               "sources":source_records,"rows":output}
    (HERE/"rows.json").write_text(json.dumps(payload,ensure_ascii=False,indent=2)+"\n")
    print(f"{len(output)} planned, {retained} with two free arcs")
    for length in LENGTHS:
        reduced = [r for r in output if r["length"]==length and r["two_strictly_free_arcs"]]
        print(length,len(reduced),sum(r["measured_signed_row"]["working_upper"]<0 for r in reduced),
              sum(r["full_bare_Wilson_certificate"]["strictly_opposite_for_nonzero_energy_difference_weight"]
                  for r in reduced))


if __name__ == "__main__":
    main()
