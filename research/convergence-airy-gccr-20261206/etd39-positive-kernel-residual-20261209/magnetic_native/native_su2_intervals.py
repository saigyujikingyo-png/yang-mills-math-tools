#!/usr/bin/env python3
"""Strict native rank-one certificates for the actual filled SU(2) square.

A = M K_beta**4 M on the COMPLETE class-function Hilbert space, where
M**2 = exp(beta*(cos(theta)-1)).  All certificate arithmetic is rational,
outward rounded.  The inherited ETD36 interval engine and Bessel proof are
reused explicitly; this is not a claim of new interval arithmetic.
"""
from __future__ import annotations

from fractions import Fraction as F
import importlib.util
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parents[1]
ENGINE = BASE / "etd36-low-energy-residual-20261208/thermal_checks/rigorous_su2_intervals.py"
spec = importlib.util.spec_from_file_location("etd36_rational_engine", ENGINE)
iv = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = iv
spec.loader.exec_module(iv)
I, up, down, fixed = iv.I, iv.up, iv.down, iv.fixed

COUNTS = {"magnetic_fusion_entries": 0, "strict_native_certificates": 0,
          "strict_native_passes": 0, "strict_native_failures": 0,
          "exponential_positive_series_terms": 0,
          "strict_noncommuting_second_moment_certificates": 0}


def exp_positive(x):
    """Strict positive Taylor enclosure for exp(x), x>=0."""
    x = F(x)
    assert x >= 0
    term = I.point(1)
    total = term
    k = 0
    while True:
        ratio = x / (k + 1)
        nxt = term * ratio
        if ratio < 1:
            remainder = nxt / (1 - ratio)
            if remainder.hi < iv.TOL:
                COUNTS["exponential_positive_series_terms"] += k + 1
                return I(total.lo, up(total.hi + remainder.hi))
        total = total + nxt
        term = nxt
        k += 1
        assert k < 2000


def weighted_tail(beta, cutoff, power, degree):
    """Sum_{n>K} (n+1)^degree c_n(beta)^power.

    c_n <= (beta/2)^n/(n+1)!, proved termwise in positive I_{n+1}/I_1.
    Ratio of consecutive displayed majorants is monotone decreasing for
    power >= degree >= 0. The first omitted majorant is included.
    """
    assert power >= degree >= 0
    n = cutoff + 1
    z = F(beta, 2)
    first = (n + 1) ** degree * (z ** n / math.factorial(n + 1)) ** power
    ratio = z ** power / ((n + 2) ** (power - degree) * (n + 1) ** degree)
    assert ratio < 1
    bound = up(first / (1 - ratio))
    return I(F(0), bound), {"first_n": n, "power": power,
            "degree": degree, "ratio_upper_exact": str(ratio),
            "tail_upper": fixed(bound)}


def characters(x, cutoff):
    """Exact rational chi_n = U_n(x), no trigonometric rounding."""
    out = [F(1)]
    if cutoff:
        out.append(2*x)
    for n in range(2, cutoff+1):
        out.append(2*x*out[-1]-out[-2])
    assert all(abs(v) <= n+1 for n, v in enumerate(out))
    return out


def sum_i(xs):
    return sum(xs, I.point(0))


def actual_data(beta, cutoff):
    """Retain every magnetic fusion coefficient needed by the finite core."""
    bs, terms = [], []
    for n in range(2*cutoff+1):
        value, info = iv.bessel_integer(n+1, F(beta))
        bs.append(value)
        terms.append(info)
    cs = [I.point(1)] + [b / bs[0] for b in bs[1:]]
    eminus = I.point(1)/exp_positive(beta)
    z = eminus * bs[0] * F(2,beta)
    b = [z*(n+1)*cs[n] for n in range(2*cutoff+1)]
    # B_nm = sum_{l=|n-m|, step 2}^{n+m} b_l.  Prefix sums preserve
    # rigorous enclosure; no character oscillation is dropped.
    prefix = []
    for n, bn in enumerate(b):
        prefix.append(bn + (prefix[n-2] if n>=2 else 0))
    B = []
    for n in range(cutoff+1):
        row = []
        for m in range(cutoff+1):
            lo = abs(n-m)
            value = prefix[n+m] - (prefix[lo-2] if lo>=2 else 0)
            # Positivity follows from fusion; intervals are only tightened
            # by a proved fact, never by a floating point observation.
            assert value.hi > 0
            row.append(I(max(F(0),value.lo), value.hi))
            COUNTS["magnetic_fusion_entries"] += 1
        B.append(row)
    a = [c**4 for c in cs[:cutoff+1]]
    trace_core = sum_i(a[n]*B[n][n] for n in range(cutoff+1))
    tail_trace, tt = weighted_tail(beta,cutoff,4,0)
    trace = trace_core + tail_trace
    return {"a":a,"B":B,"trace":trace,"z":z,
            "bessel_termination":terms,"bessel_intervals":[x.record() for x in bs],
            "trace_tail":tt}


def native_certificate(beta, cutoff, data, x, label):
    a,B = data["a"],data["B"]
    chi = characters(x,cutoff)
    hcore = sum_i(a[n]*(chi[n]**2) for n in range(cutoff+1))
    htail, ht = weighted_tail(beta,cutoff,4,2)
    h = hcore + htail
    v = [a[n]*chi[n] for n in range(cutoff+1)]
    jcore = sum_i(v[n]*v[n]*B[n][n] for n in range(cutoff+1))
    jcore = jcore + 2*sum_i(v[n]*v[m]*B[n][m]
                           for n in range(cutoff+1) for m in range(n))
    # ||M * omitted kinetic section||_2 <= delta.  M<=1 and complete
    # Haar character orthonormality give a rigorous square-summable tail.
    vtail2, jt = weighted_tail(beta,cutoff,8,2)
    delta = vtail2.sqrt()
    vcore2 = sum_i((a[n]**2)*(chi[n]**2) for n in range(cutoff+1))
    jerror = 2*vcore2.sqrt()*delta + vtail2
    j = I(down(jcore.lo-jerror.hi),up(jcore.hi+jerror.hi))
    assert j.lo > 0
    mu = j/h
    tau0 = data["trace"]-mu
    assert tau0.hi >= 0, "negative residual upper bound rejected"
    tau = I(max(F(0),tau0.lo),tau0.hi)
    q = tau/mu
    passed = q.hi < 1
    COUNTS["strict_native_certificates"] += 1
    COUNTS["strict_native_passes" if passed else "strict_native_failures"] += 1
    return {"beta":beta,"cycle_links":4,"spatial_faces":1,
            "time_steps":1,"node_label":label,"cos_theta_exact":str(x),
            "native_rank":1,"character_core_cutoff":cutoff,
            "trace_A":data["trace"].record(),"H_kinetic_diagonal":h.record(),
            "J_true_magnetic_column_gram":j.record(),"finite_eigenvalue_mu":mu.record(),
            "positive_residual_trace_tau":tau.record(),"certificate_q":q.record(),
            "gate_q_less_than_one":passed,
            "gate_status":"CERTIFIED" if passed else "NOT_CERTIFIED_BY_THIS_NODE",
            "H_tail":ht,"column_squared_tail":jt,
            "magnetic_gram_absolute_error_upper":fixed(jerror.hi),
            "scope":"actual filled SU2 square; complete continuous Haar Gauss class space; all character tails; no 4D or continuum claim"}


def second_moment_certificate(beta, cutoff, data, x, rank_one_record):
    """One actual noncommuting check of the root PM2 power-residual formula.

    Not another ETD event.  Every finite core below is only an integration
    core, with explicit positive trace and column tails for the full A.
    """
    a,B=data["a"],data["B"]
    chi=characters(x,cutoff)
    tail_a,_=weighted_tail(beta,cutoff,4,0)
    tail_v2,_=weighted_tail(beta,cutoff,8,2)
    delta=tail_v2.sqrt()
    h2core=sum_i(a[n]**2*chi[n]**2 for n in range(cutoff+1))
    v=[a[n]*chi[n] for n in range(cutoff+1)]
    a2core=sum_i(a[n]*a[m]*B[n][m].square()
                for n in range(cutoff+1) for m in range(cutoff+1))
    # A=A_K+R, R>=0, TrR<=tail_a, ||A_K||<=1, ||R||<=tail_a.
    a2error=2*tail_a+tail_a**2
    a2=I(a2core.lo,up(a2core.hi+a2error.hi))
    g3core=sum_i(a[l]*sum_i(B[l][n]*v[n]
                             for n in range(cutoff+1)).square()
                 for l in range(cutoff+1))
    # ||A||<=1 bounds the two column tails; R bounds the kinetic tail.
    g3error=2*h2core.sqrt()*delta+tail_v2+tail_a*h2core
    g3=I(down(g3core.lo-g3error.hi),up(g3core.hi+g3error.hi))
    h=I(F(rank_one_record["H_kinetic_diagonal"]["lower"]),
        F(rank_one_record["H_kinetic_diagonal"]["upper"]))
    mu=I(F(rank_one_record["finite_eigenvalue_mu"]["lower"]),
         F(rank_one_record["finite_eigenvalue_mu"]["upper"]))
    residual0=a2-2*g3/h+mu**2
    assert residual0.hi>=0,"inconsistent negative second-moment upper bound"
    residual=I(max(F(0),residual0.lo),residual0.hi)
    tau2=residual.sqrt()
    q=tau2/mu
    assert q.hi<1
    assert q.hi<F(rank_one_record["certificate_q"]["upper"])
    COUNTS["strict_noncommuting_second_moment_certificates"]+=1
    return {"beta":beta,"cos_theta_exact":str(x),"character_core_cutoff":cutoff,
            "trace_A2":a2.record(),"native_G3":g3.record(),
            "trace_positive_residual_E2":residual.record(),
            "norm_E_upper_sqrt_trace_E2":tau2.record(),
            "certificate_q":q.record(),"gate_q_less_than_one":True,
            "trace_A2_tail_upper":fixed(a2error.hi),
            "G3_absolute_tail_upper":fixed(g3error.hi),
            "event_credit":0,
            "scope":"root PM2 formula on actual magnetically interacting filled square; full infinite class space"}


def main():
    rows, numerical_inputs, power_rows = [], [], []
    for beta in (1,4,16,64):
        cutoff=max(32,2*beta+24)
        data=actual_data(beta,cutoff)
        for x,label in [(F(1),"identity"),(1-F(1,beta),"thermal_scale"),(F(1,2),"fixed_bulk")]:
            row=native_certificate(beta,cutoff,data,x,label)
            rows.append(row)
            print(json.dumps({"beta":beta,"node":label,
                "q_upper_display":float(F(row["certificate_q"]["upper"])),
                "status":row["gate_status"]}),flush=True)
            if beta==4 and label=="thermal_scale":
                power_row=second_moment_certificate(beta,cutoff,data,x,row)
                power_rows.append(power_row)
                print(json.dumps({"beta":beta,"node":label,"residual_power":2,
                    "q_upper_display":float(F(power_row["certificate_q"]["upper"])),
                    "status":"CERTIFIED"}),flush=True)
        numerical_inputs.append({"beta":beta,"cutoff":cutoff,"z":data["z"].record(),
            "trace_tail":data["trace_tail"],"bessel_termination":data["bessel_termination"],
            "bessel_intervals":data["bessel_intervals"]})
    result={"status":"PASS_FOR_STATED_STRICT_INTERVAL_VERIFICATION",
            "arithmetic":"Fractions; 90 decimal outward grid; no floating special function",
            "counts":{**COUNTS,**iv.COUNTS},"certificates":rows,
            "second_moment_certificates":power_rows,"inputs":numerical_inputs,
            "limits":["A failed native-node gate is not a claim of a gapless model.",
                "The complete true magnetic operator is retained; the representation core only evaluates bounded inputs.",
                "The filled square has no torus electric sectors; every physical class mode is included.",
                "Fixed finite graph, one time step; not 4D Yang-Mills and not a refinement-uniform certificate.",
                "This execution is verification, not another ETD event."]}
    (ROOT/"NATIVE-SU2-INTERVALS.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({"status":result["status"],"counts":result["counts"]},indent=2))


if __name__ == "__main__":
    main()
