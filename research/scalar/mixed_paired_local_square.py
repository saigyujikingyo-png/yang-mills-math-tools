"""Thermal/cold shells of a dynamical Wilson square, with a rational trace check."""

import argparse
import json
import math
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.linalg import eigh


BETA_T, BETA_S = Fr(14), Fr(3, 10)
DEGREE_T, DEGREE_S = 80, 16
FACTOR = Fr(3, 4)
WIDTH, COLD = 6, 48
Q = 2**80


def coefficients(beta, degree):
    """Character coefficients of sum beta^k(1+chi_1/2)^k/k!, without a common scale."""
    power = [Fr(1)]
    total = [Fr(0)] * (degree + 1)
    factor = Fr(1)
    for k in range(degree + 1):
        for i, item in enumerate(power):
            total[i] += factor * item
        updated = power + [Fr(0)]
        for i, item in enumerate(power):
            if i:
                updated[i - 1] += item / 2
            updated[i + 1] += item / 2
        power = updated
        factor *= beta / (k + 1)
    return [x / total[0] for x in total]


def tail_upper(mean, degree):
    """Rational bound on the Poisson tail by a geometric tail and lower exp sum."""
    term = partial = Fr(1)
    for j in range(1, degree + 1):
        term *= mean / j
        partial += term
    return term * mean / (degree + 1) / (1 - mean / (degree + 2)) / partial


def bessel_bounds(n):
    term = Fr(7**n, math.factorial(n))
    partial = Fr(0)
    for k in range(48):
        partial += term
        term *= Fr(49, (k+1)*(k+n+1))
    return partial, partial + term / (1 - Fr(49, 49*(49+n)))


def decimal_interval(a, b):
    with localcontext() as c:
        c.prec = 20
        c.rounding = ROUND_FLOOR
        low = Decimal(a.numerator) / Decimal(a.denominator)
        c.rounding = ROUND_CEILING
        high = Decimal(b.numerator) / Decimal(b.denominator)
    return [str(low), str(high)]


def dyadic(x):
    n, d = x.numerator * Q, x.denominator
    return n // d, -(-n // d)


def fusion_matrix(electric, magnetic):
    n = len(electric)
    low, high = np.zeros((n, n), dtype=object), np.zeros((n, n), dtype=object)
    half = [(val/(i+1))**2 for i, val in enumerate(electric)]
    for i in range(n):
        for j in range(i+1):
            item = half[i] * half[j] * sum(magnetic[i-j:i+j+1:2], Fr(0))
            a, b = dyadic(item)
            low[i, j] = low[j, i] = a
            high[i, j] = high[j, i] = b
    return low, high


def multiply(a, b):
    return (a[0] @ b[0]) // Q, (a[1] @ b[1] + (Q-1)) // Q


def lincomb(values, coefficients):
    low = high = Fr(0)
    for (a, b), k in zip(values, coefficients):
        low += k*(a if k >= 0 else b)
        high += k*(b if k >= 0 else a)
    return low, high


def trace_intervals(electric, magnetic, lengths):
    """Positive dyadic interval matrix operations for finite Haar thermal observables."""
    n = len(electric)
    kernel = fusion_matrix(electric, magnetic)
    with_f = [Fr(0)] * (len(magnetic)+1)
    for i, val in enumerate(magnetic):
        if i:
            with_f[i-1] += val/2
        with_f[i+1] += val/2
    field = fusion_matrix(electric, with_f)
    identity = np.array(np.eye(n, dtype=int), dtype=object) * Q
    powers = [(identity, identity), kernel]
    for _ in range(2, max(lengths)+1):
        powers.append(multiply(powers[-1], kernel))
    inserts = [multiply(multiply(field, powers[h-1]), field) for h in range(1, 5)]
    result = {}
    for period in lengths:
        zlow, zhigh = (int(np.trace(a)) for a in powers[period])
        assert zlow > 0
        corr = []
        for h, inside in enumerate(inserts, 1):
            a, b = powers[period-h-1]
            corr.append((Fr(int((inside[0]*a.T).sum()), Q*zhigh),
                         Fr(int((inside[1]*b.T).sum()), Q*zlow)))
        d1 = lincomb(corr[:3], [1, -2, 1])
        d2 = lincomb(corr[1:], [1, -2, 1])
        w = lincomb([d1, d2], [-FACTOR, 1])
        result[period] = dict(d1=d1, d2=d2, w=w)
    return result


def model(electric, magnetic, nodes):
    theta = np.arange(1, nodes+1)*np.pi/(nodes+1)
    u = np.cos(theta)
    weights = 2*np.sin(theta)**2/(nodes+1)
    degrees = np.arange(1, len(electric)+1)
    chi = np.sin(theta[:, None]*degrees)/np.sin(theta)[:, None]
    b = chi[:, :len(magnetic)] @ np.array(magnetic, dtype=float)
    d = (np.array(electric, dtype=float)/degrees)**4
    basis = np.sqrt(weights*b)[:, None]*chi
    t = (basis*d) @ basis.T
    ev, v = eigh(t)
    ev, v = ev[::-1], v[:, ::-1]
    assert ev.min() > -1e-13 and t.min() > 0
    t, ev = t/ev[0], np.maximum(ev/ev[0], 0)
    return u, t, ev, v


def shell_numerator(powers, u, span):
    """Left node is time -1 and right node is time 5."""
    numerator = np.zeros_like(powers[WIDTH])
    for i, sign_i in [(1, 1), (0, -1)]:
        for j, sign_j in [(1+span, 1), (2+span, -1)]:
            numerator += sign_i*sign_j*((powers[i+1]*u) @ (powers[j-i]*u) @ powers[5-j])
    return numerator


def bin_report(u, H, num, inside, measures, hot, bins):
    full = bins == "full"
    if full:
        labels, groups = np.arange(len(u)), len(u)
    else:
        groups = bins
        labels = np.minimum(bins-1, np.floor(bins*(u+1)/2).astype(int))
    keys = (groups*labels[:, None]+labels[None, :]).ravel()
    accumulate = lambda x: np.bincount(keys, weights=x.ravel(), minlength=groups**2)
    ph, pc = measures[hot], measures[COLD]
    bh, bc = accumulate(ph), accumulate(pc)
    mask = bc > 0
    proxy = np.zeros_like(bc)
    proxy[mask] = accumulate(pc*H)[mask]/bc[mask]
    v = proxy[keys].reshape(H.shape)
    if full:
        v = H
    errors = H-v
    rh, rc = float(np.sum(ph*errors**2)), float(np.sum(pc*errors**2))
    clone_hot = np.sum(ph*(num-v*inside)**2/inside**2)
    assert np.isclose(clone_hot, rh, atol=1e-16)
    delta = float((bh-bc) @ proxy)
    ratio = ph/pc
    avg = np.zeros_like(bc)
    avg[mask] = bh[mask]/bc[mask]
    chi_residual = float(np.sum(pc*(ratio-avg[keys].reshape(H.shape))**2))
    return {"q": bins, "occupied_ordered_bins": int(mask.sum()), "proxy_probability_term": delta,
            "r_hot": rh, "r_cold": rc, "upper_two_clones": delta+math.sqrt(rh)+math.sqrt(rc),
            "upper_exact_cold_proxy": delta+math.sqrt(rh),
            "upper_shell_ratio": delta+math.sqrt(rc*chi_residual)}


def solve(electric, magnetic, nodes, lengths, include_bins):
    u, t, ev, v = model(electric, magnetic, nodes)
    powers = [np.eye(len(u)), t]
    for _ in range(2, max(lengths)+1):
        powers.append(powers[-1] @ t)
    field = v.T @ (u[:, None]*v)
    inside = powers[WIDTH]
    nums = [shell_numerator(powers, u, h) for h in (1, 2)]
    num = nums[1] - float(FACTOR)*nums[0]
    H = num/inside
    rows, measures = {}, {}
    for period in lengths:
        outside = powers[period-WIDTH].T
        z = float(np.trace(powers[period]))
        p = inside*outside/z
        assert np.isclose(p.sum(), 1, atol=2e-13) and p.min() > 0
        measures[period] = p
        d1, d2 = [float(np.sum(n*outside)/z) for n in nums]
        w = float(np.sum(p*H))
        corr = [np.sum(field**2*(ev**h)[:, None]*(ev**(period-h))[None, :])/sum(ev**period)
                for h in range(1, 5)]
        assert max(abs((corr[0]-2*corr[1]+corr[2])-d1),
                   abs((corr[1]-2*corr[2]+corr[3])-d2),abs(d2-float(FACTOR)*d1-w)) < 2e-13
        rows[period] = {"d1": d1, "d2": d2, "d2_over_d1": d2/d1, "w": w,
                        "vacuum_thermal_weight": float(1/sum(ev**period))}
    vacuum_d = [float(np.sum(field[0]**2*(1-ev)**2*ev**h)) for h in (1, 2)]
    vacuum = {"d1": vacuum_d[0], "d2": vacuum_d[1],
              "w": vacuum_d[1]-float(FACTOR)*vacuum_d[0], "first_energy": -math.log(ev[1])}
    for hot in lengths:
        if hot == COLD:
            continue
        r = rows[hot]
        r["w_hot_minus_cold"] = r["w"]-rows[COLD]["w"]
        r["d1_hot_over_cold"] = r["d1"]/rows[COLD]["d1"]
        r["d2_hot_over_cold"] = r["d2"]/rows[COLD]["d2"]
        if include_bins:
            r["bins"] = [bin_report(u, H, num, inside, measures, hot, n)
                         for n in [1, 2, 4, 8, 16, 32, 64, "full"]]
            for entry in r["bins"]:
                assert min(entry[k] for k in ("upper_two_clones","upper_exact_cold_proxy",
                                               "upper_shell_ratio")) >= r["w_hot_minus_cold"]-1e-13
    return {"nodes": nodes, "vacuum": vacuum, "periods": rows}


def study():
    electric = coefficients(BETA_T, DEGREE_T)
    magnetic = coefficients(BETA_S, DEGREE_S)
    lengths = [7, 8, COLD]
    result = solve(electric, magnetic, 112, lengths, True)
    finer = solve(electric, magnetic, 143, lengths, False)
    assert 2*112-1 >= 2*DEGREE_T+DEGREE_S+1
    ttail, stail = tail_upper(2*BETA_T, DEGREE_T), tail_upper(2*BETA_S, DEGREE_S)
    certified = trace_intervals(electric, magnetic, lengths)
    for period in lengths:
        row = result["periods"][period]
        tv = period*(4*ttail+stail)
        row["path_tv_upper"] = float(tv)
        row["polynomial_haar_interval"] = {}
        row["wilson_haar_interval"] = {}
        for key, (lo, hi) in certified[period].items():
            source_error = (14 if key=="w" else 8)*tv
            row["polynomial_haar_interval"][key] = decimal_interval(lo, hi)
            row["wilson_haar_interval"][key] = decimal_interval(lo-source_error,hi+source_error)
            assert abs(row[key]-float((lo+hi)/2)) < 1e-13
            assert abs(row[key]-finer["periods"][period][key]) < 1e-13
    assert certified[7]["w"][0] > 14*7*(4*ttail+stail)
    assert certified[8]["w"][1] < -14*8*(4*ttail+stail)
    bessel_ratio = bessel_bounds(2)[1] / bessel_bounds(1)[0]
    assert bessel_ratio < Fr(9,10) and bessel_ratio**4 < FACTOR
    z = bessel_ratio**(4*(COLD-WIDTH))
    cold_error = 14*z/(1-z)
    low, high = certified[COLD]["w"]
    source = 14*COLD*(4*ttail+stail)
    result["true_vacuum_w_interval_from_cold"] = decimal_interval(low-source-cold_error,high+source+cold_error)
    result["cold_w_minus_nodal_vacuum"] = result["periods"][COLD]["w"]-result["vacuum"]["w"]
    result["cold_to_vacuum_w_bound"] = float(cold_error)
    result["certified_true_first_ratio_upper"] = decimal_interval(Fr(0),bessel_ratio**4)[1]
    result["design"] = {"beta_e": str(BETA_T), "beta_s": str(BETA_S), "beta_unit": "lattice",
                        "degree_e": DEGREE_T, "degree_s": DEGREE_S, "b": str(FACTOR),
                        "m": math.log(4/3), "shell_times": [-1,5], "support_times": [0,1,2,3,4],
                        "field": "u=Tr(U)/2", "dyadic_bits": 80, "binning": "equal widths of u for each ordered endpoint",
                        "crosscheck_nodes": 143, "poisson_edge_tail_upper": float(ttail),
                        "poisson_magnetic_tail_upper": float(stail)}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    report = json.dumps(study(), indent=2, allow_nan=False) + "\n"
    if arguments.output:
        arguments.output.write_text(report)
    else:
        print(report, end="")
