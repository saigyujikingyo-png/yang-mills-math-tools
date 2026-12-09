#!/usr/bin/env python3
"""ETD43 KT1/KT2 checks. Exact algebra plus continuous floating diagnostics.

No finite truncation or floating tail value is labelled an interval certificate.
Run from this folder; results have no timing-dependent fields.
"""
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sy
from scipy.linalg import eigh
from scipy.special import ive


def main():
    mp.mp.dps = 60
    result = {"status": "PASS", "scope": "exact polynomial checks and floating continuous Wilson diagnostics"}
    n, k = sy.symbols("n k", integer=True, positive=True)
    S = sy.summation((k + sy.Rational(1, 2)) ** 3, (k, 1, n))
    target = (n * (n + 2) / 2) ** 2 + 3 * n * (n + 2) / 8
    assert sy.simplify(S - target) == 0
    x = sy.symbols("x", real=True, positive=True)
    aa = 2 * sy.sqrt(2)
    # Integrals against exp(-a x^2) on the positive half-line, as exact Gamma values.
    def moment(poly):
        out = 0
        for (power,), coeff in sy.Poly(sy.expand(poly), x).terms():
            out += coeff * sy.gamma(sy.Rational(power + 1, 2)) / (2 * aa ** sy.Rational(power + 1, 2))
        return sy.simplify(out)
    p0 = x ** 2
    p1 = x ** 2 * (sy.Rational(3, 2) - aa * x ** 2) ** 2
    moments = []
    for p in (p0, p1):
        moments.append([sy.simplify(moment(p * x ** degree) / moment(p)) for degree in (2, 4)])
    assert moments == [[3 * sy.sqrt(2) / 8, sy.Rational(15, 32)], [7 * sy.sqrt(2) / 8, sy.Rational(75, 32)]]
    a0 = sy.Rational(5, 64) - 3 / (4 * sy.sqrt(2))
    a1 = sy.Rational(5, 16) - 1 / sy.sqrt(2)
    bstar = sy.Rational(1, 2) - 5 * sy.sqrt(2) / 96
    assert sy.simplify(a0 + 3 * bstar / (2 * sy.sqrt(2))) == 0
    assert sy.simplify(a1 + sy.sqrt(2) * bstar) == sy.Rational(5, 24)
    result["exact_algebra"] = {"sum_of_cubes": str(sy.factor(S)), "moments": [[str(t) for t in row] for row in moments], "a0": str(a0), "a1": str(a1), "bstar": str(bstar), "calibrated_q_coefficient": "5/24"}

    barrier_cases = 0
    min_margin = mp.inf
    for beta in (1, 2, 4, 16, 64, 256):
        for nu in (0, 1, 2, 5, 15, 64, 256):
            b = mp.mpf(beta)
            a = mp.mpf(nu) + mp.mpf("0.5")
            r = mp.besseli(nu + 1, b) / mp.besseli(nu, b)
            lo = b / (a + mp.sqrt(b*b + (a+1)**2))
            hi = b / (a + mp.sqrt(b*b + a*a))
            assert lo <= r <= hi
            min_margin = min(min_margin, r-lo, hi-r)
            barrier_cases += 1
    result["amos_barriers"] = {"cases": barrier_cases, "smallest_numeric_margin": mp.nstr(min_margin, 12), "precision_digits": 60}

    product_cases = 0
    max_scaled_error = mp.mpf(0)
    hardest = None
    for beta in (1, 2, 4, 8, 16, 64, 256):
        bb = mp.mpf(beta)
        labels = [[(1, 4)], [(1, 4*beta)], [(1, 4*beta*beta)], [(int(math.sqrt(beta))+1, 4)], [(2*beta, 4)], [(1, 8), (3, 7), (beta+1, 2)]]
        for lab in labels:
            h = sum(mp.mpf(count) * n0*(n0+2)/(2*bb) for n0, count in lab)
            e = -sum(mp.mpf(count) * mp.log(mp.besseli(n0+1, bb)/mp.besseli(1, bb)) for n0, count in lab)
            assert e >= h / mp.sqrt(1 + 2*h/bb + 1/(4*bb*bb))
            assert e <= h*(1+4/(3*bb))
            assert e >= h-h*h/(6*bb)-h/(8*bb*bb)
            for t in (mp.mpf(1), mp.mpf("1.5"), max(mp.mpf(1), bb/6), bb, bb*bb):
                err = abs(mp.exp(-t*e)-mp.exp(-t*h))
                assert err <= min(1, 2/bb)
                if bb*err > max_scaled_error:
                    max_scaled_error = bb*err
                    hardest = {"beta": beta, "labels_and_multiplicities": lab, "power": str(t)}
                product_cases += 1
    result["complete_product_examples"] = {"cases": product_cases, "largest_beta_times_error": mp.nstr(max_scaled_error, 14), "largest_case": hardest, "note": "finite examples; the infinite theorem is proved in KT1"}

    rows = []
    af0, af1, bf = float(a0), float(a1), float(bstar)
    for beta in (16, 32, 64, 128, 256, 512, 1024):
        R = int(12*math.sqrt(beta)+12)
        labels = np.arange(R+1)
        ib = ive(np.arange(2*R+3), beta)
        mag = ib[np.abs(labels[:, None]-labels[None, :])] - ib[labels[:, None]+labels[None, :]+2]
        c = ib[labels+1]/ib[1]
        ds = [c*c, np.exp(-labels*(labels+2)/beta), np.exp(-labels*(labels+2)/(beta-bf))]
        vals = []
        for d in ds:
            mat = d[:, None]*mag*d[None, :]
            vals.append(eigh(mat, subset_by_index=(R-1, R), eigvals_only=True))
        vw, vh, vc = vals
        lp = float(np.log(vw[1]/vh[1]))
        lq = float(np.log((vw[0]/vw[1])/(vh[0]/vh[1])))
        lpc = float(np.log(vw[1]/vc[1]))
        lqc = float(np.log((vw[0]/vw[1])/(vc[0]/vc[1])))
        tail_w = float((ive(R+2,beta)/ib[1])**4)
        tail_h = float(math.exp(-2*(R+1)*(R+3)/beta))
        assert lp < 0 and lq < 0 and lqc > 0
        assert max(tail_w, tail_h) < 1e-40
        rows.append({"beta": beta, "cutoff_R": R, "lambda_w": float(vw[1]), "lambda_h": float(vh[1]), "q_w": float(vw[0]/vw[1]), "q_h": float(vh[0]/vh[1]), "beta_log_perron_ratio": beta*lp, "beta_log_q_ratio": beta*lq, "beta_log_calibrated_perron_ratio": beta*lpc, "beta_log_calibrated_q_ratio": beta*lqc, "evaluated_omitted_positive_kinetic_tail_w": tail_w, "evaluated_omitted_positive_kinetic_tail_h": tail_h, "cactus_log_perron_ratio_M_1million": 1_000_000*lp})
    assert abs(rows[-1]["beta_log_perron_ratio"]-af0) < 0.001
    assert abs(rows[-1]["beta_log_q_ratio"]-af1) < 0.0001
    assert abs(rows[-1]["beta_log_calibrated_q_ratio"]-5/24) < 0.0001
    result["continuous_one_face"] = {"cases": len(rows), "target_perron_coefficient": af0, "target_q_coefficient": af1, "target_calibrated_q_coefficient": 5/24, "rows": rows, "scope": "floating character matrices and evaluated analytic positive tails; no outward-rounded certificate"}
    text = json.dumps(result, ensure_ascii=False, indent=2)+"\n"
    Path("kinetic_results.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
