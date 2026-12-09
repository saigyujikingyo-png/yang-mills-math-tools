#!/usr/bin/env python3
"""ETD43-LC1: exact algebra controls and continuous SU(2) diagnostics.

No sampled gauge field or finite subgroup replaces Haar integration.  Exact
controls concern finite rational operators; the SU(2) run is floating diagnostic.
"""
from __future__ import annotations
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.special import ive
import sympy as sp

HERE = Path(__file__).resolve().parent


def exact_psd_small(matrix: sp.Matrix) -> bool:
    """Every principal minor; only called for size <= 2."""
    assert matrix.rows <= 2 and matrix == matrix.conjugate().T
    for k in range(1, matrix.rows + 1):
        for idx in itertools.combinations(range(matrix.rows), k):
            if matrix.extract(idx, idx).det() < 0:
                return False
    return True


def exact_controls():
    records = []
    moment_count = 0
    inequality_count = 0
    nonexact_next = 0
    for seed in range(3):
        rng = np.random.default_rng(330100 + seed)
        n, p = (4,1) if seed == 2 else (5,2)
        raw = sp.Matrix(rng.integers(-2, 3, size=(n, n)).tolist())
        # Keep rational, dense, noncommuting blocks. The last case has phases.
        if seed == 2:
            raw[0, 2] += sp.I
            raw[-1, 1] -= 2 * sp.I
        weights = sp.diag(*([sp.Integer(1)] * p + [sp.Rational(1, 8)] * (n-p)))
        x = weights * raw
        t = x * x.conjugate().T
        t /= 1 + sp.trace(t)
        t = t.applyfunc(sp.simplify)
        a = t[:p, :p]
        b = t[p:, :p]
        d = t[p:, p:]
        delta = sp.trace(d)
        assert 0 < delta < sp.Rational(1, 2)
        pp = sp.diag(*([1] * p + [0] * (n-p)))
        for m in (1,):
            stack = sp.Matrix.hstack(*[(d**j) * b for j in range(m)])
            cols = stack.columnspace()
            z = sp.Matrix.hstack(*cols)
            rr = (z * (z.conjugate().T*z).inv() * z.conjugate().T).applyfunc(sp.simplify)
            pi = sp.diag(sp.eye(p), rr)
            ss = (pi * t * pi).applyfunc(sp.simplify)
            dm = (rr * d * rr).applyfunc(sp.simplify)
            for k in range(2*m):
                assert sp.simplify(b.conjugate().T*(d**k)*b -
                                   b.conjugate().T*(dm**k)*b) == sp.zeros(p)
                moment_count += 1
            tp, ssp = sp.eye(n), sp.eye(n)
            for k in range(2*m+3):
                diff = sp.simplify((tp-ssp)[:p, :p])
                if k <= 2*m+1:
                    assert diff == sp.zeros(p)
                    moment_count += 1
                elif diff != sp.zeros(p):
                    nonexact_next += 1
                tp, ssp = (tp*t).applyfunc(sp.simplify), (ssp*ss).applyfunc(sp.simplify)
            checked_n = [2*m+2, 2*m+3]
            for steps in checked_n:
                err = sp.simplify(((t**steps)-(ss**steps))[:p, :p])
                radius = sp.Rational(steps+1, steps)
                # trace(B*B) dominates ||B||^2; exact contour RHS stays rational.
                b2 = min(delta, sp.trace(b.conjugate().T*b))
                bound = (2*b2*radius**(steps+1-2*m)*delta**(2*m) /
                         ((radius-1)**2*(radius-delta)))
                assert exact_psd_small(sp.simplify(bound**2*sp.eye(p) - err*err))
                inequality_count += 1
            # Raw, independent Krylov basis realizes all retained moments.
            w_all = sp.Matrix.hstack(*[(t**j)[:, :p] for j in range(m+1)])
            w = sp.Matrix.hstack(*w_all.columnspace())
            h = w.conjugate().T*w
            c = w.conjugate().T*t*w
            coordinates = h.inv()*w.conjugate().T[:, :p]
            for steps in (1, 2*m+2):
                raw_value = coordinates.conjugate().T * h * ((h.inv()*c)**steps) * coordinates
                assert sp.simplify(raw_value - (ss**steps)[:p, :p]) == sp.zeros(p)
                moment_count += 1
            records.append({"seed": seed, "complex_phases": seed == 2,
                            "dimension": n, "retained_rank": p,
                            "return_depth": m, "krylov_rank": pi.rank(),
                            "delta_upper_exact": str(delta),
                            "moment_order": 2*m+1,
                            "checked_later_powers": checked_n})
            print("exact dense control", seed, m, flush=True)
    # Independent path-graph controls test arbitrary return depth without a
    # numerically constructed Krylov basis or large symbolic Gram inverse.
    for m in (1,2,3,4):
        n,p=m+3,1
        t=sp.diag(*([sp.Rational(1,2)]+[sp.Rational(1,16)]*(n-1)))
        for i in range(n-1):
            t[i,i+1]=t[i+1,i]=sp.Rational(1,64)
        pi=sp.diag(*([1]*(m+1)+[0]*(n-m-1)))
        ss=pi*t*pi
        delta=sp.Rational(3,32)  # rigorous Gershgorin high-block bound
        b2=sp.Rational(1,4096)
        for k in range(2*m+2):
            assert (t**k)[0,0]==(ss**k)[0,0]
            moment_count+=1
        assert (t**(2*m+2))[0,0]!=(ss**(2*m+2))[0,0]
        nonexact_next+=1
        for steps in (2*m+2,2*m+4):
            err=abs((t**steps)[0,0]-(ss**steps)[0,0])
            bound=8*b2*steps**2*delta**(2*m)/(1-delta)
            assert err <= bound
            inequality_count+=1
        records.append({"kind":"exact_tridiagonal_path","dimension":n,
                        "retained_rank":p,"return_depth":m,
                        "krylov_rank":m+1,"delta_upper_exact":str(delta),
                        "moment_order":2*m+1})
    # Real-resolvent Loewner order must not be copied to powers.
    t = sp.Matrix([[sp.Rational(1,2), 0, sp.Rational(1,10)],
                   [0, sp.Rational(1,4), sp.Rational(1,10)],
                   [sp.Rational(1,10),sp.Rational(1,10),sp.Rational(1,4)]])
    assert all(t[:k,:k].det() > 0 for k in (1,2,3))
    assert all((sp.eye(3)-t)[:k,:k].det() > 0 for k in (1,2,3))
    power_remainder = (t**3)[:2,:2] - t[:2,:2]**3
    assert power_remainder.det() < 0
    return {"status": "PASS_EXACT_RATIONAL", "cases": records,
            "exact_matrix_identities": moment_count,
            "exact_contour_norm_inequalities": inequality_count,
            "nonzero_first_unmatched_moments": nonexact_next,
            "invalid_loewner_power_remainder": {
                "matrix": [[str(v) for v in row] for row in power_remainder.tolist()],
                "determinant": str(power_remainder.det())}}


def su2_gram(beta, cutoff):
    """Actual continuous four-link, one-face G, shifted M^2 <= 1.

    Orthonormal physical basis chi_n. k_n=c_n^4. Character fusion performs
    every continuous Haar magnetic matrix element exactly at formula level.
    Floating Bessel evaluation does not become an interval certificate.
    """
    labels = np.arange(2*cutoff+3)
    c = ive(labels+1, beta)/ive(1, beta)
    weighted = (labels+1)*c
    pref = np.zeros((2, len(labels)+1))
    for parity in (0,1):
        pref[parity,1:] = np.cumsum(np.where(labels % 2 == parity, weighted, 0.0))
    fusion = np.empty((cutoff+1,cutoff+1))
    for n in range(cutoff+1):
        for ell in range(cutoff+1):
            lo, hi = abs(n-ell), n+ell
            fusion[n,ell] = pref[lo % 2,hi+1] - pref[lo % 2,lo]
    z = 2*ive(1,beta)/beta
    diagonal = c[:cutoff+1]**2
    g = z*diagonal[:,None]*fusion*diagonal[None,:]
    return (g+g.T)/2, float(c[cutoff+1]**4)


def positive_power(matrix, exponent):
    vals, vecs = eigh(matrix, check_finite=False)
    # Report all corrections. They only counter roundoff in an analytically PSD
    # contraction; no certified operator or positivity interval is claimed.
    max_clip = max(float(max(0.0,-vals[0])), float(max(0.0,vals[-1]-1.0)))
    safe = np.clip(vals,0.0,1.0)
    return (vecs*(safe**exponent)[None,:])@vecs.T, max_clip


def su2_controls():
    reports=[]
    for beta in (4.0,16.0,64.0):
        cutoff = math.ceil(9*math.sqrt(beta)+24)
        g, tail = su2_gram(beta,cutoff)
        eig = eigh(g,eigvals_only=True,check_finite=False)
        lam = float(eig[-1])
        t = g/lam
        n = len(t)
        # An elementary all-operator comparison via G <= K pays the omitted
        # outer block in norm. Numeric tail evaluation only; exact formula given.
        eta_abs = math.sqrt(tail)+tail
        full_norm_tail_relative_formula = 2*eta_abs/lam
        cutoff_refine = cutoff+8
        g2, tail2 = su2_gram(beta,cutoff_refine)
        eig2 = eigh(g2,eigvals_only=True,check_finite=False)
        lam2 = float(eig2[-1])
        assert abs(lam-lam2) < 5e-13*lam
        for keep in (0,math.ceil(math.sqrt(beta))):
            p=keep+1
            b=t[p:,:p]
            d=t[p:,p:]
            delta=float(eigh(d,eigvals_only=True,check_finite=False)[-1])
            bnorm2=float(np.linalg.norm(b,2)**2)
            assert 0 < delta < 1 and bnorm2 <= delta+1e-12
            exact_norm_tail = 2**(6-4*(keep+1)*(keep+3)/(4*beta+keep+3))
            blocks=[]
            current=b/np.linalg.norm(b,2)
            for m in (1,2,3,4):
                blocks.append(current)
                current=(d/delta)@current
                all_blocks=np.concatenate(blocks,axis=1)
                u,sv,_=np.linalg.svd(all_blocks,full_matrices=False)
                threshold=2e-14*sv[0]
                rank=int(np.sum(sv>threshold))
                q=u[:,:rank]
                basis=np.zeros((n,p+rank))
                basis[:p,:p]=np.eye(p)
                basis[p:,p:]=q
                sc=(basis.T@t@basis)
                sc=(sc+sc.T)/2
                errors=[]
                for steps in (1,2*m+1,10,1000,1000000):
                    tn,clip_t=positive_power(t,steps)
                    sn,clip_s=positive_power(sc,steps)
                    approx=sn[:p,:p]
                    measured=float(np.linalg.norm(tn[:p,:p]-approx,2))
                    # Truncating a nearly dependent numerical block loses the
                    # exact moment identity. Always show that residual explicitly.
                    bound=8*bnorm2*steps**2*delta**(2*m)/(1-delta)
                    plain,_=positive_power(t[:p,:p],steps)
                    errors.append({"steps":steps,
                                   "endpoint_return_error":measured,
                                   "plain_cut_power_error":float(np.linalg.norm(tn[:p,:p]-plain,2)),
                                   "analytic_return_bound_with_floating_inputs":bound,
                                   "power_clipping_max":max(clip_t,clip_s),
                                   "outer_cut_power_error_formula":steps*full_norm_tail_relative_formula})
                reports.append({"beta":beta,"core_max_label":cutoff,
                                "core_refinement_label":cutoff_refine,
                                "perron_core":lam,
                                "perron_refine_relative_change":abs(lam2-lam)/lam,
                                "full_electric_tail_formula_float":tail,
                                "refined_tail_formula_float":tail2,
                                "full_operator_normalization_error_formula":full_norm_tail_relative_formula,
                                "core_second_eigenvalue_ratio":float(eig[-2]/lam),
                                "retained_max_label":keep,
                                "etd36_delta_upper_formula_float":exact_norm_tail,
                                "high_block_delta_float":delta,
                                "cross_block_norm_squared_float":bnorm2,
                                "return_depth":m,"numerical_high_krylov_rank":rank,
                                "svd_absolute_threshold":float(threshold),
                                "smallest_retained_singular_value":float(sv[rank-1]),
                                "largest_discarded_singular_value":float(sv[rank]) if rank<len(sv) else 0.0,
                                "errors":errors})
    return {"status":"PASS_NUMERICAL_DIAGNOSTIC",
            "geometry":"continuous SU(2), four-link one magnetic plaquette, complete character core",
            "not_claimed":["interval spectrum","four-dimensional Wilson spectrum","Gibbs sampling","uniform mass gap"],
            "cases":reports}


def main():
    exact=exact_controls()
    print("exact algebra controls passed",flush=True)
    su2=su2_controls()
    print("continuous SU(2) diagnostic completed",flush=True)
    out={"baseline":"09b434494a4fb1aa8c26fca410f9e54113dd3ead",
         "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         "versions":{"numpy":np.__version__,"scipy":scipy.__version__,"sympy":sp.__version__},
         "exact":exact,"continuous_su2":su2}
    (HERE/"long_block_results.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"exact_cases":len(exact["cases"]),
                      "exact_identities":exact["exact_matrix_identities"],
                      "exact_norm_inequalities":exact["exact_contour_norm_inequalities"],
                      "su2_cases":len(su2["cases"]),"status":"PASS"}),flush=True)


if __name__=="__main__":
    main()
