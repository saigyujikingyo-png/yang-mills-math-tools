#!/usr/bin/env python3
"""ETD33-HM diagnostics. Analytic proofs are in REPORT.md.

No interacting Wilson Gibbs sampler, interval arithmetic, or Lean is used.
Exact rational checks are explicitly separated from floating diagnostics.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import acosh, asinh, ceil, comb, exp, factorial, log, sqrt
from pathlib import Path
import json

import mpmath as mp
import numpy as np
from scipy.special import ive
from scipy.stats import poisson

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(2026120833)
mp.mp.dps = 65


def norm(a):
    return float(np.linalg.svd(a, compute_uv=False)[0])


def root_psd(a):
    v, u = np.linalg.eigh((a + a.conj().T) / 2)
    assert min(v) >= -1e-10
    return (u * np.sqrt(np.maximum(v, 0))) @ u.conj().T


def log_tail_bound(h, degree):
    m = degree + 1
    a = m + 1
    r = exp(-asinh((degree + 2.5) / h))
    den = 1 - r
    factor = a*a/den + 2*a*r/den**2 + r*(1+r)/den**3
    return -m*(m+2)/(2*(h+m+0.5)) + log(factor)


def bessel_checks():
    hs = [0.01, 0.1, 1, 2, 6, 12, 30, 100, 300, 1000]
    count = 0
    min_lower_margin = float("inf")
    min_upper_margin = float("inf")
    for h in hs:
        for n in range(1, 121):
            logq = mp.log(mp.besseli(n+1, h) / mp.besseli(1, h))
            lo = -mp.mpf(n)*(n+3)/(2*h)
            hi = -mp.mpf(n)*(n+2)/(2*(mp.mpf(h)+n+mp.mpf("0.5")))
            assert lo <= logq + mp.mpf("1e-50")
            assert logq <= hi + mp.mpf("1e-50")
            min_lower_margin = min(min_lower_margin, float(logq-lo))
            min_upper_margin = min(min_upper_margin, float(hi-logq))
            count += 1
    tail_count = 0
    max_tail_ratio = 0.0
    # A finite sum is a diagnostic of the analytic infinite-tail majorant,
    # not a replacement for its proof.
    for h in [0.1, 1, 2, 6, 30, 100, 600]:
        for degree in [0, 1, 5, 10, 30, 100]:
            ns = np.arange(degree+1, max(2000, degree+1500))
            partial = float(np.sum((ns+1)**2 * ive(ns+1, h) / ive(1, h)))
            bound = exp(log_tail_bound(h, degree))
            assert partial <= bound*(1+1e-12) + 1e-300
            if bound:
                max_tail_ratio = max(max_tail_ratio, partial/bound)
            tail_count += 1
    cutoff_count = 0
    cutoffs = []
    for h, delta in product([1, 6, 60, 600], [1e-2, 1e-6, 1e-12]):
        ell = log(2048*(h+1)**3/delta)
        degree = max(0, ceil(4*sqrt((h+1)*ell)+4*ell)-1)
        assert log_tail_bound(h, degree) <= log(delta)
        cutoffs.append({"H":h, "delta":delta, "degree":degree})
        cutoff_count += 1
    h = 6
    negative_projection = 1 - 4*ive(2,h)/ive(1,h)
    assert negative_projection < 0
    return {"ratio_cases_mp65":count, "min_log_lower_margin":min_lower_margin,
            "min_log_upper_margin":min_upper_margin,
            "finite_tail_diagnostics":tail_count, "max_partial_to_bound":max_tail_ratio,
            "cutoff_cases":cutoff_count, "cutoffs":cutoffs,
            "degree_one_projection_at_minus_identity_h6":float(negative_projection)}


def actual_marginal_checks():
    rows = []
    max_fixed_ratio = max_renorm_ratio = max_center_ratio = 0.0
    max_positive_norm_error = 0.0
    for trial in range(160):
        nx, ny, nz = 3+trial%5, 4+(trial//5)%5, 2+trial%4
        kappa = [0.05, 0.3, 0.8, 0.99][trial%4]
        w = np.exp(RNG.uniform(-14, 14, (nx,ny,nz)))
        r = kappa+(1-kappa)*RNG.random(w.shape)
        # Hidden class signs are retained, including unequal class weights.
        sigma = RNG.choice([-1.0, 1.0], size=w.shape)
        q = r*w
        W = w.sum(axis=2)
        Q = q.sum(axis=2)
        Ws = (w*sigma).sum(axis=2)
        Qs = (q*sigma).sum(axis=2)
        wx, wy = W.sum(axis=1), W.sum(axis=0)
        qx, qy = Q.sum(axis=1), Q.sum(axis=0)
        den = np.sqrt(wx[:,None]*wy[None,:])
        Bp = W/den
        B = Ws/den
        Bs = Qs/den
        Bt = Qs/np.sqrt(qx[:,None]*qy[None,:])
        fixed, renorm = norm(B-Bs), norm(B-Bt)
        assert fixed <= 1-kappa+2e-12
        assert renorm <= 1/kappa-1+2e-12
        ux, uy = np.sqrt(wx/wx.sum()), np.sqrt(wy/wy.sum())
        Px = np.eye(nx)-np.outer(ux,ux)
        Py = np.eye(ny)-np.outer(uy,uy)
        centered = norm(Px@(B-Bs)@Py)
        assert centered <= 1-kappa+2e-12
        max_fixed_ratio = max(max_fixed_ratio, fixed/(1-kappa))
        max_renorm_ratio = max(max_renorm_ratio, renorm/(1/kappa-1))
        max_center_ratio = max(max_center_ratio, centered/(1-kappa))
        max_positive_norm_error = max(max_positive_norm_error, abs(norm(Bp)-1))
    assert max_positive_norm_error < 1e-12
    return {"joint_law_cases":160, "fixed_error_to_bound_max":max_fixed_ratio,
            "renormalized_error_to_bound_max":max_renorm_ratio,
            "centered_error_to_bound_max":max_center_ratio,
            "positive_conditional_norm_error_max":max_positive_norm_error}


def actual_gram_checks():
    max_error = max_projected_error = 0.0
    for trial in range(100):
        nx, ny, dl, dr = 9, 8, 3, 4
        left = np.exp(RNG.uniform(-3,3,(nx,dl)))
        right = np.exp(RNG.uniform(-3,3,(ny,dr)))
        coeff = np.exp(RNG.uniform(-3,3,(dl,dr)))
        signed = coeff*RNG.choice([-1.0,1.0],(dl,dr))
        Q = left@coeff@right.T
        Qs = left@signed@right.T
        ratio = 0.6+0.4*RNG.random(Q.shape)
        W = Q/ratio
        # sigma = Qs/Q is bounded by one and kept in the original weight.
        Ws = Qs/ratio
        assert np.max(np.abs(Ws)/W) <= 1+1e-14
        wx, wy = W.sum(1), W.sum(0)
        lf, rf = left/np.sqrt(wx[:,None]), right/np.sqrt(wy[:,None])
        exact = Qs/np.sqrt(wx[:,None]*wy[None,:])
        finite = root_psd(lf.T@lf)@signed@root_psd(rf.T@rf)
        err = abs(norm(exact)-norm(finite))
        max_error = max(max_error,err)
        assert err < 2e-11
        ux,uy = np.sqrt(wx/wx.sum()),np.sqrt(wy/wy.sum())
        Px,Py = np.eye(nx)-np.outer(ux,ux),np.eye(ny)-np.outer(uy,uy)
        cl,cr = Px@lf,Py@rf
        projected = root_psd(cl.T@cl)@signed@root_psd(cr.T@cr)
        err = abs(norm(Px@exact@Py)-norm(projected))
        max_projected_error = max(max_projected_error,err)
        assert err < 2e-11
        actual = Ws/np.sqrt(wx[:,None]*wy[None,:])
        assert norm(actual-exact) <= 0.4+1e-12
    return {"actual_message_gram_cases":100,"norm_identity_error_max":max_error,
            "centered_norm_identity_error_max":max_projected_error}


def character_coefficients(beta, degree):
    """Exact coefficients of sum_{k<=J} beta^k(1+t)^k/k! in chi_n=U_n(t)."""
    beta = F(beta)
    coefs = [F(0) for _ in range(degree+1)]
    for k in range(degree+1):
        factor = beta**k/F(factorial(k))
        for ell in range(k+1):
            for n in range(ell%2,ell+1,2):
                j = (ell-n)//2
                mult = comb(ell,j)-(comb(ell,j-1) if j else 0)
                coefs[n] += factor*comb(k,ell)*F(mult,2**ell)
    return coefs


def character_values(t, degree):
    vals = [F(1)]
    if degree:
        vals.append(2*t)
    for n in range(2,degree+1):
        vals.append(2*t*vals[-1]-vals[-2])
    return vals


def exact_character_checks():
    cases = 0
    for beta, degree in product([F(1,2), F(3,2), F(2)], range(13)):
        coeffs = character_coefficients(beta,degree)
        assert all(c > 0 for c in coeffs)
        for t in [F(-1),F(-1,2),F(0),F(1,3),F(1)]:
            target = sum(beta**k*(1+t)**k/F(factorial(k)) for k in range(degree+1))
            actual = sum(c*v for c,v in zip(coeffs,character_values(t,degree)))
            assert target == actual
            cases += 1
    # Integer Chebyshev extrapolation values T_N(3) via its exact recurrence.
    tm,t = 1,3
    for n in range(1,60):
        assert t > 0
        assert log(t) <= n*acosh(3)+1e-12
        tm,t = t,6*t-tm
    return {"rational_character_identities":cases,"integer_chebyshev_cases":59}


def su2_separator_checks():
    rows = []
    ns = np.arange(301)
    left,right = 3.0,7.0
    side = ive(ns+1,left)/ive(1,left)*ive(ns+1,right)/ive(1,right)
    for beta,degree in product([F(1,2),F(2),F(10)],[0,1,3,6,12,24]):
        b = float(beta)
        exact = side*ive(ns+1,b)/ive(1,b)
        coefs = character_coefficients(beta,degree)
        p_eigen = np.zeros_like(exact)
        factor = exp(-2*b)*b/(2*ive(1,b))
        p_eigen[:degree+1] = [factor*float(c)/(n+1) for n,c in enumerate(coefs)]
        approx = side*p_eigen
        assert np.min(exact-approx) >= -1e-12
        tail = float(poisson.sf(degree,2*b))
        err = float(np.max(abs(exact-approx)))
        assert err <= tail+1e-12
        renorm = float(np.max(abs(exact-approx/p_eigen[0])))
        assert renorm <= tail/(1-tail)+1e-8
        rows.append({"middle_beta":b,"middle_degree":degree,
                     "left_beta_exact":left,"right_beta_exact":right,
                     "poisson_bound":tail,"true_marginal_error":err,
                     "separately_normalized_error":renorm,
                     "unrestricted_rank":sum((n+1)**2 for n in range(degree+1)),
                     "central_rank":degree+1})
    return {"continuous_su2_spectral_separator_cases":len(rows),"cases":rows,
            "meaning":"Exact analytic convolution spectrum; float evaluations. Both side kernels untruncated. Not 4D Gibbs sampling."}


def geometry_checks():
    rows = []
    checked = 0
    for nt in [4,6,8]:
        dims = (nt,4,4,4)
        inc = Counter()
        crossing = 0
        for x in product(*(range(n) for n in dims)):
            for mu in range(4):
                for nu in range(mu+1,4):
                    xm=list(x); xm[mu]=(xm[mu]+1)%dims[mu]
                    xn=list(x); xn[nu]=(xn[nu]+1)%dims[nu]
                    edges=[(x,mu),(tuple(xm),nu),(tuple(xn),mu),(x,nu)]
                    sides={e[0][0] < nt//2 for e in edges}
                    if len(sides)==2:
                        crossing += 1
                        inc.update(edges)
                    checked += 1
        assert crossing == 2*3*4**3
        assert max(inc.values()) <= 6
        sl=sum(e[0][0]<nt//2 for e in inc)
        sr=len(inc)-sl
        rows.append({"shape":dims,"crossing_plaquettes":crossing,
                     "left_separator_links":sl,"right_separator_links":sr,
                     "max_crossing_incidence":max(inc.values())})
    return {"original_4d_plaquette_partitions_checked":checked,"geometries":rows}


def rotor_checks():
    rows=[]
    for h,w,delta in product([1,3,10,30,100,300,1000],[1,4,16],[.1,.01,.001]):
        ns=np.arange(2001)
        ev=(ive(ns+1,h)/ive(1,h))**w
        chosen=ns[ev>delta]
        assert chosen[-1]<2000
        analytic=[int(n) for n in ns if n*(n+3)<2*h/w*log(1/delta)]
        assert all(ev[n]>delta for n in analytic)
        rank=sum((int(n)+1)**2 for n in chosen)
        rankodd=sum((int(n)+1)**2 for n in chosen if n%2)
        rows.append({"h":h,"steps":w,"delta":delta,"unrestricted_rank":rank,
                     "invariant_rank":len(chosen),"odd_unrestricted_rank":rankodd,
                     "odd_invariant_rank":sum(bool(n%2) for n in chosen),
                     "largest_kept_degree":int(chosen[-1]),
                     "next_eigenvalue":float(ev[chosen[-1]+1]),
                     "analytic_lower_rank":sum((n+1)**2 for n in analytic)})
    tensors=[]
    for m,h,w,delta in product([4,8,16,32],[3,30,300],[1,4],[.1,.01]):
        q1=ive(2,h)/ive(1,h)
        ks=[k for k in range(1,m+1,2) if q1**(w*k)>delta]
        tensors.append({"rotors":m,"h":h,"steps":w,"delta":delta,
                        "odd_fundamental_unrestricted_lower_rank":sum(comb(m,k)*4**k for k in ks),
                        "odd_fundamental_invariant_lower_rank":sum(comb(m,k) for k in ks)})
    u1=[]
    for h in [1,3,10,30,100,300,1000]:
        ns=np.arange(2001)
        eigen=ive(ns,h)/ive(0,h)
        chosen=ns[eigen>.1]
        assert chosen[-1]<2000
        u1.append({"h":h,"delta":.1,"rank":2*len(chosen)-1,
                   "odd_rank":2*sum(bool(n%2) for n in chosen)})
    return {"su2_rotor_cases":len(rows),"tensor_subspace_cases":len(tensors),
            "u1_cases":len(u1),"su2_cases":rows,"tensor_cases":tensors,"u1":u1}


def main():
    result={"status":"PASS","date":"2026-12-08","seed":2026120833,
            "precision_scope":"mpmath 65 digits / NumPy-SciPy floats; exact Fraction identities marked separately; no interval certification or 4D Gibbs",
            "bessel":bessel_checks(),"actual_marginal":actual_marginal_checks(),
            "actual_gram":actual_gram_checks(),"exact_characters":exact_character_checks(),
            "su2_separator":su2_separator_checks(),"geometry":geometry_checks(),
            "rotor":rotor_checks()}
    (HERE/"CHECKS.json").write_text(json.dumps(result,indent=2)+"\n")
    lines=["ETD33-HM CHECKS: PASS",result["precision_scope"]]
    for section in ["bessel","actual_marginal","actual_gram","exact_characters","su2_separator","geometry","rotor"]:
        summary={k:v for k,v in result[section].items() if not isinstance(v,list)}
        lines.append(section+": "+json.dumps(summary,sort_keys=True))
    (HERE/"CHECKS.log").write_text("\n".join(lines)+"\n")
    print("\n".join(lines))


if __name__=="__main__":
    main()
