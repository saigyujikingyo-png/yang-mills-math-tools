#!/usr/bin/env python3
"""ETD41-IR: exact algebra and cold Gaussian diagnostics.

No target 4D Wilson sampler, interval spectrum, or finite-beta joint-limit
certificate is implemented here. Rational checks are identities on stated
finite matrices; every transcendental computation is a numerical diagnostic.
"""
from __future__ import annotations

from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import zeta
import sympy as sp

HERE = Path(__file__).resolve().parent
counts = {}
results = {"scope": __doc__, "versions": {"numpy": np.__version__, "scipy": scipy.__version__, "sympy": sp.__version__}}


def exact_scalar_checks():
    riccati = overlap = rayleigh = 0
    for r in [F(1, 11), F(1, 5), F(2, 7), F(1, 2), F(3, 5), F(7, 9), F(19, 20)]:
        mu = (1-r)**2/r
        w = (1+r)/(2*(1-r))
        a = F(1, 2)
        for n in range(13):
            zz = (a-w)/(a+w)
            assert zz == -r**(2*n+1)
            riccati += 1
            assert (4*a*w/(a+w)**2)**3 == (1-r**(4*n+2))**3
            overlap += 1
            direct = (2*a/(r*mu*((a+F(1,2)+1/mu)**2-1/mu**2)))**3
            expected = ((1-r**(4*n+2))/(1-r**(4*n+4)))**3
            assert direct == expected
            rayleigh += 1
            a = F(1,2)+(a+F(1,2))/(1+mu*(a+F(1,2)))
    counts.update(scalar_riccati=riccati, scalar_overlap_squared=overlap, scalar_rayleigh_squared=rayleigh)


def exact_matrix_checks():
    checked = 0
    for d in [2, 3, 4]:
        I = sp.eye(d)
        u = sp.Matrix([sp.Rational(j+1, d+2) for j in range(d)])
        O = I - 2*u*u.T/(u.T*u)[0]
        assert O.T*O == I
        rr = [sp.Rational(j+1, 2*d+3) for j in range(d)]
        mm = [(1-r)**2/r for r in rr]
        ww = [(1+r)/(2*(1-r)) for r in rr]
        C = O*sp.diag(*mm)*O.T
        W = O*sp.diag(*ww)*O.T
        A = I/2
        Ci = C.inv()
        for n in range(4):
            zz = [(1-r**(2*n+1))/(1+r**(2*n+1))*w for r, w in zip(rr, ww)]
            assert sp.simplify(A - O*sp.diag(*zz)*O.T) == sp.zeros(d)
            expected_O2 = sp.prod([(1-r**(4*n+2))**3 for r in rr])
            direct_O2 = 2**(6*d)*(A.det()*W.det())**3/(A+W).det()**6
            assert sp.cancel(direct_O2-expected_O2) == 0
            block = (A+I/2+Ci).row_join(-Ci).col_join((-Ci).row_join(A+I/2+Ci))
            direct_R2 = (2**d*A.det()/(C.det()*block.det()*sp.prod(rr)))**3
            expected_R2 = sp.prod([((1-r**(4*n+2))/(1-r**(4*n+4)))**3 for r in rr])
            assert sp.cancel(direct_R2-expected_R2) == 0
            A = sp.simplify(I/2+Ci-Ci*(A+I/2+Ci).inv()*Ci)
            checked += 3
    counts["matrix_schur_overlap_rayleigh_identities"] = checked


def exact_constant_checks():
    aa = F(1,250)
    log_O_bound = F(3,2)*aa**2/((1-aa)**2*(1-aa**2))
    D_times_ell_bound = 6*F(22,7)*aa**2/((1-aa)**3*(1-aa**2))
    assert log_O_bound < F(1,40000)
    assert D_times_ell_bound < F(1,3000)
    assert F(7,6)*F(39999,40000)-F(1,3000) > 1
    assert F(7,6)*F(63,64)-F(1,32) > 1
    # 2 sqrt(2)/(1+sqrt(2)) > 7/6 is equivalent to sqrt(2)<17/12.
    assert F(2) < F(17,12)**2
    # exp(4 sqrt(2)) > 250: use sqrt(2)>7/5 and a positive Taylor partial sum.
    assert F(7,5)**2 < 2
    exp_lower = sum(F(28,5)**j/math.factorial(j) for j in range(24))
    assert exp_lower > 250
    counts["rational_global_constant_inequalities"] = 7
    results["constant_bounds"] = {"minus_log_O": str(log_O_bound), "minus_log_R_times_Lplus1": str(D_times_ell_bound)}


def spectral_mu(L, stop=None):
    j = np.arange(1, (stop or L)+1, dtype=float)
    v = 4*np.sin(math.pi*j/(2*(L+1)))**2
    return v[:,None]+v[None,:]


def products(L, N, mass=0.0, truncate=False):
    t = 4*N+2
    stop = min(L, max(2, math.ceil(48*(L+1)/t))) if truncate else L
    mu = spectral_mu(L, stop)+mass**2
    om = 2*np.arcsinh(np.sqrt(mu)/2)
    xx = np.exp(-t*om)
    minus_log_O = float(-1.5*np.log(-np.expm1(-t*om)).sum())
    minus_log_R = float(1.5*np.log1p(xx*(-np.expm1(-2*om))/(-np.expm1(-t*om))).sum())
    O = math.exp(-minus_log_O) if minus_log_O < 745 else 0.0
    R = math.exp(-minus_log_R)
    q = math.exp(-2*float(om[0,0]))
    # Explicit discarded-mode *upper bounds*, evaluated floating, not intervals.
    tail_logO = tail_logR = 0.0
    if stop < L:
        h = t/(math.sqrt(2)*(L+1))
        ah = math.exp(-h)
        # j>stop or k>stop; omega >= sqrt(j^2+k^2)/(L+1).
        SX = 2*math.exp(-h*(stop+2))/(-math.expm1(-h))**2
        maxx = math.exp(-2*h)
        tail_logO = 1.5*SX/(1-maxx)
        # D <= 1.5 sum[-log(1-exp(-t omega))] = O exponent.
        tail_logR = tail_logO
    # Partial O and R are upper bounds for their complete products, so this
    # lower quotient is already conservative. A complete upper quotient
    # instead needs LOWER bounds on both products, paying discarded tails.
    lower=(1-O)/R if R>0 else None
    upper_partial=(1-(1-q)*O)/R if R>0 else None
    O_lower=math.exp(-minus_log_O-tail_logO) if minus_log_O+tail_logO<745 else 0.0
    R_lower=math.exp(-minus_log_R-tail_logR) if minus_log_R+tail_logR<745 else 0.0
    upper=(1-(1-q)*O_lower)/R_lower if R_lower>0 else None
    return dict(L=L,N=N,mass=mass,evaluated_modes=stop**2,minus_log_overlap=minus_log_O,minus_log_rayleigh=minus_log_R,overlap=O,rayleigh=R,q_exact_cold=q,deflation_lower=lower,deflation_upper=upper,deflation_upper_partial_diagnostic=upper_partial,overlap_tail_paid_lower=O_lower,rayleigh_tail_paid_lower=R_lower,rayleigh_underflow=(R==0),discarded_log_overlap_upper=tail_logO,discarded_log_rayleigh_upper=tail_logR)


def cold_diagnostics():
    values = []
    for L in [1,2,4,8,16,32,64,128]:
        for N in [0,1,max(1,round(L**0.75)),2*(L+1)]:
            row = products(L,N)
            if N == 2*(L+1):
                assert row["deflation_upper"] <= 1-1/(L+1)+1e-13
            assert 0 <= row["overlap"] <= row["rayleigh"] <= 1+1e-14
            values.append(row)
    asym = []
    coeff = 3*float(zeta(3))/(64*math.pi)
    for L in [2**12,2**16,2**20,2**24,2**28]:
        N = round(L**0.75)
        row = products(L,N,truncate=True)
        row["overlap_asymptotic_ratio"] = row["minus_log_overlap"]/(coeff*L**2/N**2)
        row["rayleigh_asymptotic_ratio"] = row["minus_log_rayleigh"]/(coeff*L**2/N**3)
        assert row["deflation_upper"] >= row["deflation_upper_partial_diagnostic"]
        asym.append(row)
    assert asym[-1]["deflation_lower"] > 1
    # Dirichlet boundary corrections converge slowly for N=L^(3/4).
    # These finite diagnostics test the direction and size, not prove a limit.
    assert all(asym[j]["overlap_asymptotic_ratio"] < asym[j+1]["overlap_asymptotic_ratio"] < 1 for j in range(len(asym)-1))
    assert abs(asym[-1]["overlap_asymptotic_ratio"]-1)<0.10
    assert abs(asym[-1]["rayleigh_asymptotic_ratio"]-1)<0.05
    massive = []
    for mass in [0.5,1.0,2.0]:
        omega0=2*math.asinh(mass/2)
        gap=1-math.exp(-2*omega0)
        target=gap/4
        for L in [4,16,64,128]:
            N=math.ceil(math.log(6*L**2/target)/(4*omega0))
            row=products(L,N,mass=mass)
            assert row["deflation_upper"]<1-gap/2
            massive.append(row)
    counts.update(cold_full_mode_diagnostics=len(values), mesoscopic_truncated_diagnostics=len(asym), massive_control_diagnostics=len(massive))
    results.update(cold=values, asymptotic=asym, massive=massive, asymptotic_constant=coeff)


def sinc_sqrt(x, lo, hi, eps):
    k=math.pi**2/math.log(32/eps)
    B=math.log(32*(1+k)/eps)
    lmin=math.floor((0.5*math.log(lo)-B)/k)
    lmax=math.ceil((0.5*math.log(hi)+B)/k)
    out=np.zeros_like(np.asarray(x),dtype=float)
    for ell in range(lmin,lmax+1):
        u=k*ell
        out+=(2*k/math.pi)*np.asarray(x)*math.exp(u)/(np.asarray(x)+math.exp(2*u))
    return out, dict(k=k,B=B,lmin=lmin,lmax=lmax,terms=lmax-lmin+1)


def rational_dressing_diagnostics():
    records=[]
    for L in [1,2,4,8,16,32,64,128,1024,2**16,2**20]:
        eps=1/(8*L*math.sqrt(L+1))
        lo=32/(L+1)**2
        hi=96.0
        xx=np.geomspace(lo,hi,1001)
        val,meta=sinc_sqrt(xx,lo,hi,eps)
        maxerr=float(np.max(abs(val/np.sqrt(xx)-1)))
        assert maxerr<=eps
        row=dict(L=L,eps=eps,max_sampled_relative_error=maxerr,**meta)
        if L<=128:
            mu=spectral_mu(L)
            nu=mu*(mu+4)
            ss,met=sinc_sqrt(nu,lo,hi,eps)
            ratio=ss/np.sqrt(nu)
            zz=(ratio-1)/(ratio+1)
            rr=np.exp(-2*np.arcsinh(np.sqrt(mu)/2))
            logO=float(1.5*np.log1p(-zz**2).sum())
            logR=float(1.5*(np.log1p(-zz**2)-np.log1p(-rr**2*zz**2)).sum())
            O=math.exp(logO);R=math.exp(logR);q=float(rr[0,0]**2)
            upper=(1-(1-q)*O)/R
            assert upper<1-1/(L+1)
            row.update(overlap=O,rayleigh=R,deflation_upper=upper)
        records.append(row)
    # Independent quadratures of the scalar integral representation.
    quad_errors=[]
    for x in np.geomspace(1e-5,96,12):
        val,err=quad(lambda z: math.sqrt(x)/(2*math.cosh(z)), -40,40,epsabs=1e-12)
        computed=2/math.pi*val
        quad_errors.append(abs(computed-math.sqrt(x)))
        assert abs(computed-math.sqrt(x))<1e-10
    counts.update(sinc_relative_scalar_samples=11*1001, sinc_full_gaussian_trial_diagnostics=8, scalar_integral_quadratures=len(quad_errors))
    results["resolvent_dressing"]=records
    results["integral_max_abs_error"]=max(quad_errors)


def polynomial_range_diagnostics():
    records=[]
    for L in [4,8,16,32,64,128]:
        mu=spectral_mu(L)
        ss=0.5*np.sqrt(mu*(mu+4))
        rr=np.exp(-2*np.arcsinh(np.sqrt(mu)/2))
        for deg in [1,2,3,4]:
            # Uniform UV cap 4 and exact p(0)=0, positive on (0,8].
            pp=4*(mu/8)**deg
            ratio=pp/ss
            zz=(ratio-1)/(ratio+1)
            logO=float(1.5*np.log1p(-zz**2).sum())
            logR=float(1.5*(np.log1p(-zz**2)-np.log1p(-rr**2*zz**2)).sum())
            t=float(ratio[0,0])
            markov=4*math.pi/(2*math.sqrt(2))*deg**2/(L+1)
            assert t<=markov
            records.append(dict(L=L,degree=deg,lowest_precision_ratio=t,markov_upper=markov,minus_log_overlap=-logO,minus_log_rayleigh=-logR))
    counts["polynomial_precision_diagnostics"]=len(records)
    results["polynomial_dressing"]=records


if __name__ == "__main__":
    exact_scalar_checks()
    exact_matrix_checks()
    exact_constant_checks()
    cold_diagnostics()
    rational_dressing_diagnostics()
    polynomial_range_diagnostics()
    results["counts"]=counts
    results["status"]="ALL_CHECKS_PASSED"
    results["script_sha256"]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (HERE/"checks.json").write_text(json.dumps(results,ensure_ascii=False,indent=2)+"\n")
    print(json.dumps({"status":results["status"],"counts":counts,"script_sha256":results["script_sha256"],"asymptotic_constant":results["asymptotic_constant"],"max_integral_error":results["integral_max_abs_error"]},indent=2))
