#!/usr/bin/env python3
"""HJ1--HJ3 exact finite tests + rigorous infinite-character tail enclosures.

No Monte Carlo. No original-Wilson probability is estimated. Decimal interval
endpoints are outward rounded by exact integer division. Asymptotic comparisons
and random Procrustes residuals are explicitly separate floating diagnostics.
"""
from __future__ import annotations
import hashlib
import json
import math
import os
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, localcontext

os.environ["OPENBLAS_NUM_THREADS"] = "1"
ROOT = Path(__file__).resolve().parent


def conv(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i+j] += x*y
    return c


def chebyshev_u(n):
    if n == 0:
        return [1]
    a, b = [1], [0, 2]
    for _ in range(1, n):
        c = [0] + [2*x for x in b]
        for i, x in enumerate(a):
            c[i] -= x
        a, b = b, c
    return b


def catalan(n):
    return math.comb(2*n, n)//(n+1)


def uniform_s3_integral(poly):
    """Exact integration of integer polynomial in Re(U), normalized Haar."""
    m = (len(poly)-1)//2
    numerator = sum(poly[2*j] * catalan(j) * 4**(m-j)
                    for j in range(m+1))
    return F(numerator, 4**m)


def heat_poly_integer(p, q, N):
    """q is denominator here; output P/C = H_{t,N}, t=-2 log(p/q)."""
    C = q**(N*N-1)
    out = [0]*N
    for d in range(1, N+1):
        coef = d * p**(d*d-1) * q**(N*N-d*d)
        u = chebyshev_u(d-1)
        for j, z in enumerate(u):
            out[j] += coef*z
    return out, C


def decimal_bound(x, digits, upper=False):
    """Exact outward decimal, no conversion through binary floats."""
    scale = 10**digits
    n, rem = divmod(x.numerator*scale, x.denominator)
    if upper and rem:
        n += 1
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n//scale}.{n%scale:0{digits}d}"


def decimal_approx(x, precision=22):
    with localcontext() as c:
        c.prec = precision
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def exact_case(p, q, N):
    qr = F(p, q)
    P, C = heat_poly_integer(p, q, N)
    Pm = [(-1)**i * x for i, x in enumerate(P)]
    pp, mm = [[1]], [[1]]
    for _ in range(6):
        pp.append(conv(pp[-1], P))
        mm.append(conv(mm[-1], Pm))
    vals = [uniform_s3_integral(conv(pp[6-k], mm[k])) / C**6
            for k in range(4)]
    r = 4*qr**(2*N+3)
    assert r < 1
    eps = F((N+1)**2)*qr**((N+1)**2-1)/(1-r)
    M = sum(F(d*d)*qr**(d*d-1) for d in range(1, N+1))
    err = 6*eps*(M+eps)**5
    assert all(v > err for v in vals), "Increase N to resolve the marked scalar."
    ratios=[]
    for k in range(1, 4):
        lo=(vals[k]-err)/(vals[0]+err)
        hi=(vals[k]+err)/(vals[0]-err)
        assert 0 < lo < hi < 1
        # Use 85 absolute decimal places, enough for the selected finite cases.
        ratios.append({"k":k, "lower":decimal_bound(lo,85),
                       "upper":decimal_bound(hi,85,True),
                       "relative_enclosure_width_upper":decimal_bound((hi-lo)/lo,60,True)})
    # n=2 convolution is checked on the polynomial using an independently
    # constructed character-coefficient formula, rather than only a tautology.
    pair_plus = uniform_s3_integral(conv(P,P))/C**2
    pair_minus = uniform_s3_integral(conv(P,Pm))/C**2
    direct_plus = sum(F(d*d)*qr**(2*(d*d-1)) for d in range(1,N+1))
    direct_minus = sum(F((-1)**(d-1)*d*d)*qr**(2*(d*d-1)) for d in range(1,N+1))
    assert pair_plus == direct_plus and pair_minus == direct_minus
    # Optional display diagnostics use floating transcendentals, not certificates.
    import mpmath as mp
    mp.mp.dps=70
    t=-2*mp.log(mp.mpf(p)/q)
    diag=[]
    for k in range(1,4):
        theta=mp.pi*k/6
        coeff=12*theta**(6-k)*(mp.pi-theta)**k/mp.sin(theta)**4
        leading=coeff/t*mp.exp(-mp.pi**2*k*(6-k)/(12*t))
        rat=mp.mpf(vals[k].numerator)/vals[k].denominator/(mp.mpf(vals[0].numerator)/vals[0].denominator)
        diag.append({"k":k,"ratio_mid_display":mp.nstr(rat,18),
                     "ratio_over_leading_asymptotic":mp.nstr(rat/leading,18)})
    return {"q":f"{p}/{q}","N":N,"t_display":str(t),
            "uniform_heat_tail_upper":decimal_approx(eps),
            "absolute_six_factor_error_upper":decimal_approx(err),
            "full_spin_ratio_intervals":ratios,
            "pair_convolution_exact_rational_check":"PASS",
            "asymptotic_diagnostics_only":diag}


def exact_fusion_and_cumulants():
    assert [catalan(m) for m in [1,2,3]] == [1,2,5]
    k4=2-3
    k6=5-15*2+30
    assert k4 == -1 and k6 == 5
    mult={0:1}
    for _ in range(6):
        new={}
        for twice_j,m in mult.items():
            for next_j in [twice_j-1,twice_j+1]:
                if next_j >= 0:
                    new[next_j]=new.get(next_j,0)+m
        mult=new
    assert mult == {0:5,2:9,4:5,6:1}
    assert sum((j+1)*m for j,m in mult.items()) == 64
    return {"mu2_mu4_mu6":[1,2,5],"connected4":k4,"connected6":k6,
            "six_spinhalf_fusion_twice_spin":mult,"status":"EXACT-FINITE-CERTIFICATE"}


def exact_gram_match():
    # Three linearly independent plus directions and one minus direction.
    # Rational unit vectors avoid any floating rank or angle decision.
    e=[[F(int(i==j)) for i in range(4)] for j in range(4)]
    v=[e[1],e[2],e[3],[F(0),F(3,5),F(4,5),F(0)],
       [F(0),F(0),F(3,5),F(4,5)],e[0]]
    signs=[1,1,1,1,1,-1]
    O=[-1,1,1,1]
    for x,s in zip(v,signs):
        assert sum(z*z for z in x) == 1
        assert [O[j]*x[j] for j in range(4)] == [s*z for z in x]
    for i in range(5):
        assert sum(v[i][j]*v[5][j] for j in range(4)) == 0
    # Reflecting u0 changes any non-even internal source: a deliberate guard.
    u=[F(3,5),F(4,5),F(0),F(0)]
    W0=1+u[0]/2
    WO=1-u[0]/2
    assert W0 != WO and W0 > 0 and WO > 0
    return {"dimensions_plus_minus":[3,1],"gram_match_exact":"PASS",
            "orthogonal_map_determinant":-1,
            "source_counter_guard":{"W(u)":str(W0),"W(Ou)":str(WO)},
            "status":"EXACT-FINITE-CERTIFICATE"}


def procrustes_diagnostics():
    import numpy as np
    rng=np.random.default_rng(173023)
    max_res=0.0
    for _ in range(100):
        V=rng.normal(size=(4,6)); V/=np.linalg.norm(V,axis=0)
        w=np.exp(rng.normal(size=6))
        signs=rng.choice([-1.,1.],size=6)
        N=(V*(w*signs))@V.T
        lam,Q=np.linalg.eigh(N)
        O=(Q*np.where(lam>=0,1.,-1.))@Q.T
        direct=np.sum(w*np.sum((O@V-V*signs)**2,axis=0))
        formula=2*np.sum(w)-2*np.sum(np.abs(lam))
        max_res=max(max_res,abs(direct-formula))
        assert abs(direct-formula) < 1e-11
    return {"status":"NUMERICAL-DIAGNOSTIC","seed":173023,
            "cases":100,"max_abs_residual":max_res}


def main():
    out={"base":"7de8affd7c2d737a21c5365babd26f9e0e21b5d0",
         "physical_mass_gap":"OPEN","law":"conditional heat junction; no Wilson occupation estimate",
         "HJ1":exact_fusion_and_cumulants(),"HJ3_exact":exact_gram_match(),
         "HJ3_float":procrustes_diagnostics(),"HJ2":[]}
    for p,q,N in [(1,2,10),(3,4,20),(7,8,28),(15,16,42)]:
        row=exact_case(p,q,N)
        out["HJ2"].append(row)
        print(f'q={row["q"]} N={N} full-spin intervals PASS',flush=True)
        for r in row["asymptotic_diagnostics_only"]:
            print(r,flush=True)
    out["source_sha256"]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    target=ROOT/'HEAT-JUNCTION-CHECKS.json'
    target.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    print('ALL EXACT CHECKS PASS; PHYSICAL GATES OPEN',flush=True)
    print('result_sha256='+hashlib.sha256(target.read_bytes()).hexdigest(),flush=True)


if __name__=='__main__':
    main()
