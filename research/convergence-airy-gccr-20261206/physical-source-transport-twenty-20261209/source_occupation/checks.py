#!/usr/bin/env python3
"""PST source-occupation checks. Exact finite algebra is labelled separately.

No Gibbs sampling, interval spectrum, continuum claim or Lean execution.
Outputs are written beside this script so it can be replayed in a fresh copy.
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

import numpy as np
import scipy.linalg as sla
import scipy.special as sp
import sympy as sy

OUT = Path(__file__).resolve().parent
RNG = np.random.default_rng(27092026)
result = {"status": "RUNNING", "seed": 27092026, "scope":
          "Exact rational algebra and incidence; floating continuous Haar and finite physical graph diagnostics only."}


def require(ok, message):
    if not bool(ok):
        raise AssertionError(message)


def exact_cauchy():
    matrices = diagonal_entries = 0
    for J in range(10):
        for ell in range(J + 1):
            n, alpha = J - ell, sy.Rational(2 * ell + 1, 2)
            C = sy.Matrix(n + 1, n + 1, lambda i, j: 1 / (i + j + alpha + 1))
            inv = C.inv()
            for i in range(n + 1):
                val = 2 * i + alpha + 1
                for k in range(n + 1):
                    if k != i:
                        val *= ((i + k + alpha + 1) / (i - k)) ** 2
                require(inv[i, i] == val, (J, ell, i, "Cauchy inverse"))
                diagonal_entries += 1
            tr = sy.trace(inv)
            upper = 3 * (J + 1) ** 2 * (3 * (J + 1)) ** (2 * J)
            require(tr <= upper, (J, ell, "coercivity bound"))
            U = sum(sy.Rational(2 ** (2 * j + 1), 2 * j + 1) for j in range(n + 1))
            require(U <= sy.Rational(8, 3) * 4 ** J, "U bound")
            matrices += 1
    return {"status": "EXACT-FINITE-CERTIFICATE", "cauchy_matrices": matrices,
            "inverse_diagonal_identities": diagonal_entries}


def exact_degree():
    count = 0
    for beta in (F(1), F(3, 2), F(4), F(16)):
        for b in range(1, 9):
            for _ in range(80):
                ns = [int(x) for x in RNG.integers(0, 40, b)]
                total = sum(ns)
                q = sum((F(n * (n + 2)) / (4 * beta + n + 2) for n in ns), F(0))
                require(total ** 2 <= q * ((4 * beta + 2) * b + total), "joint Cauchy")
                if total >= q:
                    require((total - q) ** 2 <= q * (4 * beta + 2) * b, "total degree")
                count += 1
    for delta in (F(1, 16), F(1, 4), F(1), F(2), F(4), F(8)):
        # Sufficient rational square comparison for D <= delta beta b / 16.
        require(delta / 4096 + F(5, 128) <= F(1, 16), "degree constant")
    return {"status": "EXACT-FINITE-CERTIFICATE", "joint_label_cases": count,
            "tail_constant_cases": 6}


def geometry():
    face_checks = field_checks = 0
    records = []
    for dims in ((4, 4, 4), (4, 6, 8), (6, 4, 6)):
        sites = list(itertools.product(*(range(n) for n in dims)))
        def shift(x, mu):
            y = list(x); y[mu] = (y[mu] + 1) % dims[mu]; return tuple(y)
        links = [(x, mu) for x in sites for mu in range(3)]
        colors = {(x, mu): (mu, sum(x[j] for j in range(3) if j != mu) % 2)
                  for x, mu in links}
        # Two closed, compensating center-vortex lines; no magnetic twist.
        signs = {(x, mu): (-1 if mu == 0 and x[0] == 0 and x[1] in (1, 2) else 1)
                 for x, mu in links}
        incident = {e: [] for e in links}
        deficit = 0
        for x in sites:
            for mu in range(3):
                for nu in range(mu + 1, 3):
                    es = [(x, mu), (shift(x, mu), nu), (shift(x, nu), mu), (x, nu)]
                    require(len(set(es)) == 4, "original distinct face")
                    require(len({colors[e] for e in es}) == 4, "one private link per colour")
                    sig = math.prod(signs[e] for e in es)
                    deficit += 1 - sig
                    for e in es:
                        incident[e].append(sig)
                    face_checks += 1
        min_field = 4
        for e in links:
            require(len(incident[e]) == 4, "spatial incidence")
            aligned = sum(incident[e])
            require(aligned >= 2, "single-link stable center control")
            require(abs(aligned) - aligned == 0, "conditional excess zero")
            min_field = min(min_field, aligned)
            field_checks += 1
        require(deficit == 4 * dims[2], "two vortex lines full action")
        require(all(sum(c == color for c in colors.values()) == len(sites) // 2
                    for color in set(colors.values())), "six equal colours")
        records.append({"periods": dims, "spatial_faces": 3 * len(sites),
                        "magnetic_deficit": deficit, "all_conditional_excesses": 0,
                        "minimum_staple_norm": min_field})
    return {"status": "EXACT-FINITE-CERTIFICATE", "face_incidence_checks": face_checks,
            "original_link_field_checks": field_checks, "stationary_guard_zero_event": records}


def logz(h):
    return 0.0 if h == 0 else math.log(2 * sp.ive(1, h) / h)


def logp(beta, t):
    return beta * (t - 1) - logz(beta)


def qmul(a, b):
    return np.r_[a[0] * b[0] - a[1:] @ b[1:],
                 a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])]


def kernel_comparisons():
    gradient = harnack = finite_difference = 0
    max_gradient_fraction = 0.0
    for beta in (.01, .1, 1., 4., 16., 64., 256., 4096.):
        for _ in range(120):
            g = RNG.normal(size=4); g /= np.linalg.norm(g)
            t = g[0]
            lhs = math.log(beta) + .5 * math.log(max(1e-300, 1 - t*t)) + logp(beta, t) - logp(beta/2, t)
            rhs = math.log(4 / math.sqrt(math.e)) + .5 * math.log(beta)
            require(lhs <= rhs + 2e-11, "exact-kernel gradient domination")
            max_gradient_fraction = max(max_gradient_fraction, math.exp(lhs-rhs))
            gradient += 1
            axis = RNG.normal(size=3); axis /= np.linalg.norm(axis)
            rho = float(RNG.uniform(0, math.pi))
            a = np.r_[math.cos(rho), math.sin(rho) * axis]
            ag = qmul(a, g)
            for alpha in (.2, .5, .9):
                chi = math.sqrt((1-alpha)**2+2*alpha*(1-math.cos(rho))) - (1-alpha)
                bound = -1.5*math.log(alpha) + beta*chi
                require(logp(beta, ag[0])-logp(alpha*beta, t) <= bound + 3e-11,
                        "adaptive row comparison")
                harnack += 1
            # Difference divided by p_(beta/4), evaluated without overflow.
            rsmall = .15 / math.sqrt(max(1., beta))
            aa = np.r_[math.cos(rsmall), math.sin(rsmall)*axis]
            tnew = qmul(aa,g)[0]
            x, y = logp(beta,tnew)-logp(beta/4,t), logp(beta,t)-logp(beta/4,t)
            diff = abs(math.exp(x)-math.exp(y))
            bd = 8*math.sqrt(2/math.e)*math.sqrt(beta)*rsmall*math.exp(beta*rsmall*rsmall/4)
            require(diff <= bd + 3e-11, "finite difference row comparison")
            finite_difference += 1
    return {"status": "NUMERICAL-DIAGNOSTIC", "haar_reference_quaternions_not_gibbs": gradient,
            "gradient_checks": gradient, "harnack_checks": harnack,
            "finite_difference_checks": finite_difference,
            "max_gradient_bound_fraction": max_gradient_fraction}


def basis_total(b, D):
    out = []
    for d in range(D+1):
        for positions in itertools.combinations_with_replacement(range(4*b),d):
            v=[0]*(4*b)
            for p in positions: v[p]+=1
            # Exact sphere reduction u0^2=1-u1^2-u2^2-u3^2.
            if all(v[4*i]<=1 for i in range(b)):
                out.append(tuple(v))
    return out


def haar_quadrature(q):
    theta=np.arange(1,q+1)*math.pi/(q+1)
    return np.cos(theta), 2/(q+1)*np.sin(theta)**2


def total_thermal():
    nodes, weights=haar_quadrature(120)
    @lru_cache(None)
    def moment(h, exps):
        a,b,c,d=exps
        if b%2 or c%2 or d%2: return 0.0
        ks=(b//2,c//2,d//2); k=sum(ks)
        angular=math.prod(float(sp.factorial2(2*j-1,exact=True)) if j else 1. for j in ks)
        angular/=float(sp.factorial2(2*k+1,exact=True))
        ww=weights*np.exp(h*(nodes-1)); ww/=ww.sum()
        return float(angular*np.sum(ww*nodes**a*(1-nodes*nodes)**k))
    def gram(hs, bas, extra=None):
        n=len(bas); g=np.empty((n,n))
        for i in range(n):
            for j in range(i,n):
                ex=[a+b for a,b in zip(bas[i],bas[j])]
                if extra is not None: ex[4*extra]+=1
                val=math.prod(moment(float(hs[k]),tuple(ex[4*k:4*k+4])) for k in range(len(hs)))
                g[i,j]=g[j,i]=val
        return g
    records=[]; checks=0
    for hs,D in (((0.,),3),((.5,),3),((16.,),3),((.5,4.),2),((4.,16.),2),((0.,1.,8.),2)):
        bas=basis_total(len(hs),D); G=gram(hs,bas)
        R=sum(hs)*G
        for i,h in enumerate(hs): R-=h*gram(hs,bas,i)
        lam=float(sla.eigvalsh(R,G)[-1]); bound=4*D+3*len(hs)
        require(lam<=bound+5e-7, "total-degree thermal matrix")
        mg=[]
        for t in (.2,.5,.8):
            hnew=tuple((1-t)*h for h in hs)
            factor=math.exp(sum(logz(hn)-logz(h) for hn,h in zip(hnew,hs)))
            H=factor*gram(hnew,bas)
            largest=float(sla.eigvalsh(H,G)[-1]); cap=(1-t)**(-bound)
            require(largest<=cap*(1+1e-7), "total-degree mgf matrix")
            mg.append({"t":t,"largest":largest,"bound":cap}); checks+=1
        records.append({"fields":hs,"total_degree":D,"full_basis_dimension":len(bas),
                        "largest_thermal_energy":lam,"bound":bound,"mgf":mg})
        checks+=1
    return {"status":"NUMERICAL-DIAGNOSTIC","complete_matrix_checks":checks,
            "records":records,"note":"Full reduced quaternion polynomial bases; conditional product only."}


def cap_bound(beta,J,x,theta):
    phi=(J+1)*(J+3)/(4*beta+J+3)
    logeps=(1.5-phi)*math.log(2)-math.log(theta)
    C=4*J+3
    logq=0. if x<=C else -x+C+C*math.log(x/C)
    # Return logarithm of min(1,(eps+(1+eps)*sqrt(q))^2).
    logamp=np.logaddexp(logeps, np.logaddexp(0.,logeps)+.5*logq)
    return float(min(0.,2*logamp))


def physical_square():
    # Exact physical one-square graph: K eigenvalues c_n(beta)^4 and full
    # M=exp(beta*(trace/2-1)/2). Numerical Galerkin/positive Haar quadrature.
    records=[]; matrix_checks=0; max_orth=0.
    for beta in (1.,4.,16.,64.,256.):
        R=90; x,w=haar_quadrature(500)
        ns=np.arange(R+1)
        chars=np.array([sp.eval_chebyu(int(n),x) for n in ns]).T
        c=sp.ive(ns+1,beta)/sp.ive(1,beta)
        sqrtk=c*c; M=np.exp(.5*beta*(x-1))
        features=M[:,None]*chars*sqrtk[None,:]
        G=features.T@(w[:,None]*features)
        vals,vecs=sla.eigh(G); order=np.argsort(vals)[::-1]; vals=vals[order]; vecs=vecs[:,order]
        rows=[]
        for theta in (.5,.01,.0001):
            keep=vals>=theta*vals[0]
            v=vecs[:,keep]/np.sqrt(vals[keep])[None,:]
            fs=features@v
            orth=fs.T@(w[:,None]*fs)
            max_orth=max(max_orth,float(np.max(np.abs(orth-np.eye(keep.sum())))))
            deriv=np.array([np.zeros_like(x) if n==0 else 2*sp.eval_gegenbauer(int(n)-1,2,x)
                            for n in ns]).T
            Ds=(M[:,None]*deriv*sqrtk[None,:])@v
            dg=Ds.T@((w*(1-x*x))[:,None]*Ds)
            largest_D=float(sla.eigvalsh(dg)[-1]); Db=16*beta/(math.e*theta*theta)
            require(largest_D<=Db*(1+1e-8), "physical complete low-source score")
            torque=fs.T@((w*(1-x*x))[:,None]*fs)
            torque_lam=float(sla.eigvalsh(torque)[-1])
            # One-face graph Delta V<=3, stronger than full torus<=12.
            torque_bound=(64/(math.e*theta*theta)+6)/beta
            require(torque_lam<=torque_bound*(1+1e-8), "physical torque")
            caps=[]
            for delta in (.25,.5,1.):
                H=fs.T@((w*((1-x)>=delta))[:,None]*fs)
                value=float(max(0.,sla.eigvalsh(H)[-1]))
                upper=math.exp(min(cap_bound(beta,J,beta*delta,theta) for J in range(180)))
                require(value<=upper+2e-8, "physical low-source cap")
                caps.append({"delta":delta,"largest_cap_gram":value,"theorem_bound":upper})
                matrix_checks+=1
            moves=[]
            for coeff in (.01,.1):
                rho=coeff/math.sqrt(beta); angle=np.arccos(x)
                xnew=np.cos(angle+rho*np.sin(angle))
                charsnew=np.array([sp.eval_chebyu(int(n),xnew) for n in ns]).T
                diff=(M[:,None]*(charsnew-chars)*sqrtk[None,:])@v
                err=float(math.sqrt(max(0.,sla.eigvalsh(diff.T@(w[:,None]*diff))[-1])))
                bd=8*math.sqrt(2/math.e)/theta*math.sqrt(beta)*rho*math.exp(beta*rho*rho/4)
                require(err<=bd+2e-8,"adaptive actual physical source motion")
                moves.append({"rho":rho,"full_window_norm":err,"theorem_bound":bd})
                matrix_checks+=1
            rows.append({"theta":theta,"dimension":int(keep.sum()),"score_squared_norm":largest_D,
                         "score_bound":Db,"torque_norm":torque_lam,"caps":caps,"adaptive_motion":moves})
            matrix_checks+=2
        records.append({"beta":beta,"cutoff":R,"quadrature":500,"lambda0_shifted":float(vals[0]),
                        "gap_ratio_diagnostic":float(vals[1]/vals[0]),"source_windows":rows})
    require(max_orth<2e-8,"physical source Gram orthonormality")
    asym=[]
    for beta in (1e3,1e4,1e5):
        J=int(beta/16)
        asym.append({"beta":beta,"delta":1.,"J":J,"theta":.5,
                     "log_cap_bound":cap_bound(beta,J,beta,.5)})
    return {"status":"NUMERICAL-DIAGNOSTIC","complete_matrix_checks":matrix_checks,
            "max_source_gram_error":max_orth,"records":records,"analytic_bound_evaluations":asym,
            "scope":"One original continuous four-edge physical face graph; not full4D or interval-certified spectrum."}


def main():
    for name,fn in (("cauchy",exact_cauchy),("joint_degree",exact_degree),
                    ("geometry",geometry),("kernel_comparison",kernel_comparisons),
                    ("thermal",total_thermal),("physical_square",physical_square)):
        result[name]=fn()
    result["status"]="PASS"
    (OUT/"checks.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
