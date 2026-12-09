#!/usr/bin/env python3
"""Numerical diagnostics for an analytically proved actual Wilson bridge.
Not interval spectral certificates, not Wilson Gibbs samples.
Run from this directory, or provide --output-dir.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy import linalg, special

mp.mp.dps = 105

def sval(x, digits=32):
    return mp.nstr(x, digits)

def fractional_kernel_checks():
    rows = []
    max_tail = mp.mpf("0")
    global_min = mp.inf
    for beta_text in ["0.5","1","4","16","64"]:
        beta = mp.mpf(beta_text)
        den = mp.besseli(1,beta)
        for t_text in ["0.25","0.5","1","1.5","2"]:
            t = mp.mpf(t_text)
            R = 10
            while True:
                n = R+1
                logb = 2*mp.log(n+1)+t*((n+1)*mp.log(beta/2)-mp.loggamma(n+2)-mp.log(den)+beta**2/(4*(n+2)))
                q = (mp.mpf(n+2)/(n+1))**2*(beta/(2*(n+2)))**t
                tail = mp.exp(logb)/(1-q) if q < 1 else mp.inf
                if tail < mp.mpf("1e-90"):
                    break
                R += 10
                if R > 4000:
                    raise RuntimeError("tail search did not finish")
            coeff = [(n+1)*(mp.besseli(n+1,beta)/den)**t for n in range(R+1)]
            vals = []
            for label,theta in [("0",mp.mpf(0)),("0.1",mp.mpf(".1")),("0.5",mp.mpf(".5")),("1",mp.mpf(1)),("2",mp.mpf(2)),("pi",mp.pi)]:
                if label == "0":
                    value=mp.fsum(coeff[n]*(n+1) for n in range(R+1))
                elif label == "pi":
                    value=mp.fsum(coeff[n]*((-1)**n)*(n+1) for n in range(R+1))
                else:
                    value=mp.fsum(coeff[n]*mp.sin((n+1)*theta)/mp.sin(theta) for n in range(R+1))
                assert value > 0, (beta_text,t_text,label,sval(value))
                global_min=min(global_min,value)
                item={"theta":label,"value":sval(value)}
                if t == 1:
                    exact=mp.exp(beta*mp.cos(theta))/(2*den/beta)
                    err=abs(value-exact)
                    assert err < tail+mp.mpf("1e-94")
                    item["original_wilson_error"]=sval(err)
                vals.append(item)
            max_tail=max(max_tail,tail)
            rows.append({"beta":beta_text,"t":t_text,"cutoff":R,"analytic_tail_evaluated_high_precision":sval(tail),"values":vals})
    return {"kernel_rows":rows,"total_point_evaluations":sum(len(r["values"]) for r in rows),
            "minimum_value":sval(global_min),"maximum_tail":sval(max_tail),
            "scope":"High-precision diagnostics with analytic tail formula; no outward-rounded interval arithmetic."}

def laplace_checks():
    rows=[]
    for b in [1,4,16,64]:
        beta=mp.mpf(b)
        def L(s):
            return mp.besseli(mp.sqrt(1+s),beta)/mp.besseli(1,beta)
        for t in [mp.mpf(".25"),mp.mpf(".5"),mp.mpf("1.5")]:
            for x in [mp.mpf(0),mp.mpf(".5"),mp.mpf(4)]:
                signed=[(-1)**k*mp.diff(lambda s:L(s)**t,x,k) for k in range(6)]
                assert min(signed)>0
                rows.append({"beta":b,"t":str(t),"s":str(x),"signed_derivatives":[sval(v) for v in signed]})
    mismatches=[]
    for b in [1,4,16,64]:
        beta=mp.mpf(b);den=mp.besseli(1,beta)
        for n in [1,2,4,8]:
            C=n*(n+2)
            correct=(mp.besseli(n+1,beta)/den)**4
            shared=mp.besseli(mp.sqrt(1+4*C),beta)/den
            assert shared>correct
            mismatches.append({"beta":b,"n":n,"four_independent_clocks":sval(correct),"wrong_single_clock":sval(shared)})
    return {"complete_monotonicity_rows":rows,"total_signed_derivatives":6*len(rows),
            "physical_cycle_clock_mismatches":mismatches,
            "scope":"Pointwise diagnostic only; source infinite-divisibility theorem is the proof."}

def square_bridge(beta,q):
    # Gauss-Chebyshev of second kind is actual probability-Haar class quadrature.
    k=np.arange(1,q+1)
    theta=np.pi*k/(q+1)
    weights=2*np.sin(theta)**2/(q+1)
    n=np.arange(q)
    Q=np.sqrt(weights)[:,None]*np.sin(theta[:,None]*(n[None,:]+1))/np.sin(theta)[:,None]
    assert np.max(np.abs(Q.T@Q-np.eye(q)))<1e-12
    cn=special.ive(n+1,beta)/special.ive(1,beta)
    Khalf=(Q*(cn**2))@Q.T  # four original kinetic edges, each to power 1/2
    M=np.exp(-beta*(1-np.cos(theta))/2)
    V=Khalf*M[None,:]
    A=V.T@V
    G=V@V.T
    la,OA=linalg.eigh(A,subset_by_index=(q-1,q-1))
    lam=float(la[0]);omegaA=OA[:,0]
    if omegaA.sum()<0:omegaA=-omegaA
    omegaG=V@omegaA/math.sqrt(lam)
    # Small tails near the antipode are sensitive in floating eigenvectors.
    # Work with the joint mass directly; no divisions by tiny Perron coordinates.
    joint=V*(omegaG[:,None]*omegaA[None,:])/math.sqrt(lam)
    errA=float(np.max(np.abs(joint.sum(axis=0)-omegaA**2)))
    errG=float(np.max(np.abs(joint.sum(axis=1)-omegaG**2)))
    assert abs(joint.sum()-1)<1e-12
    assert max(errA,errG)<1e-12
    rng=np.random.default_rng(4300+q+int(beta))
    losses=[]
    for _ in range(8):
        # Coordinate source numerator psi=Omega f. Admit all complex interference
        # without numerically dividing by tiny values of Omega.
        psi=rng.normal(size=q)+1j*rng.normal(size=q)
        psi-=omegaA*np.vdot(omegaA,psi)
        psi/=linalg.norm(psi)
        Cweighted=V@psi/math.sqrt(lam)
        direct=1-float(np.vdot(Cweighted,Cweighted).real)
        spectral=1-float(np.vdot(psi,A@psi).real)/lam
        assert abs(direct-spectral)<1e-12
        losses.append({"conditional_loss":direct,"spectral_loss":spectral})
    return {"beta":beta,"haar_nodes":q,"perron":lam,"marginal_error_A":errA,"marginal_error_G":errG,
            "joint_sum":float(joint.sum()),"joint_minimum_float":float(joint.min()),"source_loss_checks":losses,
            "scope":"Continuous-Haar spectral quadrature diagnostic on the full magnetic square; not a finite subgroup or a certified infinite-dimensional spectrum."}

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--output-dir",default=".");args=ap.parse_args()
    out=Path(args.output_dir);out.mkdir(parents=True,exist_ok=True)
    data={"status":"PASS","fractional_kernels":fractional_kernel_checks(),"laplace":laplace_checks(),
          "actual_square":[square_bridge(b,q) for b in [4,16] for q in [96,128]],
          "excluded":["No outward interval spectrum","No independent Gibbs samples","No 4D mass-gap conclusion","No external-model or Lean verification"]}
    for i in [0,2]:
        assert abs(data["actual_square"][i]["perron"]-data["actual_square"][i+1]["perron"])<1e-12
    target=out/"CHECKS.json";target.write_text(json.dumps(data,ensure_ascii=False,indent=2)+"\n")
    print(json.dumps({"status":"PASS","kernel_evaluations":data["fractional_kernels"]["total_point_evaluations"],
                      "signed_Laplace_derivatives":data["laplace"]["total_signed_derivatives"],
                      "actual_square_bridge_cases":len(data["actual_square"]),
                      "sha256":hashlib.sha256(target.read_bytes()).hexdigest()},sort_keys=True))
if __name__=="__main__":main()

