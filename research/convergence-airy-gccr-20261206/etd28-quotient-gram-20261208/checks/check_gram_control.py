#!/usr/bin/env python3
"""Floating diagnostics for the ETD28 local Gram controls; no Gibbs sampling."""
import json
from pathlib import Path

import numpy as np
from scipy.special import ive


def log_f0(x):
    x = np.asarray(x)
    return np.where(x < 1e-5, x*x/8 - x**4/384,
                    x + np.log(2*ive(1, np.maximum(x, 1e-300))/np.maximum(x, 1e-300)))


def bessel_a(x):
    x = np.asarray(x)
    return np.where(x < 1e-5, x/4-x**3/96,
                    ive(2, np.maximum(x, 1e-300))/ive(1, np.maximum(x, 1e-300)))


def star(v, beta, lam):
    p, q = v[:2].sum(axis=0), v[2:].sum(axis=0)
    hvec = beta*p + lam*q
    h = np.linalg.norm(hvec)
    L = 2*beta+4*lam
    psi = float(log_f0(L)-log_f0(h))
    response = float(4*bessel_a(L)-(bessel_a(h)/h)*np.dot(hvec,q)) if h else float(4*bessel_a(L))
    d = sum(1-np.dot(v[i],v[j]) for i in range(6) for j in range(i+1,6))
    Q = (L-h)*(L+h)/(2*L)
    return psi, response, float(d), float(Q), float(L), float(h)


def main():
    rng=np.random.default_rng(280127)
    reports={"scope":"ordinary floating diagnostics; no interval certification or Wilson Gibbs samples"}
    n=20000
    v=rng.normal(size=(n,6,4)); v/=np.linalg.norm(v,axis=-1,keepdims=True)
    beta=np.exp(rng.uniform(-8,10,n)); lam=np.exp(rng.uniform(-8,10,n))
    count=0
    worst_lower=0.0
    worst_upper=0.0
    response_count=0
    largest_response_lower_violation=0.0
    largest_response_upper_violation=0.0
    for k in range(n):
        psi,R,D,Q,L,h=star(v[k],beta[k],lam[k])
        assert R>=-1e-9 and R<=min(8,8*D)+1e-8
        assert psi >= Q-1.5*np.log(L/h)-1e-8
        assert psi <= Q+(L-h)**2/(2*L)+1e-8
        if h>=L/2:
            lo,hi=-4*Q/L,8*Q*Q/(9*L)
            assert psi-Q>=lo-1e-8
            assert psi-Q<=hi+1e-8
            count+=1
            worst_lower=max(worst_lower,lo-(psi-Q))
            worst_upper=max(worst_upper,(psi-Q)-hi)
            hvec=beta[k]*v[k,:2].sum(axis=0)+lam[k]*v[k,2:].sum(axis=0)
            Qlam=.5*np.sum((v[k,2:]-hvec/L)**2)
            assert Qlam>=0 and Qlam<=Q/lam[k]+1e-8
            rlo=-6*Q/(L*lam[k])-32*Q*Q/(9*L*L)
            rhi=16*Q/(L*L)+8*Q*Q/(3*L*lam[k])
            err=R-Qlam
            assert err>=rlo-1e-8 and err<=rhi+1e-8
            response_count+=1
            largest_response_lower_violation=max(largest_response_lower_violation,rlo-err)
            largest_response_upper_violation=max(largest_response_upper_violation,err-rhi)
    reports["uniform_star_cases"]={"total":n,"h_ge_L_over_2":count,
        "largest_lower_violation":worst_lower,"largest_upper_violation":worst_upper}
    reports["response_reference_cases"]={"count":response_count,
        "largest_lower_violation":largest_response_lower_violation,
        "largest_upper_violation":largest_response_upper_violation}

    tangent=[]
    for c in (0.5,1.0,2.0):
        target_psi=2*c*c/3
        target_betaR=2*c*c/9
        target_betaD=4*c*c
        target_logratio=-8*c*c/3
        rows=[]
        for b in (100.0,1000.0,10000.0,100000.0):
            nvec=np.array([1.,0.,0.,0.])
            plus=np.array([np.sqrt(1-c*c/b),c/np.sqrt(b),0.,0.])
            minus=plus.copy(); minus[1]*=-1
            original=np.array([nvec,nvec,plus,plus,plus,plus])
            hybrid=np.array([nvec,nvec,plus,plus,minus,minus])
            psi,R,D,Q,L,h=star(original,b,b)
            psih,Rh,Dh,Qh,Lh,hh=star(hybrid,b,b)
            logratio=-2*(psih-psi)
            rows.append({"beta":b,"psi":psi,"beta_R":b*R,"beta_D":b*D,
                         "Q":Q,"log_hybrid_ratio":logratio,
                         "activation_lower_bound":1-np.exp(logratio)})
        last=rows[-1]
        assert abs(last["psi"]-target_psi)<2e-4
        assert abs(last["beta_R"]-target_betaR)<2e-4
        assert abs(last["beta_D"]-target_betaD)<2e-4
        assert abs(last["log_hybrid_ratio"]-target_logratio)<3e-4
        tangent.append({"c":c,"limits":{"psi":target_psi,"beta_R":target_betaR,
            "beta_D":target_betaD,"log_hybrid_ratio":target_logratio},"rows":rows})
    reports["abelian_shared_anchor_family"]=tangent

    # General tangent family at several t, including the lambda=0 endpoint.
    n_tangent=100
    largest_psi_error=largest_R_error=0.0
    for _ in range(n_tangent):
        x=rng.uniform(-1,1,size=(6,3))
        b=200000.0
        v=np.column_stack((np.sqrt(1-np.sum(x*x,axis=1)/b),x/np.sqrt(b)))
        for t in (0.0,0.1,0.5,1.0,2.0):
            alpha=np.array([1,1,t,t,t,t]); C=alpha.sum()
            center=np.sum(alpha[:,None]*x,axis=0)/C
            V=.5*np.sum(alpha[:,None]*(x-center)**2)
            derivative=.5*np.sum((x[2:]-center)**2)
            psi,R,D,Q,L,h=star(v,b,b*t)
            pe,re=abs(psi-V),abs(b*R-derivative)
            assert pe<8e-5 and re<8e-5
            largest_psi_error=max(largest_psi_error,pe)
            largest_R_error=max(largest_R_error,re)
    reports["general_tangent_cases"]={"count":n_tangent*5,
        "largest_psi_error":largest_psi_error,"largest_beta_R_error":largest_R_error}
    nvec=np.array([1.,0.,0.,0.])
    weak_v=np.array([nvec,nvec,-nvec,-nvec,-nvec,-nvec])
    weak_rows=[]
    for b in (100.,1000.,10000.,100000.):
        for lam in (0.,1/b):
            psi,R,D,Q,L,h=star(weak_v,b,lam)
            hvec=b*weak_v[:2].sum(axis=0)+lam*weak_v[2:].sum(axis=0)
            Qlam=.5*np.sum((weak_v[2:]-hvec/L)**2)
            weak_rows.append({"beta":b,"lambda":lam,"Q":Q,
                              "Q_lambda":Qlam,"beta_response_error":b*(R-Qlam)})
    assert abs(weak_rows[-1]["beta_response_error"]+6)<.001
    reports["weak_layer_scope_control"]=weak_rows
    reports["status"]="ALL CHECKS PASS"
    output=json.dumps(reports,indent=2,ensure_ascii=False)
    print(output)
    Path(__file__).with_name("gram_control_results.json").write_text(output+"\n")


if __name__=="__main__":
    main()
