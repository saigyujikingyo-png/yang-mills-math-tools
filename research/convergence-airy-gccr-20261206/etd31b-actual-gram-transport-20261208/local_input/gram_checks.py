#!/usr/bin/env python3
"""Actual four-private-link star geometry and endpoint response checks."""
import itertools
import json
from pathlib import Path
import numpy as np
from scipy.special import ive
from local_checks import unit, mul, inv, plaq_links

RNG = np.random.default_rng(2026120832)


def A(h):
    return 0. if h == 0 else float(ive(2, h)/ive(1, h))


def star_private(x, dims, d=2, transverse=(0, 1)):
    result = []
    for mu in transverse:
        for sign in [1, -1]:
            y = list(x); y[mu] = (y[mu]+sign) % dims[mu]
            result.append((tuple(y), d))
    return result


def geometry():
    out = []
    for dims in [(4,)*4, (5, 6, 7, 8), (8,)*4, (9, 10, 11, 12)]:
        xs = list(itertools.product(*(range(0, 4*(d//4), 4) for d in dims)))
        owners = {e: j for j, x in enumerate(xs) for e in star_private(x, dims)}
        assert len(owners) == 4*len(xs)
        degree = {e: 0 for e in owners}
        count = 0
        for x in itertools.product(*(range(d) for d in dims)):
            for mu in range(4):
                for nu in range(mu+1, 4):
                    links = [(y, d) for y, d, _ in plaq_links(x, mu, nu, dims)]
                    hit = [e for e in links if e in owners]
                    assert len(hit) <= 1
                    for e in hit: degree[e] += 1
                    count += 1
        assert set(degree.values()) == {6}
        for j, x in enumerate(xs):
            assert (x, 2) not in owners
            for mu in [0, 1, 3]:
                for sign in [1, -1]:
                    base = list(x)
                    if sign < 0: base[mu] = (base[mu]-1) % dims[mu]
                    links = [(y, d) for y, d, _ in plaq_links(tuple(base), min(mu, 2), max(mu, 2), dims)]
                    hit = [owners[e] for e in links if e in owners]
                    assert hit == ([j] if mu in [0, 1] else [])
        out.append(dict(dims=dims, selected_stars=len(xs), private_links=len(owners), faces_checked=count))
    return out


def factorization():
    dims = (4,)*4
    sites = list(itertools.product(range(4), repeat=4))
    links = {(x,d):q for (x,d),q in zip(itertools.product(sites,range(4)),unit(4*len(sites)))}
    priv = star_private((0,0,0,0),dims)
    factors = [[] for _ in priv]
    for x in sites:
        for mu in range(4):
            for nu in range(mu+1,4):
                p=plaq_links(x,mu,nu,dims)
                keys={(y,d) for y,d,_ in p}
                for j,e in enumerate(priv):
                    if e in keys: factors[j].append((p,RNG.choice([-1,1])*RNG.uniform(0.,9.)))
    def factor(j,q):
        total=0.
        for p,c in factors[j]:
            v=np.array([1.,0.,0.,0.])
            for y,d,ii in p:
                u=q if (y,d)==priv[j] else links[(y,d)]
                v=mul(v,inv(u) if ii else u)
            total+=c*v[0]
        return total
    err=0.
    norms=[]
    for j in range(4):
        h=np.array([factor(j,e) for e in np.eye(4)])
        assert len(factors[j])==6 and np.linalg.norm(h)<=54+1e-12
        norms.append(float(np.linalg.norm(h)))
        for q in unit(100): err=max(err,abs(factor(j,q)-h@q))
    assert err<1e-11
    return dict(private_factors=4, cases=400, max_original_action_linearity_error=err, staple_norms=norms)


def main():
    affine_ratio = 0.
    for _ in range(5000):
        h = 10**RNG.uniform(-5, 4)
        aa = A(h)
        a = aa/h
        b = float(ive(3,h)/ive(1,h))
        t = float(RNG.choice([-1.,1.])) if RNG.random()<.3 else RNG.uniform(-1,1)
        c = 1. if RNG.random()<.5 else RNG.uniform(0,1)
        m1 = 1-c*aa*t
        m2 = 1-2*c*aa*t+c*c*(a+b*t*t)
        affine_ratio = max(affine_ratio,m2/m1**2)
        assert m2 <= 2*m1*m1+2e-12
    # Analytic second moments for independent vMF pairs, different centers.
    pair_ratio = 0.
    for _ in range(2000):
        hs = 10**RNG.uniform(-4,4,size=2)
        ns = unit(2)
        if RNG.random()<.3: ns[1]=ns[0]
        means=[]; cov=[]
        for h,n in zip(hs,ns):
            aa=A(h); a=aa/h; b=float(ive(3,h)/ive(1,h))
            means.append(aa*n); cov.append(a*np.eye(4)+b*np.outer(n,n))
        dot=means[0]@means[1]
        m1=1-dot
        m2=1-2*dot+np.trace(cov[0]@cov[1])
        pair_ratio=max(pair_ratio,m2/m1**2)
        assert m2<=4*m1*m1+2e-12
    max_violation=0.
    smallest_slack=float('inf')
    for _ in range(6000):
        beta=10**RNG.uniform(-4,4)
        v=unit(6)
        if RNG.random()<.5:
            v=v[0]+10**RNG.uniform(-6,-.3)*RNG.normal(size=(6,4))
            v/=np.linalg.norm(v,axis=1)[:,None]
        H=beta*v.sum(axis=0)
        h=np.linalg.norm(H)
        VT=v[2:].sum(axis=0)
        DT=sum(1-v[i]@v[j] for i in range(2,6) for j in range(i+1,6))
        response=4*A(6*beta)-(A(h)/h*(H@VT) if h else 0.)
        lower=A(6*beta)*DT/4
        smallest_slack=min(smallest_slack,response-lower)
        max_violation=max(max_violation,lower-response)
        assert response>=lower-3e-12 and -3e-12<=response<=8+3e-12
    first_moment_slack=float('inf')
    for _ in range(1000):
        beta=10**RNG.uniform(-3,3)
        concentrations=6*beta*RNG.random(4)
        centers=unit(4)
        means=np.array([A(h)*c for h,c in zip(concentrations,centers)])
        expected_DT=sum(1-means[i]@means[j] for i in range(4) for j in range(i+1,4))
        lower=6*(1-A(6*beta)**2)
        first_moment_slack=min(first_moment_slack,expected_DT-lower)
        assert expected_DT>=lower-1e-12
    asymptotic=[]
    for beta in [1.,10.,100.,1000.,10000.]:
        aa=A(6*beta); m=1.5*aa*(1-aa*aa)
        asymptotic.append(dict(beta=beta,m_beta=m,beta_times_m=beta*m,
                               pre_logconcavity_probability_lower=m/32,
                               final_analytic_probability_lower=1/16))
    assert abs(asymptotic[-1]['beta_times_m']-.75)<1e-4
    result=dict(status='PASS',seed=2026120832,
                scope='Actual conditional action and pointwise response algebra; no Gibbs sampling',
                geometry=geometry(),actual_conditional_action=factorization(),
                response_cases=6000,max_lower_bound_violation=max_violation,
                nonnegative_affine_moment_cases=5000,max_affine_moment_ratio=affine_ratio,
                independent_pair_moment_cases=2000,max_pair_moment_ratio=pair_ratio,
                smallest_response_slack=smallest_slack,conditional_first_moment_cases=1000,
                smallest_DT_mean_slack=first_moment_slack,asymptotic=asymptotic)
    Path(__file__).with_name('gram_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__': main()
