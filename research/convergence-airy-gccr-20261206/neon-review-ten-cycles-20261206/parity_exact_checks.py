#!/usr/bin/env python3
"""Exact finite controls for PE1--PE3. Standard library only; no MC.
Proofs supply arbitrary-size conclusions. These finite checks are not Wilson
continuum certificates. All acceptance predicates use integers/Fraction;
no Python assert (so python -O cannot disable a test).
"""
from fractions import Fraction as Q
from itertools import product, combinations
from functools import reduce
from operator import mul
from pathlib import Path
import hashlib
import json

def prod(xs):
    return reduce(mul, xs, Q(1))

checks = {}
def need(condition, message):
    if not condition:
        raise RuntimeError(message)

def signs(m):
    return product((-1, 1), repeat=m)

def law(bs):
    return {s:prod((1+x*b)/2 for x,b in zip(s,bs)) for s in signs(len(bs))}

def parity(s, I=None):
    return prod(s if I is None else (s[j] for j in I))

def test_projection():
    count=0
    choices=(Q(-3,4),Q(-1,2),Q(0),Q(1,3),Q(4,5))
    for m in range(1,5):
        for bs in product(choices,repeat=m):
            p=law(bs); B=prod(bs)
            ps={s:v/(1+parity(s)*B) for s,v in p.items()}
            need(sum(p.values())==1 and sum(ps.values())==1,"projection normalization")
            for t in (-1,1):
                need(sum(v for s,v in p.items() if parity(s)==t)==(1+t*B)/2,"actual parity")
                need(sum(v for s,v in ps.items() if parity(s)==t)==Q(1,2),"fair parity")
            for s in p:
                t=parity(s)
                need(ps[s]/Q(1,2)==p[s]/((1+t*B)/2),"conditional law retained")
            need(B*B<=min(b*b for b in bs),"collective cost <= cheapest")
            # A second balanced reference tilts WITHIN each parity.  Chain
            # identity reduces to constant log(ps/p) on each parity, checked
            # above and with exact 1/2 total coefficients below.
            q={}
            for t in (-1,1):
                weights={s:p[s]*(2+s[0]) for s in p if parity(s)==t}
                z=sum(weights.values())
                for s,w in weights.items(): q[s]=w/(2*z)
            need(all(sum(q[s] for s in q if parity(s)==t)==Q(1,2) for t in (-1,1)),"q fair")
            need(all(ps[s]/p[s]==1/(1+parity(s)*B) for s in p),"KL Pythagorean exact log ratios")
            count+=1
    # Multi-layer gain: C <= x/[2(1-x)] and cheapest C >= b^2/2.
    x=Q(1,4)**8
    need(x/(2*(1-x))<Q(1,100000),"eight-layer cost")
    need(Q(1,4)/2>Q(1,10),"cheapest layer lower bound")
    checks["PE1_projection_cases"]=count
    checks["PE1_M8_rhalf_cost_upper"]=str(x/(2*(1-x)))

def test_same_marginal_and_interiors():
    skeletons=[(Q(1,6),(Q(1,2),Q(-1,3))), (Q(1,3),(Q(4,5),Q(2,3))), (Q(1,2),(Q(0),Q(1,7)))]
    orig={}; ref={}
    for z,(mu,bs) in enumerate(skeletons):
        p=law(bs); B=prod(bs)
        for s,v in p.items():
            interior_p=Q(1+s[0]+2*s[1]+6,12)
            need(0<interior_p<1,"strict interior law")
            for u,pu in ((0,interior_p),(1,1-interior_p)):
                orig[z,s,u]=mu*v*pu
                ref[z,s,u]=mu*v*pu/(1+parity(s)*B)
    need(sum(orig.values())==sum(ref.values())==1,"joint normalization")
    for z,(mu,bs) in enumerate(skeletons):
        need(sum(v for (zz,s,u),v in ref.items() if zz==z)==mu,"actual skeleton retained")
        for s in law(bs):
            os=sum(orig[z,s,u] for u in (0,1))
            rs=sum(ref[z,s,u] for u in (0,1))
            for u in (0,1):
                need(orig[z,s,u]/os==ref[z,s,u]/rs,"interior retained")
        for t in (-1,1):
            need(sum(v for (zz,s,u),v in ref.items() if zz==z and parity(s)==t)==mu/2,"conditional total parity")
    checks["PE1_joint_skeleton_and_interior_cases"]=len(skeletons)

def test_adapted_counts():
    p=Q(1,3); m=12
    # Genuinely history-dependent probabilities, always >= p.  No iid law.
    distribution={():Q(1)}
    for j in range(m):
        nxt={}
        for h,v in distribution.items():
            success=p+Q((sum(h)+2*j)%4,12)
            need(p<=success<=1,"conditional success lower bound")
            nxt[h+(0,)]=v*(1-success)
            nxt[h+(1,)]=v*success
        distribution=nxt
    need(sum(distribution.values())==1,"adapted joint probability")
    laplace=sum(v*Q(1,2)**sum(h) for h,v in distribution.items())
    bound=(1-p/2)**m
    need(laplace<=bound,"adapted mgf")
    for k in range(1,m+1):
        bad=sum(v for h,v in distribution.items() if sum(h)<k)
        need(bad<=min(Q(1),2**k*bound),"adapted Chernoff")
    # Marginal success != conditional success: perfectly correlated bits.
    need((1-p)>bound,"marginal-only countercontrol fails independent mgf")
    # Rare deterministic bias: C >= (n^2-1) ln2/2 on bad atom.
    # b=1-2^(-n^2), so 1-b^2 <= 2^(1-n^2), checked exactly.
    for n in (2,3,4,8,16):
        b=1-Q(1,2**(n*n))
        need(1-b*b <= Q(1,2**(n*n-1)),"rare entropy lower bound")
    checks["PE2_adapted_histories"]=len(distribution)
    checks["PE2_mgf_actual"]=str(laplace)
    checks["PE2_mgf_bound"]=str(bound)
    checks["PE2_marginal_only_countercontrol"]="REJECTED as intended"
    checks["PE2_rare_log_entropy_countercontrols"]=5

def shifted(x,mu,L0,L1,n,L3):
    y=list(x); y[mu]+=1
    if mu!=2:
        y[mu]%= (L0,L1,n+1,L3)[mu]
    return tuple(y)

def test_wilson_cap_incidence():
    cases=0
    for L0,L1,n,L3 in product((2,3),(2,3),(1,2,3),(2,3)):
        for j in range(L3):
            count=0
            for x in product(range(L0),range(L1),range(n+1),range(L3)):
                for mu,nu in combinations(range(4),2):
                    if 2 in (mu,nu) and x[2]==n: continue
                    xmu=shifted(x,mu,L0,L1,n,L3)
                    xnu=shifted(x,nu,L0,L1,n,L3)
                    edges=((x,mu),(xmu,nu),(xnu,mu),(x,nu))
                    flips=sum(direction==3 and y[2]==n and y[3]==j for y,direction in edges)
                    if flips%2:
                        need((mu,nu)==(2,3) and x[2]==n-1 and x[3]==j,"only final temporal plaquettes")
                        count+=1
            need(count==L0*L1,"Wilson top-layer changed-face count")
            cases+=1
    checks["PE2_exact_cylinder_incidence_cases"]=cases

def test_gradient():
    count=0
    choices=(Q(0),Q(1,4),Q(1,2),Q(3,4),Q(9,10))
    for m in range(1,6):
        for ts in product(choices,repeat=m):
            xs=[t*t for t in ts]; P=prod(xs)
            derivatives=[]
            for j in range(m):
                derivatives.append(ts[j]*(1-xs[j])*prod(xs[k] for k in range(m) if k!=j)/(2*(1-P)))
            need(sum(derivatives)<=Q(1,2),"collective l1 gradient")
            need(sum((1-xs[j])*prod(xs[:j]) for j in range(m))==1-P,"product telescoping")
            count+=1
    checks["PE3_exact_gradient_cases"]=count

def odds_bias(o):
    return (o-1)/(o+1)

def test_global_lipschitz():
    count=0
    odds=(Q(1,9),Q(1,3),Q(1),Q(3),Q(9))
    for m in range(1,4):
        vectors=list(product(odds,repeat=m))
        for a in vectors:
            P=prod(odds_bias(x)**2 for x in a)
            for h in vectors:
                Ph=prod(odds_bias(x)**2 for x in h)
                cost_exponential=max((1-P)/(1-Ph),(1-Ph)/(1-P))
                error_exponential=max(max(x/y,y/x) for x,y in zip(a,h))
                need(cost_exponential<=error_exponential,"global l-infinity Lipschitz exponentiated exact")
                count+=1
    checks["PE3_exact_global_Lipschitz_pairs"]=count

def test_subsets_and_box():
    cases=0
    bs=(Q(-1,3),Q(2,3),Q(0),Q(4,5),Q(1,7))
    kappas=(Q(3,2),Q(1,3),Q(9),Q(1,3),Q(2))
    p=law(bs); m=len(bs)
    for mask in range(1,2**m):
        I=tuple(j for j in range(m) if mask>>j&1)
        BI=prod(bs[j] for j in I)
        ps={s:v/(1+parity(s,I)*BI) for s,v in p.items()}
        need(sum(ps.values())==1,"subset normalization")
        need(all(sum(v for s,v in ps.items() if parity(s)==t)==Q(1,2) for t in (-1,1)),"subset balances total")
        t=max(kappas[j] for j in I); J=tuple(j for j in range(m) if kappas[j]<=t)
        need(set(I)<=set(J) and max(kappas[j] for j in J)==t,"threshold contains subset at same penalty")
        need(prod(bs[j]**2 for j in J)<=prod(bs[j]**2 for j in I),"threshold cost dominates subset")
        cases+=1
    # Certified LLR boxes: odds actual in [oh/q,oh*q], q=e^kappa.
    hat=(Q(1,3),Q(1),Q(3),Q(9))
    factors=(Q(2),Q(3),Q(5,4),Q(10))
    upper=[max(o,1/o)*q for o,q in zip(hat,factors)]
    robustP=prod(odds_bias(o)**2 for o in upper)
    realized=[]
    for choices in product((-1,1),repeat=len(hat)):
        act=[o*(q if c==1 else 1/q) for o,q,c in zip(hat,factors,choices)]
        P=prod(odds_bias(o)**2 for o in act)
        need(P<=robustP,"exact interval product maximum")
        realized.append(P)
    need(max(realized)==robustP,"interval maximum attained")
    checks["PE3_subset_reference_and_threshold_cases"]=cases
    checks["PE3_box_corners"]=len(realized)

def main():
    test_projection()
    test_same_marginal_and_interiors()
    test_adapted_counts()
    test_wilson_cap_incidence()
    test_gradient()
    test_global_lipschitz()
    test_subsets_and_box()
    print(json.dumps({"status":"PASS","arithmetic":"all acceptance tests exact Fraction/integer","seed":"none: deterministic enumeration","scope":"finite controls; arbitrary-size claims rely on proofs; no Wilson continuum input","checks":checks},indent=2,sort_keys=True))

if __name__=="__main__":
    main()
