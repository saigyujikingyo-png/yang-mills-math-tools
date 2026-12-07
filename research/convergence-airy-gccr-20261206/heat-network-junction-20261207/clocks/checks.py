#!/usr/bin/env python3
"""CL1--CL3 deterministic diagnostics; not a production Wilson/HW sampler."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import json
import random
import mpmath as mp

mp.mp.dps = 100
rng = random.Random(20261207)

def spectral(t, theta):
    vals = []
    for d in range(1, 181):
        ch = mp.mpf(d) if theta == 0 else ((-1)**(d-1)*mp.mpf(d) if theta == mp.pi else mp.sin(d*theta)/mp.sin(theta))
        vals.append(d*ch*mp.exp(-(d*d-1)*t/2))
    return mp.fsum(vals)

def poisson(t, theta):
    c = mp.sqrt(mp.pi/2)*mp.exp(t/2)*t**(-mp.mpf(3)/2)
    if theta == 0:
        return c*(1+2*mp.fsum((1-4*mp.pi**2*k*k/t)*mp.exp(-2*mp.pi**2*k*k/t) for k in range(1, 15)))
    if theta == mp.pi:
        return 2*c*mp.fsum(((2*k+1)**2*mp.pi**2/t-1)*mp.exp(-(2*k+1)**2*mp.pi**2/(2*t)) for k in range(15))
    return c/mp.sin(theta)*mp.fsum((theta+2*mp.pi*k)*mp.exp(-(theta+2*mp.pi*k)**2/(2*t)) for k in range(-15,16))

out = {"seed":20261207,"precision_decimal":mp.mp.dps,"scope":"exact algebra plus high-precision diagnostics; no interval certificate, HW sampling, or Wilson MC"}

# Full conditional clock algebra, with non-Wilson finite-support test laws.
posterior_checks = 0
for _ in range(256):
    nums = [rng.randrange(1,30) for i in range(5)]
    prob = [F(x,sum(nums)) for x in nums]
    bs = [F(rng.randrange(1,100),100) for i in range(5)]
    m = sum(p*b for p,b in zip(prob,bs))
    plus = [p*(1+b)/(1+m) for p,b in zip(prob,bs)]
    minus = [p*(1-b)/(1-m) for p,b in zip(prob,bs)]
    assert sum(plus)==sum(minus)==1
    assert sum(p*b for p,b in zip(plus,bs))>=m
    tv = sum(abs(p-q) for p,q in zip(plus,minus))/2
    assert tv==sum(p*abs(b-m) for p,b in zip(prob,bs))/(1-m*m)
    # Arbitrary designated long set whose B is at most R.
    rr = F(rng.randrange(20,90),100)
    event = sum(p for p,b in zip(plus,bs) if b<=rr)
    assert event <= (1-m)/(1-rr)
    posterior_checks += 1
out["CL1_exact_posterior_cases"]=posterior_checks

# An explicitly correlated bad-face law with local-stochastic rate p.
# The all-bad probability p^n ensures every specified subset bound.
subset_cases = 0
for n in range(1,9):
    p,u = F(1,7),F(1,11)
    pb = p**n
    for r in range(n+1):
        actual = pb + (1-pb)*u**r if r else F(1)
        assert actual <= min(F(1),(p+u)**r)
        subset_cases += 1
out["CL1_correlated_subset_cases"]=subset_cases

# Exhaustively verify rooted connected-set count on small random graphs.
connected_counts=0
for n in range(2,9):
    for rep in range(4):
        adj=[set() for _ in range(n)]
        for i,j in combinations(range(n),2):
            if rng.random()<0.38:
                adj[i].add(j);adj[j].add(i)
        d=max(1,max(map(len,adj)))
        for root in range(n):
            for k in range(1,n+1):
                num=0
                for tail in combinations([x for x in range(n) if x!=root],k-1):
                    subset={root,*tail};seen={root};stack=[root]
                    while stack:
                        x=stack.pop()
                        for y in adj[x]&subset-seen:
                            seen.add(y);stack.append(y)
                    num+=seen==subset
                assert num<=(4*d)**(k-1)
                connected_counts+=1
out["CL1_connected_set_counts"]=connected_counts

errors=[]; endpoint_rows=[];kernel_cases=0
for ts in ['0.05','0.1','0.2','0.4','0.8','1']:
    t=mp.mpf(ts)
    h0,hpi=poisson(t,0),poisson(t,mp.pi)
    rr=(h0-hpi)/(h0+hpi)
    exact1mr=2*hpi/(h0+hpi)
    lower=2*mp.exp(-mp.pi**2/(2*t))
    assert exact1mr >= lower
    endpoint_rows.append({"t":ts,"one_minus_R":mp.nstr(exact1mr,18),"lower":mp.nstr(lower,18)})
    prev=None
    for j in range(17):
        theta=mp.pi*j/16
        a,b=poisson(t,theta),spectral(t,theta)
        err=abs(a-b)/max(abs(a),mp.mpf('1e-90'))
        errors.append(err);kernel_cases+=1
        assert err<mp.mpf('1e-45')
        if prev is not None: assert a<prev
        prev=a
    for j in range(9):
        theta=mp.pi*j/16
        a,b=poisson(t,theta),poisson(t,mp.pi-theta)
        assert (a-b)/(a+b)<=rr+mp.mpf('1e-90')
out["CL2_spectral_Poisson_cases"]=kernel_cases
out["CL2_max_relative_difference"]=mp.nstr(max(errors),8)
out["CL2_antipodal_rows"]=endpoint_rows
assert F(5,6)/4==2*(1-F(5,6))-F(1,8)==F(5,24)
assert F(8,9)/4==2*(1-F(8,9))==F(2,9)
b=mp.mpf(11)/(3*mp.pi**2)
out["CL1_k50_scaling_margin"]=float(50*2*b/9-4)
out["CL2_k64_scaling_margin"]=float(64*5*b/24-4)
out["CL2_small_clock_all_faces_margin"]=float(20*b-4)
assert min(out[x] for x in ['CL1_k50_scaling_margin','CL2_k64_scaling_margin','CL2_small_clock_all_faces_margin'])>0

# Genuine heat factors with a finite positive mixing law, NOT nu_beta.
clock_rows=[]
for theta in [mp.mpf('0.2'),mp.mpf('0.7'),mp.pi/2]:
    times=list(map(mp.mpf,['0.25','0.7','1.3']))
    prior=list(map(mp.mpf,['0.2','0.3','0.5']))
    hp=[poisson(t,theta) for t in times]
    hm=[poisson(t,mp.pi-theta) for t in times]
    fp=mp.fsum(p*h for p,h in zip(prior,hp));fm=mp.fsum(p*h for p,h in zip(prior,hm))
    even=[p*(a+c)/(fp+fm) for p,a,c in zip(prior,hp,hm)]
    bias=[(a-c)/(a+c) for a,c in zip(hp,hm)]
    mm=(fp-fm)/(fp+fm)
    aff=mp.fsum(p*mp.sqrt(a*c) for p,a,c in zip(prior,hp,hm))/mp.sqrt(fp*fm)
    aff2=mp.fsum(p*mp.sqrt(1-x*x) for p,x in zip(even,bias))/mp.sqrt(1-mm*mm)
    var=mp.fsum(p*(x-mm)**2 for p,x in zip(even,bias))
    assert abs(aff-aff2)<mp.mpf('1e-85')
    assert mp.sqrt((1-mm)/(1+mm))<=aff+mp.mpf('1e-85')
    assert aff<=1-var/(2*mp.sqrt(1-mm*mm))+mp.mpf('1e-85')
    err0=(1-mm)/2;err1=mp.fsum(p*(1-x)/2 for p,x in zip(even,bias))
    assert abs(err0-err1)<mp.mpf('1e-85')
    clock_rows.append({"theta":mp.nstr(theta,12),"affinity":mp.nstr(aff,18),"extra_fair_KL":mp.nstr(-mp.log(aff),18),"MAP_error_unchanged":mp.nstr(err0,18)})
assert mp.mpf(clock_rows[0]['affinity'])<1
out["CL3_positive_heat_mixture_rows"]=clock_rows

# Direct finite joint-source sewing identity with two flipped face kernels.
joint_cases=0
for _ in range(64):
    weights=[F(rng.randrange(1,20),10) for i in range(4)]
    fs=[]
    for x in range(4):
        fs.append([[[F(rng.randrange(1,20),10) for t in range(3)] for s in range(2)] for p in range(2)])
    nu=[F(1,6),F(1,3),F(1,2)]
    z=[sum(weights[x]*mp.fprod(float(sum(nu[t]*fs[x][p][s][t] for t in range(3))) for p in range(2)) for x in range(4)) for s in range(2)]
    direct=mp.mpf('0');sewn=mp.mpf('0')
    for x in range(4):
        f=[[sum(nu[t]*fs[x][p][s][t] for t in range(3)) for s in range(2)] for p in range(2)]
        bridge=float(weights[x])*mp.sqrt(mp.fprod(float(f[p][0]*f[p][1]) for p in range(2))/mp.fprod(z))
        aa=mp.fprod(mp.fsum(float(nu[t])*mp.sqrt(float(fs[x][p][0][t]*fs[x][p][1][t])) for t in range(3))/mp.sqrt(float(f[p][0]*f[p][1])) for p in range(2))
        sewn+=bridge*aa
        for ts in product(range(3),repeat=2):
            direct+=float(weights[x])*mp.fprod(float(nu[t]) for t in ts)*mp.sqrt(mp.fprod(float(fs[x][p][0][ts[p]]*fs[x][p][1][ts[p]]) for p in range(2))/mp.fprod(z))
    assert abs(direct-sewn)<mp.mpf('2e-15')
    joint_cases+=1
out["CL3_common_source_sewing_cases"]=joint_cases
out["result"]="PASS"
Path(__file__).with_name('CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
