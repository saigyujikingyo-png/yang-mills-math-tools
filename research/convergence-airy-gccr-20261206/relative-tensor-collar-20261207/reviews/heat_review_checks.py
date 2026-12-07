#!/usr/bin/env python3
"""Independent ETD17 R6--R9 scoped checks; ZERO new cycles.

Not the unavailable ETD17 original checker. No HW-density sampling, no 4D MC,
no finite Fourier sum represented as a whole-tail proof. All assertions exact.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod
import hashlib, json, random
from pathlib import Path

assert __debug__, 'Run with assertions, not -O'
rng=random.Random(2026120717)
result={'review_baseline':'aa1ab7f2ee49fe6f4ecc0a6d21b187b2bb4f745b',
        'cycles_added':0,'original_etd17_checker_replayed':False,
        'scope':'new exact algebra/constants checks; no HW sampling, physical MC, or Lean'}

def expiv(x,N=64):
    x=F(x); t=F(1); s=t
    for k in range(1,N):
        t*=x/k; s+=t
    nxt=t*x/N; rat=x/(N+1)
    assert 0<=rat<1
    return s,s+nxt/(1-rat)

def besseli(n,x,N=80):
    x=F(x); t=(x/2)**n/factorial(n); s=t
    for k in range(1,N):
        t*=x*x/(4*k*(k+n)); s+=t
    nxt=t*x*x/(4*N*(N+n)); rat=x*x/(4*(N+1)*(N+n+1))
    assert 0<=rat<1
    return s,s+nxt/(1-rat)

# R7: independent rational controls of the displayed analytic constants.
elo,ehi=expiv(1)
assert elo>F(8,3) and ehi<F(11,4)
assert F(11,4)**2<8                 # log8>2
assert F(289,32)+2-32<F(-20)
assert 4*17**3*F(3,8)**20<1
for j in range(1,513):
    assert (j+1)**2<=4**j
assert F(1,8)/(1-F(1,8))==F(1,7)
for num in range(13,1301):
    beta=F(num,13)
    m=(16*beta.numerator+beta.denominator-1)//beta.denominator
    assert 16*beta<=m<=17*beta
    assert sum(d*d for d in range(1,m+1))<=m**3
    assert m*m/(32*beta)+2*beta-2*m<=-20*beta
for beta in [F(1),F(2),F(4),F(8)]:
    m=16*int(beta)
    for n in [m,m+1,m+7]:
        a=besseli(n+1,beta); b=besseli(n,beta)
        assert a[1]/b[0] <= beta/(2*(n+1))
        assert beta/(2*(n+1))<F(1,32)
scale_lower=F(20*11,3)/F(22,7)**2-4
assert scale_lower>3
result['R7']={'geometric_terms':512,'ceil_scale_cases':1288,
              'positive_series_order_bounds':12,
              'scaling_exponent_rational_lower':str(scale_lower),
              'delta_at_beta1_rational_upper':str(4*17**3*F(3,8)**20)}

# MR3 compatibility: fixed-prefix inverse coefficient of the untruncated beta=2 Wilson.
# I1(2)<8; e^( (512^2-1)/64 ) > (8/3)^4095.
assert besseli(1,F(2))[1]<8
inverse_lower=F(8,3)**4095 / (8*512**512)
assert inverse_lower>10**300
result['MR3']={'beta':2,'unit_S3_heat_time':'1/32','representation_dimension':512,
               'untruncated_inverse_heat_coefficient_lower':'10^300',
               'interpretation':'no fixed finite-measure prefix for original f; truncated fG remains valid'}

# R8: arbitrary nonuniform positive field/source masses, independent retention per class.
c=F(1,4)
for _ in range(256):
    aa=[F(rng.randint(1,20),7) for j in range(8)]
    bb=[F(rng.randint(1,20),9) for j in range(8)]
    ww=[F(rng.randint(1,10**5),11) for j in range(8)]
    r0=[F(rng.randint(5,10),10) for j in range(8)]
    r1=[F(rng.randint(5,10),10) for j in range(8)]
    mu0=[w*a*a for w,a in zip(ww,aa)]
    mu1=[w*b*b for w,b in zip(ww,bb)]
    mg0=[v*r*r for v,r in zip(mu0,r0)]
    mg1=[v*r*r for v,r in zip(mu1,r1)]
    z0,z1,zg0,zg1=map(sum,[mu0,mu1,mg0,mg1])
    a0,a1=zg0/z0,zg1/z1
    assert c<=a0<=1 and c<=a1<=1
    assert c<=a1/a0<=1/c
    B=sum(w*a*b for w,a,b in zip(ww,aa,bb))
    BG=sum(w*a*b*x*y for w,a,b,x,y in zip(ww,aa,bb,r0,r1))
    assert c*B<=BG<=B
    Ap2=B*B/(z0*z1); ApG2=BG*BG/(zg0*zg1)
    assert c*c*Ap2<=ApG2<=Ap2/(c*c)
    Ac=2*B/(z0+z1); AcG=2*BG/(zg0+zg1)
    assert c*Ac<=AcG<=Ac/c
    for mu,mg,z,zg in [(mu0,mg0,z0,zg0),(mu1,mg1,z1,zg1)]:
        tv=sum(abs(v/z-u/zg) for v,u in zip(mu,mg))/2
        assert tv<=1-zg/z<=1-c
result['R8']={'exact_nonuniform_source_retention_affinity_TV_cases':256,
              'affinity_conventions':['unnormalized B: [cB,B]',
                                     'normalized probability: [cA,A/c]',
                                     'common mass: [cA,A/c]']}

# R9: exact counterexample to carrying arbitrary private sources into closed circuits.
K=4; theta=[F(1,4)]*K; eps=F(1,2)
sigmas=list(product([-1,1],repeat=K))
z=[]
for m in [0,1]:
    value=sum((1+eps*sig[0]*sig[3])*
              prod(1+theta[i]*sig[i]*sig[(i+1)%K]*(-1)**(m*(i==K-1))
                   for i in range(K)) for sig in sigmas)/2**K
    L=prod(theta[:-1])
    assert value==1+eps*L+(-1)**m*theta[-1]*(L+eps)
    z.append(value)
bsource=(z[0]-z[1])/(z[0]+z[1]); bare=prod(theta)
assert bsource==F(11,86) and bare==F(1,256)
assert bsource>8*bare # persists even if a rooted/oriented cycle bound counts eight copies
result['R9_source_counterexample']={'cycle_length':4,'edge_biases':['1/4']*4,
      'positive_source':'1+(1/2)sigma0*sigma3',
      'source_bias':str(bsource),'closed_cycle_weight':str(bare),
      'global_center_neutral':True,'per_vertex_center_even':False}

# General source + two-label Fourier repair, retaining signed pair biases.
for _ in range(32):
    edges=[(0,1),(1,2),(2,3),(3,0),(0,2)]
    types=[(rng.randrange(2),rng.randrange(2)) for e in edges]
    theta=[F(rng.randint(-8,8),10) for e in edges]
    labels=list(product([0,1],repeat=2))
    W={(sig,a):F(rng.randint(1,1000),19) for sig in sigmas for a in labels}
    memo={}
    def walsh(A,r):
        key=(tuple(sorted(A)),r)
        if key not in memo:
            memo[key]=sum(W[sig,a]*prod(sig[v] for v in A)*(-1)**sum(x*y for x,y in zip(a,r))
                          for sig in sigmas for a in labels)/64
        return memo[key]
    for r0 in labels:
        direct=sum(W[sig,a]*(-1)**sum(x*y for x,y in zip(a,r0))*
                   prod(1+theta[i]*sig[u]*sig[v]*(-1)**sum(x*y for x,y in zip(a,types[i]))
                        for i,(u,v) in enumerate(edges))
                   for sig in sigmas for a in labels)/64
        expanded=F(0)
        for mask in product([0,1],repeat=len(edges)):
            degree=[0]*K; typ=[0,0]; factor=F(1)
            for i,used in enumerate(mask):
                if used:
                    u,v=edges[i]; degree[u]^=1; degree[v]^=1
                    typ[0]^=types[i][0];typ[1]^=types[i][1]
                    factor*=theta[i]
            A={i for i,d in enumerate(degree) if d}
            r=(typ[0]^r0[0],typ[1]^r0[1])
            expanded+=walsh(A,r)*factor
        assert direct==expanded
result['R9_source_repair']={'exact_two_label_Walsh_cases':128,
                            'arbitrary_positive_sources':True,'signed_pair_biases':True}

# R9 sign-resolved posterior moment identity. Finite positive clock analogs only.
for _ in range(256):
    weights=[F(rng.randint(1,100)) for j in range(7)]
    p=[w/sum(weights) for w in weights]
    B=[F(rng.randint(0,9),10) for j in range(7)]
    moments=[sum(w*b**k for w,b in zip(p,B)) for k in range(6)]
    m=moments[1];m2=moments[2]
    assert m*m<=m2<=m<1
    means={}
    for sign in [-1,1]:
        posterior=[w*(1+sign*b)/(1+sign*m) for w,b in zip(p,B)]
        assert sum(posterior)==1
        for k in range(5):
            lhs=sum(w*b**k for w,b in zip(posterior,B))
            rhs=(moments[k]+sign*moments[k+1])/(1+sign*m)
            assert lhs==rhs
            if k==1:means[sign]=lhs
    assert means[-1]<=m<=means[1]<=2*m/(1+m)
result['R9_clock_posterior']={'exact_finite_positive_clock_analogs':256,
                            'actual_HW_clock_sampling':False}
result['status']='PASS: R6--R8 constants/controls; R9 arbitrary-source shortcut REFUTED and exact repair checked'
print(json.dumps(result,indent=2,sort_keys=True))
