#!/usr/bin/env python3
"""Exact finite/rational checks; diagnostics are separately labelled. No Wilson MC."""
from fractions import Fraction as F
from math import factorial
import json
import itertools
from pathlib import Path

ROOT=Path(__file__).resolve().parent
counts={}
def check(group,condition):
    assert condition, group
    counts[group]=counts.get(group,0)+1

# Q8 encoded as signed quaternion coordinate unit vectors.
G=[(s,k) for k in range(4) for s in (1,-1)]
idx={g:i for i,g in enumerate(G)}
def mul(a,b):
    s,i=a; t,j=b
    if i==0:return (s*t,j)
    if j==0:return (s*t,i)
    if i==j:return (-s*t,0)
    k=6-i-j
    return (s*t*(1 if (i,j) in ((1,2),(2,3),(3,1)) else -1),k)
def inv(a):return a if a[1]==0 else (-a[0],a[1])
def conv(a,b):
    return [sum(a[i]*b[idx[mul(inv(x),z)]] for i,x in enumerate(G))/8 for z in G]
def power(a,n):
    r=[F(8) if x==(1,0) else F(0) for x in G]
    for _ in range(n):r=conv(r,a)
    return r
K=[F(4) if x==(1,0) else F(1) if x==(-1,0) else F(1,2) for x in G]
Hu,Hs,Hv=power(K,1),power(K,2),power(K,1)
rho=[F(3,4)*x for x in power(K,3)]
Fv=conv(Hv,rho); Fur=conv(Hu,Fv); Ftot=conv(Hs,Fur)
for qi,q in enumerate(G):
    for vi,V in enumerate(G):
        # y=x V^-1; left/right order is tested on a nonabelian group.
        direct=sum(Hu[xi]*Hs[idx[mul(x,inv(mul(x,inv(V))))]]*
                   Fv[idx[mul(mul(x,inv(V)),q)]] for xi,x in enumerate(G))/8/Ftot[qi]
        formula=Hs[vi]*Fur[idx[mul(inv(V),q)]]/Ftot[qi]
        check('SC1_Q8_middle_disintegration',direct==formula)
    check('SC1_Q8_normalization',sum(Hs[vi]*Fur[idx[mul(inv(V),q)]] for vi,V in enumerate(G))/8==Ftot[qi])

# Retain a correlated pair q1=q, q2=q^-1 and a nonconstant original source.
# The mixture does NOT make physical q1,q2 independent.
weights=[F(i+1)*Ftot[i]*Ftot[idx[inv(q)]] for i,q in enumerate(G)]
den=sum(weights)
pv=[]
for vi,V in enumerate(G):
    p=sum(weights[i]*Hs[vi]*Fur[idx[mul(inv(V),q)]]/Ftot[i] for i,q in enumerate(G))/den
    pv.append(p)
check('SC1_original_source_mixture',sum(pv)/8==1)
check('SC1_original_source_mixture',pv!=Hs)

# Rational guards for infinite-image bounds and beta>=1 constants.
exp20_lower=sum(F(20)**n/factorial(n) for n in range(60))
check('SC2_exact_guards',exp20_lower>4*17**3*10000)
check('SC2_exact_guards',F(1)/(1-F(1,32))<F(17,16))
check('SC2_exact_guards',1152*F(3,2)*F(17,16)*F(10000,9999)<2000)
for z,c,bound in ((F(1,577),14,F(1,2)),(F(1,289),8,F(1))):
    check('SC2_exact_guards',c*z/(1-z)**2<bound)
check('SC2_exact_guards',F(22*11,30)>4)
check('SC2_exact_guards',F(72*11,30)>2)
check('SC3_exact_guards',F(11*11,30)>2)
# Exact product/union bound and survival comparison on finite controls.
for Knum in (1,2,5,38,100):
    p=F(1,10000); q=F(1,100000); Pnum=Knum*4
    check('SC2_product_survival',(1-Pnum*p)*(1-2*q)**Knum>=1-Pnum*p-2*Knum*q)
    check('SC2_product_survival',Pnum*p/(1-Pnum*p-2*Knum*q)>0)

# Common-bit identity and exact equivariance test on Q8 targets.
for q in (F(0),F(1,100),F(1,4),F(1,2)):
    joint={(a,b): ((1-q)/2 if a==b else q/2) for a in (-1,1) for b in (-1,1)}
    check('SC3_common_bit',sum(a*b*w for (a,b),w in joint.items())==1-2*q)
    check('SC3_common_bit',sum(a*w for (a,b),w in joint.items())==0)
for x in G:
    check('SC3_equivariant_trial',mul((-1,0),x)[0]==-x[0])

# Conditional fractional-likelihood product, with a genuinely shared latent q.
# Finite Z2 algebra control: H=[9/5,1/5], F=[7/5,3/5] are Haar densities.
Hs2=[F(9,5),F(1,5)]; Fr2=[F(7,5),F(3,5)]
norm=[sum(Hs2[v]*Fr2[v^q] for v in (0,1))/2 for q in (0,1)]
post=[[Hs2[v]*Fr2[v^q]/(2*norm[q]) for v in (0,1)] for q in (0,1)]
halflr=[F(1,3),F(3)]
mom=[sum(post[q][v]*halflr[v] for v in (0,1)) for q in (0,1)]
check('SC4_conditional_fractional_moment',mom==[F(5,11),F(15,17)])
for M in (1,2,3,4,6):
    for q in (0,1):
        exact_moment=F(0); loss=F(0)
        for vals in itertools.product((0,1),repeat=M):
            prob=F(1); factor=F(1)
            ratio=F(1)
            for v in vals:
                prob*=post[q][v]; factor*=halflr[v]; ratio*=Hs2[v]/Hs2[v^1]
            exact_moment+=prob*factor
            r=(ratio-1)/(ratio+1)
            loss+=prob*(1-abs(r))
        check('SC4_conditional_fractional_moment',exact_moment==mom[q]**M)
        check('SC4_conditional_fractional_moment',loss<=2*mom[q]**M)
    # Weight the same latent q by original source AND its M true normalizers.
    for W in ([F(1),F(1)],[F(100),F(1)],[F(1),F(100)]):
        w=[W[q]*norm[q]**M for q in (0,1)]; d=sum(w)
        mix=sum(w[q]*mom[q]**M for q in (0,1))/d
        check('SC4_actual_latent_mixture',mix<=max(mom)**M)
check('SC4_exact_guards',F(7,4)**4>8)
check('SC4_exact_guards',2*F(7,4)*128*F(17,16)*F(10000,9999)<512)

# Singular endpoint control: normalized residual measures may be atoms.
# No sup-density is used; direct posterior moment obeys geometric-mean supremum.
for weights in ([F(1),F(0)],[F(0),F(1)],[F(1,1000),F(999,1000)],[F(1,4),F(1,4)]):
    for q in (0,1):
        d=sum(Hs2[q^r]*weights[r] for r in (0,1))
        actual=sum(weights[r]*Hs2[q^r]*halflr[q^r] for r in (0,1))/d
        check('SC5_atomic_measure_moment',actual==F(3,5)*sum(weights)/d)
        check('SC5_atomic_measure_moment',actual<=F(3,5)/d)
check('SC5_exact_guards',10*F(1,145)/(1-F(1,145))**2<1)
check('SC5_exact_guards',64*F(110,49)*F(17,16)*F(10000,9999)<200)
exp7_lower=sum(F(7)**n/factorial(n) for n in range(32))
check('SC5_exact_guards',exp7_lower>1000)
check('SC5_exact_guards',F(9,16)-F(3,32)>0)
check('SC5_exact_guards',F(32,5**16)<F(1,4000000000))
# Direct rational stack-loss and survival inequality on heterogeneous contrasts.
for ratios in ((F(9),F(9)),(F(9),F(1,9)),(F(81),F(1,9),F(9)),(F(1,9),)):
    ratio=F(1); square_root_inverse=F(1)
    for z in ratios:
        ratio*=z
        square_root_inverse*=F(1,9) if z==81 else F(1,3) if z==9 else F(3)
    contrast=(ratio-1)/(ratio+1)
    check('SC5_loss_bound',1-abs(contrast)<=2*square_root_inverse)

report={'status':'EXACT-FINITE-CERTIFICATE (finite algebra and displayed rational guards only)',
        'claims':'Analytical SC proofs pay all SU(2) tails; Q8 tests are nonabelian algebra controls, not Wilson data.',
        'counts':counts,'total_assertions':sum(counts.values()),
        'rational_all_split_examples':{
            '4^4_R_upper':str(F(32,5**16)),
            '4^3x8_R_upper':str(F(32,5**32)),
            'm_beta_upper_beta_ge_1':'1/5 (strict)'}}
(ROOT/'CHECKS.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
print(json.dumps(report,indent=2,sort_keys=True))
