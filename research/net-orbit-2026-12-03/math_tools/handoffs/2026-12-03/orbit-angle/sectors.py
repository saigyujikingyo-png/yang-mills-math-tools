"""Cubic little orbits, a convex charge budget and diagonal certificates."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, permutations
from math import prod, factorial
from pathlib import Path
import sys, json

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[3]))
from scalar.mixed_paired_fractional_scale import Interval as I

# Units 1/1000. Index zero is never charged.
COST={6:{0:0,6:329,8:371,12:427,24:511,48:583},
      12:{0:0,6:170,8:196,12:232,24:290,48:343}}

def mult(k,n=6):
    # Physical sign reversals still double self-opposite NONZERO aliases.
    a=Counter(min(v%n,(-v)%n) for v in k)
    if a[0]==3:return 0
    return (2**(3-a[0]))*6//prod(factorial(m) for m in a.values())

def full(L,h):
    assert L%h==0 and h%2==0
    n=L//h
    seen=set()
    counts=Counter()
    minima={}
    for k in product(range(L),repeat=3):
        if k in seen:continue
        orbit={tuple(i*d%L for i,d in zip(a,s)) for a in permutations(k)
               for s in product([-1,1],repeat=3)}
        seen.update(orbit)
        m=mult(k,n)
        assert len(orbit)>=m
        counts[m]+=len(orbit)
        key=tuple(sorted(min(j%n,-j%n) for j in k))
        minima[key]=min(minima.get(key,49),len(orbit))
    assert len(seen)==L**3 and counts[0]==h**3
    assert all(m==mult(k,n) for k,m in minima.items() if sum(k))
    return dict(L=L,step=h,true_counts=dict(sorted(counts.items())),
                coarse_classes=len(minima),min_lift_333=minima.get((3,3,3)))

def loss(c,b,k,a):
    z=c/(1-c-a)/k
    return 2*(1+k*z.power(b)).ln()/b-(1+k*z*z).ln()

def convex(m):
    c=I('.03158' if m==6 else '.032217')
    sb=[(I(4)/3,I(4)/3)] if m==6 else [
        (I('1.13636')+I(i)/10000000,I('1.13636')+I(i+1)/10000000) for i in range(100)]
    cap=I(max(COST[m].values()))/1000
    R=c/(1-c-cap)
    hess=[]
    margins={k:[] for k in COST[m] if k}
    for lo,hi in sb:
        b=I(lo.low,hi.high)
        s=R.power(b)
        hess.append(((b-1-s)*R.power(b-2)/((1+s)*(1+s))).low)
        for k,v in COST[m].items():
            if k:margins[k].append((loss(c,b,1,I(0))-loss(c,b,k,I(v)/1000)).low)
    assert min(hess)>1 and all(min(row)>0 for row in margins.values())
    # Check the failure of raising every separate slope one more 0.001.
    b=sb[0][0]
    for k,v in COST[m].items():
        if k:assert (loss(c,b,k,I(v+1)/1000)-loss(c,b,1,I(0))).low>0
    return dict(m=m,b_pieces=len(sb),coeff_per_mille=COST[m],
                curvature_floor_1e8=int(min(hess)*10**8),
                log_slack_floor_1e10={k:int(min(row)*10**10) for k,row in margins.items()},
                next_per_mille_fails=True)

def rational_orbits(m):
    # Orbit law on Z6^3. Cosines are half-integers. Use symmetry to get exact rows.
    group=list(product(range(6),repeat=3))
    c=[2,1,-1,-2,-1,1]
    typ=[mult(k) for k in group]
    def col(g):
        return sum(COST[m][i]*c[sum(a*b for a,b in zip(k,g))%6] for k,i in zip(group,typ))
    z={k:col(k) for k in set(tuple(sorted(min(x,6-x) for x in g)) for g in group)}
    first=[z[tuple(sorted(min(x,6-x) for x in g))] for g in group]
    assert sum(first)==0
    assert all(sum(v*c[sum(a*b for a,b in zip(k,g))%6] for v,g in zip(first,group))
               ==4*len(group)*COST[m][i] for k,i in zip(group,typ))
    # For H=1+t*delta_0, a positive off-diagonal leads to an explicit violation
    # of the naive signed formula on a positive, nearly concentrated orbit.
    top=max(first[1:])
    assert top>0
    idx=first.index(top,1)
    diag=first[0]
    t=1+diag//top
    assert t*top>diag
    # Safe cap. All scaled entries in this block share denominator 432000.
    a=COST[m][6]*2*len(group)
    excess=[v-(a if i==0 else 0)+2*COST[m][6] for i,v in enumerate(first)]
    assert sum(excess)==0
    clipped=0
    for height in [1,2,3,10,t,t*t]:
        h=[1+height]+[1]*(len(group)-1)
        av=F(sum(h),len(group))
        tau=min(F(1),a*av/(height*max(excess)))
        if tau<1:clipped+=1
        s=[(a*(x-av)+tau*height*v)/x for x,v in zip(h,excess)]
        assert max(s)<=a and sum(x*y for x,y in zip(s,h))==0
    assert clipped>0
    return dict(m=m,aliases=dict(sorted(Counter(typ).items())),
                denominator=2*len(group)*1000,positive_offdiag=top,
                positive_location=group[idx],diagonal=diag,spike=t,
                uncapped_negative_diagonal=diag-t*top,cap_active=clipped,
                grouped_kernel={''.join(map(str,g)):z[g] for g in sorted(z)})

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(json.dumps(dict(lifts=[full(12,2),full(24,4),full(16,2),full(20,4)],
                          screens=[convex(m) for m in COST],
                          signed=[rational_orbits(m) for m in COST]),indent=2))
