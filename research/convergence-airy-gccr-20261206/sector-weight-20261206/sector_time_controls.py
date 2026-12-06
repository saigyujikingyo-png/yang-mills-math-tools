"""Exact finite controls, not a computation of Wilson seam input bounds."""
from fractions import Fraction as F
from itertools import product
import json
import random

G=list(product((0,1),repeat=3))
zero=(0,0,0)
units=[(1,0,0),(0,1,0),(0,0,1)]

def char(e,k):
    return (-1)**(sum(a*b for a,b in zip(e,k))%2)

def trace(spec,t):
    return sum((x**t for x in spec),F(0))

def purity(spec,t):
    z=trace(spec,t)
    return trace(spec,2*t)/z**2

def seam_bounds(c):
    q=[(1-x)/2 for x in c]
    s=sum(q); amin=max(1-s,(1+sum(c))/8); amax=min(1-x for x in q)
    bs={}
    for e in G[1:]:
        inds=[i for i,x in enumerate(e) if x]
        bs[e]=min(min(q[i] for i in inds)/amin,
                  1-sum(c[i] for i in inds)/(4*amax))
    return amin,amax,bs,min((1-amin)/amin,sum(bs.values()))

def seam_interval_bounds(lower,upper):
    assert all(0<=lo<=hi<=1 for lo,hi in zip(lower,upper))
    qplus=[(1-x)/2 for x in lower]
    amin=max(1-sum(qplus),(1+sum(lower))/8)
    amax=min((1+x)/2 for x in upper)
    bs={}
    for e in G[1:]:
        inds=[i for i,x in enumerate(e) if x]
        bs[e]=min(min(qplus[i] for i in inds)/amin,
                  1-sum(lower[i] for i in inds)/(4*amax))
    return amin,amax,bs,min((1-amin)/amin,sum(bs.values()))

def one_sided_q_bounds(qplus):
    c=[1-2*q for q in qplus]
    amin=max(1-sum(qplus),(1+sum(c))/8)
    cmin=min(c)
    rstar=min(max(qplus)/amin,(2+cmin)/(2+2*cmin))
    return amin,rstar,(1-amin)/amin

def encode(x):
    if isinstance(x,F):return str(x)
    raise TypeError(type(x))

def ceil_fraction(x,d=10**12):
    return F((x.numerator*d+x.denominator-1)//x.denominator,d)

def run():
    rng=random.Random(20261206)
    checks={'power_moment':0,'purity_monotonicity':0,'seam_dictionary':0,
            'fourier_dominance':0,'coordinate_order':0,'four_term_projector':0,
            'direct_coarse_contraction':0,'certified_interval_adapter':0,
            'one_sided_q_adapter':0}
    for case in range(80):
        scales=[F(1),F(rng.randint(1,5),10),F(rng.randint(1,5),20)]
        aa=[[F(rng.randint(1,7),8) for _ in range(3)] for _ in scales]
        specs={e:[scale*product_value([a[i]**e[i] for i in range(3)])
                  for scale,a in zip(scales,aa)] for e in G}
        for t in (1,2,3):
            z={e:trace(specs[e],t) for e in G}; zfull=sum(z.values())
            p={e:z[e]/zfull for e in G}; r={e:z[e]/z[zero] for e in G[1:]}
            ff={k:sum(char(e,k)*p[e] for e in G) for k in G}
            assert all(0<x<=1 for x in ff.values())
            amin,amax,bs,rtotal=seam_bounds([ff[k] for k in units])
            assert amin<=p[zero]<=amax
            assert sum(r.values())<=rtotal
            for e in G[1:]:
                assert r[e]<=bs[e]
                assert p[zero]-p[e]==sum(ff[k] for k in G if char(e,k)==-1)/4
                checks['fourier_dominance']+=1
            checks['seam_dictionary']+=1
            cs=[ff[k] for k in units]
            for width in (F(1,20),F(1,5),F(1)):
                lower=[c*(1-width) for c in cs]
                upper=[c+(1-c)*width for c in cs]
                al,au,rb,rr=seam_interval_bounds(lower,upper)
                assert al<=p[zero]<=au and sum(r.values())<=rr
                assert all(r[e]<=rb[e] for e in G[1:])
                checks['certified_interval_adapter']+=1
                qplus=[(1-c)/2 for c in lower]
                aq,rq,Rq=one_sided_q_bounds(qplus)
                assert aq<=p[zero] and max(r.values())<=rq and sum(r.values())<=Rq
                checks['one_sided_q_adapter']+=1
            u0=purity(specs[zero],t)
            # Direct whole-space contraction, when its sufficient margin holds.
            ractual=max(r.values())
            bound=max(1-u0,ractual)/u0
            neutral_top=max(specs[zero])**t
            others=[x**t/neutral_top for e in G for x in specs[e]
                    if not (e==zero and x==max(specs[zero]))]
            assert max(others)<=bound
            checks['direct_coarse_contraction']+=1
            for n in (2,3,4):
                for e in G[1:]:
                    assert trace(specs[e],n*t)/trace(specs[zero],n*t)<=r[e]**n/u0**(n-1)
                    checks['power_moment']+=1
                for e in G:
                    assert purity(specs[e],n*t)>=purity(specs[e],t)
                    checks['purity_monotonicity']+=1

    # A single C123 seam misses three even charged near-vacuum states.
    a,b=F(999,1000),F(1,100)
    vals={e:F(1) if e==zero else a if sum(e)%2==0 else b for e in G}
    kernel={g:sum(vals[e]*char(e,g) for e in G)/8 for g in G}
    assert min(kernel.values())>0
    assert all(v>0 for v in vals.values())
    assert all(sum(char(e,k)*vals[e]**n for e in G)>0 for k in G for n in range(1,17))
    zplus=1+3*a*a;zminus=4*b*b;r123=zminus/zplus
    ufull=sum(v**4 for v in vals.values())/sum(v*v for v in vals.values())**2
    assert r123<F(1,8000) and ufull<F(251,1000)
    assert ufull>F(249,1000)

    # All coordinate comparisons and log-convex traces do not order purity.
    counter_curvature=[]
    for q0,qm,c in [(F(9,10),F(1,10),F(1,2)),(F(1,5),F(4,5),F(1,10))]:
        assert c<=1 and c*qm<=q0
        for t in range(1,17):
            for ss in G:
                count=2**(3-sum(ss))-1
                assert c**t*(1+count*qm**t)<=1+count*q0**t
                checks['coordinate_order']+=1
            for q in (q0,qm):
                z=lambda n:1+7*q**n
                assert z(t+1)**2<=z(t)*z(t+2)
            u0q=(1+7*q0**(2*t))/(1+7*q0**t)**2
            umq=(1+7*qm**(2*t))/(1+7*qm**t)**2
            assert (u0q<umq)==(q0>qm)
        counter_curvature.append({'q0':q0,'qm':qm,'c':c,
                                  'thermal_curvature_sign':'positive' if q0>qm else 'negative'})

    eps=F(1,4097);ustar=F(9999,10000);budgets=[]
    for q in (F(1,10),F(1,5),F(6,25),F(2,5)):
        cval=1-2*q
        amin,rmax,rsum=one_sided_q_bounds([q]*3)
        eta=rmax/ustar
        assert eta<1
        for n in range(2,10001):
            rb=rsum*eta**(n-1)
            phi=(1-ustar)/ustar+2*rb
            if phi<=eps:break
        else:raise AssertionError('No budget found')
        rceil=ceil_fraction(rb)
        certified=(1-ustar)/ustar+2*rceil
        assert certified<=eps
        if n>2:assert (1-ustar)/ustar+2*rsum*eta**(n-2)>eps
        budgets.append({'q_each':q,'seam_each':cval,'neutral_purity_lower':ustar,
                        'seam_input_scope':'q upper bounds, equivalently seam lower bounds; adapter A.11',
                        'p_neutral_lower':amin,'R_initial_upper':rsum,'rmax_upper':rmax,
                        'time_multiplier':n,'R_final_rational_upper':rceil,
                        'psi_final_rational_upper':certified,
                        'target_psi':eps,'assertion':'exact rational sufficient budget'})

    # A small weighted average need not make a rare background good.
    bad_weight=F(1,10**6);pbad=F(49,100);pgood=F(1,10**8)
    weights=[(1-bad_weight)/3]*3+[bad_weight]
    probs=[pgood]*3+[pbad]
    weighted=sum(w*p for w,p in zip(weights,probs))
    assert weighted<F(2,10**5) and pbad>F(2,5)
    assert weighted<=(1-bad_weight)*pgood+bad_weight/2

    # Expand P0+ P3- in an actual four-character positive convolution model.
    for alpha,beta in product((F(1,10),F(1,2),F(9,10)),repeat=2):
        for ell in (1,2,4,8):
            z={(h,s):(1+(-1)**h*beta**ell)*(1+(-1)**s*alpha**ell)
               for h,s in product((0,1),repeat=2)}
            den=sum(z[h,0] for h in (0,1))/2
            num=sum(z[h,0]-z[h,1] for h in (0,1))/4
            assert den==1+alpha**ell and num==alpha**ell
            assert num/den==(1-sum(z[h,1] for h in (0,1))/sum(z[h,0] for h in (0,1)))/2
            if alpha==F(1,10):
                assert num!=sum(z[h,1] for h in (0,1))/2
            checks['four_term_projector']+=1

    return {'evidence':'exact finite Fraction checks; no interacting Wilson input measured',
            'checks':checks,'single_C123_countermodel':{'r_C123_at_t2':r123,
                'full_purity_at_t2':ufull,'minimum_kernel_entry':min(kernel.values())},
            'coordinate_curvature_countermodels':counter_curvature,
            'illustrative_thermal_budgets':budgets,
            'rare_background_counterexample':{'weights':weights,'p':probs,'weighted_p':weighted}}

def product_value(xs):
    out=F(1)
    for x in xs:out*=x
    return out

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    print(json.dumps(run(),default=encode,indent=2,sort_keys=True))
