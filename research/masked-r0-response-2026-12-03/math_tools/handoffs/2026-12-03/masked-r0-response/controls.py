"""Exact counterexamples and independent checks for the field conditioning."""
from fractions import Fraction as F
from itertools import product
import json


def hit_checks():
    # X1, X2 fair and independent. A BSC with correlation 1/2 produces each Y.
    # A shared binary pin Z sees Y1 through another such channel. Conditional on Z,
    # X1 has mean +/-1/4 and X2 is still fair. The disjoint new rewards are Z/2,(1-Z)/2.
    q=F(3,4)
    cap=F(1,2)
    lam=F(1,8)
    retained=F(3,4)
    checks=0
    for u,v,w in product(range(-2,3),repeat=3):
        for subset in range(4):
            old=new=total=F(0)
            for z in (0,1):
                mean=F(2*z-1,4)
                components=((1-mean**2)*u*u,(v+mean*w)**2,(1-mean**2)*w*w)
                for support,b in enumerate(components,1):
                    previous=F(2,3) if support&subset else F(0)
                    hit=cap if support&(1 if z else 2) else 0
                    total+=b/2
                    old+=b*previous/2
                    new+=b*(q*previous+(1-previous)*hit)/2
            bound=(q-cap+(cap-lam)*retained)*old+lam*retained*total
            assert new>=bound
            checks+=1
    return checks


def check():
    a=[F(1,4),F(1,3),F(1,2),F(2,3)]
    vec=[(1,0),(1,0),(-1,0),(0,1)]
    exact=F(0)
    for sign in product((-1,1),repeat=4):
        prob=F(1)
        for u,m in zip(sign,a):
            prob*=(1+u*m)/2
        exact+=prob*sum(sum(s*v[j] for s,v in zip(sign,vec))**2 for j in (0,1))
    moments=sum(1-m*m for m in a)+sum(sum(m*v[j] for m,v in zip(a,vec))**2 for j in (0,1))
    assert exact==moments
    # Rates are high only where the conditional wave is constant.
    delta=[F(0),F(1,2)]
    var=[F(1),F(0)]
    product_of_means=sum(delta)*sum(var)/4
    true=sum(x*y for x,y in zip(delta,var))/2
    assert true==0<product_of_means
    q=[F(1,4),F(3,4)]
    together=sum(v*v for v in q)/2
    apart=(sum(q)/2)**2
    assert together>apart
    N=16
    # In the infinite reversible independent-sign product the rates 1-2^-j tend to one.
    # Use the second coordinate alone to upper bound the share of the first.
    share=4*F(2,3)**(2*N)
    assert share<F(1,100000)
    # Pointwise two-column test of the one-sided shielding decomposition.
    cases=0
    lower=F(1,4)
    base=F(3,4)
    for m in (1,2,3):
        for values in product((lower,F(1,2),base),repeat=2*m):
            raw=F(1)
            for v in values:
                raw*=v
            subtotal=sum(lower**(m-i-1)*base**i*(base-min(values[2*i:2*i+2]))
                         for i in range(m))
            assert base**m-raw>=subtotal
            cases+=1
    # Circle density 1+(3/5)cos: a pair of one-step likelihoods has degree at most two.
    circle_force=1-F(4,5)
    assert 1-F(3,5)**2==F(4,5)**2
    circle_lower=F(9)/(9+2*circle_force)
    assert circle_lower==F(45,47)
    return dict(four_private_spins_squared_pin=str(exact),
        unweighted_environment_times_variance=str(product_of_means),
        actual_weighted_environment_variance=str(true),
        shared_plane_q_product=str(together),independent_plane_q_product=str(apart),
        future_sign_times_own_acceptance="1/2",conditional_mean_sign_times_acceptance="0",
        gapless_product_rational_share_upper_at_16=str(share), one_sided_product_cases=cases,
        conditional_hit_checks=hit_checks(),circle_bridge_score_fraction=str(circle_lower),
        circle_third_harmonic_bridge="1")


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
