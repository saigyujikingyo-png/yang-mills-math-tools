"""Exact integer and rational checks. The certificate does not require a floating eigenvalue."""
from fractions import Fraction as F
from math import factorial as fac, comb
from pathlib import Path
import argparse,json

def cheb(n):
    if n<0:raise ValueError('negative degree')
    a,b=1,3
    for _ in range(n):a,b=b,6*b-a
    return a

def passes(squared,error,target):
    # sqrt(squared)>error+sqrt(2*target)*(1+error)
    h=2*target*(1+error)**2
    d=squared-error**2-h
    return d>0 and d*d>4*error**2*h

def schedule(squared,target):
    if not 0<squared<=1 or not 0<target<squared/2:raise ValueError('need 0 < target < squared/2 <= 1/2')
    a,b=-1,1
    ok=lambda k:passes(squared,F(1,cheb(k+1)),target)
    while not ok(b):
        a,b=b,b*2
        if b>65536:raise ValueError('requested search would exceed the supported degree')
    while b>a+1:
        c=(a+b)//2
        if ok(c):b=c
        else:a=c
    return b

def test():
    prior=json.loads((Path(__file__).resolve().parent.parent/'boost-prefix/report.json').read_text())
    e=F(1,44)
    ell=F(3,22**2)
    ratio=(ell-4*e**2)/44
    assert ratio==F(1,10648)
    C=(7+2*e*sum(comb(12,j)**2*fac(j)*2**j for j in range(13))**2)**2
    j=F(1,3**42)*(ratio/250)**2
    jd=j/50
    assert C==F(prior['wilson']['Cstar']) and C+15<10**52
    assert j==F(prior['wilson']['j']) and jd==F(prior['time_loss']['jstar'])
    assert min(j,jd)*ell/90>F(1,10**39)
    margins=[]
    for L,U in [(F(2),F(5,2)),(F(5,2),F(3))]:
        def i(k):return (U/2)**k/(fac(k)*(1-(U/2)**2/(k+1)))
        def b(k):return i(k)+i(k+2)
        margin=e/2*(1+L**2/8+L**4/192-b(24))-(b(11)+b(13))/2-(1+e)*b(12)-3*(2+2*e)*b(12)/ratio
        assert margin>F(1,1250)
        margins.append(str(margin))
    assert margins==prior['time_loss']['margins']
    assert j/C>F(202749,10**90)
    assert passes(j/C,F(1,2**422),F(1,10**85))
    assert passes(j/C,F(1,cheb(56)),F(163,10**88))
    assert schedule(j/C,F(1,10**85))==58
    L=1440
    assert 3**3*18**L<24**L
    assert L%12==0 and (2*L//3)**48>32*192**12*10**114
    assert 3**72*fac(2*L+1)**5<10**43700
    assert F(1,4*10**39)**3>(F(1,10**112)+F(3,10**114))**2*(C+5)**2
    for n in range(L+12,2*L+1,12):
        assert (n+1)*6**n<=16**n
        assert (n-11)*2>=n
        assert fac(n)//fac(n-12)>=L**12
    # T_n(3) >= (29/5)^n / 2 by the two-root formula. No 58000 iterations needed.
    assert (29-3*5)**2<8*5**2
    assert 29**58001>2*10**43728*5**58001
    # sigma^2>10^(-87452); error<10^(-43728)
    assert F(99,100)**2>F(2,10)*F(101,100)**2
    assert 87400*3+2*52+2==262306
    return dict(same_arm_margin=margins,common_pair_squared_floor=str(j/C),pair_schedule=58,
                pair_share_power=85,short_schedule=55,short_share='163/10^88',
                high_order_candidates=L//12,max_character=2*L,three_gram_power=87400,
                three_schedule=58000,three_share_power=87453,vacuum_time_powers=[87402,262306])

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--squared',type=F)
    a.add_argument('--target',type=F)
    z=a.parse_args()
    if (z.squared is None)!=(z.target is None):a.error('supply squared and target together')
    if z.squared is None:out=test()
    else:out=dict(first_sufficient_degree=schedule(z.squared,z.target),exact_conditional_projections=True)
    print(json.dumps(out,sort_keys=True))
