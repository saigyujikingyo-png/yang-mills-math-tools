"""Fixed-window bounds for large conditional order. No Monte Carlo inputs."""
from fractions import Fraction as Q
from itertools import product
from math import prod
import json


def hit(rates):
    return 1-prod(1-u for u in rates)


def two_colours(rates):
    """Each hit is sent to exactly one of two sets with equal probability."""
    return 2*hit(a/2 for a in rates)-hit(rates)


def ratios(rates):
    w=hit(rates)
    m=two_colours(rates)
    a=max(rates,default=Q(0))
    assert 0<=m<=w<=1 and w*w<=4*m+a*w
    return w,m


def high_bound(d, steps, bad, corr, energy=None):
    """Upper bound for 2d T_{>=K}/||z||². corr already bounds the K-fold channel."""
    d,s=map(int,(d,steps))
    assert d>0 and s>0 and 0<=bad<=1 and 0<=corr<1
    # e > 2.71828. The optional energy is <P^d z,(1-P^s)P^d z>/||z||².
    paid=min(Q(1),s/(2*d*Q('2.71828')))
    if energy is not None:
        assert energy>=0
        paid=min(paid,energy)
    return min(Q(2*d),2*d*(paid+bad)/(1-corr))


def split_upper(K,alpha,full_bound,high_budget,J):
    """All budgets are normalized by 2d/||z||². Uses only certified upper inputs."""
    assert isinstance(K,int) and isinstance(J,int) and min(K,J)>=1
    assert 0<=alpha<=1 and min(full_bound,high_budget)>=0
    return min(Q(1),alpha*min(J,K-1))*full_bound+(
        min(Q(1),alpha*J)*high_budget if J>=K else 0)


def direct_upper(K,alpha,full_bound,high_budget,measured,p):
    """G = the field hit times two disjoint colours with per-colour probability p."""
    assert K>=1 and 0<p<=Q(1,2) and 0<=alpha<=1
    assert min(full_bound,high_budget,measured)>=0
    return measured+min(Q(1),alpha*(K-1))*full_bound+min(Q(1),2*alpha/(Q('2.71828')*p))*high_budget


def half_partition(K,alpha,full_bound,measured):
    """Bounds from a single equal random partition and the true field mask.
    measured is a simultaneous [lower,upper] for 2d G/||z||².
    """
    lo,hi=map(Q,measured)
    assert 0<=lo<=hi and 0<=alpha<=1 and full_bound>=0 and K>=2
    # k 2^(1-k) is nonincreasing starting at 2. Cap the shift for huge cutoffs.
    j=min(K,1024)
    missed=Q(1,2**(j-1))
    lower=max(Q(0),lo-min(Q(1),alpha*(K-1))*full_bound)
    upper=min(hi/(1-missed),hi+alpha*j*missed*full_bound,full_bound)
    return lower,upper


def tube_bracket(measured,c,power=3):
    """Extend a conditional finite-interval contrast to the infinite column."""
    l,u=map(Q,measured)
    assert 0<=l<=u and 0<c<=1 and power>0
    return l,u/c**power


def small_cap():
    # Use the good-cap lemma of the pinned Wilson screening argument with b=16.
    b=16
    slope=Q(22,7)**2*Q(3,4)**(b-1)
    assert slope+Q(2,7)/3<Q(1,4)
    assert Q(10,21)*(Q(3,4)+Q(4,3))<1
    # General beta is asymptotic. Check one explicit large-beta family of inputs.
    beta=10**11
    M=400_000_000
    s0=Q(1,2_000_000)
    assert 8*(b-1)*24*50**3 < (beta//100)**2//2
    assert Q(1,30000)**2<=s0/384
    assert 8*b*(24*30000**3)**4<2**300
    # V_c<=a^-4 and log(1/a)<=3 beta imply p_E <= exp(-7 beta).
    assert M*(s0*beta/8-300)>19*beta
    # d=1/a, h=4. 2d p_E <= 2 exp(-4 beta)<1 and exp(-exp(beta/8))<1/10000.
    assert beta//8>10000 and 10000<2**14
    C=(b*M/Q('2.71828')+1)*Q(10000,9999)
    assert C<2_355_000_000
    return dict(window=b,good_slope_upper=float(slope),asymptotic_log_ratio_slope='1/4',
                reference_beta=beta,reference_windows=M,reference_steps=b*M,
                reference_only_high_budget_upper=2_355_000_000)


def test():
    count=0
    for k in range(1,7):
        for rates in product((Q(0),Q(1,100),Q(1,3),Q(3,4)),repeat=k):
            w,m=ratios(rates)
            a=max(rates)
            assert w<=a*k
            if k==1:
                assert m==0
            for p in (Q(1,5),Q(1,2)):
                g=w*(1-2*(1-p)**k+(1-2*p)**k)
                assert 0<=g<=w
                for K in (1,3,7):
                    h=Q(int(k>=K))
                    assert direct_upper(K,a,Q(1),h,g,p)>=w
                    if p==Q(1,2) and K>1:
                        l,u=half_partition(K,a,Q(1),(g,g))
                        assert l<=h*w<=u and g<=w<=g+a
                    for J in (2,5):
                        assert split_upper(K,a,Q(1),h,J)>=w*int(k<=J)
                count+=1
    # For random disjoint uniforms, the old squared response counts a singleton.
    p=Q(1,5)
    assert 2*p-(2*p-p**2)==p*p and 2*p-2*p==0
    return count


def rate_constant():
    # q4 is read at r=4. Write t=sqrt(20-16p). The exponent is 1/2-(t-4)^2/8.
    for j in range(21,45):
        t=Q(j,10)
        x=(20-t*t)/16
        assert t-(4-2*x)==Q(1,2)-(t-4)**2/8
    # R=2*(8/7)^(3/2) controls the limiting field hazard.
    c2=4*Q(8,7)**3
    lo,hi=Q('2.4435'),Q('2.4437')
    assert lo**2<c2<hi**2
    return [float(lo),float(hi)]


if __name__=='__main__':
    print(json.dumps(dict(good_window=small_cap(),rational_mask_checks=test(),
                          limiting_rate_constant=rate_constant()),indent=2))
