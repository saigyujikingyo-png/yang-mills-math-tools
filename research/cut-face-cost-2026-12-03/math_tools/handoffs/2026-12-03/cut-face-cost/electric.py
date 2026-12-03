"""Spin coefficients, SO(4) axes and comparison of partially weakened overlapping cuts."""
from fractions import Fraction as Q
from math import factorial as fac,comb,prod
from itertools import product
import json
from budget import scaledI,ln,floor,ceil
def coeff(l,n):
    # Character integration: E((cos theta)^n chi_l)/(l+1)/n!
    if l>n or (n-l)%2:return Q(0)
    j=(n-l)//2
    return Q(comb(n,j)-(comb(n,j-1) if j else 0),(l+1)*fac(n)*2**n)
def spins():
    n=0
    for l in range(27):
        for j in range(65):
            ix=l+2*j
            c=coeff(l,ix)
            assert c==Q(1,2**ix*fac(j)*fac(j+l+1))
            assert (j+l+2)*coeff(l+2,ix)==j*c
            n+=1
    for t in range(65):
        def C(l):return sum(coeff(l,n)*coeff(l,2*t-n) for n in range(2*t+1))
        assert (t+3)*C(1)==t*C(0)
        assert C(0)==Q(comb(2*t+2,t+1),4**t*fac(t)*fac(t+2))
    return [n,65]
def norm():
    # A signed finite mixture. Signed mass of Q is one, its positive part is 2.
    # The conditional success probabilities lie above 1/2. The physical Bernoulli law is positive.
    p=[Q(1,2),Q(3,4)]
    weight=[Q(2),Q(-1)]
    a=sum(x*y for x,y in zip(weight,p))
    assert a==Q(1,4)<min(p)
    # Uniform-site probability under two large positive constant multipliers.
    z6=Q(8)
    q=[Q(1,32),Q(5,32)]
    m=[Q(3,4),Q(1,4)]
    E=sum(x*y for x,y in zip(q,m))
    assert max(q)*z6>1 and E*z6==Q(1,2)
    # One spectral configuration has mass 1/4 on the zero label.
    mass=Q(1,4);raw=mass/z6
    assert raw/E==mass/(E*z6)==Q(1,2)
    # All configurations retained by the raw projection are thinned by z^-6.
    for i in range(1,51):
        t=Q(i,30)
        assert (1-t/z6)*mass+(1-mass)==1-t*raw
    return dict(signed_success=str(a),raw=str(raw),vacuum_sector=str(E*z6),
                physical_sector=str(mass),normalized=str(raw/E),max_multiplier=str(max(q)*z6))
def comparison():
    # Positive series enclosures for 2 I_{l+1}/x truncated after 64 terms.
    # Numerical tests are separate from the analytic barrier proof.
    cache={}
    def zi(x,l):
        if (x,l) not in cache:
            a,b,_=scaledI(x,l)
            cache[x,l]=(a,b)
        return cache[x,l]
    def gamma(x,l):
        a,b=zi(x,l);u,v=zi(x,0)
        assert a>0
        return a/v,b/u
    tests=0;one=0
    for b in (Q(1,2),Q(1),Q(2),Q(23,10),Q(4),Q(6),Q(10),Q(14)):
        for l,r,s in product(range(1,15),(Q(1,4),Q(1,2),Q(3,4),Q(15,16)),(Q(5,4),Q(3,2),Q(2))):
            x=b*r;y=b*s
            a,A=gamma(x,l);m,M=gamma(b,l);z,Z=gamma(y,l)
            assert A<m and M<z
            K=min(Q(2),1/(1-5/(2*x))) if x>=5 else Q(2)
            # log upper below log lower by the Dini/Riccati envelope.
            assert ln(ceil(M/a,10**24))[1]<K*(1/r-1)*ln(floor(z/M,10**24))[0]/(1-1/s)
            tests+=1;one+=int(K<2)
    return dict(distinct_degree_cases=tests,fine_cases=one)
def sparsify():
    # Repeated choices merge before evaluating the product. No assumption on label independence.
    probs=(Q(2,7),Q(4,7),Q(1,7))
    trials=0
    for v in ((Q(1,5),Q(1,5),Q(1,5)),(Q(1,3),Q(0),Q(2)),(Q(11,9),Q(2),Q(1))):
        base=sum(a*b for a,b in zip(probs,v))
        var=sum(p*(x-base)**2 for p,x in zip(probs,v))
        for n in range(1,6):
            avg=mse=Q(0)
            for draws in product(range(3),repeat=n):
                pm=prod(probs[i] for i in draws)
                value=sum(draws.count(i)*v[i] for i in range(3))/n
                avg+=pm*value;mse+=pm*(value-base)**2;trials+=1
            assert avg==base and mse==var/n
    return trials
def overlapping():
    # A positive joint label law with complete correlation and overlapping translated patterns.
    # An edge may be touched by many translated patterns; the sum of its fractional charges is one.
    budget=0
    for n in (4,6,8):
        for q in (1,2,3):
            w=[Q((1+i*i)%7+1,12) for i in range(n)]
            tot=sum(w)
            H=[Q(1+i+q,i+q) for i in range(n)]
            m=[Q(1,5),Q(4,5)]
            for e in range(n):
                assert sum(w[(e-i)%n]/tot for i in range(n))==1
            for mask in product([0,1],repeat=n):
                # The all-zero label uses all factors one; all-one uses the selected multipliers.
                prob=m[0]+m[1]*prod(h for h,k in zip(H,mask) if k)
                assert prob<=prod(h for h,k in zip(H,mask) if k)
                budget+=1
    assert (Q(1)+4)/2 > ((Q(1)+2)/2)**2
    return dict(subsets=budget,shared_label_moment='5/2',false_independent='9/4')
if __name__=='__main__':
    print(json.dumps(dict(degrees=spins(),control=norm(),sparsification=sparsify(),bound=comparison(),overlap=overlapping()),indent=2))
