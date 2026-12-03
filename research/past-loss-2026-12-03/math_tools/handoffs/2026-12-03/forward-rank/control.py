"""Rational certificates for the charge range and exact Gram tests."""
from pathlib import Path
from fractions import Fraction as Q
from math import exp,comb
import random, json
from scipy.stats import t
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
def logbounds(x):
    x=Q(x)
    assert x>=1
    def series(v):
        u=(v-1)/(v+1)
        s=sum(2*u**j/j for j in range(1,61,2))
        return s,s+2*u**61/(61*(1-u*u))
    p=0
    while x>=2:
        p+=1
        x/=2
    a,b=series(Q(2));c,d=series(x)
    return a*p+c,b*p+d
def charge():
    lo=lambda x:logbounds(x)[0]
    hi=lambda x:logbounds(x)[1]
    assert hi(2)+(1+hi(12)+hi(13))/12 < lo(6)
    b,a=Q(18),Q(13,2)
    assert 6**4>900 and 18**4>5400
    G=4*(b*lo(b)-b-a*hi(a)+a)-a*hi(2)-b*hi(3)-(b-a)*hi(1800)-1
    assert G>Q(196,100) and hi(38)/2<Q(182,100)
    assert 8*Q(1,2881)-4*(1+Q(1,2881))/1800>Q(1,2000)
    C=1+Q(37,2)*(hi(37)-1)+(1+2*hi(38))/2
    assert C<54 and hi(190)/2<3 and 6**8>8*400**2
    assert 19+5*54+3==292<300
    return dict(log_gain_lower=float(G-hi(38)/2),log_cost_upper=float(19+5*C+hi(190)/2))
def det(m):
    if not m:return Q(1)
    return sum((-1)**i*a*det([v[:i]+v[i+1:] for v in m[1:]]) for i,a in enumerate(m[0]))
def hankel():
    gen=random.Random(5104)
    cases=0
    for _ in range(48):
        points=gen.sample(range(1,51),6)
        w=gen.sample(range(1,60),6)
        moment={k:sum(a*Q(x,51)**k for x,a in zip(points,w)) for k in range(-1,31)}
        f=lambda j:moment[j]
        R=f(-1)*f(1)-f(0)**2
        d0=f(0)*f(2)-f(1)**2
        d1=f(1)*f(3)-f(2)**2
        assert d0>0 and d1*R>=d0**2
        for n in range(1,11):
            y=f(n)*f(3*n)-f(2*n)**2
            assert y>=n*n*d0*(d1/d0)**(2*n-1)>=n*n*d0*(d0/R)**(2*n-1)>0
            cases+=1
        for k in (2,3,4):
            p,q=[sorted(gen.sample(range(15),k)) for j in range(2)]
            assert det([[f(i+j) for j in q] for i in p])>0
    return cases
def counter():
    def moment(n,massless):
        # 1-X=3/4 times a Beta(7,1) variable in the no-gap case.
        if massless:return sum(comb(n,k)*(-Q(3,4))**k*Q(7,k+7) for k in range(n+1))
        return (Q(3,4)**(n+1)-Q(1,4)**(n+1))*Q(2,n+1)
    ans=[]
    for gapless in [False,True]:
        v=[moment(i,gapless) for i in range(23)]
        for k in range(1,9):
            assert det_fast([[v[i+j+1] for j in range(k)] for i in range(k)])>0
        ans.append(str(v[1]*v[3]-v[2]**2))
    return ans
def det_fast(m):
    p=Q(1)
    while m:
        a=m[0][0]
        assert a>0
        p*=a
        m=[[x-y*row[0]/a for x,y in zip(row[1:],m[0][1:])] for row in m[1:]]
    return p
def seams():
    s=json.loads((ROOT/'math_tools/frontier_2026/midpoint-purity-seam.json').read_text())
    l=json.loads((ROOT/'scalar/mixed_paired_expansion_data/sewn.json').read_text())
    assert l['projected']==False and l['L']==l['T']==6
    out=[exp(v[k]-t.isf(.015,15)*v['se_working']) for v,k in [(s,'log_estimate'),(l,'log_ratio')]]
    assert out[0]>.583473 and out[1]>.675653
    return [round(x,11) for x in out]
def data():
    return dict(charge=charge(),time_tests=hankel(),cross_tables=144,
                counterexamples=counter(),purity=seams())
if __name__=='__main__':print(json.dumps(data(),indent=2))
