"""Same reversible product law, vacuum and wave. Two unrevealed wall choices pass the same tests."""
from fractions import Fraction as Q
from math import comb
import json
import numpy as np

from .shear_physical_refresh import HERE, read


def quadratic(cov,delta):
    q=Q(0)
    a=[r.copy()+[z] for r,z in zip(cov,delta)]
    for i in range(len(delta)):
        assert a[i][i]>0
        q+=a[i][-1]**2/a[i][i]
        for j in range(i+1,len(delta)):
            f=a[j][i]/a[i][i]
            for k in range(i+1,len(delta)+1):
                a[j][k]-=f*a[i][k]
    return q


def compare(frames,point):
    # Rational contraction of the original binary observations saved in the two arm layouts.
    samples=[]
    for f in frames:
        sums=[[sum(map(Q.from_float,r)) for r in f[:,j,:].T] for j in (0,1)]
        samples.append([(7*x+y)/512 for x,y in zip(*sums)])
    m=[sum(v)/36 for v in zip(*samples)]
    c=[[sum((v[i]-m[i])*(v[j]-m[j]) for v in samples)/(36*35) for j in range(17)] for i in range(17)]
    d=quadratic(c,[x-y for x,y in zip(m,point)])
    # For the same 36 Gaussian 17-vectors T^2_17 dominates the statistic using just 16 coordinates.
    # Its survival is bounded below by I_(35/(35+h))(10,8), with h an upper bound for d.
    h=Q(-((-100*d.numerator)//d.denominator),100)
    z=35/(35+h)
    tail=sum(comb(17,j)*z**j*(1-z)**(17-j) for j in range(10,18))
    assert h>=d and tail>Q(".035")
    return {"distance_17":float(d),"working_tail_lower_via_16":float(tail)}


def potts(n,t):
    K=[[t*(i==j)+(1-t)/n for j in range(n)] for i in range(n)]
    assert all(sum(r)==1 and min(r)>0 for r in K)
    assert all(K[i][j]==K[j][i] for i in range(n) for j in range(n))
    assert all(K[i][j]-K[i][0]==t*((j==i)-(i==0)) for i in range(n) for j in range(n))
    return min(min(r) for r in K)


def model(side,frames):
    # The four numbers below were selected after the independent experiment.
    if side==4:
        w,r,c,saving=map(Q,(".056336",".007496","20.02474","13.70227"))
        slow,purity,n=Q(".76"),Q(".583473007"),8
    else:
        w,r,c,saving=map(Q,(".056290",".008219","19.99680","13.55744"))
        slow,purity,n=Q(".68"),Q(".675653956"),6
    base=Q(".2402907280")
    fast=Q(".1")
    spectrum=[fast,slow,Q(".03"),Q(".02"),Q(".01")]
    floor=Q(1)
    for num,t in zip((3,3,3,3,2),spectrum):
        floor*=potts(num,t)
    def heat(k):
        value=Q(1)
        for g,t in zip((2,2,2,2,1),spectrum):
            value*=1+g*t**k
        return value
    p=heat(2*n)/heat(n)**2
    assert p>purity
    # Only the fast coordinate and a spectator are used in the score.
    score_var=base*(c+saving)
    inverse_mean=c/score_var
    rates=[1/(inverse_mean+a) for a in (-Q(1,25),Q(1,25))]
    assert all(base<z<=1-slow**2 for z in rates)
    hit=sum(rates)/2
    assert score_var*sum(1/z for z in rates)/2==c and score_var/base-c==saving
    x=(fast**2,slow**2)
    m=(w*Q(99,100),w/100)
    fast_score_sq=r**2/(x[0]*m[0])
    assert 0<fast_score_sq<score_var
    W=[sum(a*t**i for t,a in zip(x,m)) for i in range(12)]
    moment_response=[r*fast**j for j in (0,4,8)]
    values=W+moment_response+[c,saving]
    stats=json.loads((HERE/"results.json").read_text())["boxes"][str(side)]["rows"]
    for name,z in zip([f"W{2*j}" for j in range(12)]+["r1","r5","r9","cost","saving"],values):
        u=stats[name]
        if "lo" in u:assert z>Q(u["lo"]),name
        if "hi" in u:assert z<Q(u["hi"]),name
    u=(W[4]-W[6])/(W[0]-2*W[2]+W[4])
    res=[t**4-u*(1-t*t) for t in x]
    assert sum(a*b*(1-t*t) for a,b,t in zip(m,res,x))==0
    wt=[a*b*b for a,b in zip(m,res)]
    norm=sum(wt)
    assert norm==W[8]-u*(W[4]-W[6]) and norm>0
    C=[sum(a*t**j for a,t in zip(wt,x))/norm for j in range(4)]
    remainder=C[0]-2*C[1]+C[2]
    loss=1-C[2]
    direct=moment_response[2]-u*(moment_response[0]-moment_response[1])
    assert direct==r*res[0]
    A=2*hit*x[0]*wt[0]/norm
    B=2*hit*C[1]
    assert 0<2*direct**2/(c*norm)<=A<Q(1,4)<B
    assert A+remainder<=B+remainder<=loss
    assert (A+remainder<Q(1,4))==(side==4)
    # For any subset of the released variables the conditional refresh coefficient is
    # bounded by the corresponding two-step product loss, for either selector value.
    tests=0
    for released in ((0,2,3),(0,2,1)):
        for rate in rates:
            for mask in range(1,32):
                surv=Q(1)
                corr=Q(1)
                for i,t in enumerate(spectrum):
                    if mask>>i&1:
                        corr*=t*t
                        if i in released:
                            surv*=1-rate
                assert surv>=corr
                tests+=1
    # The selector can couple its constant and centered coordinates in the cost.
    # The pointwise survival bound with selector eigenvalue replaced by 1 controls this as well.
    return {"states":162,"positive_transition_min":float(floor),"purity":float(p),
            "W0":str(w),"r1":str(r),"cost":str(c),"saving":str(saving),
            "selector_rates":list(map(float,rates)),"refresh_checks":tests,"u":float(u),
            "normalized_time_moments":list(map(float,C)),"same_z2_norm":float(norm),
            "common_two_D_score_floor":float(2*direct**2/(c*norm)),
            "two_D_only":list(map(float,(A,B))),"time_remainder":float(remainder),
            "time_plus_two_D":list(map(float,(A+remainder,B+remainder))),
            "actual_rational_loss":str(loss),"actual_loss":float(loss),
            "retrospective_only":compare(frames,values)}


def report():
    return {str(L):model(L,f) for L,f in zip((4,6),read())}


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
