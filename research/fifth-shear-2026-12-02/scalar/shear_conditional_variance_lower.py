"""Exact two-endpoint finite-update covariance on a three-state reversible bridge."""
from fractions import Fraction as F
from itertools import combinations,product
import json


def mat(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def mv(a,b):
    return [sum(x*y for x,y in zip(row,b)) for row in a]


def covariance(p,data):
    means=[sum(x*y for x,y in zip(p,col)) for col in zip(*data)]
    return [[sum(w*(row[i]-means[i])*(row[j]-means[j]) for w,row in zip(p,data))
             for j in range(3)] for i in range(3)]


def plus(a,b,w=1):
    return [[x+w*y for x,y in zip(r,s)] for r,s in zip(a,b)]


def psd(a):
    assert all(a[i][j]==a[j][i] for i,j in product(range(3),repeat=2))
    assert all(a[i][i]>=0 for i in range(3))
    assert all(a[i][i]*a[j][j]>=a[i][j]**2 for i,j in combinations(range(3),2))
    a0,b,c=a[0]; _,d,e=a[1]; _,_,f=a[2]
    assert a0*d*f+2*b*c*e-a0*e*e-d*c*c-f*b*b>=0


def subset_heatbath(p,pair):
    kernel=[[F(i==j) for j in range(3)] for i in range(3)]
    total=sum(p[i] for i in pair)
    if total:
        for i in pair:
            kernel[i]=[x/total if j in pair else F(0) for j,x in enumerate(p)]
    return kernel


def check(v):
    P=[[F(n,8) for n in row] for row in ((6,2,0),(2,5,1),(0,1,7))]
    P2=mat(P,P)
    T=mat(P2,P2)
    tv=mv(T,v)
    cv=sum(x*y for x,y in zip(tv,v))/sum(x*x for x in v)
    f=[x-cv*y for x,y in zip(tv,v)]
    data=list(zip(f,mv(P,f),mv(P2,f)))
    zero=[[F(0)]*3 for _ in range(3)]
    identity=[[F(i==j) for j in range(3)] for i in range(3)]
    trials=[zero for _ in range(5)]
    target=zero
    for l,r in product(range(3),repeat=2):
        w=P2[l][r]/3
        if not w: continue
        p=[P[l][i]*P[i][r]/P2[l][r] for i in range(3)]
        K=mat(subset_heatbath(p,(0,1)),subset_heatbath(p,(1,2)))
        assert mat([p],K)[0]==p
        C=covariance(p,data)
        target=plus(target,C,w)
        power=identity
        for k in range(5):
            observed=zero
            for u,i,j in product(range(3),repeat=3):
                prob=p[u]*power[u][i]*power[u][j]/2
                diff=[a-b for a,b in zip(data[i],data[j])]
                observed=plus(observed,[[a*b for b in diff] for a in diff],prob)
            assert plus(C,observed,-1)==covariance(p,mat(power,data))
            trials[k]=plus(trials[k],observed,w)
            power=mat(power,K)
    def estimates(V):
        a=V[0][0]+V[2][2]
        return [a+2*V[0][2],a-2*V[0][2]+4*V[1][1]]
    loss=sum(x*x-y*y for x,y in zip(f,mv(P2,f)))/3
    exact=estimates(target)
    assert 0<max(exact)<=loss
    read=[]
    for i,V in enumerate(trials):
        psd(V); psd(plus(target,V,-1))
        if i: psd(plus(V,trials[i-1],-1))
        ends=estimates(V)
        assert all(0<=a<=b for a,b in zip(ends,exact))
        read.append({"sweeps":i,"signed_endpoint_fractions_of_loss":[str(a/loss) for a in ends],
                     "best_fraction_of_exact_trial":str(max(ends)/max(exact))})
    assert 0<max(estimates(trials[1]))<max(exact)
    return {"source":v,"exact_endpoint_fractions_of_loss":[str(a/loss) for a in exact],
            "recovered_after_one_sweep":float(F(read[1]["best_fraction_of_exact_trial"])),
            "trials":read}


if __name__=="__main__":
    print(json.dumps([check([1,-4,3]),check([3,-2,-1])],indent=2))
