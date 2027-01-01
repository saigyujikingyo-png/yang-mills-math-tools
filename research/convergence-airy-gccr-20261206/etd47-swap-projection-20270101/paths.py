"""PA1--3. Callback for field code (float diagnostics) and rational finite enumerator."""
from fractions import Fraction as F
from itertools import product
from math import exp, fsum, isfinite, prod


def work(z0, n, delta, step):
    """delta(z) is the untempered difference H_target-H_initial at FIXED records.
    step(z,j,n) leaves the j/n bridge invariant. Supply a fresh starting state
    for each path; state mutation must not corrupt the original state/records.
    See PATH.md for reverse-kernel and initial-ensemble requirements.
    """
    if type(n) is not int or n<1:
        raise ValueError("positive number of steps required")
    def parts():
        z=z0
        for j in range(1,n+1):
            d=delta(z)
            if not isfinite(d):
                raise ValueError("non-finite action difference")
            yield d/n
            if j<n:
                z=step(z,j,n)
    return fsum(parts())


def affinity_score(L):
    if not isfinite(L):
        raise ValueError("finite work required")
    x=exp(-abs(L)/2)
    return 2*x/(1+x*x)


def nested_score(works):
    """PA3 only. Identity inserted here. The other seven costs must all be present."""
    values=tuple(works)
    if len(values)!=7 or not all(map(isfinite,values)):
        raise ValueError("expected seven finite alternative works")
    return exp(min((0,)+values))


def check(p,msg):
    if not p:
        raise ArithmeticError(msg)


def finite(n,refresh):
    # Two records interchanged by J, hidden spin z, base p(r,z)=a[r,z]**(2*n).
    a=((F(1),F(3)),(F(2),F(1)))
    Z=[sum(x**(2*n) for x in row) for row in a]
    den=sum(Z)
    def weight(r,z,j):
        return a[r][z]**(2*(n-j))*a[1-r][z]**(2*j)
    def k(r,x,y,j):
        return refresh*weight(r,y,j)/sum(weight(r,v,j) for v in range(2))+(1-refresh)*(x==y)
    def path(r,z):
        return weight(r,z[0],0)*prod(k(r,z[j-1],z[j],j) for j in range(1,n))/den
    affinity=score=F(0)
    for r in (0,1):
        end=F(0)
        for z in product(range(2),repeat=n):
            p=path(r,z)
            root=prod(a[1-r][x]/a[r][x] for x in z)
            check(p*root**2==path(1-r,z[::-1]), "path reversal")
            end+=p*root**2
            affinity+=p*root
            score+=p*2*root/(1+root**2)
        check(end==Z[1-r]/den,"AIS identity")
    check(score==affinity and affinity**2<=4*Z[0]*Z[1]/den**2,"bounded lower score")
    if refresh==0:
        check(affinity==2*sum((a[0][i]*a[1][i])**n for i in range(2))/den,"bare case")
    if refresh==1:
        # exp(-osc/(4*n))^2=1/6 for this example.
        check(6*affinity**2>=4*Z[0]*Z[1]/den**2,"linear budget")
        for r in (0,1):
            ratio=F(1)
            for j in range(n):
                mid=sum(a[r][i]**(2*(n-j)-1)*a[1-r][i]**(2*j+1) for i in range(2))
                ratio*=mid**2/(sum(weight(r,i,j) for i in range(2))*
                               sum(weight(r,i,j+1) for i in range(2)))
            check(affinity**2==ratio*4*Z[0]*Z[1]/den**2,"midpoint curvature")
    return affinity


def minimum():
    # Eight alternative arrangements on eight records; each is a permutation.
    # One common hidden state, N=1. Projection can only improve the minimum.
    p=[[F(1+(i+3*j)%8) for j in range(4)] for i in range(8)]
    q=[sum(row) for row in p]
    lower=F(0)
    for i in range(8):
        ratios=[[p[i^k][j]/p[i][j] for k in range(8)] for j in range(4)]
        for k in range(8):
            check(sum(p[i][j]*ratios[j][k] for j in range(4))==q[i^k],"alternative")
        lower+=sum(p[i][j]*min(ratios[j]) for j in range(4))
    check(0<lower<8*min(q),"minimum bias direction")


if __name__=="__main__":
    for n in range(1,8):
        bare,partial,full=[finite(n,f) for f in (F(0),F(1,3),F(1))]
        if n>1:
            check(bare<partial<full,"strict on this fixture only")
    minimum()
    check(work(0,3,lambda z:z+1,lambda z,j,n:z+1)==2,"update order")
    check(affinity_score(0)==1 and nested_score([0]*7)==1,"scoring")
    check(nested_score([1]*6+[-1])==exp(-1),"min")
    print("PA PASS | 21 exact path laws, detailed reversal, partial refresh, curvature, eight minima")
