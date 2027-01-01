"""DP1--5, exact rational sparse scalar witness and small consistency tests."""
from fractions import Fraction as F
from math import comb, factorial, prod
from new_witness import cheb, check


def sparse(n, g, d, m, k, epsilon, moments, delta=0):
    """moments = [1, observation at r, ..., observation at kr], r=floor(m/k).
    Deterministic absolute error epsilon except exact unit mass. Common root
    ratio in [1-delta, 1+delta]. Assumes admissibility, not a feasibility test.
    """
    check(all(type(i) is int for i in (n,m,k)) and 1 <= k <= m <= n, "lengths")
    check(all(type(v) in (int,F) for v in (g,d,epsilon,delta,*moments)), "exact")
    check(g>0 and d>0 and n>g+d and 0<=delta<1 and epsilon>=0, "parameters")
    check(len(moments)==k+1 and moments[0]==1, "mass and length")
    r=m//k
    b=(1-F(g+d,n))*(1+delta)
    t=(1-F(g,n))*(1-delta)
    check(t>b, "overlapping thresholds")
    B=b**r
    def shift(p):
        return [2*x/B-y for x,y in zip([F(0)]+p[:-1],p)]
    u=[F(1)]+[F(0)]*k
    v=shift(u)
    for _ in range(1,k):
        u,v=v,[2*x-y for x,y in zip(shift(v),u)]
    denom=1+cheb(k,2*t**r/B-1)
    v[0]+=1
    coeff=[x/denom for x in v]
    cost=sum(abs(x) for x in coeff[1:])
    check(sum(map(abs,coeff)) <= (1+cheb(k,1+2/B))/denom, "coefficient cost")
    value=sum(x*y for x,y in zip(coeff,moments))
    upper=value+epsilon*cost
    check(upper>=0, "data inconsistent with positivity/error")
    return dict(stride=r, mass_upper=min(F(1),upper), error_cost=epsilon*cost,
                safe_compatible_upper=min(F(1),2/denom+2*epsilon*cost))


def walk():
    for j in range(1,41):
        for t in (F(1,5), F(15,16), F(1)):
            p=[F(comb(j,i),2**j) for i in range(j+1)]
            vals=[cheb(abs(2*i-j),t) for i in range(j+1)]
            check(sum(x*y for x,y in zip(p,vals))==t**j, "walk identity")
            for k in (1,3,j//2,j):
                tail=[i for i in range(j+1) if abs(2*i-j)>k]
                check(abs(sum(p[i]*vals[i] for i in tail))<=sum(p[i] for i in tail),
                      "truncation")


def noisy():
    for n in (64,128):
        for m in (12,23):
            for k in range(1,10):
                r=m//k
                for delta in (0,F(1,4*n)):
                    eps=F(1,10**9)
                    for s in (1-delta,1+delta):
                        for p in (F(0),F(1,3),F(1)):
                            a,b=s*(1-F(1,n)),s*(1-F(2,n))
                            vals=[p*a**(r*j)+(1-p)*b**(r*j) for j in range(k+1)]
                            obs=[v+((-1)**j)*eps if j else v for j,v in enumerate(vals)]
                            out=sparse(n,1,1,m,k,eps,obs,delta)
                            check(out["mass_upper"]>=p and out["stride"]==r, "danger")
                            if p==0:
                                check(out["mass_upper"]<=out["safe_compatible_upper"],"safe")
    try:
        sparse(64,1,1,8,1,0,[1,1],F(1,10))
    except ArithmeticError as ex:
        check(str(ex)=="overlapping thresholds", "reject wrong cause")
    else:
        raise ArithmeticError("accepted overlap")


def smooth():
    n,m=4096,64
    for k in (2,4,6):
        r=m//k
        a,L=F(3,2),F(6*k)
        def w(y):
            return 1+cheb(k,(L+a-2*y)/(L-a))
        for x in (F(0), F(1), F(2), L, L+3, F(n)):
            y=F(n,r)*(1-(1-x/n)**r)
            check(0<=y<=x and w(y)>=0,"compression")
            if x<=1:
                check(w(y)>=w(1), "low")
            if x>=2:
                check(y>=a and (w(y)<=2 if y<=L else w(y)/w(1)<=(8*y/L)**k),
                      "bulk/tail")
    for k in (1,2,3):
        v=F(1,n)
        nodes=[2+F(i,k) for i in range(k+1)]
        weights=[prod((v-y)/(z-y) for y in nodes if y!=z) for z in nodes]
        mass=sum(x for x in weights if x>0)
        check(mass>0 and sum(weights)==1,"split")
        for j in range(m+1):
            diff=((1-v/n)**j-sum(q*(1-x/n)**j for q,x in zip(weights,nodes)))/mass
            err=2*F(3*m,n)**(k+1)/factorial(k+1)
            check(abs(diff)<=(0 if j<=k else err), "Taylor obstacle")


if __name__=="__main__":
    walk()
    noisy()
    smooth()
    print("DP1--5 PASS | walk, stride, shared root, tail, interpolation")
    for n in (128,1024,4096,65536):
        m=(192*n-1).bit_length()
        cap=2/(1+cheb(m,F(n,n-2)))
        check(0<cap<1, "capacity")
        print("N, m, floor(10^6 * exact hidden mass):",n,m,(cap*10**6)//1)
