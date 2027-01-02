"""AR1--4: one horizontal record, rational strictly positive probability table.
Use upper D and genuine lower A,a. Integers and fractions only.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import isqrt


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def logbounds(x):
    check(x>0, "log domain")
    if x==1:
        return F(0),F(0)
    with localcontext() as c:
        c.prec=46
        a=Decimal(x.numerator).ln()
        b=Decimal(x.denominator).ln()
        def bounds(v):
            return (F(v.next_minus()),F(v.next_plus())) if v else (F(0),F(0))
        l,h=bounds(a)
        p,q=bounds(b)
        return l-q,h-p


def sqrt_bounds(x):
    s=1<<144
    z=isqrt(int(x*s*s))
    return F(z,s),F(z+(z*z<x*s*s),s)


def exp_upper(k):
    with localcontext() as c:
        c.prec=46
        return F(Decimal(k).exp().next_plus())


def certify(A,a,u,rank=1,*,D_upper=None,tail_upper=None):
    check(all(type(x) in (int,F) and 0<x<=1 for x in (A,a)), "affinities")
    check(type(u) is int and 1<=u<=10000 and type(rank) is int and rank>=1,"u or rank")
    estimates=[]
    if D_upper is not None:
        check(type(D_upper) in (int,F) and D_upper>=0 and u>1,"KL or u")
        estimates.append(F(D_upper,u-1))
    if tail_upper is not None:
        check(type(tail_upper) in (int,F) and 0<=tail_upper<=1,"tail")
        estimates.append(F(tail_upper))
    check(estimates,"missing upper bound")
    p=min([F(1)]+estimates)
    z=max(F(0),1-sqrt_bounds(p/A)[1])
    delta=sqrt_bounds(F(a))[0]-sqrt_bounds(1-z**4)[1]
    if delta<=0:
        return {"status":"INCONCLUSIVE","delta_lower":delta}
    return {"status":"CONDITIONAL_BOUND","delta_lower":delta,
            "K_upper":rank**4*exp_upper(u)/(A*delta**4)}


def costs(P,M,left,right,coupling=None):
    """left=exp(f), right=exp(g); primal interval and optional dual lower."""
    n,m=len(left),len(right)
    def positive(row):
        return all(type(v) in (int,F) and v>0 for v in row)
    check(n*m>0 and positive(left) and positive(right),"positive factors")
    def valid(tab):
        return len(tab)==n and all(len(row)==m and positive(row) for row in tab)
    check(valid(P) and valid(M) and sum(map(sum,P))==1,"tables")
    cells=[(i,j) for i in range(n) for j in range(m)]
    weight={(i,j):F(left[i]*right[j],M[i][j]**4) for i,j in cells}
    Z=sum(P[i][j]*weight[i,j] for i,j in cells)
    lo=hi=F(0)
    for i,j in cells:
        l,h=logbounds(Z/weight[i,j])
        lo+=P[i][j]*l
        hi+=P[i][j]*h
    out={"D_lower":max(0,lo),"D_upper":hi}
    if coupling is not None:
        C=coupling
        def margins(T):
            return list(map(sum,T)), list(map(sum,zip(*T)))
        check(valid(C) and margins(C)==margins(P),"coupling")
        price=F(0)
        for i,j in cells:
            l,h=logbounds(F(M[i][j]))
            t=4*(P[i][j]-C[i][j])
            price+=min(t*l,t*h)-C[i][j]*logbounds(F(C[i][j],P[i][j]))[1]
        out["optimum_lower"]=max(0,price)
        check(out["optimum_lower"]<=hi,"duality")
    return out


def test():
    for r in range(1,17):
        p=F(1,4)
        P=[[p,p],[p,p]]
        M=[[r,1],[1,r]]
        v=F(1,2*(1+r**4))
        C=[[v,r**4*v],[r**4*v,v]]
        a=costs(P,M,[1,1],[1,1],C)
        check(a["D_upper"]-a["optimum_lower"]<F(1,10**40),"attained")
        a2=costs(P,[[2*r,6],[5,15*r]],[2**4,5**4],[1,3**4],C)
        check(a["D_upper"]==a2["D_upper"],"row/column invariance")
        if r>1:
            check(a["optimum_lower"]>0,"positive cost")
        else:
            check(a["D_upper"]==0,"product")
    check(certify(F(1,2),F(1,4),3,D_upper=F(1,10**6))["K_upper"]>1,"threshold")
    check(certify(1,F(1,3),3,tail_upper=F(1,2))["status"]=="INCONCLUSIVE","fail closed")
    for i in range(1,21):
        n=i*3
        Z=[F(j,n) for j in range(1,n+1)]
        # Cauchy with nonconstant posterior probe and column mass
        xi=[F(1,j) for j in range(1,n+1)]
        left=(sum(xi)/n)**4
        right=(sum(x*y for x,y in zip(xi,Z))/n)**2*(sum(1/(y*y) for y in Z)/n)
        check(left<=right,"weighted test")
    print("AR PASS | 16 primal/dual optima + regaugings, 20 weighted Cauchy, both thresholds")


if __name__=="__main__":
    test()
