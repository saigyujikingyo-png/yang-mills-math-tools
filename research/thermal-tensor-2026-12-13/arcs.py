"""Checks of the finite transfer and the post-95 long-circle inequality.

Trace ratios and all log arguments are rational. Both sides of the bridge
identity are compared before summing the square roots. Logs and roots used
for inequalities are enclosed outward.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from functools import lru_cache
import json
from capacity import logbox
from rank import powers, tr


def rt(x):
    scale=10**28
    return F(isqrt((x.numerator*scale**2)//x.denominator),scale)


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def sub(x,y):
    return x[0]-y[1],x[1]-y[0]


def average(atoms):
    lo=hi=F(0)
    for w,x in atoms:
        a,b=logbox(x)
        # Fixed outward grid avoids gcd growth in many unlike log arguments.
        scale=10**39
        lo+=F((w*a*scale)//1,scale)
        hi-=F((-w*b*scale)//1,scale)
    return lo,hi


def run(w,t,h,k,m):
    # Positive rank-one ground state plus a constant multiple of the identity.
    n=len(w)
    U=range(n)
    d0=sum(r*r for r in w)
    s=2*h
    d=k*s
    L=m*s
    R=L+s
    T=[[t*(i==j)+(1-t)*F(x*y,d0) for j,y in enumerate(w)] for i,x in enumerate(w)]
    a=powers(T,R)
    K=list(map(tr,a))
    assert K[0]==n and all(K[i]==1+(n-1)*t**i for i in range(R+1))

    # Equality (L3) as a sum of nonnegative radical terms.
    bridge_count=0
    ad=F(0)
    for u,v in product(U,repeat=2):
        long=a[L-2*d][u][v]
        if not long:
            continue
        for W in U:
            root=a[h+d][W][u]*a[h+d][W][v]
            p=[a[h][W][x]*a[d][x][u]/a[h+d][W][u] for x in U]
            q=[a[h][W][x]*a[d][x][v]/a[h+d][W][v] for x in U]
            assert sum(p)==sum(q)==1
            for x,z in product(U,repeat=2):
                lhs=(a[h][W][x]*a[h][W][z])**2
                lhs*=a[d][x][u]*a[d][x][v]*a[d][z][u]*a[d][z][v]
                rhs=root**2*p[x]*q[x]*p[z]*q[z]
                assert lhs==rhs
                bridge_count+=1
                ad+=long*rt(lhs)/(K[s]*K[L])
    # The stronger finite-R version, checked with a lower bound on the root.
    assert ad**(k*m)*K[s]**(k*m+m+k)>=K[R]**(m+k)
    assert ad<=1/K[s] and ad>0

    @lru_cache(None)
    def mean(r):
        return average((a[r][x][y]*a[R-r][x][y]/K[R],a[r][x][y])
                       for x,y in product(U,repeat=2) if a[R-r][x][y])
    correction=sub(mean(R),mean(R-h))
    assert correction[1]<0
    cs=[]
    for r in range(h,d+1,h):
        q=average((a[h][W][x]*a[r][x][y]*a[R-h-r][y][W]/K[R],
                   a[r][x][y]*a[R][W][W]/(a[h+r][W][y]*a[R-h][W][x]))
                  for W,x,y in product(U,repeat=3))
        b=add(sub(mean(r),mean(r+h)),correction)
        assert max(q[0],b[0])<=min(q[1],b[1])
        assert q[0]>0 and (not cs or q[1]<cs[-1][0])
        cs.append(q)
    assert len(cs)==2*k
    assert 2*k*cs[-1][1]<=sum(p[1] for p in cs)<=logbox(K[s]/K[R])[0]
    # The one-sided negative moment used in BACKTRACK, with n=2k integer
    # powers before Cauchy. No floating-point square-root exponents are used.
    for i in range(2,2*k+1):
        r=i*h
        left=sum(a[r][x][y]**2*(a[r][x][y]/a[r+s][x][y])**(i-1)
                 for x,y in product(U,repeat=2))
        right=sum(a[r-h][x][y]**2*(a[r-h][x][y]/a[r+h][x][y])**(i-2)
                  for x,y in product(U,repeat=2))
        assert left<=right<=K[s]
    return bridge_count,len(cs),int(ad*10**12)


def main():
    total=terms=levels=0
    sample=[]
    for (w,t),h,k,offset in product([((1,2),F(3,4)),((1,2,3),F(7,8)),
                                     ((3,1,4),F(9,10))],[1,2],[1,2,3,7],[0,1]):
        m=2*k+offset
        count,steps,ad=run(w,t,h,k,m)
        terms+=count
        levels+=steps
        total+=1
        if k==7 and h==1:
            sample.append(dict(ground_vector=w,t=str(t),k=k,m=m,
                               lower_affinity_times_1e12=ad))
    return dict(circles=total,radical_terms=terms,conditional_steps=levels,
                correction_strict=total,examples=sample)


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
