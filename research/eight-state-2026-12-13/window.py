"""Exact finite tests for the rectangular weights, reduced-angle arithmetic and prime alphabet."""
from fractions import Fraction as Q
from itertools import combinations,product
from math import gcd
from collections import Counter
import json
from twist import require


def coeff():
    for i in range(201):
        x=Q(i,200)
        w4=x**3
        w3=3*(x**3-x**4)
        w2=6*x*x*(1-x)**2
        w1=1-w4-w3-w2
        require(w1==(1-x)**3*(1+3*x) and min(w1,w2,w3,w4)>=0,"simplex")
        require(w1+2*w2+3*w3+6*w4==1+6*x*x-x**3,"weights")
        require(1+6*x*x-x**3<=6,"baseline")
    return 201


def dyadic():
    n=0
    for r in range(2,12):
        for s in range(1,7):
            b,c=2**r,2**s
            for k in range(1,b):
                m=1
                rel=[]
                for d in (b,b*c,b*c*c):
                    d_i=d//gcd(k*m,d)
                    rel.append(d_i)
                    m*=d_i
                require(rel==[b//gcd(k,b),c,c],"actual relative orders")
                n+=1
    return n


def slopes():
    n=0
    for A in range(1,31):
        a=Q(A,30)
        for D in range(A):
            d=Q(D,30)
            s=min(a-d,3*(1-d)/4)
            best=min(2+4*(a-d)/3,3-d)
            require(2*min(1+2*s/3,2-2*s/3-d)==best,"limit")
            for i in range(11):
                z=d*i/10
                h=1-s/3
                l=[s+z,h,h,h-z]
                require(min(l)>0 and sum(l)==3,"volume")
                require(2*sum(sorted(l)[:2])>=best,"two lengths")
                n+=1
    return n


def words(p,j):
    power=[p**i for i in range(j)]
    for data in product(range(p),repeat=2*(j-1)):
        a=[0]+list(data[:j-1])
        b=[0]+list(data[j-1:])
        c=[(a[i-1]+(b[i-2] if i>=2 else 0))%p for i in range(1,j+1)]
        yield (sum(x*y for x,y in zip(power,a[1:]+[b[-1]])),
               sum(x*y for x,y in zip(power,b[1:])),
               sum(x*y for x,y in zip(power,c)))


def test(p,j):
    d=p**j
    orders=[d//gcd(k,d) for k in range(d)]
    def good(v):
        return len({orders[k%d] for k in v}-{1})>=2
    code=list(words(p,j))
    require(len(code)==len(set(code))==p**(2*j-2),"code size")
    count=0
    for a,b in combinations(code,2):
        require(good([x-y for x,y in zip(a,b)]),"difference")
        count+=1
    h={((a+d//p*b)%d,(a+d//p*c)%d,a) for a in range(d) for b in range(p) for c in range(p)}
    require(not any(good(v) for v in h) and len(h)*len(code)==d**3,"packing dual")
    dual={((p*x)%d,(p*y)%d,(-p*(x+y))%d) for x in range(d//p) for y in range(d//p)}
    require(len(dual)==len(code),"annihilator size")
    gen=((1,1,1),(d//p,0,0),(0,d//p,0))
    require(all(sum(x*y for x,y in zip(a,b))%d==0 for a in gen for b in dual),"annihilator")
    require(all([0 if i==0 else 1 for i in c].count(1)>0 for c in code if c!=(0,0,0)),"origin")
    # For the smallest grid confirm each character by cyclotomic division.
    chars=0
    if (p,j)==(3,2):
        for v in product(range(d),repeat=3):
            vcounts=Counter(sum(x*y for x,y in zip(v,w))%d for w in dual)
            if v in h:
                require(vcounts[0]==len(dual),"trivial restricted character")
            else:
                require(all(vcounts[k]==vcounts[k+d//p]==vcounts[k+2*d//p]
                            for k in range(d//p)),"cyclotomic factor")
            chars+=1
    return dict(p=p,j=j,size=len(code),pair_tests=count,dual=len(dual),character_tests=chars)


def report():
    return dict(simplex=coeff(),dyadic=dyadic(),slopes=slopes(),
                codes=[test(p,j) for p,j in ((3,2),(3,3),(3,4),(5,2),(5,3),(7,2))])


if __name__=='__main__':
    print(json.dumps(report(),sort_keys=True,indent=2))
