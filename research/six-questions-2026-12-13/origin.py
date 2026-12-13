"""Small exact tests of the origin quotient. No fitted Wilson input."""
from functools import lru_cache
import json
from fractions import Fraction as F
from math import gcd,lcm
from itertools import product
from spectrum import root,require

def divs(n):
    return [d for d in range(1,n+1) if n%d==0]

@lru_cache(None)
def mob(n):
    return 1 if n==1 else -sum(mob(i) for i in divs(n)[:-1])

def rad(n):
    return max(i for i in divs(n) if mob(i))

def rem(p,Q):
    p=list(p)
    d=len(Q)-1
    require(Q[d]==1,"monic divisor")
    a=[0]*max(1,len(p)-d)
    while len(p)>d:
        m=len(p)-1-d
        a[m]=p[-1]
        if p[-1]:
            for i,x in enumerate(Q):p[m+i]-=x*a[m]
        p.pop()
    return a,p

@lru_cache(None)
def cyclo(n):
    P=[-1]+[0]*(n-1)+[1]
    for i in divs(n)[:-1]:
        P,r=rem(P,cyclo(i))
        require(not any(r),"factorization")
    return tuple(P)

def test_sum(prefix,b):
    q=prefix*b
    units=[x for x in range(q) if gcd(x,b)==1]
    d=rad(b)
    require(all(all(gcd((u+z)%q,b)==1 for z in range(0,q,d)) for u in units),"coset")
    require([v for v in divs(q) if all(gcd(1+z,b)==1 for z in range(0,q,v))]
            ==[v for v in divs(q) if v%d==0],"maximal subgroup")
    for p in range(q):
        s=[0]*q
        for u in units:s[p*u%q]+=1
        cn=0
        if not p%prefix:
            cn=prefix*sum(d*mob(b//d) for d in divs(gcd(b,p//prefix)))
        s[0]-=cn
        require(not any(rem(s,cyclo(q))[1]),"Fourier average")
        if b==d and b>2 and mob(b)==1 and p==q//b:
            require(cn!=0,"non-prime test")
        if b&(b-1)==0:
            require(cn==len(units)*(2*(p%q==0)-(p%(q//2)==0)),"dyadic")
    return q

def orders():
    rows=0
    tests=set()
    for b in product(range(2,6),repeat=3):
        pref=1
        for v in b:
            q=pref*v
            tests.add((pref,v))
            for k in range(q):
                if gcd(k,v)==1:
                    require(lcm(pref,q//gcd(k,q))==q,"order")
                    rows+=1
            pref=q
    tests.update((1,v) for v in range(2,31))
    return dict(orders=rows,denominators=len(tests),integer_modes=sum(test_sum(*x) for x in sorted(tests)))

def example(m,eps):
    q=m**3
    labels=range(1,q,m)
    N=len(labels)
    # Use translation invariance to sum a single row of each block.
    z=F(0)
    same=F(0)
    coarse=F(0)
    fl=fh=F(0)
    fine={a:F(0) for a in labels}
    off=N*(N-1)*q*eps**2
    for k in labels:
        K=[eps+4*(x==0)+int(x==k or x==q-k) for x in range(q)]
        z+=sum(v*v for v in K)
        for a in labels:
            fine[a]+=sum(v*K[(x+a)%q] for x,v in enumerate(K))
        # Forget the relative origin, retaining the entire block label.
        p=[sum(K[x]**2 for x in range(i,q,m)) for i in range(m)]
        for i,v in enumerate(p):
            u=p[(i+1)%m]
            fl+=root(u*v,False)
            fh+=root(u*v,True)
            if u+v:coarse+=2*u*v/(u+v)
            same+=v
    require(same==z,"disintegration")
    f={(a+off)/(z+off) for a in fine.values()}
    require(len(f)==1,"not homogeneous on the coset")
    f=f.pop()
    lo,hi,L=[(x+off)/(z+off) for x in (fl,fh,coarse)]
    require(0<f<=lo<=hi<=N*f and hi**2<=L<=lo,"erasure or fair posterior")
    if not eps:require(lo==hi==F(4,9)==N*f,"loss sharp")
    else:require(lo>F(99,100)*N*f,"positive kernel")
    return dict(m=m,eps=str(eps),N=N,f=str(f),F_lower=str(lo),F_upper=str(hi),
                posterior_residual=str(L),ratio_lower=str(lo/f),ratio_upper=str(hi/f))

def hidden():
    # Under each shift h, the two arms are independent given the true report r.
    # In the mixture neither the hidden shifts nor a predecessor may be shared.
    q=8
    W=[7,2,1,2,5,3,1,3]
    def joint(label):
        return {(r,h):F(W[(r-h)%q],4*sum(W)) for r in range(q)
                for h in range(label,q,2)}
    A,B=joint(0),joint(1)
    residual=F(0)
    cross=F(0)
    shared=F(0)
    for r in range(q):
        table={h:t for (i,h),t in {**A,**B}.items() if i==r}
        n=sum(table.values())
        hl=sum(t for h,t in table.items() if h%2==0)
        residual+=2*hl*(n-hl)/n
        cross+=sum(t*u*int((h-k)%2!=0) for h,t in table.items() for k,u in table.items())/n
        shared+=sum(t*int((h-h)%2!=0) for h,t in table.items())
    require(0==shared<cross==residual<=1,"hidden origin")
    return dict(true_L=str(residual),two_independent_posteriors=str(cross),shared_hidden_origin=str(shared))

def report():
    return dict(orders=orders(),positive_blocks=[example(5,F(i,10**6)) for i in (0,1)],
                hidden=hidden(),scope="translation-positive kernels, no Wilson measurement")

if __name__=="__main__":
    print(json.dumps(report(),sort_keys=True,indent=2))
