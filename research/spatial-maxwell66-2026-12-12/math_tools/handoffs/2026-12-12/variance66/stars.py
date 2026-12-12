"""One-sided exact-label diagonal tilts and an independent black-star amplitude."""
from math import comb,factorial
from functools import lru_cache
from mag import F,bessel,end,upper,sqrtceil,ceilq
from budgets import MASKS,N,repeat
from cover import CUTS
from visits import exact

SCALE=10**25


def ceiling(x):
    return (x.numerator*SCALE+x.denominator-1)//x.denominator


def sixth(U,V,mu):
    return mu**6+V*sum(comb(6,i)*mu**(6-i)*U**(i-2) for i in range(2,7))


def minimal(test):
    a=0
    den=10**10
    b=4*den
    assert test(F(b,den))
    while a+1<b:
        j=(a+b)//2
        if test(F(j,den)):b=j
        else:a=j
    return F(b,den)


@lru_cache(None)
def multiply(a,b):
    out=[0]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        if x:
            for k,y in enumerate(b):
                if y:
                    add=x*y
                    for l in range(abs(j-k),j+k+1,2):
                        out[l]+=add
    return tuple(out)


def haar(rows):
    v=(1,)
    for u in rows:v=multiply(v,u)
    return F(v[0],SCALE**len(rows))


@lru_cache(None)
def angles(b,eps):
    bs=[F(1)]+[bessel(n+1,b)[1]/bessel(1,b)[0] for n in range(1,16)]
    assert b<1 and F(18,17)**2*b/36<F(1,2)
    tail=2*17**2*(b/2)**16/factorial(17)
    assert sum((j+1)**2*x for j,x in enumerate(bs))+tail<3
    err=6*tail*3**5
    table=[]
    for power in (1,2):
        A,B,C=([scale]+bs[1:] for scale in (eps,F(1),F(1)))
        C[1]*=eps
        table.append(tuple(tuple(ceiling((i+1)*x**power) for i,x in enumerate(seq)) for seq in (A,B,C)))
    S={}
    for j in range(7):
        for l in range(7-j):
            if j+l==1:continue
            mu=eps**j
            U,V=[haar([a]*j+[c]*l+[d]*(6-j-l))+err-mu**p for p,(a,c,d) in enumerate(table,1)]
            assert U>=0 and V>=0
            S[j,l]=sixth(U,V,mu)
            if j+l==0:
                star0=(U,V)
    mult=240*(sum((n+1)**2*bs[n]**4 for n in range(2,16))+tail)
    return star0,S,mult


def residual(b):
    (U,V),S,mult=angles(b,F(0))
    a=F(4)
    sixth_star=sixth(a*U,a*a*V,F(1))
    bound=minimal(lambda z:z**6>=sixth_star)
    return ceilq((1-1/a)*mult+(bound**32-1)/a**3)


@lru_cache(None)
def factors(b,eps):
    _,S,_=angles(b,eps)
    star=minimal(lambda z:z**6>=S[0,0])
    sigma=minimal(lambda z:z**12*star**6>=S[2,0])
    def enough(tau):
        if tau<1:return False
        for (j,l),v in S.items():
            m=max(1,(j+1)//2+l)
            if v>(star*sigma**j*tau**(2*(m-1)))**6:return False
        return True
    tau=minimal(enough)
    return ceilq(star**32),sigma,tau


def rare(b,cut,degree):
    eps=F('.16') if degree else F(0)
    scale,sigma,tau=factors(b,eps)
    t,gamma,e=end(b)
    Q=upper(b)[3]
    x=gamma*tau
    y=sqrtceil(x)*e
    assert sigma<y and 0<x<1 and cut>=10
    total=F(0)
    for i in range((cut+1)//2,N):
        n=2*i
        raw=sum(comb(3,h.bit_count())*exact(h)[0][i][0] for h in MASKS)
        corr=F(0)
        if n>cut:
            R=sum(comb(3,h.bit_count())*repeat(h)[i][0] for h in MASKS)
            corr=x*R*(sigma**cut*y**(n-cut)-sigma**n)/(n-cut)
        total+=t**n*(sigma**n*raw+corr)
    return ceilq(2*Q*scale*total/(eps**degree))


if __name__=='__main__':
    b=F('.826')
    print('diagonal',float(residual(b)))
    for eps in [F(0),F('.16')]:
        print('tilt',float(eps),*[float(x) for x in factors(b,eps)])
    for cut,floor in CUTS:print(cut,float(rare(b,cut,floor-1)))

