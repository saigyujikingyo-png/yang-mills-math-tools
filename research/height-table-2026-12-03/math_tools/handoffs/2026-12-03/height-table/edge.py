"""Rational Laguerre first-root bounds and independent confluent Gram enclosures."""
from fractions import Fraction as Q
from math import factorial as fac
from itertools import product
import json
from height import pencil


def first(n,alpha):
    # Signed leading minors of the symmetric Jacobi matrix minus xI.
    def below(x):
        d,e=Q(1),alpha-x
        if e<=0:
            return False
        for j in range(1,n):
            d,e=e,(alpha+2*j-x)*e-j*(j+alpha-1)*d
            if e<=0:
                return False
        return True
    l,u=Q(0),Q(alpha)
    assert below(l) and not below(u)
    for _ in range(48):
        m=(l+u)/2
        if below(m):
            l=m
        else:
            u=m
    return l,u


def interval(n,alpha,tau):
    a=alpha-1
    c=1/tau
    if alpha<2 or tau<=0 or n<1:
        raise ValueError
    lo,hi=first(n,alpha)
    u,v=Q(0),Q(1)
    for _ in range(50):
        m=(u+v)/2
        if m*(a+c+n*m)<=c:
            u=m
        else:
            v=m
    d=(a+n*u)/(1-u)
    t=d-(alpha-lo)/2
    assert t>0
    y=lo*t/(1+t)
    return y/(c+y),min(Q(1),tau*hi)


def confluent(n,alpha,tau):
    def gram(t):
        return [[Q(fac(alpha+i+j-1))/(1+t)**(alpha+i+j)
                 for j in range(n)] for i in range(n)]
    return pencil(gram(0),gram(tau))


def test():
    count=0
    for n,al,t in product(range(1,7),(2,4,8),(Q(1,5),Q(1,2),Q(2))):
        lo,hi=interval(n,al,t)
        a,b=confluent(n,al,t)
        assert lo<=b and a<=hi
        count+=1
    a,b=confluent(3,2,Q(1,2))
    assert a>Q(323847,10**6)
    table={}
    for n in [1,2,3,4,8,12,24,64,128,256]:
        l,u=interval(n,2,Q(1,2))
        row={'k_times_loss_millionths':[int(10**6*n*l),-int((-10**6*n*u)//1)]}
        if n<=12:
            x,y=confluent(n,2,Q(1,2))
            row['exact_loss_enclosure']=[str(x),str(y)]
        table[n]=row
    return dict(gram_comparisons=count,alpha2_h_equals_L=table)


if __name__=='__main__':
    print(json.dumps(test(),sort_keys=True,indent=2))
