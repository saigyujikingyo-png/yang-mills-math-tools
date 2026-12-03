"""Price the same missing direction twice using positive roots, without changing it."""
from fractions import Fraction as Q
from math import isqrt
import json
from common import cheb
from rational import sq, solve
from stencil import times


def priced(g,c,n):
    x=Q(isqrt(int(c*g*10**76)),10**38)
    assert x*x<=c*g<(x+Q(1,10**38))**2
    err=1/cheb(n,Q(3))
    a=max(0,1-err/x)
    t=a*g/(2*(1+err)**2)
    return dict(scale=str(t),lower_1e33=int(t*c*a*10**33))


def test():
    b,e=Q(5,24),Q(3,44)
    rho=(b*b-5*e*e/3)/(Q(319,4)-b*b)
    chi=(1+rho)*rho**3*(b-e)**2
    h=chi**2/24
    old=288*Q(1,2**422)/h**2
    assert 0<old<Q(161,10**77)
    r=1+3*old
    c=Q(353553390593273762,10**18)
    assert 0<8*c*c<1
    g=2*h/12
    cost={}
    for n in (17,18,19,20,24):
        cost[n]=dict(position=priced(3*g/r**2,c,n),locked=priced(9*g/r**4,c,n))
    for n,wanted in [(17,(0,2311000)),(18,(6934300,26055300)),(24,(11394700,34184300))]:
        for j,label in enumerate(('position','locked')):
            assert cost[n][label]['lower_1e33']>=wanted[j]
    prices=0
    def check(p,d,l):
        nonlocal prices
        for i in range(17):
            s=Q(i,16)
            K=[[s**(l*abs(a-b)) for b in range(len(p))] for a in range(len(p))]
            r=sq(K,p)
            sub=sum(z*s**(d+l*j+1) for j,z in enumerate(p))**2
            assert 0<=r-sub<=r<=sum(z*z for z in p)
            prices+=1

    # Test exact generalized eigenvectors and old blind moments on the same measures.
    atoms=[Q(i,7) for i in range(1,8)]
    count=0
    for k in range(2,8):
        for l in (1,2,3):
            for d in (0,1,3):
                def moment(n):
                    return sum((i+1)*s**n for i,s in enumerate(atoms[:k]))
                G=[[moment(d+l*(i+j)) for j in range(k)] for i in range(k-1)]
                p=[v[0] for v in solve([r[:-1] for r in G],[[-r[-1]] for r in G])]+[Q(1)]
                assert all(not sum(x*y for x,y in zip(row,p)) for row in G)
                check(p,d,l)
                for a in atoms[:k]:
                    p=[Q(1)]
                    for s in atoms[:k]:
                        if s!=a:
                            p=times(p,[-s**l,1])
                    check(p,d,l)
                    for step in (1,3):
                        for i in range(k):
                            assert sum(v*(moment(2*d+l*(i+j)+step)-a**step*moment(2*d+l*(i+j)))
                                       for j,v in enumerate(p))==0
                        count+=1
    assert sq([[Q(1)]*3 for _ in range(3)],[1,1,1])==9>3
    return dict(tables=54,eigenvectors_with_steps=count,axis_prices=prices,
                old_error=str(old),old_error_upper='1.61e-75',new=cost,chains=0)


if __name__=='__main__':
    print(json.dumps(test(),indent=2,sort_keys=True))
