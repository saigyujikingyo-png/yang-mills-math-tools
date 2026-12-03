"""Two true traces on a single section and a separated-four-point bridge."""
from fractions import Fraction as F
from itertools import product
import json


def f(u):
    return u*u/(2-u*u)


def g(u):
    return (4*u+3*u*u)/(2-u*u)


def iteration(u):
    return f(g(g(g(u))))


def witness(denominator, numerator, missing=0):
    """Denominator is Tr K^n, numerator is Tr K^(2n). All inputs rational."""
    dn,nu,delta = map(F,[denominator,numerator,missing])
    if not (dn>0 and 0<nu<=dn**2 and 0<=delta<1):
        raise ValueError("inconsistent positive heat traces or loss")
    lower=(1-delta)**2*nu/dn**2
    return lower, lower>=F(75,76)


def base():
    for d in range(1,9):
        assert 4*sum(2**(d-1-k)*9**k for k in range(d)) == 4*(9**d-2**d)//7
    assert 4*(9**4-16)//7==3740 and 27*4<=7480
    a=F(1,75)
    steps=[a]
    for _ in range(3):
        u=steps[-1]
        assert g(u)==(1+u)**2*(1+f(u))-1
        steps.append(g(u))
    assert max(steps)<F(1,8)
    gain=iteration(a)/a**2
    assert gain<F(75,2)
    assert witness(100,10000,F(1,200))[1] and not witness(100,10000,F(1,100))[1]
    # Optional, less demanding threshold at a lower physical rate.
    slow=F(1,43)
    assert iteration(slow)/slow<F(99,100)
    return dict(old=3740,levels=list(map(str,steps)),ratio=str(gain),
                gain=float(gain),last=float(iteration(a)/a),
                alternate=float(iteration(slow)/slow))


def spectra():
    pairs=saturated=0
    for raw in product(range(1,9),range(9),range(9),range(9)):
        if list(raw)!=sorted(raw,reverse=True):
            continue
        w=[F(v,sum(raw)) for v in raw]
        s=sum(x*x for x in w)
        d=sum(x**4 for x in w)
        assert 2*(s*s-d)<=(1-s)**2
        u=1/s-1
        assert (1-w[0])/w[0]<=u
        if u<=1:
            assert s*s/d-1<=f(u)
            if raw[2]==0:
                assert s*s/d-1==f(u)
                saturated+=1
        pairs+=1
    return dict(spectra=pairs,sharp=saturated)


def bridge():
    count=0
    for x,y in [(F(1,3),F(1,8)),(F(1,2),F(1,2)),(F(1,4),F(1,10))]:
        lam=[F(1),x,y]
        for N,t,s,w in [(16,4,2,1),(24,5,3,2),(28,6,4,0)]:
            Z=sum(a**N for a in lam)
            u=sum(a**(N//2) for a in lam[1:])
            for i in range(1,25):
                B=[[F((i*(j+1)+k*k+2*i*k+1)%11-5) for j in range(3)] for k in range(3)]
                B[0][0]=-sum(lam[j]**(N-w)*B[j][j] for j in (1,2))
                def middle(k):
                    return [[sum(B[a][j]*B[b][j]*lam[j]**(k-w) for j in range(3))
                             for b in range(3)] for a in range(3)]
                def corr(k):
                    D=middle(k)
                    return sum(lam[j]**(N-k-w)*D[j][j] for j in range(3))/Z
                D=middle(t)
                def four(p):
                    return sum(lam[a]**p*lam[b]**(N-2*t-2*w-p)*D[a][b]**2
                               for a in range(3) for b in range(3))/Z
                midpoint=four(N//2-t-w)
                fixed=four(t-w)
                exc=sum(lam[a]**(N-t-w)*D[a][a] for a in (1,2))/Z
                assert exc**2<=u**2*midpoint<=u**2*fixed
                assert B[0][0]**2/Z<=u**2*corr(s)
                rem=corr(t)-(x**(t-s)+u**2)*corr(s)
                assert max(0,rem)**2<=u**2*fixed
                count+=1
    return count


if __name__=='__main__':
    print(json.dumps(dict(doubling=base(),**spectra(),bridge=bridge()),indent=2))
