"""A continuous SU(2) edge test of the local tube identity. Fractions only in bounds."""
import json
from fractions import Fraction as Q
from math import factorial as f,comb,ceil
def b(l,beta):
    u=(beta/2)**l/f(l+1);lo=u
    for k in range(1,29):
        u*=beta**2/(4*k*(l+k+1))
        lo+=u
    ratio=beta**2/(4*29*(l+30))
    assert 0<=ratio<1
    return lo,u*ratio/(1-ratio)
def monomial(n):
    # x^n = sum c_l U_l(x), c_l nonnegative. Use the integer fusion rule.
    c=[Q(1)]
    for _ in range(n):
        a=[Q()]*(len(c)+1)
        for k,t in enumerate(c):
            a[k+1]+=t/2
            if k:a[k-1]+=t/2
        c=a
    assert sum((k+1)*x for k,x in enumerate(c))==1
    return c
def test(beta,c,N=35,M=39):
    # f(x,y)=x0*y0. Differentiate the Haar integral of E_{N+1}(c*x0+beta*x.y).
    coeff=[Q()]*(N+2)
    for i in range(1,(N+1)//2+1):
        for j in range(i):
            t=Q(2*i,4**i*f(i)*f(i+1))*comb(i-1,j)*(c*c+beta*beta)**(i-1-j)*(2*c*beta)**j
            coeff[j+1]+=t*c;coeff[j+2]+=t*beta
    # Independent beta-monomial expansion at y = north and south.
    for y in [-1,1]:
        val=sum(v*y**j for j,v in enumerate(coeff))
        assert val==y*sum((c+y*beta)**l/f(l)*monomial(l+1)[0] for l in range(1,N+1,2))
    T=[Q()]*(N+2)
    for i,v in enumerate(coeff):
        for l,w in enumerate(monomial(i)):T[l]+=w*v
    norm=inversion=Q()
    for l,t in enumerate(T):
        lo,err=b(l,beta)
        norm+=(l+1)*abs(t/lo);inversion+=(l+1)*abs(t/lo)*err
    U=c+beta
    # Z = integral exp((c e0+beta y).x) at least 1 for this single pin.
    tail=3**ceil(U)*U**(N+1)/f(N+1)
    extra=norm*3**ceil(c)*c**(M+1)/f(M+1)
    bound=tail+inversion+extra
    assert bound<Q(1,10**10)
    return dict(beta=str(beta),past_pin=str(c),N=N,M=M,
                character_cut=max(i for i,z in enumerate(T) if z),
                error_ceil_per_1e30=ceil(bound*10**30),
                norm_upper_ceil=ceil(norm*3**ceil(c)))
if __name__=='__main__':
    assert __debug__
    print(json.dumps([test(beta,Q(c)) for beta in (Q(2),Q(2299188,10**6),Q(2510363,10**6),Q(3))
                      for c in range(4)],indent=2,sort_keys=True))
