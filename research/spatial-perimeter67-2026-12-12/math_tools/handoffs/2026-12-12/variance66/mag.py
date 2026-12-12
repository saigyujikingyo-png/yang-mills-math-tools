"""Wilson magnetic constants for a 4^3 slice, retaining full beta at every step."""
import os,sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../variance65'))
from fractions import Fraction as F
from costs import bessel,sqrtceil,ceilq,f
from sharp import fsq,face


def end(b):
    lo=bessel(2,b)[0]/bessel(1,b)[1]
    hi=bessel(2,b)[1]/bessel(1,b)[0]
    t=ceilq(hi,10**8)
    u=ceilq(b/(4*lo),10**9)
    eta=(1+b*b/24)/(1+b*b/(6*(8+b*b/10)))
    e=sqrtceil(eta,10**10)
    assert F(3,4)*u*u<=1 and 1<e and t*F(2,3)*e*e<F(1,5)
    return t,F(2,3),e


def start(b):
    assert 12*b*b<16 and (4*b)**2<=F(40,3)
    A=ceilq((4*b)**2)
    for step in range(50):
        A=min(A,ceilq(b*b*(4+12*f(A))))
    return A


def upper(b,verbose=False):
    t=end(b)[0]
    c=ceilq(f(start(b)))
    H=ceilq(f(16*b*b))
    R=f(9*b*b)
    factor=[ceilq(face(b,k)**2*R**(k-2)) for k in (2,3,4)]
    d=F(10,7)
    m=F('.0166')
    p=[m*192**2*24-6*48**2,
       m*(192**2*d+2*192*12*24)-2*6*48-48**2*(d+3)/4,
       m*(12**2*24+2*192*12*d)-6-2*48*(d+3)/4,
       m*12**2*d-(d+3)/4]
    z=F('3.315')
    assert p[3]>0 and p[2]>0 and (p[1]+3*p[3]*z*z)**2<4*p[2]*(p[0]-2*p[3]*z**3)
    for step in range(9):
        A=ceilq(b*b*(4+12*c))
        U=ceilq(b*b*(3+6*c))
        q=ceilq(F(1,4)+3*A/(4*(24+d*A)))
        o=ceilq(f(A))
        O=ceilq(m*A)
        pi=ceilq(b*b*(3*q+6*o+A/(48+A))/16)
        L=ceilq(o*H)
        for _ in range(9):
            C=ceilq(b**4*(16+96*c+24*q+96*O+24*L))
            L=min(L,fsq(A,C))
        T=fsq(U,b**4*(9+36*c+12*q+24*O))
        v2,v3,v4=(ceilq(a*T) for a in factor)
        if step<8:
            cost=t*t+2*t*sqrtceil(v4)
            c=min(c,ceilq((2*min(o,cost+v2)+min(o,cost+v3))/3))
    assert 0<v4<=pi
    xs=[q,pi]+[min(pi,a) for a in (v2,v3,v4)]
    assert xs==sorted(xs,reverse=True) and 0<L<O<pi<o<q<1
    z=C/A
    assert 0<z<=16
    Q=ceilq(F(1,4)+F(3,4)*A*z/(24+d*z)**2)
    assert o<Q<q
    if verbose:
        print('A U C H q Q o O L',*[float(k) for k in (A,U,C,H,q,Q,o,O,L)])
        print('faces',*[float(k) for k in xs])
    return H,C,q,Q,o,O,L,xs


from functools import lru_cache

UNIT=10**16


def scale(x):
    return (x.numerator*UNIT+x.denominator-1)//x.denominator


@lru_cache(None)
def profiles(b):
    H,C,q,Q,o,O,L,X=upper(b)
    y=16*b*b
    cap=F(1,4)+3*y/(4*(24+F(10,7)*y))
    # On [0,16], f^3/y^2 has its maximum at the smaller root of y^2-128y+768.
    lo,hi=F('6.3111'),F('6.3113')
    poly=lambda z:z*z-128*z+768
    assert poly(lo)>0>poly(hi)
    assert hi*((48+lo)/(192+12*lo))**6<F('.00044')
    B=[Q,O,L,min(L*H,C*F('.00044'))]+[min(L,C*(H/y)**2)*H**(j-2) for j in range(4,42)]
    R=[q,o]+B[2:]
    assert all(x==sorted(x,reverse=True) for x in (B,R))
    spare=[scale(w*cap) if k>=2 else scale(w) for k,w in enumerate(B)]
    return tuple(map(scale,B)),tuple(map(scale,R)),tuple(spare),tuple(map(scale,X))


def normalized(b):
    t,_,_=end(b)
    eps=sqrtceil(upper(b)[-1][4])
    assert eps<t and 4>3072*t**6
    return 1+768*t**4*(t-eps)**2


if __name__=='__main__':
    b=F('.826')
    upper(b,True)
    print(profiles(b)[0][:7],float(normalized(b)))
