#!/usr/bin/env python3
"""Independent finite checks of thermal factors and conditional projection."""
import math
from fractions import Fraction as F
from itertools import combinations
from math import factorial, log1p, exp, prod, log
from random import Random


def ratio(z):
    def bounds(n):
        s=t=(z/2)**n/factorial(n)
        for k in range(1,100):
            t*=z*z/(4*k*(n+k))
            s+=t
        r=z*z/(400*(100+n))
        assert r < 1
        return s,s+t*r/(1-r)
    return bounds(2)[0]/bounds(1)[1]


def exact():
    for k in range(2,44):
        for L in (k+1,k+7,2*k+1):
            v=F(0)
            for K in range(k,L+1):
                g=F(K+1,K)
                for i in range(4):
                    assert v==1-F(k**4,K**4)/g**i
                    v+=(1-1/g)*F(k**4,K**4)/g**i
    # Derivative bound on the original rectangle extension.
    assert F(5,3)/(F(5,3)-1)**4==F(135,16)
    for n in range(2,10002):
        L=(5*n+2)//3
        slope=F(3,5) if 3*L>=20 else F(71,125)
        assert int(F(1,2)+slope*L)==n
    # Local normalizer and six-pin directed constants.
    for b,A in [(F(2299188,10**6),F(16)),(F(2510363,10**6),F(86,5))]:
        assert (A-2)**2>=4+36*b*b
        t=b*b/(2*(A+b*b))
        assert (t-t*t/2)/A>F(727,100000)
        r=ratio(b)
        r6=ratio(6*b)
        assert r>F(47916,10**5) and r6>F(865,1000)
        # (24 sqrt(8/3)+6 sqrt(3))^2=1644+576 sqrt(2).
        assert F(1414214,10**6)**2>2
        lower=(3*r/2+r6/6)**2/(1644+576*F(1414214,10**6))
        assert lower>F(3,10**4)
        print("beta",b,"(46) >",int((t-t*t/2)/A*10**12)/10**12,"(47) >",int(lower*10**12)/10**12)
    assert F(5,16)>F(12,47)
    assert F(5,2)-F(3349,10000)>0 and (F(5,2)-F(3349,10000))**2>F(75,16)
    assert F(8)**2/20==F(16,5) and F(2,5)**2/6==F(2,75)
    assert F(2,75)/4/6==F(1,900)
    print("exact telescoping, 10000 roundings, n=1 exception and projected bounds OK")


def ell(z):
    return log1p(exp(-z))


def thermal():
    # Every axis has an exact positive binomial trace. There is no claim
    # of gauge invariance or an actual 4d Wilson measurement in this test.
    r=Random(7441)
    total=0
    absent=0
    resolved=0
    for trial in range(100):
        m=r.uniform(.54,1.82)
        h=r.uniform(.16,.48)
        def F0(*s):
            return sum((prod(s)//v)*ell(m*v) for v in s)+sum(
                prod(s)//(a*b)*ell(h*a*b) for a,b in combinations(s,2))
        L=r.randrange(6,21)
        n=r.randrange(3,L-1)
        n2=r.randrange(n,L+1)
        g=(L+1)/L
        u=n/L
        for i in range(3):
            a,b=[L+1]*i+[L]*(2-i)
            G=F0(L,L,a,b)
            D=F0(n,L,a,b)-u*G
            P=F0(L+1,n,a,b)-g*F0(L,n,a,b)
            Dg=F0(L+1,L,a,b)-g*G
            nxt=F0(n,L+1,a,b)-u*F0(L,L+1,a,b)
            assert abs(nxt-(g*D+P-u*Dg))<1e-8
            assert P<0 and Dg<0
            x=r.randrange(1,n)
            rr=x/L
            PX=F0(x,n,a,b)-rr*F0(L,n,a,b)
            DX=F0(x,L,a,b)-rr*G
            assert PX+1e-8>=u*DX-rr*D
            assert F0(x,n,a,b)<=a*b/(n*n)*F0(x,n,n,n)+1e-8
            total+=1
        X=[L+1]*3
        G=F0(L,*X)
        t=n2/L
        D=F0(n2,*X)-t*G
        Dg=F0(L+1,*X)-g*G
        actual=F0(n2,*X)-(t/g)*F0(L+1,*X)
        assert abs(actual-(D-(t/g)*Dg))<1e-8
        V=prod(X)
        correction=V*(g*ell(m*L)-ell(m*(L+1)))+sum(
            V//x*(g*ell(h*L*x)-ell(h*(L+1)*x)) for x in X)
        assert correction>=(g-1)*V*ell(m*L)>0
        assert abs(correction+Dg)<1e-8
        absent+=correction>0
        resolved+=abs(actual-D)>1e-8
        # Entropy bound with actual odds at n.
        L=(5*n+2)//3
        s=L/n
        z=[L]*3
        H=s*F0(n,*z)-F0(L,*z)
        for i in range(3):
            z[i]=r.randrange(2*n,4*n+1)
            H2=s*F0(n,*z)-F0(L,*z)
            assert 0<=H2+1e-8 and H2<=H*(z[i]/n-1)/(s-1)+1e-8
            H=H2
        assert 2*F0(n,*z)-F0(2*n,*z)<=H/(s-1)+1e-8
    assert absent==100
    print(total,"spatial comparisons,",absent,"nonzero fourth terms,",resolved,"above 1e-8, 100 entropy checks (floating)")


def bit():
    # q has two histories, two posterior laws per history. z has three values.
    r=Random(13)
    for _ in range(100):
        def law():
            v=[F(r.randrange(1,20)) for i in range(3)]
            return [t/sum(v) for t in v]
        a,b=law(),law()
        c=F(r.randrange(1,20),20)
        q=[c*x+(1-c)*y for x,y in zip(a,b)]
        sig=[F(r.randrange(-20,21),20) for i in range(3)]
        A,B,Q=[sum(x*y for x,y in zip(v,sig)) for v in [a,b,q]]
        assert c*A*A+(1-c)*B*B-Q*Q==c*(A-Q)**2+(1-c)*(B-Q)**2
    print("100 one-bit resampling identities (exact)")


if __name__=="__main__":
    exact()
    thermal()
    bit()
