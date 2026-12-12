#!/usr/bin/env python3
"""Exact tests of the fair-prior, deletion and finite-lookahead estimates."""
import random
from fractions import Fraction as F
from math import isqrt, log, cosh, acosh, sqrt


def fair():
    rng=random.Random(6302)
    n=nt=ne=0
    def norm(x):
        z=sum(x)
        return [F(a,z) for a in x]
    def h(p,s,t):
        return sum(x*y/(x+t*y) for x,y in zip(p,s))
    def angle(p,s):
        return 1-2*h(p,s,F(1))
    bars=[]
    for u in (F(94636,100000),F(93724,100000),F(93672,100000)):
        d=(1-u*u)/(3+u*u)
        b=10**12
        # Certified lower decimal for 1-sqrt(u).
        k=isqrt(u.numerator*b*b//u.denominator)
        c=F(b-k-1,b)
        assert (1-c)**2>u and (1-c-F(1,b))**2<=u
        print("purity",str(u),"D <",str(d),"%.12f"%d,
              "safe prefix %.12f"%c)
        bars.append(d)
    assert bars[0]==F(65251719,2434748281)
    for size in range(2,8):
        for j in range(50):
            a=[rng.randint(1,23) for _ in range(size)]
            b=[rng.randint(1,23) for _ in range(size)]
            if size==2:b=a[::-1]
            sa=sum(x*x for x in a)
            sb=sum(x*x for x in b)
            u2=F(sum(x*y for x,y in zip(a,b))**2,sa*sb)
            p=norm([x*x for x in a])
            q=norm([x*x for x in b])
            s=norm([x*y for x,y in zip(a,b)])
            d=(angle(p,s)+angle(q,s))/2
            assert u2>=(1-3*d)/(1+d)
            if size==2:
                assert u2==(1-3*d)/(1+d)
                ne+=1
            for t in (F(2,3),F(1,100),F(1),F(19,13)):
                assert h(p,s,t)+h(q,s,u2/t)==1
            for zeta in (F(0),F(1,200),F(1,20),F(1,4)):
                # Identical reports are stronger than any positive-tail comparison.
                K=1-zeta
                aa=(1+d)/(1-d)
                L=2*K-aa
                if L<=0:continue
                def estimate(t):
                    return t*(L-zeta*t)/(aa-K+t)
                de=zeta+K*d
                assert estimate(L)==L*L
                assert estimate(1)==(1-3*de)/(1+de)
                for i in range(9):
                    assert estimate(L+F(i,8)*(1-L))<=u2
                    nt+=1
            n+=1
    print("fair laws",n,"sharp symmetric cases",ne,"interior and endpoint tests",nt)
    # (17), floating verification of the conjugate and quadratic relaxation only.
    nt=0
    for y in (1.e-5,.08,.5,1,7,23,90,313):
        z=acosh(pow(2.718281828459045,y))
        assert z*z<=y*y+2*y+1.e-10
        for gamma in (.001,.02,.125,.35,.9):
            d=max(0.,y-gamma*z)
            v=(d+gamma**2+gamma*sqrt(d*d+2*d+gamma*gamma))/(1-gamma**2)
            assert v>=y-1.e-10
            q=(log(1+gamma)-log(1-gamma))/2
            h=((1+gamma)*log(1+gamma)+(1-gamma)*log(1-gamma))/2
            assert abs(q*gamma-log(cosh(q))-h)<1e-14
            nt+=1
    print("KL conjugate diagnostics (floating)",nt)


def matching():
    # x=m log(r). Center mass restores rational x*=m log(r0) by symmetry.
    def A(a,r):
        m=len(a)-1
        w=[x*r**(2*i-m) for i,x in enumerate(a)]
        return sum(w),sum(x*F(2*i-m,m) for i,x in enumerate(w))
    n=eq=sides=0
    for m in range(1,11):
        for c in ((F(1,2),) if m==1 else (F(1,4),F(1,8),F(1,16))):
            a=[c]+([(1-2*c)/(m-1)]*(m-1) if m>1 else [])+[c]
            assert sum(a)==1
            for s in (F(101,100),F(3,2),F(3),F(20)):
                M=((s**m+s**(-m))/2)**2
                t=1-1/M
                A0,B0=A(a,s)
                G=A0*A0-B0*B0
                W=4*c*c*(M-1)
                lower=W/(W+G)
                upper=1-1/(A0*A0)
                assert 4*c*c*t<=lower<=upper<=t
                for shift in (F(1,3),F(7,8),F(1),F(9,8),F(4)):
                    vals=[A(a,shift*ss) for ss in (s,1/s)]
                    z4=sum(y*y for x,y in vals)/sum(x*x for x,y in vals)
                    assert z4>=lower
                    if shift==1:
                        assert z4<=upper
                        if m<=2:
                            assert z4==lower
                            eq+=1
                    n+=1
                if m==2 and c==F(1,4):
                    root=(s**m+s**(-m))/2
                    assert lower==(root-1)/(root+1)
                # Nonconstant symmetric center energies, with a mass at smaller |x|.
                # Choose the mixture weight to realize exactly M(s).
                b=2*s
                M2=((b**m+b**(-m))/2)**2
                w=(M-1)/(M2-1)
                mix=[(w/2,b),(w/2,1/b),(1-w,F(1))]
                for shift in (F(1),F(2),F(1,2)):
                    u=[(p,*A(a,shift*r)) for p,r in mix]
                    z4=sum(p*y*y for p,x,y in u)/sum(p*x*x for p,x,y in u)
                    assert z4>=lower
                    if shift==1:assert z4<=upper
                    sides+=1
    print("two energies",n,"sharp cases",eq,"three energies",sides)


def geometry():
    count=0
    for A in (1,3,17,103):
        for d in (0,1,2,4,8):
            for n in (1,2,5,11,24):
                lam=F(1,A) if d==0 else F(1,4*(A+d))
                q=1/(1+lam)
                theta=F(0) if d==0 else F(1)
                if d:assert (1+theta)*A*lam+((1+lam)**d-1)/theta<=1
                p=[(1-q)*q**i/(1-q**n) for i in range(n)]
                assert sum(p)==1
                end=max(n,n-1+d)
                for i in range(end):
                    charge=-sum(p[i+1:])
                    if i<n:charge+=(1+theta)*A*p[i]
                    if d:charge+=sum(p[j]/theta for j in range(n) if j<=i<j+d)
                    assert charge<=q**n/(1-q**n)
                    count+=1
    print("lookahead coefficient checks",count)
    n=0
    for h1,h2 in ((1,1),(2,1),(1,2),(4,1),(3,2),(7,4)):
        ell=F(h2,h1)
        l=max(0,1-ell**2)
        for j in range(101):
            u=F(j,101)
            k=(1-u**2)/(1+(ell**2-1)*u)
            assert k<=2 and (2-k)**2>=k*k*(1-l*l)
            n+=1
    # (22), fixed rational rows with unequal h and arbitrary weights.
    h=(1,2,4,1)
    a=(1,4,9,16)
    v=[[F(1,(i+1)*h[j]) for j in range(i+1)] for i in range(4)]
    C=max(sum(a[i]*v[i][j]**2 for i in range(j,4)) for j in range(4))
    for j in range(1,101):
        d=(j,101-j,1,j*j)
        val=sum(F(a[i])/sum(F(h[k]**2,d[k]) for k in range(i+1)) for i in range(4))
        assert val<=C*sum(d)
    print("two-distance tests",n,"four-distance witnesses",100)
    print("OK exact algebra and separate KL diagnostics")


if __name__=="__main__":
    fair()
    matching()
    geometry()
