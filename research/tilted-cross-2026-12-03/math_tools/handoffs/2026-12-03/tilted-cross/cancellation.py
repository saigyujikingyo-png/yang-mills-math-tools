"""Seven rational moment controls. Identical transfer spectrum and C_0,...,C_3,
different sign only after including Pq. Auxiliary chains, not Wilson measures."""
from fractions import Fraction as Q
from math import isqrt
from itertools import product
import json
from signed import table, chains, S


def square_up(x):
    v=x*10**24
    return Q(isqrt(v.numerator//v.denominator)+1,10**12)


def controls(L,k,arr):
    result=table(L,k,arr)
    A={4:[4,6,8],6:[4,5,7,8]}[L][k]
    rho,s,t,alpha,la=result['coefficients']
    F=alpha-rho*(s-la+t*rho)
    a=result['a']+10**6
    y=max(Q(10**7),F*a-t*result['r']+10**7)
    r=(F*a-y)/t
    v=(la-s-t*rho)/t
    U=result['u']*Q(49,50)
    H=result['h']*Q(101,100)
    gam=H/U
    eps=Q(1,400)
    tau=Q((A*10**6-isqrt((A*A-4)*10**12))//2+500,10**6)
    # p = sqrt(a/S) X1, B=(P-rho)p=sqrt(r/S) X2 and z=sqrt(U/S) X3.
    # w = (y/a)p + sqrt(U/S)(gam X3 + eps X4).
    sigma2=r/a
    assert rho>0 and rho*v>sigma2 and rho+v<Q(1,10)
    assert rho+v+2*square_up(sigma2)<1
    assert alpha-rho*(s-la+t*rho)-t*sigma2==y/a
    assert la-s-t*(rho+v)==0
    assert a>=result['a'] and r>=result['r']
    assert U<=result['u'] and H>=result['h']
    assert y*y/a+U*(gam*gam+eps*eps)<result['v']
    assert all(l+4<q<h-4 for (l,h),q in zip(result['signed'],[0,0,0,y,0]))
    assert max(square_up(a/S),square_up(U/S))<Q(1,4)
    # u_+,u_- in [-1,1] giving exactly the stated p and q by half differences.
    max_q_over_p=(abs(Q(5,4)-s-t*rho)+abs(t)*square_up(sigma2)+square_up(U/a))
    ucap=(1+2*max_q_over_p)/Q('2.299188')+square_up(a/S)
    assert ucap<1
    assert Q(1)-A*(rho+v)>0
    verdict=[]
    for zeta in (Q(0),Q(1,10)):
        b=Q(1,5)
        assert gam>0 and gam*tau>eps**2 and (gam*tau-eps**2)*b>gam*zeta**2
        assert gam+tau+b+2*(eps+zeta)<1
        assert max(gam+eps,tau+eps+zeta,b+zeta)<Q(2,5)
        M33=1-A*gam+gam*gam+eps**2
        M34=eps*(gam+tau-A)
        M44=1-A*tau+tau*tau+eps**2+zeta**2
        assert M33>0 and gam*M33+eps*M34>0
        assert (M44>0)==(zeta!=0)
        assert (M33*M44-M34*M34>0)==(zeta!=0)
        verdict.append(M44)
    assert verdict[1]-verdict[0]==Q(1,100)
    return dict(L=L,mode=k,A=A,a=str(a),r=str(r),y=str(y),v=str(v),
                U=str(U),H=str(H),gamma=str(gam),tau=str(tau),
                M44=[str(x) for x in verdict],C4_change=str(U*eps**2/(100*S)),
                face_maximum_bound=str(ucap),spectrum_below="2/5")


def wall_fixture():
    # Reversible sign-flip exchange of two conditionally iid signs. Empty wall contents or three-valued W.
    rows=0
    for t in [Q(i,16) for i in range(16)]:
        for a,b,c in product(range(-2,3),repeat=3):
            if not (a or b or c):continue
            # Three W values, conditional sign mean t*W.
            mean=lambda f:sum((1+t*w*j)*(1+t*w*k)*f(w,j,k)/12
                               for w,j,k in product((-1,0,1),(-1,1),(-1,1)))
            m=lambda w,j,k:(a+b*w)*(j-k)+c*(j+k-2*t*w)
            n=mean(lambda w,j,k:(j-t*w)**2)
            g=mean(lambda w,j,k:(j-k)**2)
            x=mean(lambda w,j,k:m(w,j,k)*(j-t*w))
            y=mean(lambda w,j,k:m(w,j,k)*(k-t*w))
            d=mean(lambda w,j,k:m(w,j,k)*(j-k))
            assert d==x-y and g==2*n and n>0
            assert (x*x+y*y)/(2*n)-d*d/(2*g)==(x+y)**2/(4*n)
            if c==0:assert x*x/n==d*d/(2*g)
            rows+=1
    return rows

if __name__=='__main__':
    out=[controls(L,k,a) for L in (4,6) for k,a in enumerate(chains(L).transpose(1,0,2,3,4))]
    print(json.dumps(dict(modes=out,wall_cases=wall_fixture()),indent=2))
