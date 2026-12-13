"""Exact rational checks of the two-peak, three-scale and five-column bounds.
This checks finite algebra and explicit thresholds, not the shape-limit argument.
"""
from fractions import Fraction as Q
from math import factorial, comb
from spectrum import require, log_hi, root
import json

TAU=Q(7,8)
ETA=Q(1,2**110)
ZETA=Q(1,2**50)
ROWS=[[5000,50,8647,492],[4900,70,9000,2600],[4500,120,9300,12000],[4000,200,9600,29000],[3750,270,9700,40200],[3500,470,9800,59500],[3400,770,9890,73000],[3350,1600,9940,86000],[3334,8192,9980,97100]]


def exponential(x,n=22):
    """Rational Taylor lower and geometric tail upper for exp(x), x>=0."""
    x=Q(x)
    require(0<=x<n+2,"exp range")
    a=sum(x**j/factorial(j) for j in range(n+1))
    return a,a+x**(n+1)/factorial(n+1)/(1-x/(n+2))


def poly(r,s,j):
    p,q=Q(2),r
    for i in range(j):
        p,q=q,r*q-s*p
    return p


def cross():
    # Degrees in v at most 15 and in w at most 5, so a tensor grid suffices.
    count=0
    for i in range(16):
        v=Q(i,15)
        for j in range(6):
            w=Q(j-3,7)
            def R(m):return 1+v**m
            def y(m):return (R(m)**2-poly(R(2),v**2+w,m))/2
            def D(m):return poly(R(3),y(3),m)-poly(R(m),y(m),3)
            require(y(3)==v**3+Q(3,2)*(1+v*v)*w,"third identity")
            require(D(4)==Q(3,2)*w*((1+6*v*v+v**4)*w-4*v**3*(1-v)**2),"D4")
            require(D(5)-Q(5,4)*R(1)*R(2)*D(4)==Q(15,8)*R(1)*R(2)**2*(1-v)**2*w**2,"D5")
            count+=3
    return count


def perturb():
    r,s=Q(201,100),Q(21,10)
    require(2+ETA<r and r*r/2+81*ETA<s,"range")
    abs_x=[3*(r*r+s),4*r**3+8*r*s,5*r**4+15*r*r*s+5*s*s]
    abs_y=[3*r,4*(r*r+s),5*r**3+10*r*s]
    pos_x=[3*max(r*r,s),max(4*r**3,8*r*s),max(5*r**4+5*s*s,15*r*r*s)]
    newton=[3,5*r,5*r*r*(1+Q(1,4)+Q(1,20))]
    dx,dy,dp,rem=[19,67,232],[7,25,84],[13,34,130],[3,11,27]
    for left,right in [(abs_x,dx),(abs_y,dy),(pos_x,dp),(newton,rem)]:
        require(all(x<=y for x,y in zip(left,right)),"derivative majorants")
    yerr=[11,25,81]
    for n in range(3):
        require(2*r+dp[n]+rem[n]<=2*yerr[n],"s_j")
    for n,err in ((1,550),(2,1772)):
        require(rem[n]+dx[n]+dy[n]*yerr[0]+dx[0]+dy[0]*yerr[n]<=err,"D sign")
    require(Q(8,15)*(3*ZETA+(1772+5*550)*ETA)<Q(1,2**49),"coarse D78")
    require(550*ETA<=Q(1,2**100),"D4 error")


def split():
    sig=root(6*ETA)
    dmin=Q(1,2**38)
    v=Q(31,32)
    require(sig<=dmin/10000,"tiny tail")
    # v <= 1/4
    require((Q(3,4)*Q(2,5)/2**19)**2>Q(1,2**49),"small v")
    require((1-Q(1,16)-sig)/2>Q(2,5),"small split")
    # 1/4 <= v <= 31/32
    require((1-v*v-sig)/2>=Q(1,64),"middle split")
    require((Q(1,32)*Q(1,2**18))**2>Q(1,2**49),"w ceiling")
    require(4*Q(1,4)**3*Q(1,32)**2/8>=Q(1,2**17),"wstar middle")
    require(Q(3,2)*dmin/64/2**18>550*ETA,"D4 middle")
    # v >= 31/32
    require(1+v>=Q(196,100) and 1+v+v*v>=Q(29,10)
            and Q(3,2)*(1+v*v)>=Q(29,10),"near interval")
    require((1-sig/(2*dmin))*Q(101,100)>=1,"d/h")
    require(1+6*v*v+v**4>=7 and v**3/2>Q(45,100),"D4 root")
    for X in (Q(29,40),Q(101,100)):
        require(X*(Q(196,100)-X)>Q(89,100),"concave endpoint")
    require(Q(29,10)*Q(89,100)>Q(9,4)+100*ETA/(dmin/2)**2,"large d contradiction")
    require(100*ETA<dmin**2/4,"absorb")
    require(Q(8,32)+3*ETA/(dmin/2)**2<Q(26,100),"w upper")
    require(Q(3,2)*7*(Q(45,100)-Q(26,100))>1,"near sign")
    require(Q(95,100)/8>Q(1,10) and dmin**5>100*(550*ETA)**2,"near contradiction")


def last_step():
    t=TAU
    C=1/(1-t*t)
    g=Q(200,297)/t
    require(g<1 and (1+C+C*C)*g/t<21,"vacuum pressure")
    x=Q(21,4)
    require((1+21*x**3)/2**19<1-Q(1251,1260),"low branch log margin")
    require(Q(1,4)+root(6*ETA)<Q(251,1000),"low branch normalization")
    require(Q(26,100)**3<Q(1,55) and exponential(4)[1]<55,"single mode cooling")
    require(Q(175,10000)/x>Q(331,100000),"single mode rate")
    require(Q(832**3*21,2**38)<Q(7,136),"rank-two branch margin")
    k,h=2,3
    # Degree 10 by all monomials, degree 9 by (x-1) times the negative roots squared.
    D=min(comb(k+2,3)+k*k+k,2*k*k+1)
    require(D==9,"signed degree")
    B=max(2**D*(2*k)**h,h*(2*k)**(2*h-1))
    C2=max(2**k*factorial(h),(4*k)**h*(B*comb(D*(h+3),D))**3)
    require(2*C2*17**312<6*24**309*8**3,"small transverse recurrence")
    require(Q(2,3)+Q(2,81)>Q(69,100) and Q(69,20800)>Q(331,100000),"rank-two rate")
    return C2


def test_row(p,m,x,b):
    """p, m, x, b all exact. Checks the sufficient worst-case hypotheses at m."""
    t=TAU
    require(Q(1,3)<p<=Q(1,2) and type(m)==int and m>=50 and 0<b<x<1,"row type")
    require((55*(1/p-1))**7*x**(4*m-7)<1,"short branch")
    for z in (x,1):
        require(p*(1+z+b)**2>1+z*z+b*b,"third weight suppression")
    l=[]
    r=Q(1,m)
    for n,d in ((3,115),(5,55)):
        a=t*(m-1)/(n*t-r)
        require((t-r)/(1-r)>=(1-r)/(n*t-r),"first column")
        j=a.__floor__()
        require(b**(j-1)*2**d<=1,"heat tail")
        l.append(j)
    return {"p":str(p),"m":m,"x0":str(x),"b":str(b),"l3":l[0],"l5":l[1]}


def direct_third():
    # s=1/2; K=129/64.  First and last groups require different powers.
    K=Q(129,64)
    require(log_hi(K)*Q(4,3)<1 and K**3<16,"time one-half")
    require(2*TAU*(2*TAU-1)>1 and K*exponential(Q(1,4))[1]<3,"first column")
    require(exponential(Q(1,2))[1]<2 and exponential(3*(TAU-Q(1,2)))[1]<4,"log prefactors")
    require(exponential(Q(7,6))[1]<Q(7,2),"axis factor")
    require(log_hi(3)*Q(2500,2499)<Q(4,3),"g(r)")
    require(6*Q(1,2**800)<Q(1,2**20),"third-sum tail")
    for n,j,target in [(3,5,ETA),(5,8,ZETA)]:
        require(2*n*TAU-1<=j,"column normalization")
        exponent=(2*TAU-1)/(2*n*TAU-1)
        require(exponent==Q(3,17 if n==3 else 31),"angle exponent")
        factor=(2*K**j)**3*4/6
        require((factor/target)**exponent.denominator
                *Q(1,2**796)**exponent.numerator<1,"direct third test")
    # Single formula for p>1/3; m > 160 + 66/sqrt(p-1/3).
    require(66**2>Q(12800,3),"asymptotic bound")
    require(80>115*log_hi(2) and 48>55*log_hi(2),"log 2 bounds")
    for n in (3,5):
        require((120-1-n)*240>=120*(1+n),"uniform log correction")


def run():
    ct=cross()
    perturb()
    split()
    C=last_step()
    direct_third()
    table=[test_row(Q(p,10**4),m,Q(t,10**4),Q(b,10**5)) for p,m,t,b in ROWS]
    return dict(polynomial_grid_equalities=ct,epsilon_123=str(ETA),
                epsilon_5=str(ZETA),trial_table=table,constant_C2=str(C),
                real_shape_tests="conditional only")


if __name__=="__main__":
    print(json.dumps(run(),ensure_ascii=False,indent=2))
