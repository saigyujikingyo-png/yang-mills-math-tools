"""Rational upper bounds for the observed Gaussian bin. No Monte Carlo."""
from fractions import Fraction as F
from math import isqrt
import json

def ceil_dec(q,scale=10**18):
    return F(-((-q*scale)//1),scale)
def up(q,scale=10**12):
    return float(ceil_dec(q,scale))
def exp_interval(x):
    # Nonnegative x. Suppress huge denominators after enclosing by 10^-40.
    assert 0<=x<=50
    t=s=F(1)
    for k in range(1,171):
        t*=x/k
        s+=t
    rem=t*x/(171-x)
    scale=10**40
    return F((s*scale)//1,scale),ceil_dec(s+rem,scale)
def tail(L,beta,R,j):
    M=3*L**3
    D=4*M
    scale=10**7
    a=R-F(isqrt(int(4*beta*scale**2))+1,scale)
    assert a>1 and (R-a)**2>=4*beta
    p=ceil_dec(2/exp_interval(a*a/2)[0],10**25)
    u=beta*M/j**2
    v=4*beta/(a*a)
    # Separate the no-tail term and bound the event of any tail with an exponential tilt.
    # E[exp(u+vJ) 1_{J>=1}] <= exp(u) D p exp(v) exp(Dp(exp(v)-1)).
    elu,ehu=exp_interval(u)
    ev=exp_interval(v)[1]
    rare=ehu*D*p*ev*exp_interval(D*p*(ev-1))[1]
    lam=1-1/ehu
    budgets=[((ehu-1)*lam**power+rare)/2 for power in (0,1,3,5)]
    assert 0<budgets[-1]<=budgets[-2]<=budgets[-3]<=budgets[0]<F(1,64)
    assert budgets[0]<F('0.00764') and budgets[1]<F('.000115') and budgets[2]<F('2.7e-8')
    # Conservative ratio of guaranteed coefficients. The ideal sweep statement is not a cost bound.
    assert (elu-1)/2>66*budgets[1]
    return dict(L=L,beta=float(beta),R=R,width='1/'+str(j),D=D,bins=2*R*j+2,
        per_coordinate_tail_hi=up(p,10**24),rare_term_hi=up(rare,10**20),
        first_hi=up(budgets[0]),one_hi=up(budgets[1]),two_hi=up(budgets[2],10**15),
        three_hi=up(budgets[3],10**17))
def sharp():
    # Pure electric exact one-sided endpoint update, k=0, f=normalized plaquette.
    out=[]
    for b in [F('2.299188'),F('2.510363')]:
        def bessel(j):
            z=F(1)
            for i in range(1,j+1):z*=b/(2*i)
            s=z
            for i in range(1,24):
                z*=b*b/(4*i*(i+j));s+=z
            return s,s+z*b*b/(4*24*(24+j)-b*b)
        l,u=bessel(2)
        v,w=bessel(1)
        lo,hi=l/w,u/v
        sq0=b*b*(3+4*hi+2*hi*hi)+4*b
        sq1=2*b*b*(1+hi*hi)
        def normbound(sq):
            y=F(isqrt(int((9+4*sq)*10**32))+1,10**16)
            assert y*y>9+4*sq
            return ((y-3)/(y+3))**4
        assert hi**4<normbound(sq0)<F(1,4)
        assert hi**12<normbound(sq1)<F(1,16)
        out.append(dict(beta=float(b),link_upper=up(hi),C1_hi=up(hi**4),
                    C3_hi=up(hi**12),central_k0_hi=up(normbound(sq0)),
                    away_k1plus_hi=up(normbound(sq1))))
    return out
if __name__=='__main__':
    rows=[tail(L,F(b),r,j) for L,b,r,j in [(4,'2.299188',11,171),(6,'2.510363',11,328),(12,'2.299188',12,887)]]
    print(json.dumps(dict(schedules=rows,electric=sharp()),indent=2))
