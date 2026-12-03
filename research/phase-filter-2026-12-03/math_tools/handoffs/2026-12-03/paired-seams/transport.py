"""Exact scalar budgets; the optional acceptance envelope uses floating point."""
from fractions import Fraction as F
from math import ceil, exp, expm1, log, log1p
import argparse
import json

def pos(x):
    if x<=0:raise ValueError('positive argument required')
    return x
def one_minus(x):
    """1 - exp(-x) >= 1 - 1/(sum_{k=0}^4 x^k/k!)."""
    x=F(x)
    if x<0:raise ValueError('negative argument')
    return 1-1/(1+x+x**2/2+x**3/6+x**4/24)

def z_interval(x,n=22):
    """Probability Haar integral on S^3. Geometric tail after the term of order 2n."""
    y=F(x)**2/4
    t=s=F(1)
    for k in range(1,n+1):
        t*=y/(k*(k+1))
        s+=t
    ratio=y/((n+1)*(n+2))
    if ratio>=1:raise ValueError('increase n')
    return s,s+t*ratio/(1-ratio)
def rates(beta):
    b=F(pos(beta))
    c=3/((4+6*b)*(3+12*b))
    j=3*one_minus(2*b*b*c)/(32*(4+6*b))
    kappa=c*one_minus(j/4)/8
    return c,j,kappa
def floor_scaled(x,n=15):
    a=int(x*10**n)
    return str(a//10**n)+'.'+str(a%10**n).zfill(n)
def budget(beta,L):
    if L<4 or L%2:raise ValueError('even spatial side >=4')
    b=F(pos(beta))
    c,j,k=rates(b)
    v=L**3
    raw=z_interval(b/2,ceil(b)+22)[1]**2/z_interval(b,ceil(b)+22)[0]
    r=ceil(raw*10**12)
    return dict(beta=str(b),side=L,c_lower=floor_scaled(c),j_lower=floor_scaled(j),
        kappa_lower=floor_scaled(k,20),exponent_lower=floor_scaled(k*v),
        raw_factor_upper=str(F(r,10**12)),raw_power=v-1,
        annealing_intervals=max(1,ceil(24*b*v)))
def three_circle(a_lower,b_upper=F(1,2)):
    a=pos(F(a_lower))
    b=min(F(1,2),F(b_upper))
    if a>b:raise ValueError('inconsistent population bounds')
    return b/a
def envelope(logX):
    """log of the sharp multiplicative penalty (before -log X)."""
    if logX<0:raise ValueError('X must be >=1')
    if logX==0:return 0.,0.
    def phi(t):
        if t<1.e-3:return t*t/6-t**4/180+t**6/2835
        return t+log(-expm1(-2*t))-log(2*t)
    lo=0.
    hi=1+logX
    while phi(hi)<logX/2:hi*=2
    for _ in range(110):
        t=(lo+hi)/2
        if phi(t)<logX/2:lo=t
        else:hi=t
    r=(lo+hi)/2
    if r<1.e-4:return r,log1p(-2*r/3+r*r/3-2*r**3/15)
    return r,log1p(expm1(-2*r)/(2*r))-log(r)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    sub=a.add_subparsers(dest='task',required=True)
    b=sub.add_parser('collar')
    b.add_argument('beta',type=F)
    b.add_argument('L',type=int)
    p=sub.add_parser('ratio')
    p.add_argument('a_lower',type=F)
    p.add_argument('--b-upper',type=F,default=F(1,2))
    e=sub.add_parser('envelope')
    e.add_argument('logX',type=float)
    z=a.parse_args()
    if z.task=='collar':print(json.dumps(budget(z.beta,z.L),indent=2))
    elif z.task=='ratio':print(three_circle(z.a_lower,z.b_upper))
    else:
        r,v=envelope(z.logX)
        print(json.dumps(dict(R=r,log_accept_lower=v-z.logX)))
