"""Exact scalar tests for F1-F5. No samples or assumptions about a Wilson history."""
from fractions import Fraction as Q
from collections import Counter

checks=Counter()

def check(key, cond):
    assert cond,key
    checks[key]+=1

def rank_floor():
    # d=32 c², V=R^6, variable endpoint X=W V. t=pR³/c, s=b³R³/c.
    for W in (Q(1,2), Q(2,3), Q(3,4), Q(1), Q(3,2), Q(2)):
        for denominator in (1,2,4,8,80):
            for i in range(33):
                for j in range(49):
                    t,s=Q(i,8),Q(j,8)
                    price=W*(t+s)*(t+s/denominator)
                    check('upper',price<=2*(t+s)**2)
                    if price>=32:
                        check('dichotomy', t>=1 or s>=3)
    # A one-layer relaxation, no history. p much smaller than V^-1/2.
    for r in range(5,81):
        V=2**(6*r)
        b=Q(2*r,2**r)
        p=Q(1,V)
        check('same-layer-insufficient',V*(p+b**3)*(p+b**3/(6*r+1)**2)>=1 and V*p**2<1)

def segment():
    for n in range(12):
        t=Q(n,11)
        for y in range(17):
            z=Q(y,16)
            p=t*z
            for i in range(25):
                r=1+Q(i,24)
                check('interior-p',r*r*p<=4*p)
                check('interior-b',t+2*(r*r-1)*p<=t+6*p)
                check('barrier-a',t/r**2+3*(1-1/r**2)*p<=max(t,3*p))
                check('backwards',(2/r)**4<=16)
    for j in range(1,65):
        check('descent',Q(99,100)**(69*j)<Q(1,2**j))
        check('support',Q(99,100)**(68*j)>Q(1,2**j))

def windows():
    # Late parameter r, V=2^(6r). Model polynomial bounds checked by integer arithmetic.
    for r in range(128,2049):
        m=r+5
        b=Q(1,2**(r+4))
        price=Q(4,2**(3*r))
        win=2**32*m*m.bit_length()
        check('expense',price*2**136*m*m<b)
        check('rise',400*price*win<b)
        check('length',70*m*win<2**r)
        check('sum',70*m*win*price<1)
    for W in range(1,24):
        for N in range(100):
            n=N//(1+W)
            check('packing',all((i+1)*(W+1)<=N for i in range(n)) and (n+1)*(W+1)>N)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('requires assertions')
    rank_floor()
    segment()
    windows()
    for name in sorted(checks): print(name,checks[name])
    print('total',sum(checks.values()))
