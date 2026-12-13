"""Fixed rational continuation schedule for COOL. All inequalities use exact fractions."""
from fractions import Fraction as Q
from twist import decimal, require
import json

STARTS=(0,3,12,21,28,35,42,48,54,60,66,71,76,81,86,91,95,100,105,109,113,118,122,126,131,135,139,144,148,152,157,161,165,170,174,179,183,188,193,198,203,208,213,218,223,229,235,241,247,253,260,267,274,282,290,299,308,317,328,339,352,366,381,399,420)
SCALE=10**10
ROUND=10**35


def up(x,d=ROUND):
    return Q(-((-x*d).__floor__()),d)


def down(x,d=SCALE):
    return Q((x*d).__floor__(),d)


def negexp(x):
    """Use exp(-x) <= (sum_{j<=14} (x/512)^j/j!)^(-512).
    Nine monotone squarings after reciprocal, always rounded upwards."""
    require(x>=0,"negative exponential argument")
    y=Q(1)
    for i in range(14,0,-1):
        y=1+y*x/(512*i)
    y=up(1/y)
    for _ in range(9):
        y=up(y*y)
    return y


def cost(y,q):
    x=y/q
    require(1<q<=2 and x>=4,"first branch domain")
    b=negexp((q-1)*x)
    r=negexp(x)
    require(0<b<1 and 0<r<1,"series")
    factor=1+r/2-r*r/6+r**3/3
    return up(3*q*(factor*(1+r*b)+(1+r)*x*b)/(1-b),SCALE)


def audit():
    y=Q(831775,100000)
    log2lo=2*sum(Q(1,(2*i+1)*3**(2*i+1)) for i in range(12))
    require(y<12*log2lo,"starting logarithm")
    a=Q(11,90)
    require(8*a*a+(1-8*a)**2==Q(3,25) and 8*Q(11,640)/a-1==Q(1,8),"joint input")
    require(3*Q(9,8)/8<4/Q(169,100)-1<2,"merge")
    B=Q(101,100)
    q=Q(170,100)
    out=[]
    last=0
    for i in range(513):
        if i in STARTS:
            q-=Q(1,100)
        c=cost(y,q)
        require(y>c and y>=last,'positive drift')
        rate=(y-c)/B**i
        if i%64==0 or i in STARTS:
            out.append(dict(i=i,q=str(q),y_down=decimal(y),cost_up=decimal(c,True),
                            T_delta_down=decimal(rate)))
        last=y
        y=down(B*y-(B-1)*c)
    require(q==Q(105,100) and rate>Q(311,100),'rate')
    return {'rate_lower':decimal(rate),'nodes':513,'geometry':'T=4s, K=8, p>=3/25, zero<=11/640',
            'segments':len(STARTS),'witness':out}


if __name__=='__main__':
    print(json.dumps(audit(),indent=2,sort_keys=True))
