"""One electric cut, with outward discrete SU(2) star probabilities and archived rows."""
from fractions import Fraction as F
from math import floor
import json

S=1<<256

def law(beta):
    # J is half the degree, with mass r^(2J)/(4^J J!(J+1)! z(r)).
    r=6*F(beta)
    v=[F(1)]
    for j in range(1,128):
        v.append(v[-1]*r*r/(4*j*(j+1)))
    ratio=r*r/(4*128*129)
    assert ratio<1
    upper=sum(v)+v[-1]*ratio/(1-ratio)
    return [int(x*S/upper) for x in v]

def conv(x,y):
    # Coefficients of the unrounded product sum to at most 2^512. 65-byte slots suffice.
    def enc(a):
        assert sum(a)<=S and min(a)>=0
        return int.from_bytes(b''.join(v.to_bytes(65,'little') for v in a),'little')
    a=enc(x);b=enc(y) if x is not y else a
    v=(a*b).to_bytes(65*(len(x)+len(y)-1),'little')
    z=[int.from_bytes(v[k+32:k+65],'little') for k in range(0,len(v),65)]
    while not z[-1]: z.pop()
    return z

def dist(n,beta):
    v=law(beta)
    test=conv(v,v)
    assert test+[0]*(2*len(v)-1-len(test))==[sum(v[j]*v[i-j] for j in range(len(v)) if 0<=i-j<len(v))//S
                      for i in range(2*len(v)-1)]
    p=[S]
    while n:
        if n%2:p=conv(p,v)
        n//=2
        if n:v=conv(v,v)
    return p

def cdf_table(L,b):
    n=L**3//2 if L else 1
    assert L==0 or (L%2==0 and L>=4)
    w=dist(n,b);tot=sum(w)
    assert S>=tot>S-S//10**60
    tail=S-tot
    values=[]
    a=0
    for v in w:
        a+=v;values.append(a)
    def interval(d):
        r=values[min(d//2,len(w)-1)]
        return F(r,S),F(min(S,r+tail),S)
    def degree(p):
        j=next(i for i,x in enumerate(values) if x>=S*p)
        assert values[j-1]+tail<S*p
        return 2*j
    quant={str(p):degree(p) for p in (F(1,2),F(9,10),F(99,100),1-F(1,2*10**8))}
    cap=6*n*F(b)
    def summary(d):
        lo,hi=interval(d)
        return dict(degree=d,retention_floor_display='%.10g'%float(lo),floor_width_lt_1em60=hi-lo<F(1,10**60),
                    omitted_upper_display='%.9g'%float(1-lo))
    old=[2*floor(p*cap/2) for p in [F(55,100),F(60,100),F(65,100)]]
    return dict(L=L or "single_star",beta=b,quantiles=quant,legacy=[summary(d) for d in old],
                median=summary(quant['1/2']),threshold=summary(quant['199999999/200000000']))

if __name__=='__main__':
    print(json.dumps([cdf_table(L,b) for L,b in [(0,'2.299188'),(0,'2.510363'),(4,'2.299188'),(6,'2.299188'),(6,'2.510363'),(12,'2.299188')]],indent=2))
