"""Rational dual prices and genuine two-state thermal examples."""
from fractions import Fraction as Q
from itertools import product
from math import comb
import json

def T(z):
    return (8*z**4-8*z*z+1,4*z**3-3*z,2*z*z-1,z)
def cost(y):
    y=Q(y)
    if y<1:raise ValueError('y must be at least 1')
    d=16*y**4+16*y**3+3;a=2*(2*y*y+2*y+1);b=-(2*y+1)**2*(4*y+1)
    return a,b,d-a-b,d
def upper(c,y):
    a,b,g,d=cost(y)
    return (a*c[0]+b*c[1]+g*c[2])/d
def price(c,steps=120):
    """For compatible *population* data. Each bisection step gives a valid upper."""
    A,B=Q(c[0])-Q(c[1]),Q(c[1])-Q(c[2])
    if B==0:
        if A:raise ValueError('incompatible constant')
        return Q(c[2])
    if B<0 or 5*A<=7*B:raise ValueError('incompatible moment ratio')
    def diff(y):return B*(8*y**3+4*y*y-4*y-1)-A*(4*y*y+2*y-1)
    l=Q(1);r=Q(2)
    while diff(r)<0:r*=2
    for _ in range(steps):
        m=(l+r)/2
        if diff(m)<0:l=m
        else:r=m
    return min(upper(c,l),upper(c,r))
def det(x,y,z):
    return sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-y[(i+2)%3]*z[(i+1)%3]) for i in range(3))
def check():
    pts=[Q(i,j) for j in (1,3,17) for i in range(j,j+14)]
    for y,z in product(pts,repeat=2):
        a,b,c,d=cost(y)
        u,v,w,x=T(z)
        assert a*u+b*v+c*w-d*x==4*(y-z)**2*(z-1)*((8*y*y+8*y+4)*z+4*y*y+8*y+3)>=0
        assert a+b+c==d
    for y in pts:
        if y==1:continue
        c=[2*x+3 for x in T(y)]
        assert upper(c,y)==c[3]<=price(c)<=c[3]+Q(1,10**50)
        assert abs(det(T(Q(1)),T(y),[32*y**3-16*y,12*y*y-3,4*y]))==2*(y-1)**2*cost(y)[3]
    examples=0
    for x,y,z in product([Q(2),Q(4),Q(14)], [Q(21,20),Q(7,6)], [Q(3),Q(5)]):
        # A fixed pair of atoms, then replace the slower one by a closer-to-one
        # atom. The remaining real root is demonstrated by a sign bracket.
        p=tuple(a+b for a,b in zip(T(x),T(y)))
        u=1+Q(1,10**int(z))
        def residual(v):return det(T(u),T(v),p)
        m=Q(y);l=m;h=x
        assert residual(l)*residual(h)<0
        for _ in range(75):
            mid=(l+h)/2
            if residual(mid)*residual(l)>0:l=mid
            else:h=mid
        v=(l+h)/2
        x1,x2,x3,_=T(u);y1,y2,y3,_=T(v)
        den=x1*y2-x2*y1
        a=(p[0]*y2-p[1]*y1)/den;b=(x1*p[1]-x2*p[0])/den
        assert a>0 and b>0 and abs(a*x3+b*y3-p[2])<Q(1,10**16)
        examples+=1
    r=Q(1,25);theta=Q(1,6);c=Q(1,32);q=Q(3,4)
    lower=2*c*(r*r/(1+r**10)-r**3-r**7)-c*c*(r+r**9+theta*(r*r+r**8))-(1+theta*c*c)*(1-q)*(r**3+r**7)
    assert (1+theta)*c*c+(1+theta*c*c)*(1-q)<Q(63,250)
    floor=lower-Q(63,250*128**2)
    assert floor>Q(252,10**7)
    two=0
    for N in (10,12,18,36,100,260):
        seq=[Q(0) for _ in range(4)]
        for i in range(16):
            x=1-Q(1,i+10) if i else r
            z=Q(1,128**2*2**i) if i else 1
            mom=[(x**j+x**(N-j))/(1+x**N) for j in range(1,5)]
            seq=[u+z*v for u,v in zip(seq,mom)]
            a,b,d,e=seq
            g=2*c*(b-d)-c*c*(a-b+theta*(b-d))-(1+theta*c*c)*(1-q)*d
            assert floor<g<=(1+theta*c*c)*(q*d-e)
            assert r*r*(b-q*a)-2*r*(d-q*b)+e-q*d>0
            two+=1
    return dict(dual=len(pts)**2,sharp=sum(y>1 for y in pts),replacement=examples,
        bracket_width='13/2^75',chains=two,guaranteed_floor=str(floor))
if __name__=='__main__':print(json.dumps(check(),indent=2))
