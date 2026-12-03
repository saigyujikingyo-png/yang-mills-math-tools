"""Exact finite differences of a four-dimensional massless scalar with a y-difference."""
from fractions import Fraction as Q
from math import comb, log10
import argparse, json


def case(T,d):
    if not 1<=T or not 0<=d<=1024:raise ValueError('T >= 1 and 0 <= d <= 1024 required')
    def a(u,r2):
        t=u*u+r2
        return Q(1,t*(t+1))
    def z(u):
        return 2*(Q(1,u**4)-Q(1,(u*u+1)**2))
    terms=[((-1)**i*comb(2*d,i),T+i) for i in range(2*d+1)]
    def trace(f):return sum(k*f(u) for k,u in terms)
    v=trace(lambda u:a(u,0))
    assert v>0
    g=sum(abs(k)*a(u,0) for k,u in terms)/v
    assert g>=1
    def show(x):return '%.12g'%float(x)
    x=trace(lambda u:a(u,T))/v
    t=trace(lambda u:a(u+1,0))/v
    y=T*trace(z)/v
    I=T*trace(lambda u:a(u,0)/u)/v
    assert abs(x)<=1 and 0<t<1 and y>0 and I>0
    assert 2*(1-x)<=y
    return dict(T=T,d=d,shift=show(x),next=show(t),T_p2=show(y),I=show(I),
                log10_Gamma=round(log10(g.numerator)-log10(g.denominator),6))


def tests():
    # Strict sine and cosine brackets at 2. Both alternating remainders have the
    # sign of their first missing term after the displayed orders.
    from math import factorial
    def series(n,k):return sum(Q((-1)**i*2**(2*i+k),factorial(2*i+k)) for i in range(n))
    s0,s1=series(14,1),series(15,1)
    c0,c1=series(14,0),series(15,0)
    assert Q(65309666,10**8)<3*(s0-2*c1)/8<3*(s1-2*c0)/8<Q(65309667,10**8)
    values={}
    for key,degree in [('first',lambda j:1),('quarter',lambda j:j),('critical',lambda j:j*j)]:
        values[key]=[case(j**4,degree(j)) for j in (2,4,8,16)]
    assert float(values['critical'][-1]['shift'])<.66
    assert float(values['critical'][-1]['next'])>.99
    assert float(values['quarter'][-1]['shift'])>.99
    return values


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--td',nargs=2,type=int)
    a=p.parse_args()
    print(json.dumps(case(*a.td) if a.td else tests(),indent=2))
