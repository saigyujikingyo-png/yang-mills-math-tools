"""Exact certificate for the shorter negative test, including both filter choices."""
from fractions import Fraction as Q
from itertools import product
from math import comb
import json
from rational import matrix, psd, mul, tr, add, sc, sq


def cheb(n,x):
    t,u=Q(1),x
    for _ in range(n):
        t,u=u,2*x*u-t
    return t


def poly(n,s):
    d,e,b,c=1,3,Q(0),Q(4)
    for _ in range(n):
        d,e,b,c=e,6*e-d,c,2*(4*s-1)*c-b+8*e
    return b/d


def cost():
    a=Q(113,44)
    b=Q(1,36)-Q(45,7744)
    c=Q(319,4)+Q(125,16)
    H=Q(729,1024)*b**4/c**3
    j=H**2/(72*a**4)
    r=Q(1742466,10**28)
    assert c==Q(1401,16) and j**3>8*r**4
    old=Q(1,1089)**2*Q(2,22869)**10/(48*a**4)
    upstream=(old-Q(1,2**422))**2/2
    assert upstream>Q(558,10**103)
    neumann=(r-Q(1,2**422))**2
    assert neumann>Q(30361,10**48) and neumann>10**56*upstream
    values={}
    for n in [28,29,32,35]:
        scale=cheb(n,Q(3))
        v=(max(Q(0),r*scale-1)/(scale+1))**2
        values[n]=str(v)
    assert Q(values[32])>Q(30140,10**48)
    return dict(H=str(H),j=str(j),r_floor=str(r),upstream=str(upstream),
                neumann=str(neumann),cheb=values)


def test():
    Q0=matrix([[1,0,0],[0,1,0],[-1,0,1],[0,-1,0],[0,0,-1]])
    filters=0
    for i in range(101):
        s=Q(i,100)
        a,b,c=2*s*s+Q(1,2),s**3-s,s**4-2*s*s-Q(1,4)
        T=[[s**abs(j-k) for j in range(5)] for k in range(5)]
        K=[[Q(5,4)*(j==k)-T[j][k] for j in range(5)] for k in range(5)]
        assert mul(tr(Q0),mul(K,Q0))==[[a,b,c],[b,a,b],[c,b,a]]
        assert a-c>=Q(3,4) and (a+c)*a-2*b*b==(6*s*s-1)**2/8
        assert psd(mul(tr(Q0),mul(K,Q0)))
        for deg in (1,2,3,8,29,32,35):
            x=s/2
            e=1-(1-x)*poly(deg,x)
            assert e==cheb(deg,4*x-1)/cheb(deg,Q(3))
            assert abs(e)<=1/cheb(deg,Q(3))
            filters+=1
    shifts=0
    for a,b,c in product(range(-3,4),repeat=3):
        p=[Q(x) for x in (0,a,b,c,0,0)]
        q=[Q(x) for x in (0,a,b,c-a,-b,-c)]
        for i in range(7):
            s=Q(i,6)
            T=[[s**abs(j-k) for j in range(6)] for k in range(6)]
            cross=mul([q],mul(T,tr([p])))[0][0]
            assert 2*cross==sq(T,q)
            assert sq(T,q)<=Q(5,4)*sum(x*x for x in q)
            shifts+=1
    for i in range(1,300):
        t=Q(i,87)
        assert (t+1)**6/(64*t*t)>=Q(729,1024)
    tables={}
    for k in (3,4,8,16,32):
        a=Q(113,44)
        ga=(Q(1,6)-Q(9,88))**2
        rho=(Q(1,36)-Q(18,44**2))/(Q(319,4)+Q(25,2))
        chi5=Q(5,6)**5/comb(2*k-2,k-1)**6/24
        j5=(ga**2*rho**(2*k)/(8*k*k*a**4))**5*chi5**2
        # r^20 = j^15 / 8^5. Minimum number of S applications plus final subtraction.
        n=1
        while cheb(n,Q(3))**20*j5**3<=8**5:
            n+=1
        tables[k]=n
    return dict(certificate=cost(),stencils=101,short_pairs=shifts,filter_cases=filters,
                arbitrary_arc_first_positive=tables)


if __name__=='__main__':
    print(json.dumps(test(),sort_keys=True,indent=2))
