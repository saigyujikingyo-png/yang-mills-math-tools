"""Exact arithmetic for the diagonal trial. Stops before the Wilson limits."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
import json

def floor_root(x,n=68):
    p=10**n
    return Q(isqrt(x.numerator*p*p//x.denominator),p)
def cheb(n):
    a,b=1,3
    for _ in range(n):
        a,b=b,6*b-a
    return a

def main():
    N=Q(319,4)
    a=Q(113,44)
    assert N+25<Q(105)
    assert N+Q(125,16)==Q(1401,16)
    b=min(Q(4,109)-Q(20,7744),Q(18,467)-Q(45,7744))
    assert b==Q(118377,3616448)
    H=Q(729,1024)*b**4/N**3
    j=H**2/(72*a**4)
    assert H>Q('1.61129e-12')
    r=floor_root(j/(2*(floor_root(Q(2))+Q(1,10**68))))
    assert r**4<j**2/8 and r**2>Q('2.9306993e-28')
    def capture(e,L):
        return max(Q(0),r-e)**2/L**2
    full=capture(Q(1,2**422),1)
    assert full>Q('2.93069e-28')
    levels={}
    for n in [18,19,20,22,24,28,32]:
        e=Q(1,cheb(n))
        levels[n]=format(float(capture(e,1+e)),'.12g')
    count=0
    for coeff in product(range(-3,4),repeat=3):
        x,y,z=coeff
        q=(x,y,z-x,-y,-z)
        assert sum(v*v for v in q)==sum(v*v for v in coeff)+(x-z)**2+y*y
        for s in [Q(0),Q(1,3),Q(9,10),Q(1)]:
            c=sum(q[i]*q[j]*s**abs(i-j) for i,j in product(range(5),repeat=2))
            assert c<=Q(5,4)*sum(v*v for v in q)
            u=sum(q[i]*coeff[j]*s**abs(i-j) for i,j in product(range(5),range(3)))
            assert 2*u==c
            count+=1
    for m in range(401):
        c=Q(9,8)
        t=Q(m,5)
        D=t*t+c*t+6
        assert (2*c-3)*D+(4+t)*(2*t+c)==Q(5,4)*t*t+Q(265,32)*t
        s=Q(m,400)
        b0=s**3-s
        a0=2*s*s+Q(1,2)
        c0=s**4-2*s*s-Q(1,4)
        assert a0-c0>=Q(3,4) and (a0+c0)*a0-2*b0**2==(6*s*s-1)**2/8
    return dict(b=str(b),H=str(H),j=str(j),r_floor=str(r),corrected_lower=str(full),
        corrected_display=format(float(full),'.14g'),chebyshev_by_residual_degree=levels,
        five_slice_checks=count,riccati_and_even_block_checks=401,old_order=421)
if __name__=='__main__':print(json.dumps(main(),indent=2))
