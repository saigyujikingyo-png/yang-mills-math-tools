"""Rational truncation comparisons, conditional Haar projections and signed tests."""
from fractions import Fraction as F
from math import isqrt,factorial,comb
from itertools import product
from functools import cache
import json
@cache
def expup(x):
    assert x>=0
    k=0
    while x>1:
        x/=2;k+=1
    d=10**36
    def up(y):return F(-(-y.numerator*d//y.denominator),d)
    s=up(sum(x**j/factorial(j) for j in range(24))+x**24/factorial(24)/(1-x/25))
    for _ in range(k):s=up(s*s)
    return s
def upper(x):
    unit=10**12
    return -(-x.numerator*unit//x.denominator)
@cache
def root(x):
    d=10**8
    return F(isqrt(x*d*d)+1,d)
def table(M,b):
    # Prescribed radius exp(y)=2. No minimality claim.
    q=expup(3*b/2)
    r=next(j for j in range(300) if M*(j+2)*q/4**(j+1)<F(1,1000))
    tab=dict(M=M,beta=str(b),J=r,r_over_B_ceil_1e12=upper(M*(r+2)*q/4**(r+1)))
    for m in (1,4):
        e=expup(3*b*5)
        for j1 in range(m,1000,m):
            j=j1-1;dj=(j+1)*(j+2)*(2*j+3)//6
            tau=(1+root(dj))*e/4**(j1//m)
            z=M*tau
            if z<F(1,1001):break
        assert z<F(1,1001)
        tab['arms_m'+str(m)]=dict(J=j,abs_error_ceil_1e12=upper(z/(1-z)),
            after_two_ceil_1e12=upper(z**3/(6*(1-z))))
    return tab
def haar(i):
    if i%2:return F(0)
    n=i//2
    return F(comb(2*n,n),(n+1)*4**n)
@cache
def cheb(n):
    p=[F(1)];q=[F(0),F(2)]
    for _ in range(n):p,q=q,[a-b for a,b in zip([0]+[2*x for x in q],p+[0,0])]
    return p
@cache
def coef(n,j):return sum(a*haar(n+i) for i,a in enumerate(cheb(j)))
@cache
def dot(n,m,u):
    return sum(x*y*haar(i+j+u) for i,x in enumerate(cheb(n)) for j,y in enumerate(cheb(m)))
def checks():
    n0=0
    for n in range(13):
        assert sum(coef(n,j)**2 for j in range(n+1))==haar(2*n)
        for j in range(13):
            if j>n or (n-j)%2:assert coef(n,j)==0
            n0+=1
    # Exact bilinear coefficient for adjacent variables including x*y coupling.
    # Keep real signed terms so high-low products cannot be dropped.
    def field(a,b,j,k):
        return sum(F(w)*coef(a+i,j)*coef(b+l,k) for i,l,w in
            [(0,0,2),(1,0,-3),(0,1,7),(1,1,-5),(3,2,2)])
    def mul(j,k):
        return (F(j==k),F(abs(j-k)==1,2))
    n1=0;neg=0
    for J in (1,2,3):
        nodes=list(product(range(J+1),repeat=2))
        for a,b in product(range(3),repeat=2):
            c={(j,k):field(a,b,j,k) for j,k in nodes}
            for r,s in product(range(3),repeat=2):
                d={(j,k):field(r,s,j,k) for j,k in nodes}
                lhs=F(0);rhs=F(0)
                for (j,k),x in c.items():
                    for (l,h),y in d.items():
                        A,B=mul(j,l);C,D=mul(k,h)
                        lhs+=x*y*(B*C-A*D+B*D)
                        rhs+=x*y*(dot(j,l,1)*dot(k,h,0)-dot(j,l,0)*dot(k,h,1)+dot(j,l,1)*dot(k,h,1))
                assert lhs==rhs
                neg+=int(lhs<0);n1+=1
    assert neg and neg<n1
    return dict(powers=n0,projected_pairs=n1,negative_pairs=neg)
def fejer():
    # Machin's identity, with alternating upper/lower sums for atan.
    def atan(q,n):return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    assert 16*atan(5,9)-4*atan(239,4)<F(355,113)<F(4000,1273)
    cnt=0
    for k in range(65):
        r=F(k,64);w=r*r
        prev,cur=F(-1),F(1);total=F(0)
        # Compute sin(j x)/sin(x) independently by the single-step Chebyshev recurrence
        # in pairs, storing even-index polynomials and odd ones divided by cos(x).
        ev,odd=F(1),F(2)
        for j in range(1,128,2):
            assert ev==cur
            total+=F(128-j,j)*cur
            prev,cur=cur,(2-4*w)*cur-prev
            ev=2*(1-w)*odd-ev
            odd=2*ev-odd
            cnt+=1
        t=total*r*F(1273,128000)
        assert 0<=t<=1
        for _ in range(3):
            new=t*(3-t*t)/2
            assert t<=new<=1
            t=new
        assert r*(F(1273,1000)*F(355,113)/4-t)<=F(2546,128000)
    return dict(odd_recurrences=cnt,prefactor='1273/1000',degree=2*127*27)
if __name__=='__main__':
    print(json.dumps(dict(cut=[table(6*L**3,b) for L,b in [(6,F('2.299188')),(12,F('2.299188')),(16,F('2.510363'))]],tests=checks(),polynomial=fejer()),sort_keys=True,indent=2))
