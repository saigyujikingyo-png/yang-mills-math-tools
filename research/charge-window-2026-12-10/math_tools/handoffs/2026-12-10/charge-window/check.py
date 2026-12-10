"""Rational checks for the collective charge tail, spatial tilt and thermal bridge."""
from fractions import Fraction as F
from math import factorial
from collections import Counter
import json
import sympy as s
tilt=F(9,8)

def positive_series(x, order=54, bessel=False):
    # exp(x) or normalized F0(x) = 2 I1(x)/x.
    t=v=F(1)
    for j in range(1,order+1):
        t*=x**2/(4*j*(j+1)) if bessel else x/j
        v+=t
    q=x**2/(4*(order+1)*(order+2)) if bessel else x/(order+1)
    assert 0<q<1
    return v,v+t*q/(1-q)

def constants():
    assert F(9,8)-1>F(1,9)
    assert F(1,36*33+1)>F(1,1200)
    assert (1+F(193,32)**2)*(1+F(1,32)**2)<49
    assert F(36,1)/(6+2*tilt)==F(48,11) and F(48,11)*32>136
    assert positive_series(F(5))[0]>136
    assert F(6,136)-(F(1,2)-F(3,272))/9 < -F(1,100)
    assert tilt**7>2 and 192*(F(1,100)-F(1,1200))>1
    assert F(1,9)**2/14==F(1,1134) and 1134<1200
    assert positive_series(F(2))[1]<8 and 1+F(11,32)>F(4,3)
    for b in range(192,272*3):
        assert (b+271)//272*136<=b
    for p in (0,2,4,6):
        data=Counter({0:1})
        for x in [1]*(6-p)+[2]*p:
            out=Counter()
            for j,v in data.items():
                for k in range(abs(j-x),j+x+1,2):
                    out[k]+=v
            data=out
        assert data[0]==[5,6,9,15][p//2]
    # L_2(9*beta/8) <= 3/2 for beta >= 2.
    assert (8-F(9,4))**2<=9*(1+(2*tilt)**2)

def error_bounds(beta,b):
    f,g=positive_series(beta,bessel=True)
    f2,_=positive_series(beta*tilt,bessel=True)
    _,exp=positive_series(beta*(tilt-1))
    assert b%2==0
    squared=(exp*g/f2)**2/tilt**3
    # Round the ratio upwards before exponentiation.
    M=10**22
    ratio=F(-((-squared*M)//1),M)
    assert squared<=ratio<1
    return ratio**(b//2)/tilt**7

def degree(beta,b,N):
    e,ee=positive_series(2*beta)
    z,zz=positive_series(beta,bessel=True)
    tol=F(1,64*N)
    for m in range(1,46):
        a=positive_series(2*beta,m)[0] if m>=6 else sum((2*beta)**i/factorial(i) for i in range(m+1))
        v=positive_series(beta,m,True)[0]
        lo,hi=a*v/(ee*zz),a*v/(e*z)
        # For 0 <= p <= 1, b(1-p)/(1+b(1-p)) <= 1-p^b <= b(1-p).
        if b*(1-lo)<tol:
            assert prev>=tol
            return m,b*(1-lo)
        assert hi<1
        prev=b*(1-hi)/(1+b*(1-hi))
        assert prev>=tol
    raise ArithmeticError("degree budget exceeded")

def thermal():
    # Non-commuting positive matrices and thermal bounds.
    A=s.Matrix([[6,2,1],[2,4,1],[1,1,3]])/10
    D=s.Matrix([1,0,-1])*s.Matrix([[1,0,-1]])/12
    B=A-D
    assert A*B!=B*A and B.is_positive_definite and D.is_positive_semidefinite
    for r in range(1,7):
        Z=(A**(2*r)).trace()
        Zp=(B**(2*r)).trace()
        eps=(D*A**(2*r-1)).trace()/Z
        assert Z>=Zp>=Z*(1-eps)**(2*r)
        assert (A**r*B**r).trace()>=Zp
        # A second example with rational vacuum vector and correlated excited states.
        C=s.Matrix([[8,0,0],[0,4,1],[0,1,3]])/8
        vac=s.diag(1,0,0)
        c=(C**(2*r)).trace()
        assert ((C**r-c*vac)**2).trace()==c*(c-1)
    for j in range(2,8):
        # Norm error 1/10 is insufficient to control a heat trace.
        assert 1/(1+F(10**(j+2),10**j))<F(1,100)

def main():
    if not __debug__:raise RuntimeError("require assertions")
    constants(); thermal()
    records={}
    for beta, caps in [(F("2.299188"),[".000814","2.65e-10"]),(F("2.510363"),[".00175","3.50e-9"])]:
        for L,cap in zip([4,6],caps):
            b=3*L**3
            N=10**6
            delta=error_bounds(beta,b)
            assert 0<delta<F(cap)
            m,rel=degree(beta,b,N)
            assert 3*beta<8 and 192*b*N<=2**(45-8)
            if L==6:assert N*delta<F(1,64)
            rank=2**(2*L**3+1)*5**(L**3)
            records[f"{float(beta):.6f} L={L}"]={"one_step_display":float(delta),
                    "strict_cap":cap,"min_degree":m,"ratio_error_upper_display":float(rel),
                    "rank_lower":str(rank)}
    print(json.dumps(records,indent=2))
    return records
if __name__=="__main__":main()
