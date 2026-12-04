"""Exact positivity on three angular shells, plus the late-time and massless controls."""
from fractions import Fraction as F
from math import comb, factorial, lcm
import json

def convolution(a,b,n):
    return sum((a[i]*b[n-i] for i in range(n+1)),F(0))

def positive_bernstein(coeff):
    degree=len(coeff)-1
    powers=[v/comb(degree,j) for j,v in enumerate(coeff)]
    den=lcm(*(t.denominator for t in powers))
    weights=[int(t*den) for t in powers]
    root=[sum(comb(i,j)*weights[j] for j in range(i+1)) for i in range(degree+1)]
    def visit(block,level):
        if min(block)>0:return 1,level
        if level>=25:raise ArithmeticError("positive Bernstein lower bound not obtained")
        left=[];right=[]
        row=block
        for k in range(degree+1):
            left.append(row[0]<<(degree-k))
            right.append(row[-1]<<(degree-k))
            row=[a+b for a,b in zip(row,row[1:])]
        n1,d1=visit(left,level+1)
        n2,d2=visit(right[::-1],level+1)
        return n1+n2,max(d1,d2)
    return visit(root,0)

def shell(k,n=116):
    # phi_k(q) = sum a_j q^(2j) for the density proportional to (1-u^2)^k.
    a=[F(1)]
    for j in range(1,n+1):a.append(-a[-1]/(2*j*(2*j+2*k+1)))
    b=[F(1)]+[a[j]*4**j/2 for j in range(1,n+1)]
    coef=[5*b[j]-9*convolution(a,a,j)+8*convolution(a,b,j)-4*convolution(b,b,j) for j in range(n+1)]
    # Taylor to order 2n+1 (odd coefficients vanish), then use the total variation 26.
    coef.append(-F(26*4**(2*n+2),factorial(2*n+2)))
    zero=next(i for i,x in enumerate(coef) if x)
    assert zero==(3 if k==0 else 2) and coef[zero]>0
    leaf,level=positive_bernstein([x*256**j for j,x in enumerate(coef) if j>=zero])
    return dict(k=k,first_power_in_q=2*zero,leading=str(coef[zero]),leaves=leaf,deepest=level)

def massless():
    import sympy as sp
    t=sp.symbols('t',positive=True)
    def trace(j):
        return sum(c/((t+i)**2+j*j*t)**4 for i,c in enumerate((1,-2,1)))
    f0,f1,f2=map(trace,range(3))
    value=sp.cancel((3*f0-4*f1+f2)/(2*f0))
    top,bot=map(lambda a:sp.Poly(a,t),sp.fraction(value))
    assert all(v>0 for v in bot.all_coeffs()) and all(v>0 for v in top.all_coeffs())
    assert bot.degree()-top.degree()==2
    numerator=20*top-bot
    def passes(j):return numerator.eval(j)>0
    first=next(i for i in range(1,1000) if not passes(i))
    assert all(passes(i) for i in range(1,first))
    shifted=sp.Poly(numerator.as_expr().subs(t,t+first),t)
    assert all(c<0 for c in shifted.all_coeffs())
    return dict(first_failure=first,prior_value=float(value.subs(t,first-1)),
                failed_value=float(value.subs(t,first)),asymptotic_t2=str(top.LC()/bot.LC()),
                shifted_negative_coefficients=len(shifted.all_coeffs()))

def run():
    amin=F(15,128)
    blo=(1-F(15,256))/2
    bhi=(1+F(15,256))/2
    large=5*blo-9*amin**2-8*amin*bhi-4*bhi**2
    assert large>0
    # Sharp constant from the first two nonconstant angular moments.
    ratios=[]
    for k in range(3):
        d=2*k+3
        ratios.append(1-F(1,d*d)/F(3,d*(d+2)))
    assert ratios==[F(4,9),F(8,15),F(4,7)]
    return dict(angular_small=[shell(k) for k in range(3)],angular_large_margin=str(large),
                infinitesimal=[str(x) for x in ratios],massless=massless())

if __name__=='__main__':print(json.dumps(run(),indent=2))
