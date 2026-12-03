"""Exact shifted Ritz equations. All test roots are genuine compression roots."""
from math import prod
from fractions import Fraction as Q
import json
from algebra import dot, det
def poly(rs):
    p=[Q(1)]
    for r in rs:p=[u-r*v for u,v in zip([0]+p,p+[0])]
    return p
def val(p,x):
    v=Q()
    for c in p[::-1]:v=v*x+c
    return v
def ip(p,q,x,w):return sum(c*val(p,y)*val(q,y) for c,y in zip(w,x))
def L(s,t,a):return sum(s**i*t**(a-1-i) for i in range(a))
def vol(w,x,n,k):
    mom=[sum(c*y**j for c,y in zip(w,x)) for j in range(2*n+2)]
    return det([mom[i+k:i+k+n] for i in range(n)])
def run(n,a,b,D,k):
    ss=[Q(2*i+1,2*n+3) for i in range(n+1)]
    ts=[Q(2*i+2,2*n+3) for i in range(n)]
    x=[s**a for s in ss];t=ts[k]
    pi=poly([r**a for r in ts])
    q=poly([r**a for i,r in enumerate(ts) if i!=k])
    eta=[1/(val(pi,s)*prod(s-y for y in x if s!=y)) for s in x]
    assert min(eta)>0
    mu=[m*L(s,t,a)/(s**(2*D)*L(s,t,b)) for s,m in zip(ss,eta)]
    for j in range(n):
        assert not sum(w*s**(2*D+a*j)*(s**b-t**b)*val(q,s**a) for w,s in zip(mu,ss))
    e0=[w/L(s,t,a) for w,s in zip(mu,ss)]
    det0=vol(e0,x,n,1)/vol(e0,x,n,0)
    assert vol(eta,x,n,1)/vol(eta,x,n,0)==abs(q[0])*t**a>=det0
    assert det0>=vol(e0,x,n+1,0)/(vol(e0,x,n,0)*sum(e0))
    J=sum(w/s for w,s in zip(mu,ss))
    gain=q[0]**2/dot(q,q)
    for d0 in sorted({0,min(D,a//2),D}):
        z=[m*s**(2*d0) for m,s in zip(e0,ss)]
        # For n+1 atoms, barycentric weights give the degree n orthogonal values.
        pp=[1/(w*prod(s-y for y in x if s!=y)) for w,s in zip(z,x)]
        f=[Q()]*(n+1)
        for s,v in zip(x,pp):
            g=poly([y for y in x if y!=s])
            f=[c+u*v/val(g,s) for c,u in zip(f,g)]
        assert all(not sum(w*c*y**j for w,c,y in zip(z,pp,x)) for j in range(n))
        r2=f[0]**2/dot(f,f)
        assert gain*t**(2*a)>=(1+t**(2*a))*r2
        low=ip(f,f,x,[w*s**(2*d0) for w,s in zip(mu,ss)])/dot(f,f)
        if 2*d0+1>=a:
            assert gain>=2*low/(a*J)
        else:
            assert gain**(a+2*d0+1)>=(low/(3*a*J))**(2*a)
    return int(2*D+1>=a)
def examples():
    from decimal import Decimal,localcontext
    ans=[]
    with localcontext() as c:
        c.prec=34
        cv=lambda q:Decimal(q.numerator)/Decimal(q.denominator)
        g=Q(1,36);rho=Q(1,2870);A=Q(5,2);J=2*(Q(319,4)+A*A)
        C=g**4*(1-rho**4)/(2*A**6)
        for a in (1,2,3,4,6):
            n=3;D=a//2
            prior=(C*rho**(4*a*n)/(3*a*J))**a
            now=2*C*rho**(4*(a*n+D))/(a*J)
            assert now**(a+1)>prior**2
            ans.append([a,D,format(cv(prior)**(Decimal(1)/(a+1)),'.8E'),format(cv(now).sqrt(),'.8E')])
    return ans
if __name__=='__main__':
    assert __debug__
    rows=[run(n,a,b,D,k) for n in range(1,5) for a in (1,2,3,4,6) for b in (1,3,5)
          for D in (0,1,2,4) for k in range(n)]
    print(json.dumps(dict(total=len(rows),full_exponent=sum(rows),lower_exponent=len(rows)-sum(rows),
        shifted_examples_a_D_fractional_at_zero_full_at_D=examples()),sort_keys=True,indent=2))
