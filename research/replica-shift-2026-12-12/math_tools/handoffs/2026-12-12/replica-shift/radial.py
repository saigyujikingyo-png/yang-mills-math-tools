"""Exact Gaussian harmonic moments and finite posterior thresholds on S^3."""
from math import factorial, comb
from fractions import Fraction as F
import sympy as sp

BETAS = ("2.299188", "2.510363")


def harmonic(n, ell, t):
    # E[|Y|^(2n) H_ell(Y)] / H_ell(X), with |X|=1 in dimension four.
    return sum(comb(n,k)*factorial(n+ell+1)//factorial(n-k+ell+1)*2**k*t**k
               for k in range(n+1))


def moment_and_variance(coeff, t):
    mean = sum(c*harmonic(i,1,t) for i,c in enumerate(coeff))
    assert sp.cancel(mean - 1) == 0
    R = sum(c*d*harmonic(i+j+1,0,t) for i,c in enumerate(coeff) for j,d in enumerate(coeff))
    S = sum(c*d*harmonic(i+j,2,t) for i,c in enumerate(coeff) for j,d in enumerate(coeff))
    return R,S


def fit(n, t):
    v=sp.Matrix([harmonic(i,1,t) for i in range(n+1)])
    G=sp.Matrix(n+1,n+1,lambda i,j: harmonic(i+j+1,0,t))
    u=G.inv()*v
    a=u/(v.dot(u))
    assert (G*a)==v/(v.dot(u))
    return [F(int(p.p),int(p.q)) for p in a]


def upper(D, s, k=1):
    r=F(1,1024)
    p=4*s*(1-s*s/(3*(1-s*s)))-2*k*s*s*D/(1-s)**2
    assert p>0
    return r/(2*(1-r)*p)


def optimize(D):
    # Rational grid around the stationary point. Only lower feasibility matters.
    s0=1/(float(D)+3)
    def loss(x):return -4*x*(1-x*x/(3*(1-x*x)))+2*x*x*float(D)/(1-x)**2
    idx=min(range(max(1,int(1e5*s0)-1000),int(1e5*s0)+1200),key=lambda j:loss(j/1e5))
    p=F(idx,100000)
    return p,upper(D,p)


def verify():
    t,x,f=sp.symbols('t x f')
    l=1/(2*(1+9*t+12*t**2))
    r,s=moment_and_variance([1+l*(1+6*t),-l],t)
    R=1+4*t-2*t*l
    S=1-4*t*l+4*t*(1+5*t)*l**2
    assert sp.cancel(R-r)==0 and sp.cancel(S-s)==0
    g=1+9*t+12*t*t
    rn=(1+4*t)*g-t
    sn=g*g-2*t*g+t*(1+5*t)
    assert sp.cancel(rn-g*R)==0 and sp.cancel(sn-g**2*S)==0
    def check(num):
        # Bernstein substitution without rational-function blowup
        pp=sp.Poly(num,t)
        n=pp.degree()
        z=sp.Poly(sum(pp.nth(i)*x**i*(1+2*x)**(n-i) for i in range(n+1)),x)
        assert min(z.all_coeffs())>=0
        return z.degree()
    d0=rn**4*g**4-sn**4
    checks=[check(z) for z in (sn,g**2-sn,4*g**8*(73*t*t+4*t)-d0,4*g**8*(73*t*t+1)-d0-4*sn**4)]
    A=(36*t*t-3*t+2)/2
    R5,S5=moment_and_variance([15/(8*A),-5/(4*A),3/(8*A)],t)
    assert sp.cancel(4*A**2*R5-(12960*t**5+9000*t**4+480*t**3+135*t**2+4))==0
    assert sp.cancel(4*A**2*S5-(7560*t**4+180*t**3+167*t**2-16*t+4))==0
    base=4*t*(1-f)+(16+8*f)*t*t
    for c,k in [(sp.cancel(R5),sp.cancel(S5))]:
        num,den=sp.together((c**4-k**4)/4+(k**4-1)*f-base).as_numer_denom()
        assert den.subs(t,0)!=0 and sp.Poly(num,t).rem(sp.Poly(t**3,t)).is_zero
    res={'nonnegative_degrees':checks,'target_through_order_two':str(base),'beta':{}}
    for b,a,Dmax,Qmax in zip(BETAS,(642,773),('12.713244','10.107373'),('.00357347','.00293188')):
        v=1/F(b)
        table={}
        prev=None
        for n in (0,1,2,4,8):
            coeff=fit(n,v)
            r0,s0=moment_and_variance(coeff,v)
            assert 0<=s0<=1
            gap=(r0**4-s0**4)/4
            assert prev is None or gap<prev
            prev=gap
            z,Q=optimize(gap)
            row={'R':round(float(r0),10),'S':round(float(s0),10),'D':round(float(gap),10),
                 's':str(z),'Q':round(float(Q),11)}
            if n==1:
                assert gap<F(Dmax)
                q=upper(gap,F(a,10000))
                assert q<F(Qmax)
                row['simple_test']=round(float(q),11)
            if n==8:
                dv,sx,qx={'2.299188':('12.596259','1617/25000','.003544701'),
                          '2.510363':('10.001312','7791/100000','.002905713')}[b]
                assert gap<F(dv) and z==F(sx) and upper(gap,F(sx))<F(qx)
            table[str(2*n+1)]=row
        res['beta'][b]=table
    return res


if __name__=='__main__':
    import json
    print(json.dumps(verify(),indent=2,ensure_ascii=False))
