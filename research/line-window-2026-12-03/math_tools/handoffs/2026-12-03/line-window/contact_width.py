"""Rational certificates for conditional staple losses and signed resolvent widths."""
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
import json
from functools import lru_cache

HERE=Path(__file__).resolve().parent


def upper(q,scale=10**12):
    return Q(-((-q*scale)//1),scale)


def lower(q,scale=10**12):
    return Q((q*scale)//1,scale)


def roots(q,d=2,scale=10**12):
    n=q*scale**d
    if d==2:
        k=isqrt(n.numerator//n.denominator)
        return Q(k+(k*k<n),scale)
    a,b=0,scale
    while b**d<n:b*=2
    while b-a>1:
        mid=(a+b)//2
        if mid**d>=n:b=mid
        else:a=mid
    assert (b-1)**d<n<=b**d
    return Q(b,scale)


@lru_cache(None)
def iv(order,x):
    # 72 terms and a decreasing ratio of the rest.
    a=(x/2)**order/factorial(order)
    s=a
    for i in range(1,72):
        a*=x*x/(4*i*(i+order))
        s+=a
    ratio=x*x/(4*72*(72+order))
    assert 0<ratio<1
    return lower(s,10**38),upper(s+a*ratio/(1-ratio),10**38)


def z(x):
    a,b=iv(1,x)
    return 2*a/x,2*b/x


def expub(x):
    return upper(sum(x**j/factorial(j) for j in range(96))+x**96/factorial(96)/(1-x/97))


def ratio(j,x):
    a,b=iv(j+1,x)
    c,d=iv(1,x)
    return a/d,b/c


def fourth(beta):
    x=6*beta
    l,r=ratio(1,x)
    B=1-3*l/x
    w=r/x
    t=r*r
    return upper((25+200*t+4*(10*(B*B+3*w*w)+60*B*t+30*t*t))/625)


def contact(beta,d):
    # Fourth moment plus a rigorous lower exponent for the Bessel quotient.
    m4=fourth(beta)
    p,q=(19,20) if d==4 else (1,1)
    assert (d*(d+2)*q)**2 >= (2*p)**2*((d+1)**2+25*beta**2)
    factor=roots(m4**p,q)
    r0,r1=ratio(d,beta)
    raw=ratio(d,5*beta)[1]**4/r0
    rho=upper(raw*factor)
    assert rho<1
    h=[((j+1)*a,(j+1)*b) for j,(a,b) in ((j,ratio(j,beta)) for j in range(d+1))]
    weights=[(2*h[i][0]*sum(1/(h[j][1]*h[j+1][1]) for j in range(i,d)),
              2*h[i][1]*sum(1/(h[j][0]*h[j+1][0]) for j in range(i,d))) for i in range(d)]
    lo=sum(a for a,b in weights)
    hi=sum(b for a,b in weights)
    scale=10**15
    a=[lower(l/hi,scale) for l,u in weights]
    assert 0<sum(a)<=1
    err=sum((weights[i][1]/lo-a[i])*(i+1)*(2+i/beta) for i in range(d))
    R=lower(z(5*beta)[0]/z(6*beta)[1])
    g=lower(R*((1-rho)/hi-err),10**14)
    assert g>0
    center=max(a[i]/(h[i][0]*z(beta)[0]) for i in range(d))/2
    # Applied only to the noncontact spectral mass. The actual trial is unchanged.
    A2=upper(expub(4*beta)*z(10*beta)[1]/z(6*beta)[0],10**5)
    cost=upper(5*A2*roots(Q(15,2)/beta)*center,10**5)
    return dict(beta=str(beta),d=d,old_rho_upper=str(upper(raw)),fourth=str(m4),
                exponent=str(Q(p,q)),rho_upper=str(rho),R_lower=str(R),
                numerators=[int(v*scale) for v in a],denominator=scale,
                delta=str(g),A2=str(A2),TV=str(cost),
                L=[width(cost,g,alpha) for alpha in (Q(1),Q(1,2),Q(1,10),Q(1,100))])


def support(L):
    # pi < 22/7, cot(u)>=1/u-u. S and D are lower bounds.
    S=Q(7*L,11)-1-Q(11,7*L)
    T=14*S/11
    assert T>2
    return S*(T-4/T)


def width(cost,g,alpha):
    lo,hi=4,8
    while support(2*hi)*alpha*g<2*cost:hi*=2
    while hi-lo>1:
        c=(lo+hi)//2
        if support(2*c)*alpha*g>=2*cost:hi=c
        else:lo=c
    assert support(2*lo)*alpha*g<2*cost<=support(2*hi)*alpha*g
    return 2*hi


def packing():
    count=0
    for l0 in range(6,65,2):
        for n in range(l0,4*l0+2,2):
            m=n//l0
            allidx=set()
            for r in range((m+1)//2):
                ks=[(n*i+l0-1)//l0+r for i in range(1,l0//2)]
                assert len(ks)==l0//2-1 and min(ks)>0 and max(ks)<n//2
                assert not set(ks)&allidx
                assert all((b-a)*2*l0>=n for a,b in zip(ks,ks[1:]))
                assert (n//2-ks[-1])*4*l0>=n
                assert all(k*l0>=n*i for i,k in enumerate(ks,1))
                allidx.update(ks)
            assert ((m+1)//2)*4*l0>=n
            count+=1
    return count


def rational_extrema():
    # tan(arcsin(sqrt(u_i/B))) rational. Choose a final angle so the sum is pi/4.
    # Residue polynomial is evaluated by squaring through conjugate complex linear factors.
    n=0
    from math import prod
    for J in range(1,13):
        a=[Q(i,4*J*J) for i in range(1,J)]
        v=Q(0)
        for x in a:v=(v+x)/(1-v*x)
        a.append((1-v)/(1+v))
        assert a[-1]>max(a[:-1],default=0) and all(x>0 for x in a)
        B=Q(4)
        us=[B*x*x/(1+x*x) for x in a]
        D=sum(B*x/(1+x*x) for x in a)
        # Write each squared factor as (s*(1-2u/B)-u)+i*2tan/(1+tan^2)*sqrt(s(s+B)).
        def re(s):
            p,q=Q(1),Q(0)
            for x,u in zip(a,us):
                l=s*(1-2*u/B)-u
                r=2*x/(1+x*x)
                p,q=p*l-q*r*s*(s+B),p*r+q*l
            return p
        weights=[-re(-u)/(D*prod(v-u for v in us if v!=u)) for u in us]
        assert sum(weights)==1
        for s in [Q(0),Q(1,10**6),Q(1,9),Q(4,7),Q(1),Q(23,5),Q(10**8)]:
            val=sum(w/(s+u) for w,u in zip(weights,us))
            assert val==-re(s)/(D*prod(s+u for u in us))
            assert abs(val)<=1/D
            if not s:assert abs(val)==1/D
            n+=1
    return n


def run():
    bs=(Q('2.299188'),Q('2.510363'))
    rows=[contact(bs[0],4)]+[contact(b,5) for b in bs]
    old=json.loads((HERE.parent/'line-transfer/contact.json').read_text())['trials']
    for a,b in zip(rows[1:],old):
        assert a['beta']==b['beta'] and 450*a['L'][0]<b['width']
        assert Q(a['delta'])>25*Q(b['contact_lower'])
    return dict(trials=rows,alpha=['1','1/2','1/10','1/100'],packing=packing(),filters=rational_extrema())


if __name__=='__main__':print(json.dumps(run(),indent=2))
