"""Seven spatial differences, a positive inverse and arbitrary even wrap."""
from fractions import Fraction as F
from math import comb, factorial, gcd, ceil
from functools import lru_cache
import json
import argparse

Q = F(1,10)
DEG = 7


def lag(a):
    return [sum(u*v for u,v in zip(a,a[i:]))*(2 if i else 1) for i in range(len(a))]


def forward(q=Q,l=DEG):
    return [comb(l,i)*(-q)**i for i in range(l+1)]


def cap(M,q=Q,l=DEG):
    if M < 2 or not 0 < q < 1 or l<1:
        raise ValueError("require at least two whole widths and 0<q<1")
    B=sum(comb(l-1,j)**2*q**(2*j) for j in range(l))/(1-q*q)**(2*l-1)
    Z=(1-q)**(-l)
    tail=Z-sum(comb(l-1+j,j)*q**j for j in range(M))
    assert tail>0
    return B, B+2*Z*tail


def circular(a,b):
    n=len(a)
    return [sum(x*b[(i-j)%n] for j,x in enumerate(a)) for i in range(n)]


@lru_cache(None)
def inverse(n,q=Q,l=DEG):
    """Coefficients of (1-q U*)^{-l} modulo (U*)^n=1."""
    v=[1]+[0]*(n-1)
    base=[q**j/(1-q**n) for j in range(n)]
    for _ in range(l):
        v=circular(v,base)
    u=[0]*n
    for i,t in enumerate(forward(q,l)):
        u[i%n]+=t
    assert circular(u,v)==[1]+[0]*(n-1)
    return tuple(v)


def cost_weights(width,period):
    if width<=0 or width%2 or period%2 or period<2*width:
        raise ValueError("even width and period, period at least two widths")
    n=period//gcd(period,width)
    v=inverse(n)
    out={}
    for i,x in enumerate(v):
        for j,y in enumerate(v):
            k=((i-j)*width)%period
            k=min(k,period-k)
            out[k]=out.get(k,0)+x*y
    assert sum(out.values())==(1-Q)**(-2*DEG)
    return out


def compile_row(width,period):
    """C[k] uses the mean of +/- displacements. g includes its scale."""
    B,Bm=cap(period//width)
    cost=cost_weights(width,period)
    return dict(width=width,period=period,period_in_steps=period//gcd(width,period),
                forward=forward(),C_lags=lag(forward()),G_by_site_distance=cost,
                exact_score_b=2,exact_score_G_factor=-1,
                reciprocal_limit=B,finite_overestimate=Bm,
                sufficient_alpha=F(3,5),minimum_whole_widths_for_014=8)


def continuum(n=20):
    # x=(7/50)*u for u in [0,1]. Taylor at 0, followed by Bernstein conversion.
    w=F(7,50)
    c=lag(forward())
    a=[sum(v*(i+1)*(-k*k*w)**i for k,v in enumerate(c))/factorial(i) for i in range(n+1)]
    b=[sum(a[i]*F(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
    err=sum(abs(v)*(n+2+k*k*w)*(k*k*w)**(n+1) for k,v in enumerate(c))/factorial(n+1)
    B,B8=cap(8)
    assert max(b)+err<F(380494,10**6)
    assert B8*(max(b)+err)<F(599685,10**6)<F(3,5)
    return dict(taylor=n,max_bernstein_up_e12=ceil(max(b)*10**12),
                tail_up_e12=ceil(err*10**12),B=float(B),B8=float(B8),
                alpha_cap_up_e9=ceil(B8*(max(b)+err)*10**9),x_limit=str(w))


def test():
    for i in range(13):
        assert sum((-1)**j*comb(13,j)*comb(6+i-j,6)**2 for j in range(i+1)) == comb(6,i)**2
    count=uneven=0
    for period in range(4,42,2):
        for width in range(2,period//2+1,2):
            v=cost_weights(width,period)
            # Bound every short return by G, drop every separated lag.
            assert sum(y for k,y in v.items() if k<width)<=cap(period//width)[1]
            count+=1
            uneven+=int(period%width!=0)
    # First-order equality at every integer wrap.
    order=0
    for n in range(2,26):
        for q in [F(1,10),F(1,4),F(1,2),F(2,3),F(4,5)]:
            v=inverse(n,q,1)
            assert sum(x*x for x in v)==(1+q**n)/((1-q*q)*(1-q**n))
            order+=1
    return dict(legacy_equalities=order,periods=count,nondividing=uneven,
                threshold=continuum(),sample=compile_row(4,18))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--geometry',nargs=2,type=int,metavar=('WIDTH','PERIOD'))
    args=cli.parse_args()
    print(json.dumps(compile_row(*args.geometry) if args.geometry else test(),default=str,indent=2))
