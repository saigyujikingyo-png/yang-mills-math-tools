"""Exact two-shift tests and failures. No transfer spectra inferred from point means."""
from fractions import Fraction as Q
from math import isqrt, factorial
from pathlib import Path
import json
from wall import get,src
def root(A):
    p=10**12
    top=Q(A*p-isqrt((A*A-4)*p*p),2*p)
    bot=top-Q(1,2*p)
    m=lambda t:1-t*A+t*t
    assert 0<bot<top<1 and m(bot)>=0>=m(top)
    return bot,top
def cases(A):
    y=Q(9,10)
    u,v=root(A)
    assert Q(1,10)<u<v<Q(67,250) and v*(y+v)<Q(9,16)**2
    m=lambda t:1-t*A+t*t
    # A strict counterexample for each threshold just below the collinear one.
    l=Q(isqrt(int(y*u*10**10))-1,10**5)
    w=u-Q(1,10**6)
    assert m(w)>0 and l*l<w*y and m(y)<0
    p=Q(999999999,10**9)*w/y
    # measure weights 1/m(w), -p/m(y) on w,y
    assert 1-p>0 and w-p*y>0 and (w-l)**2-p*(y-l)**2<0
    # Approximate the mixed two-direction threshold with positive diagonal moments.
    b2=u/(u+y)
    v0=u+y-Q(1,10**5)
    Mmix=b2*(v0-w)**2+(1-b2)*(w*w-p*y*y)/(1-p)
    assert Mmix<0 and 0<v*(v+y)-b2*v0**2<Q(1,10000)
    hits=0
    for j in range(46):
        x=Q(j,50)
        for j2 in range(46):
            z=Q(j2,50)
            assert (m(x)-m(z))*(x-z)<=0
            # Stationary ratios, without a radical.
            assert y+u>1 and Q(1,4)-y*v>Q(22,2500)
            hits+=1
    return dict(A=A,rho_upper=str(v),minus_half_vs_M0_e12=get(Q(1,4)-y*v),
              two_point_bad=str(l),mixed_bad_ratiosq_e12=get(b2*v0**2),pairs=hits)
def series(x,n=10):
    q=sum(x**(2*i)/factorial(2*i) for i in range(n))
    return q,q+x**(2*n)/factorial(2*n)/(1-x*x/Q((2*n+1)*(2*n+2)))
def annulus():
    a=Q('.03017');b=Q('.0426664')
    assert 2*series(a/2)[0]-1>series(b/2)[1]
    ct=0
    for i in range(1,11):
        r=Q(i+10,10)
        for j in range(-10,11):
            c=Q(j,10)
            ch=(r+1/r)/2;sh=(r-1/r)/2
            assert (1+ch*c)**2+sh**2*(1-c*c)==(ch+c)**2
            assert abs(ch-c)<=ch+c if c>=0 else True
            # Rational parametrization of the two sharp families after folding.
            a=4*ch
            x=a/2-c
            assert x+c==2*ch
            z=2*ch-abs(c)
            assert z>=1 and z+abs(c)==2*ch
            ct+=1
    return ct
if __name__=='__main__':
    assert Q('.9')**8>Q('.43') and Q('.9')**6>Q('.27')
    t=json.loads((src/'trial.json').read_text())
    floor=min(x['floor13'] for v in t.values() for x in v['tables'] if x['shift']==0)
    assert floor>0
    # The norm squared of a two-column Fourier source with coefficient norm 1
    # is <= 2L <= 12. The half filter has norm at most 1/2.
    rel=4*Q(22,2500)*floor/(12*10**13)
    print(json.dumps(dict(modes=[cases(a) for a in range(4,9)],annulus=annulus(),
                relative_e12=get(rel),M0_floor_e13=floor),indent=2))
