"""Certified continuum Gaussian determinant efficiencies by rational integration."""
from fractions import Fraction as Q
from functools import lru_cache
import json

@lru_cache(None)
def integral(i,a):
    # Integral x^(2i) exp(-a x^2) from -1/2 to 1/2, even Taylor above, odd below.
    u=Q(1,4**i)
    hi=u/(2*i+1)
    for n in range(1,65):
        u*=-a/(4*n)
        hi+=u/(2*i+1+2*n)
    lo=hi-u*a/(4*65*(2*i+131))
    assert 0<lo<hi and hi-lo<Q(1,10**23)
    return lo,hi

def at(z):
    x=Q(0)
    for n in range(24):x+=(-1)**n*z**(2*n+1)/(2*n+1)
    return x,x+z**49/49

a,b=at(Q(1,5)),at(Q(1,239))
pi=16*a[0]-4*b[1],16*a[1]-4*b[0]

def fractions(slo,shi,A):
    pairs=[]
    for j in (0,1):
        pairs.append((integral(j,shi**2+A)[0]**2/integral(j,2*A)[1],
                      integral(j,slo**2+A)[1]**2/integral(j,2*A)[0]))
    lo=8*slo**4*pairs[0][0]*pairs[1][0]/pi[1]
    hi=8*shi**4*pairs[0][1]*pairs[1][1]/pi[0]
    return lo,hi

def display(lo,hi):
    d=10**10
    return [str(Q((d*lo)//1,d)),str(Q(-((-d*hi)//1),d))]

def run():
    table=[]
    for s in (Q(1),Q(2),Q(3),Q(7,2),Q(4)):
        l,h=fractions(s,s,s*s)
        x,y=fractions(s,s,Q(23,2))
        table.append(dict(s=str(s),strip=display(l,h),cube=display(l**3,h**3),
                          sign=display(l**3/2,h**3/2),fixed_shape_sign=display(x**3/2,y**3/2)))
    N=128
    A=Q(23,2)
    floor=Q(1)
    for j in range(N):
        lo,hi=fractions(3+Q(j,N),3+Q(j+1,N),A)
        floor=min(floor,lo**3/2)
    assert floor>Q(2,5)
    assert (1-2*Q(1,25))**2 > 1-Q(2,5)**2
    assert (1-Q(1,25))**2 > Q(9,10)
    return dict(cells=N,shape_squared=str(A),s_interval=[3,4],sign_lower=str(Q((10**10*floor)//1,10**10)),cases=table)
if __name__=='__main__':print(json.dumps(run(),indent=2))
