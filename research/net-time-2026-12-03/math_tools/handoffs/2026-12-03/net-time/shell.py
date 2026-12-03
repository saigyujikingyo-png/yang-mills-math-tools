"""Independent real-line K0 quadrature, exact inertia, and the discrete inverse cost."""
from fractions import Fraction as Q
from functools import lru_cache
from decimal import Decimal as D, getcontext
import json
from rational import add, sc, matrix, psd
getcontext().prec=78
V=10**44
def cut(y):
    return Q(int(y*V),V)
def grid(i):
    x=D(i)/16
    return (x.exp()+(-x).exp())/2
gridpoints=[grid(i) for i in range(145)]

@lru_cache(None)
def k0(a):
    # a is the exact rational square of the K0 argument.
    x=(D(a.numerator)/D(a.denominator)).sqrt()
    assert D('0.2')<=x<=100
    return cut(((-x).exp()/2+sum((-x*p).exp() for p in gridpoints[1:]))/16)

@lru_cache(None)
def shell(m,t):
    if m==0:
        return cut((1+D(4)/D(t*t)).ln()/2)
    return k0(m*m*t*t)-k0(m*m*(t*t+4))

def atan(k):
    a=sum((-1)**j*Q(1,(2*j+1)*k**(2*j+1)) for j in range(50))
    assert Q(1,101*k**101)<Q(1,10**68)
    return D(a.numerator)/D(a.denominator)
pi=16*atan(5)-4*atan(239)

def inverse(m):
    if m==0:
        a=cut((((2*pi).exp()-(-2*pi).exp())/(4*pi)).ln()/2)
    else:
        assert m==Q(1,10)
        a=sum(shell(m,t) for t in range(2,802))
    out={}
    for t in range(1 if m==0 else 2,9):
        out[t]=a
        a-=shell(m,t)
    return out

def inertia(z):
    c=0
    while z:
        p=z[0][0]
        assert p
        c+=int(p<0)
        z=[[r[j]-r[0]*z[0][j]/p for j in range(1,len(z))] for r in z[1:]]
    return c

def bracket(A,B):
    # At both outward endpoints, the two perturbed pencils have the same inertia.
    assert psd(A) and psd(B)
    results=[]
    for order in range(1,4):
        lo=0;hi=100*10**15
        while hi-lo>1:
            mid=(lo+hi)//2
            if inertia(add(sc(Q(mid,10**15),A),B,-1))>=order:
                lo=mid
            else:hi=mid
        for j in [lo,hi]:
            for sign in (-1,1):
                z=add(sc(Q(j,10**15),A),B,-1)
                for i in range(3):
                    z[i][i]+=Q(sign,10**27)
                assert inertia(z)==(order if j==lo else order-1)
        results.append([lo,hi])
    return results

def main():
    r=(1,2,4)
    out={}
    for m in [Q(0),Q(1,10),Q(1,4),Q(1)]:
        def gram(f):
            return [[f(i+j) for i in r] for j in r]
        a=gram(lambda t:shell(m,t))
        b=gram(lambda t:shell(m,t+1))
        assert inertia(add(a,sc(-Q(1,10**27),matrix([[1,0,0],[0,1,0],[0,0,1]]))))==0
        d=dict(forward=bracket(a,b))
        if m<=Q(1,10):
            vals=inverse(m)
            d['inverse_step']=bracket(a,gram(lambda t:vals[t]))
        out[str(m)]=d
    assert out['0']['forward'][0][0]>852672130658000
    assert out['0']['forward'][0][1]<852672130661000
    assert out['1/10']['forward'][0][0]>793746430890000
    assert out['1/10']['forward'][0][1]<793746430893000
    return dict(interval_units='1e-15',r=r,L=2,h=1,roots=out)
if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
