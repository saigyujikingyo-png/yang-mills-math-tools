"""Ordered Holder inequality and a rational Bessel certificate. Standard library only."""
from fractions import Fraction as F
from math import comb, factorial as fac
from itertools import product
import json

def z(x):
    u=x*x/4
    a=s=F(1)
    for i in range(1,29):
        a*=u/(i*(i+1))
        s+=a
    r=u/(29*30)
    assert 0<=r<1
    return s,s+a*r/(1-r)

def translate(p,h):
    return [sum(p[i]*comb(i,j)*h**(i-j) for i in range(j,len(p))) for j in range(len(p))]
def cert(b,t,k):
    # z(tx)^2 = sum Cat_(n+1) t^(2n) y^n/(n!(n+1)!), y=x^2/4.
    ratio=z(t*b)[1]**12/(k*k*z(b)[0]**6)
    c=F((ratio*10**14).__ceil__(),10**14)
    N=16
    cat=lambda n:comb(2*n,n)//(n+1)
    p=[(cat(i+1)*t**(2*i)-c)/(fac(i)*fac(i+1)) for i in range(N+1)]
    assert p[-1]>0 and (4*N+6)*t*t>N+3
    assert all(a>0 for a in translate(p,F(64)))
    # Certify [0,64] by adaptive Bernstein convex hulls.
    mins=[]
    def rec(u,v,depth):
        tr=translate(p,u)
        co=[a*(v-u)**i/comb(N,i) for i,a in enumerate(tr)]
        values=[sum(comb(j,i)*co[i] for i in range(j+1)) for j in range(N+1)]
        if min(values)>0:
            mins.append((depth,min(values)))
            return
        assert depth<30
        rec(u,(u+v)/2,depth+1)
        rec((u+v)/2,v,depth+1)
    rec(F(0),F(64),0)
    return dict(t=str(t),k=str(k),rounded_ratio=str(c),leaves=len(mins),
                min_bernstein_lower_1e12=int(min(v for d,v in mins)*10**12),depth=max(d for d,v in mins))

def weights(L):
    assert L%2==0 and L>=4
    w=[F(0)]*L
    w[-1]=F(1,4)
    for i in range(L-2,1,-1):w[i]=(1-w[i+1])/4
    w[0]=(4*(1-w[-1])-(1-w[2]))/15
    w[1]=(4*(1-w[2])-(1-w[-1]))/15
    assert all(0<q<1 for q in w)
    return w

def check_order(L):
    w=weights(L)
    near={}
    for o in product(range(L),repeat=3):
        if sum(o)%2==0:continue
        vs=[tuple((o[i]+s*(d==i))%L for i in range(3)) for d in range(3) for s in (-1,1)]
        assert len(set(vs))==6
        # No charge at the last variable, independent Haar at the five earlier sites.
        for v in sorted(vs)[:-1]:near[v]=near.get(v,F(0))+w[o[0]]
    assert max(near.values())<=1
    assert sum(near.values())==5*sum(w)*L*L/2
    return sum(w)*L*L/4

def decade(k,e):
    # Outward round the exponent down to the next smaller tenth.
    E=int(e*10)
    a=k**E
    i=0
    while a*10**10<1:i+=1;a*=10**10
    assert a<1
    # Outward decimal mantissa at this decade.
    m=next(j for j in range(1,1001) if a<F(j,1000)**10)
    return dict(exponent_lower=str(F(E,10)),strict_upper=f'{m}e-{i+3}')

def run():
    out={}
    for b,t,k,L,h in [('2.299188','.59728','.78227',12,'.757'),('2.510363','.58886','.73277',24,'.724')]:
        B,T,K=map(F,(b,t,k))
        c=cert(B,T,K)
        assert z(B/2)[1]**2 < F(h)*z(B)[0]
        e=check_order(L)
        c.update(L=L,exponent=str(e),one=decade(K,e),two=decade(K,2*e),
                 baseline=str(F(L**3,24)),increase=float(e*24/L**3-1))
        out[b]=c
    for L in range(4,16,2):check_order(L)
    print(json.dumps(out,indent=2))
if __name__=='__main__':run()
