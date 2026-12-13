"""Uniform rational lower bounds for (31) in the finite Q8 field."""
from math import sqrt
from collections import Counter
from rotor import F, wilson, information, logq, rootq, UNIT, cut, PARAMETERS, SCALE
import json
import numpy as np


def lower_coin(u, d2, tau, cost):
    if u == 0 or u == 1:
        return F(0)
    assert 0 < u < 1 and tau > 2*abs(cost)
    V = rootq(d2*(1-u)/u)[0]
    # Floating point only proposes a rational supporting line.
    a = float(V)
    r = a*a-8*float(cost*tau)
    s = min(1., 2*float(tau)/(a+sqrt(r))) if r>0 else 1.
    e = F(max(round(s*10**10), 1), 10**10)
    assert 0 < e <= 1
    f = V*e - tau*logq(e)[1]+cost*(1-e*e)
    df = V - tau/e - 2*cost*e
    return max(F(0),2*u*(f+min(-e*df,(1-e)*df)))


def solve(b, times=(0,2,4,8,16,32,64,128), branches=(64,512,8192)):
    T, R = wilson(b)
    V = np.linalg.matrix_power(T, b)
    J = V*V.T
    Z = J.sum()
    R2 = R.T@J@R
    c = information(J)[1] - information(R2)[0]
    gamma, tau, kappa = map(F, PARAMETERS[b][1].split()[:3])
    omega = 1/(1/kappa+2*(1+1/gamma))
    d2 = 1+gamma**2
    d = rootq(d2)[1]
    results={k:[-tau*c/2]+[F(0)]*len(branches) for k in times}
    mass = 0
    for y in range(4):
        weights = Counter()
        for a, w in zip((R[:,0,None]*R[None,:,y]).flat, J.flat):
            weights[a] += w
        assert sum(weights.values()) == Z
        assert sum(a*w for a,w in weights.items())==R2[0,y]
        cost=(-kappa,0,omega,0)[y]
        q = ((1-(-1)**y*gamma)/4)**2/d2
        curvature=2*tau/(tau-2*max(cost,0))
        rates={i:F(i,16)/(F(i,16)+q) for i in weights}
        # After k applications, the lower endpoint has lost at most k+1 units.
        v={i:(a*UNIT)//1 for i,a in rates.items()}
        raw={i:F(w,Z) for i,w in weights.items()}
        for i,p in raw.items():
            mass += 2*p*(F(i,16)+q)
        for k in range(max(times)+1):
            if k in results:
                out=results[k]
                for i,n in v.items():
                    prob=2*raw[i]*(F(i,16)+q)
                    lo,hi=F(n,UNIT),min(F(1),F(n+k+1,UNIT))
                    loF=min(lower_coin(u,d2,tau,cost) for u in (lo,hi))
                    out[0] += prob*loF
                    h=min(lo,1-hi)
                    a=rootq(h*(1-h))[0]
                    for j,s in enumerate(branches,1):
                        err=d/rootq(F(s))[0]
                        if a>0:
                            err=min(err,curvature*d*(1-h)/(s*a))
                        out[j] += prob*min(err,loF)
            mean=F(sum(weights[i]*n for i,n in v.items()),Z)
            v={i:(a*v[i]+(1-a)*mean)//1 for i,a in rates.items()}
    assert mass == 1
    vals={}
    for k,L in results.items():
        vals[k]=[cut(L[0])]+[cut(L[0]-e) for e in L[1:]]
    assert vals[max(times)][1] > 82*SCALE//100
    return vals


if __name__ == '__main__':
    print(json.dumps({'scale':SCALE,'columns':['conditional','n64','n512','n8192'],
        'lower': {b:solve(b) for b in (2,4,8,12)}},sort_keys=True,indent=2))
