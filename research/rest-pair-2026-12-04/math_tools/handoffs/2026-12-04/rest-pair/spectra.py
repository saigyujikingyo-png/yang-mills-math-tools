"""Exact reversible controls. All spectra and verification are rational."""
from fractions import Fraction as F
from math import prod, sqrt
from pathlib import Path
import json
import numpy as np

HERE=Path(__file__).resolve().parent
HIST=HERE.parents[1]/"2026-12-03/corner-team/seed32-evidence-chains.json"
def inner(x,y):return sum(a*b for a,b in zip(x,y))
def series(x,w):return [sum(q*t**j for t,q in zip(x,w)) for j in range(7)]
def det(a,b,c,d):return a*d-b*c

def models(side, filename="fitted.json"):
    data=json.loads((HERE/filename).read_text())[str(side)]
    x1,x2,pole,numerator=map(F,data["shape"])
    x=[F(2,1000),x1,x2,F(17,100),F(28,100),F(39,100),F(1,2)]
    mu=list(map(F,data["mu"]))
    base=[numerator*q/(pole-t) for t,q in zip(x,mu)]
    gamma=[b*b/a+F(w) for a,b,w in zip(mu,base,data["slack"])]
    moments_m,moments_g=series(x,mu),series(x,gamma)
    nu=[moments_m[i]-moments_m[i+2] for i in range(5)]
    sig=[moments_g[i]-moments_g[i+2] for i in range(5)]
    hbase=series(x,base)
    h=[hbase[i]-hbase[i+2] for i in range(4)]
    a=h[1]-h[0]*nu[1]/nu[0]
    assert a>0
    def edge(crossw):
        c=series(x,crossw);j=[c[i]-c[i+2] for i in range(4)]
        b=[j[i+s]-j[i]*nu[s]/nu[0] for i in (0,1) for s in (1,2)]
        return c,det(*b)
    _,zero=edge(base)
    assert zero==0
    cost=[sig[0]-h[0]**2/nu[0],sig[1]-h[0]*h[1]/nu[0],sig[2]-h[1]**2/nu[0]]
    src=[nu[2]-nu[1]**2/nu[0],nu[3]-nu[1]*nu[2]/nu[0],nu[4]-nu[2]**2/nu[0]]
    assert cost[0]>0 and cost[0]*cost[2]>cost[1]**2
    assert src[0]>0 and src[0]*src[2]>src[1]**2
    # Coefficient of x^5 in each degree-six Lagrange basis polynomial.
    five=[-sum(t for j,t in enumerate(x) if j!=i)/
          prod(s-t for j,t in enumerate(x) if j!=i) for i,s in enumerate(x)]
    # A second perturbation preserves the first three loss-weighted mixed moments.
    picked=[0,2,4,6]
    three=[F(0)]*len(x)
    for i in picked:
        three[i]=1/((1-x[i]**2)*prod(x[i]-x[j] for j in picked if i!=j))
    spectra=[]
    for key,direction in [("all-except-MR5",five),("same-cost",three)]:
        step=F(1,1000)
        while any((abs(b)+step*abs(w))**2>=a0*g for a0,g,b,w in zip(mu,gamma,base,direction)):
            step/=2
        for sign in (-1,0,1):
            bw=[b+sign*step*w for b,w in zip(base,direction)]
            c,target=edge(bw)
            eh=[c[j]-c[j+2] for j in range(4)]
            assert eh[:3]==h[:3]
            if key=="all-except-MR5":
                assert all(c[j]==hbase[j] for j in (0,1,2,3,4,6))
                assert c[5]-hbase[5]==sign*step
            assert target==a*(eh[3]-h[3])
            assert all(a0*g>b*b for a0,g,b in zip(mu,gamma,bw))
            spectra.append(dict(kind=key,sign=sign,h3=float(eh[3]),det=float(target),
                                delta=str(step),moments=np.array([list(map(float,t)) for t in
                                (moments_m,c,moments_g)]).T))
    # Two independent spin coordinates per atom and three axis copies.
    n=8 if side==4 else 6
    purity=prod(((1+t**(2*n))/(1+t**n)**2)**6 for t in x)
    assert purity>F("0.583473007" if side==4 else "0.675653956")
    return spectra,dict(nodes=list(map(str,x)),mu=list(map(str,mu)),base_cross=list(map(str,base)),
          rectangle=list(map(str,gamma)),pole=str(pole),purity=float(purity),threshold=float(h[3]),
          cost=list(map(float,cost)),cost_det=float(cost[0]*cost[2]-cost[1]**2),
          remaining_energy_det=float(src[0]*src[2]-src[1]**2))

def screen(chains,mat):
    center=chains.mean(0);n=len(chains);err=chains.std(0,ddof=1)/sqrt(n)
    dev=(mat-center)/err
    ix=np.unravel_index(np.argmax(abs(dev)),dev.shape)
    ar=chains.reshape(n,-1);z=(mat-center).ravel()
    return dict(max_component_se=float(abs(dev[ix])),worst=[int(i) for i in ix],
                mahalanobis2=float(z@np.linalg.pinv(np.cov(ar.T)/n,hermitian=True)@z))

def report(fresh=None,filename="fitted.json"):
    out=[]
    for i,r in enumerate(json.loads(HIST.read_text())["runs"][:2]):
        side=r["side"];u=np.array([c["conditional"] for c in r["rows"]]);u[:,:,2]-=u[:,:,3]
        ss,desc=models(side,filename);checks=[]
        for s in ss:
            obs=s.pop("moments")
            s["historical"]=screen(u[:,:,:3],obs)
            if fresh is not None:s["independent"]=screen(fresh[i],obs)
            checks.append(s)
        out.append(dict(side=side,parameters=desc,models=checks))
    return out
if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
