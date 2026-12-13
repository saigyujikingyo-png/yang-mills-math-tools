"""Small rational grids and power-density limits for HANKEL (H1).
Hankel normalization means a*Gamma(a)^2 times the squared evaluation kernel.
"""
from fractions import Fraction as Q
from math import factorial
import json
from spectrum import require,outward
from muntz import inv,ep

def limit(a,tau,N=48):
    require(a>=1 and 0<=tau<=16 and N>=10,"limit")
    p=[Q(1)]
    for j in range(N+1):
        p.append(p[-1]*tau/((1+j)*(a+j)))
    lower=sum(x*y*a/(a+i+j) for i,x in enumerate(p[:-1]) for j,y in enumerate(p[:-1]))
    rho=tau/((N+2)*(a+N+1))
    tail=p[-1]/(1-rho)
    upper=lower+(2*sum(p[:-1])+tail)*tail
    require(0<=upper-lower<Q(1,10**40),"tail precision")
    return lower,upper

def finite(t,a,tau):
    require(int(a)==a and min(t)>0 and len(t)==len(set(t)),"power/node conditions")
    a=int(a)
    A=2*sum(t)
    H=inv([[(x+y)**(-a) for y in t] for x in t])
    merged={}
    for i,x in enumerate(t):
        for j,y in enumerate(t):
            merged[x+y]=merged.get(x+y,Q(0))+H[i][j]
    bot=top=Q(0)
    for y,w in merged.items():
        e1,e2=ep(tau*y/A,400)
        bot+=min(e1*w,e2*w)
        top+=max(e1*w,e2*w)
    c=Q(factorial(a),1)/A**a
    require(0<bot<=top and (top-bot)*c<Q(1,10**40),"positive quadrature")
    if a==1 and tau==0:require(bot*c<=1<=top*c,"unit")
    return bot*c,top*c

def report():
    out=[]
    for aa in (1,2,4,6,8):
        a=Q(aa)
        for tau in (0,Q(1,2),1,4):
            tau=Q(tau)
            k=limit(a,tau)
            if tau==0:require(k==(1,1),"normalization")
            rows=[]
            for n in (1,3,6,10):
                p=finite([Q(1)+Q(i,n) for i in range(1,n+1)],a,tau)
                if n==1 and tau==0:require(p[0]<=factorial(aa)<=p[1],"single")
                rows.append(dict(n=n,value=list(p),ratio=[p[0]/k[1],p[1]/k[0]]))
            out.append(dict(a=a,tau=tau,limit=list(k),grid=rows))
    noninteger=[dict(a="19/4",tau=tau,limit=list(limit(Q(19,4),Q(tau)))) for tau in (0,1,4)]
    return dict(tables=out,noninteger=noninteger,checks=len(out)*4,
        scope="Power laws on prescribed grids only. No Wilson measurements.")
if __name__=="__main__":
    print(json.dumps(outward(report()),sort_keys=True,indent=2))
