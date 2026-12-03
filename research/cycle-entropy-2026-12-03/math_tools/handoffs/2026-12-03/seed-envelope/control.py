"""Diagnostic controls. Bessel and high-volume rows here are floating, not certified."""
import math
import numpy as np
from scipy.special import ive
from scipy.integrate import quad
from envelope import degree,hq,weight

def power(q,r):
    if q<=0:return 1.,0.
    if q>=1:return 0.,0.
    return hq(q,r),weight(q,r)

def area(n,x,count=220):
    # Exact 2D torus character formula before truncation. x is the bare coupling.
    if x<=.01:return 0.,0.
    j=np.arange(count,dtype=float)
    v=ive(np.arange(1,count+2),x)
    a=2*n*n
    ratios=v[:-1]/v[0]
    w=ratios**a
    slope=j/x+np.divide(v[1:],v[:-1],out=np.zeros_like(j),where=v[:-1]>0)-v[1]/v[0]
    ww=w*w
    return (2*math.log(w.sum())-math.log(ww.sum()),
            2*a*((w@slope)/w.sum()-(ww@slope)/ww.sum()))
def area_test():
    data=[]
    for D in (8,13,16,25,32,51,64):
        beta=4*D**2
        contributions=[]
        for j in range(7):
            n=4*2**j
            r=degree(j)
            s,_=area(n,beta)
            v,_=power(math.exp(-64*s),r)
            s2,_=area(n,beta,320)
            assert abs(s-s2)<1e-10
            def fun(y):
                x=beta*math.exp(y)
                a,b=area(n,x)
                return x*b*power(math.exp(-64*a),r)[1]
            pts=[math.log(n*n/beta)+t/4 for t in range(-25,26)]
            w,err=quad(fun,-18,0,points=[k for k in pts if -18<k<0],epsabs=1.e-8,limit=300)
            assert abs(v-w)<2.e-7,(n,D,v,w)
            contributions.append([n,v,w])
        c=sum(r[1] for r in contributions)
        data.append(dict(D=D,clock=round(c,7),excess=round(c-math.log2(D/4),7),
                         pressure_error=max(abs(r[1]-r[2]) for r in contributions)))
    return data
def chain_entropy(n,D,extra=1):
    # Symmetric 4D product of real reversible two-state transfer matrices, one chain per axis line.
    x=math.ldexp(float(n),-D)*extra
    if x>700:return 0.
    q=math.exp(-x)
    return (2*n)**3*math.log1p(2*q/(1+q*q))
def products():
    out=[]
    for b in (12,24,48,96,192):
        row={'log2D':b}
        for label,extra in [('gap1',1),('gap_inverse_log',1/(math.log(2)*b))]:
            J=b+23
            S=[chain_entropy(256*2**j,b,extra) for j in range(J+1)]
            k=next(j for j,s in enumerate(S) if s<=math.log(1681/1601))
            c=sum(power(math.exp(-64*s),degree(j))[0] for j,s in enumerate(S))
            assert k-.5<=c<=k+5.5
            row[label]=dict(K=k,H=round(c-b+8,7),physical_gap=extra)
        out.append(row)
    return out
if __name__=='__main__':
    import json
    print(json.dumps(dict(area=area_test(),chains=products()),indent=2))
