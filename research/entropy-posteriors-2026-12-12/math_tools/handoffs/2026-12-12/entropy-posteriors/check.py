#!/usr/bin/env python3
"""Rational checks for symbol observations. No network, no original fields."""
from fractions import Fraction as F
from itertools import product
from math import prod

def conditional(law, n, kept, b, a, derivative=False):
    factors=[]
    for v,p in law:
        h=[(1+a*bit*v[j])/2 for bit,j in zip(b,kept)]
        w=p*prod(h,start=F(1))
        dw=F(0)
        if derivative:
            dw=w*sum((bit*v[j]/(1+a*bit*v[j]) for bit,j in zip(b,kept)),F(0))
        factors.append((v,w,dw))
    total=sum(w for v,w,dw in factors)
    dtotal=sum(dw for v,w,dw in factors)
    sums=[sum(v[i]*w for v,w,dw in factors) for i in range(n)]
    dsums=[sum(v[i]*dw for v,w,dw in factors) for i in range(n)]
    means=[s/total for s in sums]
    cov=[[sum(v[i]*v[j]*w for v,w,dw in factors)/total-means[i]*means[j]
          for j in range(n)] for i in range(n)]
    dq=sum((2*m*dm-m*m*dtotal for m,dm in zip(means,dsums)),F(0))
    return total,means,cov,dq

def eval_law(law,a):
    n=len(law[0][0])
    assert sum(p for v,p in law)==1 and min(p for v,p in law)>0
    assert max(abs(x) for v,p in law for x in v)<=1
    assert all(sum(p*v[i] for v,p in law)==0 for i in range(n))
    s=a*a
    q,chi,der,weight=F(0),F(0),F(0),F(0)
    allset=list(range(n))
    for b in product((-1,1),repeat=n):
        z,m,c,d=conditional(law,n,allset,b,a,True)
        weight+=z
        q+=z*sum(x*x for x in m)/n
        chi+=z*sum(x*x for row in c for x in row)/n
        der+=d/(2*a*n)
    assert weight==1
    formula=F(0)
    before=F(0)
    for j in range(n):
        kept=[i for i in allset if i!=j]
        for b in product((-1,1),repeat=n-1):
            z,m,c,d=conditional(law,n,kept,b,a)
            assert d==0
            formula+=z*sum(c[i][j]**2 for i in range(n))/n/(1-s*m[j]**2)**2
            cbar=[F(0) for i in range(n)]
            zsum=0
            for sign in (-1,1):
                bits=b[:j]+(sign,)+b[j:]
                zz,mm,cc,_=conditional(law,n,allset,bits,a)
                assert zz==z*(1+a*sign*m[j])/2
                zsum+=zz
                for i in range(n):
                    assert mm[i]==m[i]+a*sign*c[i][j]/(1+a*sign*m[j])
                    cbar[i]+=zz/z*cc[i][j]
            assert zsum==z
            for i in range(n):
                assert cbar[i]==c[i][j]*(1-s*(c[j][j]+m[j]**2))/(1-s*m[j]**2)
        for b in product((-1,1),repeat=j):
            z,m,_,_=conditional(law,n,allset[:j],b,a)
            before+=z*m[j]**2/n
    assert der==formula and der>=0 and der<=chi/(1-s)**2
    assert F(0)<=before<=q<=sum(p*sum(x*x for x in v) for v,p in law)/n
    return before,q,chi,der

def laws():
    for n in (2,3,4):
        fair=[(tuple(map(F,v)),F(1,2**n)) for v in product((-1,1),repeat=n)]
        parity=[(v,p*2) for v,p in fair if prod(v)==1]
        coupled=[(tuple((2*x+v[(i+1)%n])/3 for i,x in enumerate(v)),
                  p*(1+v[0]*v[-1]*F(2,5))) for v,p in fair]
        for a in map(F,("1/40","1/8","1/3","1/2","7/9","19/20")):
            prefix,q,chi,dq=eval_law(fair,a)
            assert prefix==0 and q==a*a and chi==(1-a*a)**2 and dq==1
            eval_law(parity,a)
            eval_law(coupled,a)
    print("54 rational finite priors and strengths: chain, posterior derivative, covariance and independent controls")

def arms():
    # A reversible conditional two-state walk with a negative eigenvalue.
    pi=[F(3,4),F(1,4)]
    P=[[F(2,3),F(1,3)],[F(1),F(0)]]
    v=[F(1),F(-1)]
    assert all(pi[i]*P[i][j]==pi[j]*P[j][i] for i in range(2) for j in range(2))
    mean=sum(x*y for x,y in zip(pi,v))
    for k in range(25):
        w=[sum(p*y for p,y in zip(row,v)) for row in P]
        two=sum(t*y*y for t,y in zip(pi,v))
        one=sum(t*y*z for t,y,z in zip(pi,v,w))
        assert two==F(1,4)+F(3,4)*F(1,9)**k
        assert two>=mean**2
        if k==0:
            assert one==0
        if k==1:
            assert two==F(1,3)
        v=w
    print("25 reversible arm lengths: one-step 0 < posterior 1/4 < independent arms 1/3")

def heatbath():
    cases=0
    for z in (F(-1),F(-2,3),F(-1,4),F(1,3),F(1)):
        for w in (F(-1),F(0),F(2,7),F(1)):
            for p in (F(2,5),F(1,2),F(3,4)):
                m=z*p+w*(1-p)
                v=p*(1-p)*(z-w)**2
                for a in (F(0),F(1,4),F(1,2),F(3,4)):
                    square=F(0)
                    for sign in (1,-1):
                        u=p*(1+a*sign*z)/2
                        t=(1-p)*(1+a*sign*w)/2
                        m2=(u*z+t*w)/(u+t)
                        assert m2==m+a*sign*v/(1+a*sign*m)
                        square+=(u+t)*m2*m2
                    assert square==m*m+a*a*v*v/(1-a*a*m*m)
                    assert v+m*m-square>=(1-a*a)*v
                    cases+=1
    print(cases,"rational joint heat baths: posterior square and unobserved variance")

def bounds():
    assert (48+F(8,3))/(1024*F(8,3)**4)<F(1,1000)
    d=F(18,36)+F(7,32)
    assert 8*F(1,1024)/((1-d)*(1-F(1,1024))**2)<F(28,1000)
    beta=F(2299188,10**6)
    c=3/((4+6*beta)*(3+12*beta))
    assert c/16>F(34,100000)
    for j in range(1,256):
        H=F(j,11)
        assert 1-3/(4+H)-(H/(4+H))**2-4/(4+H)**2==5*H/(4+H)**2
    print("zero-strength shell, strong-coupling comparison, 255 Riccati substitutions and private-edge budget")

def aliases():
    L=2
    sites=list(product(range(L),repeat=3))
    v=[tuple(a[x]*a[L+y]*a[2*L+z] for x,y,z in sites)
       for a in product((-1,1),repeat=3*L)]
    n=len(sites)
    assert len(v)==64 and len(set(v))==16
    for i in range(n):
        assert sum(row[i] for row in v)==0
        for j in range(n):
            assert sum(row[i]*row[j] for row in v)==len(v)*(i==j)
    assert all(prod(row[:4])==1 for row in v)
    print("64 hidden triples: 16 supports, identity Gram, deterministic four-site product")

if __name__=="__main__":
    laws()
    arms()
    heatbath()
    bounds()
    aliases()
    print("all rational checks passed")
