"""Independent identities for angular pinning, weighted gradients and finite conditional copies."""
from fractions import Fraction as F
from itertools import product
from math import factorial,prod
from collections import Counter
import json

def moment(n):
    if any(j%2 for j in n):return F(0)
    return F(prod(prod(range(1,j,2)) for j in n),prod(range(4,4+sum(n),2)))

def haar():
    # Diagonalize the 1, scalar and vector blocks by a rational eigenbasis.
    basis=list(product(range(-1,4),repeat=2))
    def exp(p,q):
        return tuple((p==j)+(q==j) for j in range(4))
    def term(a,i,j):
        return tuple(x+(d==i)+(d==j) for d,x in enumerate(a))
    mat=[]
    for i,j in basis:
        row=[]
        for k,l in basis:
            x,y=exp(i,k),exp(j,l)
            factor=2**(sum(x)+sum(y))
            row.append(2*factor*sum(moment(term(x,s,s))*moment(term(y,t,t))-
                                    moment(term(x,s,t))*moment(term(y,s,t))
                                    for s in range(1,4) for t in range(1,4)))
        mat.append(row)
    vectors=[]
    for ix in basis:
        if min(ix)<=0:vectors.append({ix:1})
    for j in range(1,4):
        for i in range(1,j):
            for sign in [-1,1]:vectors.append({(i,j):1,(j,i):sign})
    vectors.extend([{(1,1):1,(2,2):1,(3,3):1},{(1,1):1,(2,2):-1},{(1,1):1,(2,2):1,(3,3):-2}])
    assert len(vectors)==25 and all(sum(v.get(key,0)*u.get(key,0) for key in basis)==0
                       for i,v in enumerate(vectors) for u in vectors[:i])
    ev=Counter()
    for v in vectors:
        y=[sum(row[basis.index(key)]*val for key,val in v.items()) for row in mat]
        key=next(iter(v))
        lam=y[basis.index(key)]/v[key]
        assert all(lam*v.get(a,0)==y[j] for j,a in enumerate(basis))
        ev[str(lam)]+=1
    assert min(map(F,ev))==F(1,3)
    return dict(sorted(ev.items(),key=lambda it:F(it[0])))

def beta_checks():
    # S^3 scalar tilt. The complement to a 2-plane has conditional
    # Beta(1,k+1); 1/|Im W|^2 has conditional mean 2(k+1).
    for k in range(65):
        weight=moment((2*k,0,0,0))/factorial(2*k)
        assert weight==F(1,4**k*factorial(k)*factorial(k+1))
        assert F(2*k+2,1)*weight==F(2,4**k*factorial(k)**2)
        if k:
            assert 2*k*weight==F(1,2*4**(k-1)*factorial(k-1)*factorial(k+1))
    return 65

def geom():
    n=0
    for a,b,z in product(range(1,13),range(1,13),range(13)):
        x,y,c=F(a,12),F(b,12),F(z,12)
        d=x*y*(1-c*c)
        s=x+y
        r=d/s
        div=2-6*r-4*d/s**2
        assert div-(1-6*r)==((x-y)**2+4*x*y*c*c)/s**2
        normsum=sum((d*t-d*d)/s**2 for t in [x,y])
        assert normsum==r-2*r**2 and 2*d>=8*r*r
        assert 4*r>=2*min(d/x,d/y)
        n+=1
    # Unrestricted envelopes. Pointwise kernel domination is not Loewner order.
    # P: symmetric stochastic, spectrum 1 and 1/5. The bad set is the first atom.
    P=((F(3,5),F(2,5)),(F(2,5),F(3,5)))
    f=(3,-2)
    w=[sum(u*v for u,v in zip(row,f)) for row in P]
    assert w==[1,0]
    assert max(P[i][0]*P[0][j]/sum(P[i][k]*P[k][j] for k in range(2))
               for i in range(2) for j in range(2))==F(9,13)
    return dict(divergence=n,signed_density_counterexample=dict(entrywise='9/13',actual='1',input_ratio='13'))

def arms():
    total=0
    for u,v,w in product(range(1,6),repeat=3):
        p=[F(u,u+v+w),F(v,u+v+w),F(w,u+v+w)]
        g=[-2,1,4]; a=[2,0,-1]; b=[0,-2,3]
        avg=lambda z:sum(i*j for i,j in zip(z,p))
        cov=sum(p[i]*(g[i]-avg(g))*(a[i]-avg(a)) for i in range(3))
        triple=sum(p[i]*(g[i]-avg(g))*(a[i]-avg(a))*(b[i]-avg(b)) for i in range(3))
        first=second=0
        for i,j,k in product(range(3),repeat=3):
            prob=p[i]*p[j]*p[k]
            z=(g[i]-g[j])*(a[i]-a[j])
            first+=prob*z/2
            second+=prob*z*(b[i]-b[k])
        assert first==cov and second==triple
        total+=1
    return total

def examples():
    ans=[]
    for b in (F('2.299188'),F('2.510363'),F(3)):
        cap=1+3*b
        R=F(2)
        chi=1/(2*R*cap**2)
        eig=1/(2*R*cap)
        # Illustrative derivative assumption: mixed ratio at most 12, never a data claim.
        d=12+18*b+3
        ans.append(dict(beta=str(b),ratio_assumed=2,chi=str(chi),min_eigen=str(eig),
                        mixed_ratio_assumed=12,gradient_eigen=str(1/d),gradient_chi=str(1/(2*d*d))))
    assert ans[-1]['chi']=='1/400' and ans[-1]['min_eigen']=='1/40'
    return ans

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(json.dumps(dict(haar=haar(),series=beta_checks(),geometry=geom(),
                          conditional_copies=arms(),examples=examples()),indent=2))
