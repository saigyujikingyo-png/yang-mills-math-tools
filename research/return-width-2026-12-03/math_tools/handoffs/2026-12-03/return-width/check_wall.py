"""Oriented quaternion faces. Keep the same active noise set in each square."""
import json
from itertools import product,combinations
from fractions import Fraction as Q
from math import comb


def mul(a,b):
    w,x,y,z=a
    t,i,j,k=b
    return (w*t-x*i-y*j-z*k,w*i+x*t+y*k-z*j,w*j-x*k+y*t+z*i,w*k+x*j-y*i+z*t)


def trace(U):
    x=(1,0,0,0)
    for e,u in enumerate(U):
        x=mul(x,tuple((v if e<2 or i==0 else -v) for i,v in enumerate(u)))
    return x[0]


def main():
    E=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    U=tuple(tuple(Q(i,2) for i in u) for u in [(1,1,1,-1),(1,1,1,1),(1,-1,1,1),(1,-1,-1,1)])
    assert all(sum(v*v for v in u)==1 for u in U)
    sq={}
    for k in range(1,5):
        for F in combinations(range(4),k):
            x=Q(0)
            for d in product(E,repeat=k):
                u=list(U)
                for e,z in zip(F,d):u[e]=z
                x+=trace(u)**2
            assert x==4**(k-1)
            sq[k]=sq.get(k,Q(0))+x
    assert sq=={1:4,2:24,3:64,4:64}
    rows=0
    for i in range(2*97,20*97+1):
        b=Q(i,97)
        lam=(b-Q(3,2))/(b+2)
        mu=1-Q(3,2)/b
        raw=16*b*(1-2*lam*mu+lam**2)+32*lam**2
        assert raw==80-196/(b+2)
        weighted=raw+sum(sq[k]*b**(2-k)/k for k in (2,3,4))
        once=raw+sum(sq[k]*b**(2-k) for k in (2,3,4))
        assert weighted<=92 and once<=104
        assert (92-weighted)*3*b*b*(b+2)==524*(b-2)**2+1920*(b-2)+1648
        assert (104-once)*b*b*(b+2)==132*b*b-192*b-128
        rows+=1
    # A product of four independent centered noise variables costs 4, not 1, in the sum.
    costs=[]
    for k in range(1,5):
        p=list(product((-1,1),repeat=k))
        f=lambda w: (-1)**sum(t<0 for t in w)
        full=Q(sum((f(x)-f(y))**2 for x in p for y in p),2*len(p)**2)
        one=sum(Q(sum((f(x)-f(x[:i]+(s,)+x[i+1:]))**2 for x in p for s in [-1,1]),4*len(p)) for i in range(k))
        assert full==1 and one==k
        costs.append([int(full),int(one)])
    # Finite two-arm transfer costs with exact inverse.
    for i in range(1,16):
        a=Q(i,16)
        g=(1/a-a)
        # For E[X_1|X_0]=a X_0 take G=(a+1/a) X_0-X_{-1}.
        c=a+1/a
        paths=list(product((-1,1),repeat=4))
        prob=lambda x:(1+a*x[0]*x[1])*(1+a*x[1]*x[2])*(1+a*x[2]*x[3])/16
        D=lambda x,i:c*x[i]-x[i-1]-x[i+1]
        Id=sum(prob(x)*D(x,1)**2 for x in paths)
        assert Id==1/a**2-a**2
        assert sum(prob(x)*D(x,1)*D(x,2) for x in paths)==-g
        for r,s,t in product((-1,1),repeat=3):
            assert sum(prob(x)*D(x,1) for x in paths if (x[0],x[2],x[3])==(r,s,t))==0
        Ig=Id-(1-a*a)
        assert Id-2*g==(1-a)**3*(1+a)/a**2
        assert Ig==1/a**2-1
    print(json.dumps(dict(orders=[int(sq[i]) for i in range(1,5)],budgets=rows,active=costs,crossed=15),sort_keys=True))


if __name__=="__main__":main()
