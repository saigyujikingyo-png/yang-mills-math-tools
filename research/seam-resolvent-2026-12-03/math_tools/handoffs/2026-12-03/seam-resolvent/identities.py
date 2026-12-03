"""Rational path-law tests and finite real numerical prefix controls."""
from fractions import Fraction as F
from itertools import product
from math import prod
import json, numpy as np
def kernel(p):
    K=[[F(i==j,3)+2*p[j]/3+(0 if i==j else F(1 if (j-i)%3==1 else -1,500)/p[i])
        for j in range(3)] for i in range(3)]
    R=[[p[j]*K[j][i]/p[i] for j in range(3)] for i in range(3)]
    assert all(min(x)>0 and sum(x)==1 for x in K+R)
    return K,R
def step(x,K):return [sum(b*a for a,b in zip(x,t)) for t in zip(*K)]
def scalar(a,b,p):return sum(x*y*t for x,y,t in zip(a,b,p))
def tilt():
    w=[[F(j) for j in row] for row in [(1,3,2),(3,1,4),(1,4,5)]]
    p,q,r=[[v/sum(row) for v in row] for row in w]
    K,J=kernel(q);L,R=kernel(r)
    a=[F(1),F(4),F(2)]
    raw=[F(0)]*3;weighted=raw.copy()
    for i,j in product(range(3),repeat=2):
        mass=p[i]*K[i][j]
        raw[j]+=mass
        weighted[j]+=mass*w[1][i]/w[0][i]*w[2][j]/w[1][j]
    c=sum(w[2])/sum(w[0])
    assert weighted==[v*c for v in r] and raw!=r
    M=[step(row,L) for row in R]
    assert step(r,M)==r
    E=sum(v*s for v,s in zip(r,a));u=[x-E for x in a]
    centered=u[:];b=[]
    for i in range(9):
        b.append(scalar(u,centered,r))
        pair=sum(weighted[j]*weighted[k]*(a[j]-a[k])*(centered[j]-centered[k])/2
                 for j,k in product(range(3),repeat=2))
        assert pair==c*c*b[-1]
        centered=[sum(t*x for t,x in zip(row,centered)) for row in M]
    assert all(b[j]>b[j+1]>=0 for j in range(8))
    def var(z):return sum(x*y*y for x,y in zip(z,a))-sum(x*y for x,y in zip(z,a))**2
    assert b[0]==var(r)!=var(raw)
    return dict(correct_variance=str(var(r)),wrong_unweighted=str(var(raw)),moment_checks=len(b),pair_multiplier=str(c*c))

def cheb(x,k):
    a=F(1);b=x
    for _ in range(1,k):a,b=b,2*x*b-a
    return b
def poly():
    h=F(1,2048)
    lam=F(1,63);N=129
    e=1/cheb(1+2*h,128)
    assert e<F('0.007')
    grid=[F(i,128) for i in range(129)]+[1-F(1,10**k) for k in (4,8,16,32)]
    for x in grid:
        z=x/(1+h-x)
        q=x*(1-cheb(2*x-1,128)*e)/(1+h-x)
        assert (1-e)*z<=q<=(1+e)*z
        a=sum(F(N-l,N*N)*x**l*(2 if l else 1) for l in range(N))
        gls=(1+x)/(N*(1-x)+2*x)
        assert a>=gls>=lam*x/(1+lam-x)
        assert (1+x)*(1+lam-x)-lam*x*(N*(1-x)+2*x)==(1-x)*(1+x+lam*(1-(N-2)*x))
    return dict(rational_nodes=len(grid),k=128,square_length=N,coefficient=str(2047+1/lam))
def cloud():
    # All combinations share rows. The cloud mean is the average over independent row permutations.
    import itertools as it
    values=[(F(-1),F(3)),(F(-3),F(2)),(F(-2),F(4)),(F(1),F(5))]
    f=lambda a:sum(a)/(1+abs(sum(a)))
    mean=sum(f(row) for row in it.product(*values))/16
    m=[sum(f(row) for row in zip(*g))/2 for g in it.product(*(list(it.permutations(v)) for v in values))]
    assert sum(m)/16==mean and sum(x*x for x in m)/16>mean*mean
    return dict(products=16,permutations=16,cloud=str(mean))

def trials():
    rng=np.random.default_rng(17419);ratios=[]
    for n in [3,4,8,16]:
        for _ in range(64):
            H=np.abs(rng.normal(size=(n+1,5)))+.01
            H/=np.linalg.norm(H,axis=1)[:,None]
            v=H[0].copy();A=np.eye(5);X=0;cost=0;lam=1/n
            D=np.sum((H[1:]-H[:-1])**2)
            for j in range(1,n+1):
                h=H[j]
                X=max(X,1-v@h)
                if j==n:break
                # Sometimes keep every coordinate frozen. No inverse at zero is taken.
                if j%3==0:S=A
                else:
                    B=A-np.outer(h,h)
                    s=B@rng.normal(size=(5,5))@B
                    S=np.outer(h,h)+s*(.95/np.linalg.norm(s,2))
                y=S@(H[j+1]-h*(h@H[j+1]))
                cost+=y@np.linalg.solve((1+lam)*A-S@S.T,y)
                v=S.T@v
            upper=D/2+np.sqrt(X*(2-X)*(1+(n-1)*lam)*cost)
            assert X<=upper+1.e-11
            ratios.append(X/upper)
    return dict(numerical_prefix_controls=len(ratios),max_ratio=round(float(max(ratios)),10))
if __name__=='__main__':print(json.dumps(dict(tilt=tilt(),polynomials=poly(),pooling=cloud(),prefix=trials()),indent=2))
