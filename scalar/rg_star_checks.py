"""Exact-cover star decimation, rational CB-3A gate, Gram moment controls.
Finite mathematical tests; not a Wilson continuum RG or physical gap certificate.
"""
from fractions import Fraction as F
from itertools import product,combinations
from math import prod, factorial, exp, sqrt, log
import random
import numpy as np
from scipy.special import ive
from scipy.integrate import quad

SIGN=np.array(list(product((-1,1),repeat=6)),dtype=float)
MASK=np.array([[prod(s[i] for i in range(6) if (m>>i)&1) for m in range(64)] for s in SIGN],dtype=float)

def select(x,mu):
    a,b,c,d=(i%2 for i in x)
    return (b==c==d if mu==0 else c!=a and d==a if mu==1 else b==a and d!=a if mu==2 else c==a and b!=a)
def geom(N):
    sites=list(product(*(range(n) for n in N))); E=list(product(sites,range(4))); S={e for e in E if select(*e)}
    def plus(x,i):y=list(x);y[i]=(y[i]+1)%N[i];return tuple(y)
    stars={e:[] for e in S};count=0
    for x in sites:
        for i,j in combinations(range(4),2):
            p=[(x,i),(plus(x,i),j),(plus(x,j),i),(x,j)]
            assert len(set(p))==4
            se=[e for e in p if e in S];assert len(se)==1
            stars[se[0]].append((x,i,j,p));count+=1
    assert all(len(st)==6 for st in stars.values()) and len(S)*4==len(E)
    # At each erased link choose one distinct retained side-link at its tail from each face;
    # this gives six independent local sign controls, even when N_i=2.
    for e,star in stars.items():
        tail,mu=e;choices=[]
        for x,i,j,p in star:
            nu=j if i==mu else i
            candidates=[a for a in p if a[1]==nu and (a[0]==tail or plus(a[0],nu)==tail)]
            assert len(candidates)==1; choices.append(candidates[0])
        assert len(set(choices))==6
        assert all(sum(c in p for _,_,_,p in star)==1 for c in choices)
    print('complete family',N,'links',len(E),'erased',len(S),'faces',count)
    return E,stars

def qmul(x,y):return np.r_[x[0]*y[0]-x[1:]@y[1:],x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:],y[1:])]
def qinv(x):return x*np.array([1.,-1.,-1.,-1.])
def qprod(xs):
    q=np.array([1.,0.,0.,0.])
    for x in xs:q=qmul(q,x)
    return q

def logz(r):
    r=np.asarray(r);out=np.zeros_like(r,dtype=float);good=r>1e-8;out[good]=r[good]+np.log(2*ive(1,r[good])/r[good]);out[~good]=r[~good]**2/8
    return out

def stars_controls():
    rng=np.random.default_rng(20261206);mx=0.;quaderr=0.;count=0;num=0
    for N in ((2,2,2,2),(2,4,2,4),(4,4,4,4),(8,4,4,4)):
        edges,stars=geom(N)
        U={}
        for e in edges:
            x=rng.normal(size=4);U[e]=x/np.linalg.norm(x)
        m=1;k=(1,0,1)
        for e,star in stars.items():
            V=[];sg=[]
            for x,i,j,p in star:
                factors=[U[a] if l<2 else qinv(U[a]) for l,a in enumerate(p)]
                l=p.index(e);R=qprod(factors[l+1:]+factors[:l]);v=qinv(R) if l<2 else R
                sign=(-1)**(int(i==0 and x[i]==N[i]-1 and x[j]==N[j]-1)* (k[j-1] if i==0 else 0)+int((i,j)==(2,3) and x[2]==N[2]-1 and x[3]==N[3]-1)*m)
                assert abs(qprod(factors)[0]-U[e]@v)<1e-12
                V.append(v);sg.append(sign);count+=1
            V=np.array(V);r=np.linalg.norm(np.array(sg)@V)
            if num<24:
                for beta in (.025,.1,1.,4.):
                    z=beta*r
                    direct=quad(lambda th:2/np.pi*np.sin(th)**2*np.exp(z*(np.cos(th)-1)),0,np.pi,epsabs=2e-13)[0]
                    quaderr=max(quaderr,abs(np.log(direct)+z-float(logz(np.array(z)))))
                num+=1
            # actual retained staple background for local center Walsh checks
            beta=.0288;w=41/40;G=V@V.T;S=sum(abs(G[i,j]) for i,j in combinations(range(6),2))
            fs=logz(beta*np.linalg.norm(SIGN@V,axis=1));a=MASK.T@fs/64
            assert max(abs(a[z]) for z in range(64) if z.bit_count()%2)<2e-14
            rho=exp(2*w)*beta**2*S/4
            for i in range(6):
                marked=sum(abs(a[z])*exp(w*z.bit_count()) for z in range(1,64) if z>>i&1)
                bound=exp(2*w)*beta**2/4*sum(abs(G[i,j]) for j in range(6) if j!=i)/(1-rho)
                assert marked<=bound+1e-12;mx=max(mx,max(0.,marked-bound))
            for beta in (1.,4.,16.,64.):
                fs=logz(beta*np.linalg.norm(SIGN@V,axis=1))
                assert np.ptp(fs)+1e-12>=sqrt(6)*beta**2/(6*beta+4)
    print('actual signed plaquette/staple checks',count,'radial quadrature max log error',quaderr,'marked Fourier max excess',mx)

def gram_exact():
    rng=random.Random(20261206)
    for _ in range(256):
        V=[]
        for j in range(6):
            t=[F(rng.randrange(-5,6),rng.randrange(1,6)) for i in range(3)];r=sum(x*x for x in t)
            V.append([(1-r)/(1+r)]+[2*x/(1+r) for x in t])
        G=[[sum(x*y for x,y in zip(u,v)) for v in V] for u in V]
        assert all(G[i][i]==1 for i in range(6))
        vals=[]
        for s in product((-1,1),repeat=6):vals.append(sum(s[i]*s[j]*G[i][j] for i in range(6) for j in range(6)))
        assert sum(vals)/64==6
        variance=sum((x-6)**2 for x in vals)/64
        assert variance==4*sum(G[i][j]**2 for i,j in combinations(range(6),2))>=6
        assert (max(vals)-min(vals))**2>=4*variance
    a=[sum(F(abs(sum(s)))*prod(s[i] for i in range(k)) for s in product((-1,1),repeat=6))/64 for k in (0,2,4,6)]
    assert a==[F(15,8),F(3,8),F(-1,8),F(3,8)]
    print('exact rational Gram/variance/range controls',256,'aligned asymptotic Walsh coefficients',a)

def exp_bounds(x,n=60):
    # x>=0, positive exponential series and geometric tail
    t=F(1);s=t
    for i in range(1,n+1):t*=x/i;s+=t
    ratio=x/(n+1);assert ratio<1
    return s,s+t*ratio/(1-ratio)

def certificate():
    alpha=F(2,5);kappa=F(5,8);w=alpha+kappa
    # e^(2w) < 7.8 by rational series
    _,eh=exp_bounds(2*w,30);E=F(39,5);assert eh<E
    # marked star envelope with all six face terms, all staple orientations
    beta=F(18,625);x=E*beta**2;rho=F(15,4)*x
    edge=15*x/(1-rho);assert rho<1 and edge<=alpha/4
    root=32*edge/6
    lo,_=exp_bounds(kappa*16,60);b=root/lo
    assert b<F(1,40000)
    print('exact Wilson 4^3x8 certificate beta',beta,'alpha',alpha,'kappa',kappa,'edge bound',float(edge),'root bound',float(root),'b upper',float(b),'p upper',float(b/(1+b)))
    print('target 1/40000 PASS; no continuum claim')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    stars_controls();gram_exact();certificate()
