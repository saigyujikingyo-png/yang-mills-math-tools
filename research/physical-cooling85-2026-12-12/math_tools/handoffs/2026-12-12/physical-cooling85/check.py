"""Independent diagnostics for the cooling estimate. Needs Python 3 and NumPy."""
from fractions import Fraction as F
from itertools import permutations
from math import log, log1p, exp, pi, prod, sqrt
from cmath import phase
import numpy as np

def finite_positive():
    # Gauge invariant finite plaquette system.  Three edges of a square are gauged
    # to 1 on each layer. Sum the 16 choices of temporal bonds without gauge fixing.
    from itertools import product
    states=(-1,1)
    W=lambda j: F(2**j) if j>=0 else F(1,2**(-j))
    entries=[]
    for x in states:
        row=[]
        for y in states:
            row.append(sum(W(sum(a[i]*a[i-1] for i in range(1,4))+x*y*a[0]*a[-1])
                           for a in product(states,repeat=4))/16*F(3)**(x+y))
        entries.append(row)
    P=np.array(entries,float)
    assert np.linalg.eigvalsh(P)[0]>0
    P/=np.linalg.eigvalsh(P)[-1]
    checked=0
    for R in (6,8,10,14):
        for s in range(1,R):
            K,J,D=(np.linalg.matrix_power(P,i) for i in (s,R-s,R))
            target=log(K.trace())+log(J.trace())-log(D.trace())
            Pxy=K*J/D.trace()
            mu=D.diagonal()/D.trace()
            assert np.allclose(Pxy.sum(1),mu)
            I=(Pxy*np.log(Pxy/np.outer(mu,mu))).sum()
            loss=0.
            for A in (K,J):
                d=A.diagonal()
                assert np.all(A<=np.sqrt(np.outer(d,d))+1e-13)
                loss+=(mu*np.log(mu*A.trace()/d)).sum()
                loss-=(Pxy*np.log(A/np.sqrt(np.outer(d,d)))).sum()
            assert abs(I+loss-target)<1e-13
            assert min(I,loss)>-1e-13
            checked+=1
    print("finite Z2 Wilson (21)",checked)

def branched():
    # Entire determinant of a contraction pencil. The complex collision of the
    # two roots is an actual branch point. H(z)=[[z,1],[1,2]], Re z>1.
    import cmath
    def roots(z):
        s=cmath.sqrt((z-2)**2+4)
        return ((z+2-s)/2,(z+2+s)/2)
    for sign in (-1,1):
        p,q=roots(2+2j*sign)
        assert p==q
    count=0
    for r in (1,1.2,2):
        # g(r) for the logarithms of exp(-H(x))
        G=-roots(r)[0].real+1e-6
        for eta in (.0001,.05,.4,1.1,4):
            for u in (1e-4,.1,.6,1.,3.,10.,100.):
                for v in (-100,-13,-2,-.00001,0,.5,2,2.5,100):
                    z=r+u+1j*v
                    for a in roots(z):
                        w=1-cmath.exp(-eta*(G+a))
                        assert w.real>=0
                        assert abs(phase(w))<=abs(phase(z-r))+2e-10
                        count+=1
            for x in (r+.125,r+1,r+10):
                for X in (x+.125,x*2,1000.):
                    for a,b in zip(roots(x),roots(X)):
                        ratio=(G+b.real)/(G+a.real)
                        assert (x-r)/(X-r)-1e-12<=ratio<=(X-r)/(x-r)+1e-12
                        count+=1
    print("angle and ordered eigenvalues including complex crossings",count)

def recurrence():
    c=F(7,13)
    # Bound on T^2 p(T,T,T,T), equalities in the four scalar steps.
    upper=F(0)
    for _ in range(50):
        before=upper
        upper*=4
        for j in range(4):
            upper=(upper+12*c)/2
        assert upper==before/4+F(45,4)*c
        assert upper<15*c
    print("50 exact simultaneous shrinks, upper/c <",15)

def series(q):
    return 2*sum(log1p(exp(-pi*(2*j+1)*q)) for j in range(int(22/q)+2))

def stable_series(q):
    return series(q) if q>=1 else pi*(1/q-q)/12+series(1/q)

def two(u,v):
    return pi*(u/v)/12+stable_series(u/v)

def multiset(x,y,z,cutoff):
    from math import floor
    rates=(1/(x*y*z),x/(y*z),y/(x*z),z/(x*y))
    E=[0.]
    for c in rates:
        for j in range(floor(cutoff/(2*pi*c)+.5)):
            value=(2*j+1)*pi*c
            for _ in range(2):
                E+= [u+value for u in E if u+value<=cutoff]
    return np.array(sorted(E))

def sharp():
    n=0
    for u in (.004,.25,.52,1.,2.,3.6,4.,5.,123.):
        for v in (.1,.245,1.,1.36,2.):
            assert abs(pi*(u/v)/12+series(u/v)-pi*(v/u)/12-series(v/u))<1e-10
    for t,x,y,z in permutations([.61,.87,1.5,2.1]):
        V=x*y*z
        forms=[t,x,y,z]
        raw=sum(two(a,prod(forms)/a) for a in forms)
        B=pi*(1/V+sum(V/l**2 for l in forms[1:]))/12
        S=stable_series(t/V)+sum(stable_series(t*V/l**2) for l in forms[1:])
        assert abs(raw-t*B-S)<2e-13
        n+=1
    # Sorting after a change of shape may exchange towers.
    y,z=.93,1.45
    W=y*z
    G=lambda x: pi*(1/W+W)/(12*x)
    order_tests=0
    for r,x,X in ((.7,.87,1.1),(.6,.87,1.7),(.7,1.18,1.52)):
        low=multiset(x,y,z,12.)
        high=multiset(X,y,z,12.)
        k=min(len(low),len(high))
        a=(x-r)/(X-r)
        u=G(r)-G(x)+low[:k]
        v=G(r)-G(X)+high[:k]
        assert np.all(u*a<=v+1e-12) and np.all(v*a<=u+1e-12)
        order_tests+=k
    for R in (2,5,8,32,100):
        F=lambda t:stable_series(t/R**3)+3*stable_series(t*R)
        J=F(R/2)+F(1.5*R)-2*F(R)
        if R>=5:
            assert abs(J/R**2-pi/18)<1e-11
        for t in (1.,2.14,5.07):
            if R>=32:
                assert abs(t*F(t)/(R**3)-pi/12)<1e-7
    print("symmetric pair products:",n,"axis choices,",order_tests,"sorted roots")
    print("J_R(R/2)/R^2:",J/R**2,"limit pi/18:",pi/18)

if __name__=='__main__':
    finite_positive()
    branched()
    recurrence()
    sharp()
    import exterior
    exterior.run()
    import two
    import replicas
    two.run()
    replicas.run()
    import prefix
    prefix.run()
