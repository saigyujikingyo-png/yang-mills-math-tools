"""Count balance and conditional returns in a magnetic Z2 model on a 2x2 space."""
from math import log,sqrt
from itertools import product
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import brentq
from count import z2


def setup(E,m,n,prior):
    R=2*n
    assert n>=2*m>=2 and min(prior)>0
    center=R-m
    t=np.arange(m+1)*2./m-1
    lp=np.log(prior)
    F=lambda s:logsumexp(-s*E)
    J=F(R)+F(R-2*m)-2*F(center)
    tilt=(F(R)-F(R-2*m))/(2*m)
    level=np.tanh(J/4)
    def evaluate(at):
        # The joint count table has total weight one.
        k=np.arange(m+1)
        N=k[:,None]+k[None,:]
        raw=lp[:,None]+lp[None,:]+at*N+logsumexp(-(R-N[:,:,None])*E,axis=2)
        table=np.exp(raw-logsumexp(raw))
        b=.5*np.sum((table@t))
        z=.25*(t@table@t)
        # Independently change from the central spectrum.
        x=.5*m*(at+E)
        f=lp[None,:]+x[:,None]*t[None,:]
        a=logsumexp(f,axis=1)
        D=logsumexp(-center*E+2*a)-F(center)
        h=np.exp(f-a[:,None])@t
        weights=-center*E+2*a
        p=np.exp(weights-logsumexp(weights))
        assert abs(.5*p@h-b)<1e-12
        assert abs(.25*p@(h*h)-z)<1e-12
        assert z+1e-12>=prior[0]**2*level
        assert 4*z<=-np.expm1(-D)+1e-12
        M=(1+np.exp(J/2)*np.cosh(m*(at-tilt)))*.5
        assert D<=log(M)+1e-12
        assert 4*z+1e-12>=4*prior[0]**2*(1-1/M)
        dz=np.sum(table*(t[:,None]*t[None,:]/4-z)*N)
        assert abs(dz)<=m/2*sqrt(max(z,0))+2e-10
        return b,z
    balance=brentq(lambda x:evaluate(x)[0],tilt-10/m,tilt+10/m,xtol=1e-14)
    bias,value=evaluate(balance)
    assert abs(bias)<1e-12 and value<=level/4+1e-12
    if m==1:assert abs(value-level/4)<1e-12
    assert evaluate(tilt)[1]<=level/4+1e-12
    for dx in (-3.,-.75,-.1,.02,.6,1.,5.):
        b,z=evaluate(balance+dx/m)
        assert abs(sqrt(max(0,z))-sqrt(max(0,value)))<=abs(dx)/4+2e-12
        c=prior[0]
        if abs(b)<sqrt(c/2):
            assert abs(dx)<=sqrt(2/c)*np.arctanh(sqrt(2/c)*abs(b))+2e-12
    return float(balance),float(value),float(level),float(abs(balance-tilt)*m)


def balance_tests():
    rng=np.random.default_rng(11565)
    cases=[]
    for m in [1,2,3,5,12,23]:
        for j in range(10):
            E=np.sort(rng.uniform(0,.9,size=rng.integers(3,24)))
            E-=E.min()
            p=rng.uniform(.01,2,size=m+1)
            p+=p[::-1].copy()
            p/=p.sum()
            if j%2==0 and m>1:p=np.array([.25]+[.5/(m-1)]*(m-1)+[.25])
            cases.append(setup(E,m,2*m+j%3,p))
    return dict(count=len(cases),scaled_balance_shift=max(x[3] for x in cases),
                max_v_over_t=max(x[1]/x[2] for x in cases if x[2]>1e-8))


def returns():
    T=z2()[0]
    T/=np.linalg.eigvalsh(T)[-1]
    E=-np.log(np.linalg.eigvalsh(T))
    prior=np.array([.25,.5,.25])
    at,value,t,_=setup(E,2,4,prior)
    Q=T@T
    g=np.array([-.5,0,.5])
    raw=prior*np.exp(at*np.arange(3))
    mass=0.
    tally=np.zeros(6)
    floor=0.
    worst=0.
    total=0
    # A normalized transfer T is used throughout. The scalar per deleted
    # layer is absorbed into lambda. The right arm is a true reflection.
    arm=sum(raw[k]*np.linalg.matrix_power(T,4-k) for k in range(3))
    for x,y in product(range(32),repeat=2):
        W=np.array([Q[x]*Q[:,y],T[x]*Q[:,y],T[x]*T[:,y]])*raw[:,None]
        assert abs(W.sum()-arm[x,y])<1e-13
        mass+=W.sum()**2
        pi=W.sum(1)/W.sum()
        paths=W/W.sum(1)[:,None]
        post=W/W.sum(0)[None,:]
        R=paths@post.T
        assert abs(R.sum(1)-1).max()<1e-13
        assert abs(pi@R-pi).max()<1e-13
        H=np.sqrt(pi[:,None]/pi[None,:])*R
        assert abs(H-H.T).max()<1e-13
        eig=np.linalg.eigvalsh(H)
        O=R/pi[None,:]
        assert np.max((np.sqrt(paths)@np.sqrt(paths.T))**2-O)<2e-13
        assert eig[0]>=-1e-13 and eig[1]<=1-O.min()+1e-13
        assert abs(eig[2]-1)<1e-13
        assert abs(.5*np.sum(pi[:,None]*R*(g[:,None]-g[None,:])**2)
                   -pi@(g*(g-R@g)))<1e-13
        lower=(pi@g)**2
        floor+=lower*W.sum()**2
        costs=[]
        z=g.copy()
        for j in range(6):
            cost=pi@(z*z)
            assert lower-1e-13<=cost<=lower+(1-O.min())**(2*j)*(pi@(g*g)-lower)+1e-13
            costs.append(cost)
            z=R@z
        # Unknown coefficients are checked at the actual two-endpoint level.
        z=g.copy()
        for lam in eig[:2]:
            z=(R@z-lam*z)/(1-lam)
        worst=max(worst,float(np.max(np.abs(z-pi@g))))
        assert worst<5e-10
        tally+=W.sum()**2*np.array(costs)
        total+=1
    assert abs(mass-np.sum(arm*arm))<1e-13
    assert abs(floor/mass-value)<5e-13
    assert (np.diff(tally)<1e-15).all()
    return dict(endpoints=total,balanced=float(at),tanh=float(t),
                exact=float(floor/mass),upper=(tally/mass).tolist(),polynomial_error=worst)


def verify():
    return dict(table=balance_tests(),conditional=returns())
