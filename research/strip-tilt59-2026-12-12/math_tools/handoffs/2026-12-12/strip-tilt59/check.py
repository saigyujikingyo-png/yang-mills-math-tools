"""Offline finite tests for the compact matrix strip and information formulas.

They test identities, orientations and counterexamples. They do not prove the
uniform estimates in the accompanying notes.
"""
from fractions import Fraction
from itertools import product
from math import exp, log, sqrt
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.integrate import quad
from scipy.linalg import svdvals
from scipy.special import expit, ndtr

def within(x, tol=2e-11):
    m = float(np.max(np.abs(x)))
    assert m < tol, (m, tol)
    return m

def check_feature():
    nodes, weights = hermegauss(64)
    weights /= weights.sum()
    beta = 1.7
    lam = np.array([0.3, -1.0, 0.4, -0.7])
    x = np.array([-1.0, -0.6, 0.4, 1.0])
    weight = np.array([1.,0.2,1.5,0.4])
    w = np.sqrt(np.outer(weight,weight))
    base = np.exp(beta*np.outer(x,x))
    kernel = base*w
    l = len(lam)
    trace = np.trace(np.linalg.matrix_power(kernel,l))
    tilted = np.eye(len(x))
    error = 0.
    for t in lam:
        U = np.exp(t*(x[:,None]-x[None,:]))
        K = kernel*U
        tilted = tilted@K
        def phi(z):
            return np.exp(sqrt(beta)*z[:,None]*nodes[None,:]-beta*z[:,None]**2/2)
        u = t/(2*beta)
        def shift(a):
            return phi(x-a) * np.exp(beta*a*x+beta*a*a/2)[:,None]
        a,b = shift(u),shift(-u)
        for lft, rgt, wanted in [(a,b,base*U),(a,a,base*exp(t*t/(2*beta))),
                                  (b,b,base*exp(t*t/(2*beta)))]:
            error=max(error,within((lft*weights)@rgt.T-wanted))
    assert log(np.trace(tilted)/trace) <= np.sum(lam**2)/(2*beta)+1e-11
    print("linear signs / feature residual",error)

    g = lambda z: 0.62*np.sin(0.7*z)+0.12*np.cos(z)
    val = g(x[:,None]+nodes/sqrt(beta))
    smooth = val@weights
    plus = np.exp(val-smooth[:,None])@weights
    minus = np.exp(-val+smooth[:,None])@weights
    v=phi(x)
    d=smooth[:,None]-g(nodes/sqrt(beta)-x[:,None])
    a = v*np.exp(0.5*d)/np.sqrt(minus[:,None])
    b = v*np.exp(-0.5*d)/np.sqrt(plus[:,None])
    target=base*np.exp(smooth[:,None]-smooth[None,:])/np.sqrt(minus[:,None]*plus)
    cross = (a*weights)@b.T-target
    assert np.min(cross)>-1e-11
    assert np.max(cross)>1e-5
    for op in [a,b]:
        assert np.max((op*weights)@op.T-base)<1e-11
    print("nonlinear Jensen slack",np.max(cross))

def check_arms():
    rng=np.random.default_rng(725)
    errs=[]
    for n in range(2,7):
        v=rng.uniform(.2,2,(n+2,n))
        # Two distinct half paths at each fixed pair of end states.
        v_split = np.stack([.25*v,.75*v])
        T=v.T@v
        lengths=(6,3,2,1)
        total=sum(lengths)
        current=np.eye(n)
        for d in lengths:
            # A nonnegative half kernel with W*W = T^d
            if d%2:
                W=v_split@np.linalg.matrix_power(T,(d-1)//2)
            else:
                w=np.linalg.matrix_power(T,d//2)
                W=np.stack([.25*w,.75*w])
            a2=2*expit(4*rng.normal(size=W.shape))
            A=np.sum(W*np.sqrt(a2),axis=0)
            B=np.sum(W*np.sqrt(2-a2),axis=0)
            C=(A@A.T+B@B.T)/2
            W0=W.sum(axis=0)
            assert np.max(C-W0@W0.T)<2e-12
            assert np.max(svdvals(A.T@B)-svdvals(C)[:n])<1e-9
            current=current@(A.T@B)
        ratio=np.trace(current)/np.trace(np.linalg.matrix_power(T,total))
        assert 0 < ratio < 1
        errs.append(ratio)
    print("half-path Gram / maximal ratio", max(errs))

def check_js():
    # Exact enumeration of a thermal law with a nonlocal random tag.
    V=np.array([[.6,.1,.2],[.2,.8,.3],[.1,.4,.7]])
    states=np.asarray(list(product(range(3), repeat=8)))
    endpoints=states[:,::2]
    features=states[:,1::2]
    nextpts=np.roll(endpoints,-1,axis=1)
    w=np.prod(V[features,endpoints]*V[features,nextpts],axis=1)
    w/=w.sum()
    tag=expit(2*(endpoints[:,2]==1)+.8*(endpoints[:,0]==2)-1.)
    vals=np.array([[0,2],[1,0],[2,1]],dtype=float)
    full_info=0.
    total_js=0.
    for p in (tag,1-tag):
        pm=np.dot(w,p)
        r=w*p/pm
        cost=np.dot(r,np.log(p/pm))
        full_info+=pm*cost
        js=0.
        G=np.zeros((2,2)); d=np.zeros(2)
        for i in range(4):
            def view(e):
                out=np.zeros((3,3))
                np.add.at(out,(features[:,i],e[:,i]),r)
                return out
            a,b=view(endpoints),view(nextpts)
            c=(a+b)/2
            js+=.5*np.sum(a*np.log(a/c)+b*np.log(b/c))
            d+=(a-b).sum(axis=0)@vals*(i+1)
            mean=c@vals/c.sum(axis=1,keepdims=True)
            delta=vals[None,:,:]-mean[:,None,:]
            cov=np.einsum('zx,zxi,zxj->ij',c,delta,delta)
            rep=vals[None,:,:]-vals[:,None,:]
            rep_w=np.einsum('zx,zy,z->xy',c,c,1/c.sum(axis=1))
            within(2*cov-np.einsum('xy,xyi,xyj->ij',rep_w,rep,rep))
            G+=2*(i+1)**2*cov
        assert d@np.linalg.solve(G,d) <= 4*js+1e-12
        assert js <= cost+1e-12
        total_js+=pm*js
    print("half-edge JS / label information",total_js,full_info)

def check_adaptive():
    # Noncommuting Q_i, the second one switches orientation on Z_1.
    beta=1.25
    x=np.array([.6,.8])
    y=np.array([-.8,.6])
    B0=np.array([[.5,0.]])
    D=x-y
    q0=(B0.T@B0)
    def choose(sign):
        b=np.array([[.3,.45*sign]])
        q=np.eye(2)*beta-q0-b.T@b
        return b, np.linalg.cholesky(q).T
    maxerr=0.
    for X,Y in ((x,x),(x,y),(y,x),(y,y)):
        S=X+Y
        # Integrate the half-line for the first record exactly.
        w0=(B0@S).item()
        pref=exp(beta*(X@Y))
        u0=.2
        for same in (1,-1):
            lhs=0.
            for sign in (-1,1):
                b,c=choose(sign)
                within(q0+b.T@b+c.T@c-beta*np.eye(2))
                assert np.linalg.norm(q0@b.T@b - b.T@b@q0)>.01
                # In a same-side product the Gaussian density has shifted mean.
                mean=w0-same*u0
                lhs+=ndtr(sign*mean)*pref
            maxerr=max(maxerr,within(lhs-pref))
        # Conditional characteristic function of final sufficient statistic.
        u=np.array([.25,-.72])
        mgf=0.
        for sign in (-1,1):
            b,c=choose(sign)
            z0=(B0@u).item()
            second=(b@u).item()
            third=c@u
            mgf+=ndtr(sign*(w0+z0))*exp((z0*z0+second**2+third@third)/2)
        maxerr=max(maxerr,within(mgf-exp(beta*(u@u)/2)))
    # Integrate a nonconstant predictable shift using normal half-line probabilities.
    # Its cross-kernel spectral norm in trace is compared on a full circle.
    Xs=np.array([x,y,-x,-y])
    K=np.exp(beta*Xs@Xs.T)
    tilt=np.eye(len(Xs))
    for j in range(4):
        C=np.zeros_like(K)
        for i,X in enumerate(Xs):
            for k,Y in enumerate(Xs):
                D=X-Y
                mu=(B0@(X+Y)).item()
                for sign in (-1,1):
                    b,c=choose(sign)
                    u=.19*(-1)**j
                    v=.12*sign
                    z=np.array([.18*(-1)**j, .02*sign])
                    score=u*(B0@D).item()+v*(b@D).item()+z@(c@D)
                    penalty=(u*u+v*v+z@z)/2
                    C[i,k]+=ndtr(sign*mu)*K[i,k]*exp(score-penalty)
        tilt=tilt@C
    ratio=np.trace(tilt)/np.trace(np.linalg.matrix_power(K,4))
    assert 0<ratio<1
    print("adaptive density residual / tilted circle",maxerr,ratio)

def check_heat():
    # Formula (23), a scalar Gaussian signal and non-optimal continuations.
    for c in (.125,1.,4.):
        for k in (2,3):
            # V_s=z/s^k, s0=1.
            cost=quad(lambda s:k*k*(s+c)/s**(2*k),1,np.inf)[0]
            pos=quad(lambda s:((1-k)/s+1/(c+s))**2*(s+c)*s**(2-2*k),
                     1,np.inf)[0]
            cov=quad(lambda s:s*c/((s+c)*s**(2*k)),1,np.inf)[0]
            within(cost-(c+2)-pos-cov)
    lam=2*(1-log(2))
    exact=1/lam
    upper=.25+2*log(2)
    assert 1.5 < exact < upper
    wt=quad(lambda s:2/(s*(1+s)**3),1,np.inf)[0]
    within(1.5+wt-upper)
    for k in range(24):
        assert Fraction(1,k+1)*(k+1)==1
        within(quad(lambda s:s**(-2-k),1.,np.inf)[0]-1/(k+1))
    print("inverse cost / posterior extension",exact,upper)

def main():
    check_feature()
    check_arms()
    check_js()
    check_adaptive()
    check_heat()

if __name__=="__main__":
    main()
