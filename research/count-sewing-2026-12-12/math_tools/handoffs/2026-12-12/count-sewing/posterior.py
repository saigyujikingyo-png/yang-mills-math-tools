"""Finite reports, conditional paired branches and a moving four-boundary example."""
from math import exp,expm1,log,sqrt,pi,atan
import numpy as np
from circles import make


def layer_weights(A,D,n):
    """n positions, starting with the first allowable layer. Return weights and q^n."""
    if A<0 or int(D)!=D or D<0 or int(n)!=n or n<1:
        raise ValueError('invalid bound, reach or number of layers')
    if A+D==0:
        w=np.zeros(n);w[0]=1.
        return w,0.
    r=1/(sqrt(A)+sqrt(2*D))**2
    exponent=np.log1p(r)
    assert sqrt(A*r)+sqrt(expm1(D*exponent))<=1+1e-12
    w=np.exp(-exponent*np.arange(n))
    return w/w.sum(),exp(-exponent*n)


def sqrt_coin(trial,cap,rng):
    """trial() must generate a fresh independent bounded Bernoulli draw."""
    if cap<1:raise ValueError('positive attempt budget required')
    for i in range(1,cap+1):
        if trial():return True
        if i==cap or rng.random()<1/(2*i):return False


def paired_coin(branch,cap,rng):
    """branch() must start afresh at the same true root on every call."""
    return sqrt_coin(lambda:branch()!=branch(),cap,rng)


def shared_coin(root_factory,inner_cap,outer_cap,rng):
    """root_factory() gives independent true roots at the SAME public index."""
    return 2**.25*sqrt_coin(lambda:paired_coin(root_factory(),inner_cap,rng),outer_cap,rng)


def survival(N):
    return np.cumprod(np.r_[1.,1-.5/np.arange(1,N+1)])


def finite_B(p,n):
    p=np.asarray(p)
    out=np.zeros_like(p,dtype=float)
    for v in survival(n)[:-1][::-1]:out=v+(1-p)*out
    return p*out


def stats(p,q):
    s=p+q
    a=(np.sqrt(p)*np.sqrt(q)).sum()
    d=np.divide(p-q,s,out=np.zeros_like(s),where=s>0)
    T=(d*d*s).sum()*.5
    assert T<=2-2*a+2e-12 and 1-a<=T+2e-12
    return a,T


def geom_checks():
    count=0
    for D in (0,1,2,4,14):
        for A in (0.,.01,.375,1.,10.,3000.):
            for n in (1,4,12,31):
                w,rn=layer_weights(A,D,n)
                assert abs(w.sum()-1)<2e-14
                # Check every extreme ray of the decreasing finite sequence V.
                for j in range(n+D+2):
                    x=(np.arange(n+D+2)<j).astype(float)
                    d=x[:-1]-x[1:]
                    e=x[:n]-x[D:D+n]
                    u=x[:n]+A*d[:n]+2*np.sqrt(A*d[:n]*e)
                    assert (1-rn)*(u@w)<=x[0]+1e-12
                    count+=1
    # A report uses one future sign, and loses more than the current-layer cost.
    a,b=.55,.4
    X=np.array([1.,1.,-1.,-1.])
    Z=np.array([1.,-1.,1.,-1.])
    label=a*X+b*Z
    Y=np.where(X==Z,0,X)
    def project(x):return np.array([np.mean(x[Y==y]) for y in Y])
    one=np.mean((a*X-project(a*X))**2)
    paid=np.mean((a*X)**2)-np.mean(project(label)**2)
    assert paid>one and paid<=one+2*sqrt(one*b*b)
    return dict(rays=count,naive_cost=one,actual_loss=paid)


def moving():
    # Genuine transfer arrays. Two opposing arms of b and c each give four
    # moving inner endpoints. At j=0, each boundary pair is a repeated point.
    K,energy=make(5,8692)
    b,c=13,17
    def prob(l,j):
        a=K(2*j)
        d=K(l-2*j)
        row=np.einsum('ik,jl,ij,kl->ijkl',a,a,d,d)
        total=np.trace(K(2*l))
        assert abs(row.sum()/total-1)<1e-13
        return (row/total).ravel()
    p0,q0=prob(b,0),prob(c,0)
    ratio=np.trace(K(b+c))/sqrt(np.trace(K(2*b))*np.trace(K(2*c)))
    assert abs(stats(p0,q0)[0]-ratio)<1e-12
    x=np.indices((5,5,5,5)).reshape(4,-1)
    bins=4*(x[0]%2)+2*(x[1]%2)+(x[2]+x[3])%2
    def coarse(p):return np.bincount(bins,weights=p)
    laws=[(prob(b,j),prob(c,j)) for j in range(7)]
    A=0.
    vals=[]
    for t in np.exp(np.arange(-4,5,dtype=float)):
        def V(p,q):
            return np.sum(np.divide(t*p*q,p+t*q,out=np.zeros_like(p),where=p+t*q>0))/(1+t)
        v=np.array([V(p,q) for p,q in laws])
        vr=np.array([V(coarse(p),coarse(q)) for p,q in laws])
        assert np.max(np.diff(v))<0 and min(vr-v)>-1e-13
        A=max(A,float(np.max((vr[1:-1]-v[1:-1])/(v[1:-1]-v[2:]))))
        vals.append((v[0],vr[1:-1]))
    w,r=layer_weights(A,0,5)
    for base,row in vals:assert (1-r)*(w@row)<=base+2e-14
    return dict(priors=len(vals),affinity=ratio,finite_observed_A=A,tail=r)


def quad():
    rng=np.random.default_rng(34252)
    counts=0;err=0.
    for _ in range(20):
        p=rng.dirichlet([.3]*12);q=rng.dirichlet([.7]*12)
        a,T=stats(p,q)
        for h,K in ((1.,16),(.8,40),(.5,89),(.25,211)):
            t=np.exp(np.arange(-K,K+1)*h)
            val=np.sum(h/pi*np.sqrt(t[:,None])*p*q/(p+t[:,None]*q))
            et=4/expm1(2*pi*pi/h)
            tail=2*h*exp(-(K+1)*h/2)/(pi*(-expm1(-h/2)))
            assert (1-et)*a-tail-1e-14<=val<=(1+et)*a+1e-14
            if h==.25:err=max(err,float(abs(a-val)))
            counts+=1
    oracle=4*atan(1/sqrt(2))/(sqrt(2)*pi)
    assert .5<oracle<sqrt(.5)
    return dict(grids=counts,finest_error=err,incompatible=oracle)


def paired():
    rng=np.random.default_rng(230925)
    checks=0
    J=np.array([.2,.35,.45])
    seen=[]
    for _ in range(40):
        p=rng.dirichlet([.3]*6,size=3)
        q=rng.dirichlet([.7]*6,size=3)
        def test(a,b):
            nonlocal checks
            aff,T=stats(a,b)
            x=np.outer(a,b);y=x.T
            wt=(x+y)*.5
            rho=(x-y)/(x+y)
            cost=np.sum(wt*rho**2)
            assert T<=cost+1e-13 and cost<=2*T-T*T+1e-13
            assert abs(aff**2-np.sum(wt*np.sqrt(1-rho**2)))<2e-11
            out=[]
            for retention in (0.,.3,.9):
                # Exact one-step reset-or-hold kernel on the conditionally fair pair.
                u=retention*np.array([1,-1])[:,None,None]+(1-retention)*rho
                state=np.array([x,y])*.5
                z=(1-u*u)/2
                budget=np.sum(state*np.sqrt(1-u*u))
                assert 1-np.sum(state*(u*u))<=budget+1e-13 and budget<=aff**2+3e-11
                for m in [1,3,12,64]:
                    rate=np.sum(state*finite_B(z,m))
                    assert 0<=rate and -1e-13<=budget-sqrt(2)*rate<=sqrt(2)*survival(m)[-1]+1e-12
                    outer=2**.25*finite_B(rate,m)
                    assert outer<=aff+2e-10
                    assert budget**.5-outer<=2**.25*(sqrt(survival(m)[-1])+survival(m)[-1])+1e-13
                    checks+=1
            return aff
        a=np.array([test(p[j],q[j]) for j in range(3)])
        b=test((J[:,None]*p).ravel(),(J[:,None]*q).ravel())
        assert abs(b-J@a)<1e-13
        seen.append(float(J@(a*a)-b*b))
    assert max(seen)>.02
    for n in (1,2,5,10,80):
        B=survival(n)
        assert abs(B[:n].sum()-2*n*B[n])<1e-12
    # A deterministic trial with only failures cannot succeed at any finite cap.
    assert not sqrt_coin(lambda:False,8,rng)
    assert shared_coin(lambda:lambda:1,4,4,rng)==0.
    return dict(bounded_checks=checks,public_index_gap=max(seen))


def verify():
    return dict(reach=geom_checks(),true_law=moving(),quadrature=quad(),pairs=paired())
