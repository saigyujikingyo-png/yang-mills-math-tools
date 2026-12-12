"""Tests for (19) through (30), with no sampling of the priors."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, sqrt
import numpy as np


@lru_cache(None)
def kernel(length):
    # Strictly positive transfer. At zero use the identity, including its zeros.
    assert length >= 0
    return np.linalg.matrix_power(np.array([[5, 1], [1, 4]],dtype=object), length)


def marginal(arms, j, mode='front'):
    r"""The two moving gaps have lengths b,c. Common pieces have lengths w,v.

    Order alpha, beta, gamma, delta. Replace alpha by the next interior
    site on its gap (lead), or drop it altogether (drop).
    """
    b,c,w,v=arms
    assert min(b,c)>2*j+1
    Z=int(np.trace(kernel(b+c+w+v)))
    B=b-2*j
    C=c-2*j
    W=w+2*j
    V=v+2*j
    if mode=='lead':
        B-=1
        V+=1
    result={}
    for a,e,g,d in product(range(2),repeat=4):
        wt=kernel(B)[a,e]*kernel(W)[e,g]*kernel(C)[g,d]*kernel(V)[d,a]
        x=(e,g,d) if mode=='drop' else (a,e,g,d)
        result[x]=result.get(x,F(0))+F(int(wt),Z)
    assert sum(result.values())==1
    return tuple(result.values())


def aff(p,q,alpha=.5):
    return sum(float(a)**alpha*float(b)**(1-alpha) for a,b in zip(p,q))


def risk(p,q,t):
    return sum((a*b*t/(a+t*b) for a,b in zip(p,q) if a and b),F(0))/(1+t)


def report(arms,j):
    # A test of genuine lookahead and nonrefining erasure in the same kernel.
    return tuple(x*c for mode,c in (('front',F(24,25)),('drop',F(1,50)),
                                    ('lead',F(1,50))) for x in marginal(arms,j,mode))


def risk_grid():
    m,n=2,7
    gamma=F(4,5)    # A=D=1 allows lambda=1/4
    # Numerical integral (24) checked separately. All inequalities here are exact.
    tests=0
    for arms,alt in [((22,22,0,0),(28,28,0,0)),
                     ((23,30,0,4),(26,27,0,4)),
                     ((24,29,3,3),(29,24,3,3))]:
        N=m+n+1
        p=[marginal(arms,j) for j in range(N+1)]
        q=[marginal(alt,j) for j in range(N+1)]
        p_=[report(arms,j) for j in range(m,m+n)]
        q_=[report(alt,j) for j in range(m,m+n)]
        for i in range(-10,11):
            t=F(7)**i
            u=[risk(P,Q,t) for P,Q in zip(p,q)]
            assert all(a>=b for a,b in zip(u,u[1:]))
            risk_y=F(0)
            for k in range(n):
                j=m+k
                loss=u[j]-u[j+1]
                drop=risk(marginal(arms,j,'drop'),marginal(alt,j,'drop'),t)
                lead=risk(marginal(arms,j,'lead'),marginal(alt,j,'lead'),t)
                assert lead<=u[j]<=drop
                # E Var(r_j | Y_j) <= (1/25) E Var(r_j | three current endpoints).
                assert (drop-u[j])/25<=loss
                risk_y+=(1-gamma)*gamma**k*risk(p_[k],q_[k],t)
            assert risk_y+gamma**n*u[N]<=u[m]<=u[0]
            tests+=1
        for r in (.02,.25,.5,.75,.98):
            lhs=sum(float((1-gamma)*gamma**k)*aff(p_[k],q_[k],r) for k in range(n))
            lhs+=float(gamma**n)*aff(p[N],q[N],r)
            assert lhs<=aff(p[m],q[m],r)+2e-14
        print("prior test",arms,alt,"initial, last full affinities",
              aff(p[0],q[0]), aff(p[N],q[N]))
    print("exact all-window tests at chosen rational priors",tests)


def orientation():
    modes=0
    for a,b,c,d in product(range(1,5),repeat=4):
        p=(F(a,a+b),F(b,a+b))
        q=(F(c,c+d),F(d,c+d))
        D=1-4*risk(p,q,F(1))
        C=F(0)
        double=0.
        for i,j in product(range(2),repeat=2):
            u,v=p[i]*q[j],p[j]*q[i]
            mass=(u+v)/2
            rho=(u-v)/(u+v)
            C+=mass*rho*rho
            double+=float(mass)*sqrt(float(1-rho*rho))
        assert D<=C<=D*(2-D)
        assert abs(aff(p,q)**2-double)<1e-14
        assert float(1-C)-1e-14<=double<=sqrt(float(1-C))+1e-14
        modes+=1
    print("paired report identities",modes)
    # Positive finite reversibilization on each unordered pair.
    for p in [F(1,9),F(1,5),F(1,2),F(8,9)]:
        rho=2*p-1
        wp,wm=F(1),F(-1)
        for k in range(1,9):
            x=p*wp+(1-p)*wm
            wp,wm=(wp+x)/2,(wm+x)/2
            assert p*wp+(1-p)*wm==rho
            assert rho*rho<=p*wp*wp+(1-p)*wm*wm
            val=float(p)*sqrt(float(1-wp**2))+float(1-p)*sqrt(float(1-wm**2))
            assert val<=sqrt(float(1-rho*rho))+2e-15
    for n in [1,2,8,64]:
        tail=F(comb(2*n,n),4**n)
        assert tail+sum(F(comb(2*r,r),4**r*(2*r-1)) for r in range(1,n+1))==1
        assert sum(F(comb(2*k,k),4**k) for k in range(n))==2*n*tail
        for p in [F(1,10**6),F(1,32),F(1,2),F(1)]:
            val=sum(p*(1-p)**k*F(comb(2*k,k),4**k) for k in range(n))
            assert val**2<=p<=(val+tail)**2
    for e in (F(1,10000),F(1,10**8)):
        p=(1-e**2-e**5,e**2,e**5)
        q=p[::-1]
        leak=lambda t:(t[0]+e**3*t[2],t[1],(1-e**3)*t[2])
        risk_ratio=risk(leak(p),leak(q),F(1))/risk(p,q,F(1))
        aff_ratio=aff(leak(p),leak(q))/aff(p,q)
        assert 1<risk_ratio<1+3*e and aff_ratio>.9/sqrt(float(e))
        print("fair-only counterexample",e,float(risk_ratio),aff_ratio)


def reverse_check():
    count=0
    for R in [16,20,24,32,40]:
        K=kernel
        W=int(np.trace(K(R)))
        def corr(l):
            return sum((-1)**(i+j)*F(int(K(l)[i,j]*K(R-l)[j,i]),W)
                       for i,j in product(range(2),repeat=2))
        signal=corr(R//4)-corr(R//2)
        for w,d in product(range(1,4),repeat=2):
            b=R//2-w-d
            P=marginal((b,b+2*d+w,0,w),0)
            Q=marginal((b+2*d,b+w,0,w),0)
            delta=corr(b)-corr(b+2*d)
            assert 4*signal**2*32*w*d/R**2<=delta
            assert delta**2<=4*(2-2*aff(P,Q))+2e-14
            count+=1
    print("quarter-time lower bound",count)


def run():
    risk_grid()
    orientation()
    reverse_check()


if __name__=="__main__":
    run()
