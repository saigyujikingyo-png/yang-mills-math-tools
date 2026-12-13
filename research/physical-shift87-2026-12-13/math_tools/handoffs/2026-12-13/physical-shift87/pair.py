"""Exact finite tests and positive transfer comparisons for (39)-(77)."""

from fractions import Fraction as Q
from math import comb
from itertools import product
import numpy as np


def root(p, q):
    return ((np.sqrt(p)-np.sqrt(q))**2).sum()


def entropy(p, q):
    # Stable also when the two laws are nearly identical.
    return (p*np.log(p/q) - p + q).sum()


def four():
    # Signed spatial displacement, true complement, two independently
    # variable band lengths. Heterogeneous orbits also occur.
    rng=np.random.default_rng(324056)
    count=0
    maximum=1.
    for n,f in [(2,2),(3,2),(4,2),(5,1)]:
        d=n*f
        perm=lambda j: np.roll(np.arange(d).reshape(n,f),-j,axis=0).ravel()
        for scale in [0.,2.,50.]:
            B=rng.lognormal(0.,1.,(d,d))+scale*np.eye(d)
            C=B.T@B
            T=sum(C[np.ix_(perm(j),perm(j))] for j in range(n))/n
            T=T/np.linalg.eigvalsh(T)[-1]
            for span in [7,10,13,16]:
                K=[np.linalg.matrix_power(T,j) for j in range(span+1)]
                Z=np.trace(K[-1])
                for h in range(1,n):
                    U=perm(h)
                    F=np.trace(K[-1][:,U])/Z
                    B=[]; L=[]; A=[]; KL=[]
                    for j in range(1,span):
                        p=K[j]*K[span-j]/Z
                        q=p[:,U]
                        r=K[j][:,U]/K[j]
                        s=K[span-j][:,U]/K[span-j]
                        eps=1.e-11
                        for u,v in [((p*r).sum(),F),((p*s).sum(),F),((p*r*s).sum(),1)]:
                            assert abs(u-v)<eps
                        B.append(root(p,q))
                        A.append(-(p*np.log(r)).sum())
                        KL.append(entropy(p,q))
                        L.append(root(p,p*r))
                        assert L[-1]<=B[-1]-(1-F)+eps
                        assert 2*(1-F)<=B[-1]+eps
                    assert max(np.diff(L))<eps and max(np.diff(A))<eps
                    for a,b,c in product(range(1,span),repeat=3):
                        w=span-a-b-c
                        if w<1 or b>c:continue
                        # First band a, gaps b,c, second band w
                        p=(K[a][:,:,None,None]*K[b][None,:,:,None]*
                           K[w][None,None,:,:]*K[c].T[:,None,None,:])/Z
                        assert abs(p.sum()-1)<eps
                        q=np.take(np.take(p,U,axis=2),U,axis=3)
                        prob=root(p,q)
                        assert B[b-1]-eps<=prob<=min(2*B[b-1], B[b-1]+B[c-1])-(1-F)+eps
                        assert abs(entropy(p,q)-A[b-1]-A[c-1])<eps
                        assert entropy(p,q)<=2*KL[b-1]+eps
                        if B[b-1]>1.e-10:maximum=max(maximum,prob/B[b-1])
                        count+=1
    print('full positive bands',count,'largest observed two-slice ratio',round(maximum,7))


def identities():
    # Arm length and shift need not divide a correlation length.
    # States are all translations of a binary array and one other orbit.
    count=0
    for n in range(3,14):
        def move(u,i):
            return [u[(j+i)%n] for j in range(n)]
        def D(u):
            return [(a-b)/Q(2) for a,b in zip(move(u,1),move(u,-1))]
        def A(u,v):
            return sum(a*b for a,b in zip(u,v))/n
        for a,b in product(range(1,6),repeat=2):
            f=[Q((i+a)**3%11-5,5) for i in range(n)]
            g=[Q((i+b)**2%7-3,3) for i in range(n)]
            diff=[(u-v)/2 for u,v in zip(g,move(g,2))]
            assert A(D(f),move(g,1))==A(f,diff)
            assert not A(D(f),f)
            # All weights exact for a singular or full-rank Gram.
            for r in [Q(1,3), Q(9,10)]:
                prev=move(f,b);mid=g;last=move(g,a)
                err=A(prev,last)-A(mid,mid)
                signal=A(last,last)-2*r*A(mid,mid)+r*r*A(prev,prev)
                w=[x-r*y for x,y in zip(last,prev)]
                assert signal==A(w,w)+2*r*err
                count+=1
            for k in range(1,9):
                h=Q(1,k)
                def V(g):
                    return [(x-y)/2 for x,y in zip(move(g,k),move(g,-k))]
                def W(g):
                    return [h*sum(g[(l+2*j+1-k)%n] for j in range(k)) for l in range(n)]
                assert D(W(g))==[h*x for x in V(g)]
                assert not A(V(f),W(f))
                assert not A(V(f),[x+y for x,y in zip(move(W(f),1),move(W(f),-1))])
                plus=A(V(f),move(W(g),1))
                minus=A(V(f),move(W(g),-1))
                assert plus-minus==2*h*A(V(f),V(g))
                count+=1
    print("signed spatial identities",count)


def bridges():
    # Exact enumeration on a six-step, three-site spin chain.
    X=np.array(list(product([-1,1],repeat=3)),dtype=float)
    T=1.5**(X@X.T)
    d=1.13**np.sum(X*np.roll(X,1,axis=1),axis=1)
    T=d[:,None]*T*d[None,:]
    T/=np.linalg.eigvalsh(T)[-1]
    n=6
    K=[np.linalg.matrix_power(T,j) for j in range(n+1)]
    D=(np.roll(X,-1,axis=1)-np.roll(X,1,axis=1))/2
    S=(np.roll(X,-1,axis=1)+np.roll(X,1,axis=1))/2
    A=D@D.T/3
    Z=D@S.T/3
    checks=0
    for x,y in product(range(len(X)),repeat=2):
        p=np.array([K[j][x,:]*K[n-j][:,y]/K[n][x,y] for j in range(n+1)])
        G=(p@D)@(p@D).T/3
        assert max(abs(np.diag(p@Z@p.T)))<1.e-13
        for j in range(1,n):
            lhs=G[j-1,j+1]-G[j,j]
            rhs=p[j-1]@A@p[j+1]/2+p[j+1]@A@p[j-1]/2-p[j]@A@p[j]
            assert abs(lhs-rhs)<1.e-13
            u=p[j]@A
            tot=p[j]@(A*A)@p[j]-G[j,j]**2
            one=p[j]@(u*u)-G[j,j]**2
            assert -1.e-12<=one<=tot/2+1.e-12
            assert abs(p[j]@D@np.roll(X,-1,axis=1).T@p[j]/3-G[j,j])<1.e-13
            checks+=1
    print('conditional two-arm Gram',checks)


def bits():
    # Each site has a separate unbiased conversion coin.
    count=0
    for k in range(3,8):
        m=np.arange(k)/k-0.4
        X=np.array(list(product([-1,1],repeat=k)),float)
        p=np.prod((1+X*m)/2,axis=1)
        T=X@(X-np.roll(X,-2,axis=1)).T/(2*k)
        q=(m@m-m@np.roll(m,-2))/(2*k)
        assert abs(p@T@p-q)<1.e-13
        assert -1.e-14<=p@(T*T)@p-q*q<=2/k
        count+=len(X)**2
    # Tensor product of two-state kernels. For one pair of columns
    # a nontrivial cycle h has dot-product variance exactly 2(1-rho^2/2).
    # Check all full product layouts, including zero and unit correlation.
    for k in [5,7]:
        X=np.array(list(product([-1.,1.],repeat=k)))
        T=X@(X-np.roll(X,-2,axis=1)).T/(2*k)
        for r in [0.,1/8,1/2,7/8,1.]:
            p=np.prod((1+r*X[:,None,:]*X[None,:,:])/4, axis=2)
            assert abs((p*T).sum()-r/2)<1.e-13
            assert abs((p*(T-r/2)**2).sum()-(2-r*r)/(4*k))<1.e-13
            count+=1
    print("independently randomized bits and binary tests",count)


def polls():
    # Exact majority derivative and a latent-mixture guard.
    count=0
    for n in range(1,60,2):
        k=n//2
        def win(x):
            p=(1+x)/2
            return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1,n+1))
        c=Q(n*comb(2*k,k),2*4**k)
        assert n<=16*c*c<=16*n
        for i in range(-12,13):
            x=Q(i,12)
            assert win(x)==Q(1,2)+c*sum((-1)**j*comb(k,j)*x**(2*j+1)/(2*j+1) for j in range(k+1))
            assert win(x)+win(-x)==1
            count+=1
        if n>=3:
            assert (win(Q(0))+win(Q(1)))/2!=win(Q(1,2))
    # Unit vectors forming a triangle. Conditional iid arms do not force
    # majority to be favorable for every n without a concentration argument.
    assert win(Q(1))/3+2*win(Q(-1,2))/3<Q(1,2)
    print("conditional vote checks",count)


def order():
    rng=np.random.default_rng(834083)
    count=0
    for h in [1.,.2,.01]:
        for _ in range(900):
            p=rng.dirichlet(np.ones(18))
            L=rng.standard_normal(18)
            L-=min(p@L,0)
            Y=L+rng.exponential(size=18)
            Z=rng.standard_normal(18)
            # Round the two actual readouts while preserving their
            # order relative to a common signed lower variable.
            k=np.arange(18)%6
            lo=np.floor((Z-h*Y)+k/2)/2
            hi=np.ceil((Z+h*Y)+k/2)/2
            z=Z/2+k/4
            prob=lambda t: np.bincount(np.clip(np.rint(t*2+32),0,63).astype(int),p,64)
            assert min(lo)>=-16 and max(hi)<=31
            aff=np.sqrt(prob(hi)*prob(lo)).sum()
            assert aff**2<=1-(h*(p@L))**2/(4*(p@z**2)+h*h*(p@L**2))+1.e-12
            count+=1
    for i in range(21):
        t=i/20
        assert abs((2*np.sqrt(t*(1-t)))**2-1+(2*t-1)**2)<1.e-12
    print('signed lower comparison',count,'equalities',21)


def multi():
    rng=np.random.default_rng(716043)
    count=0
    for n in [2,3,4,5]:
        d=2*n
        U=np.roll(np.arange(d).reshape(n,2),1,axis=0).ravel()
        W=np.eye(d)[U]
        for _ in range(8):
            a=rng.lognormal(0,.9,(d,d))+5*np.eye(d)
            c=a@a.T
            T=sum(np.linalg.matrix_power(W,j)@c@np.linalg.matrix_power(W,j).T
                  for j in range(n))/n
            T/=np.linalg.eigvalsh(T)[-1]
            def power(m):return np.linalg.matrix_power(T,m)
            for k,b,w in product([2,3,8,19],[1,2,4],[0,1,3]):
                A,K=power(w),power(b)
                N=k*2*(b+w)
                Z=np.trace(power(N))
                H=np.sqrt(K*K[:,U])
                true=2-2*np.trace(np.linalg.matrix_power(A@H@A@H.T,k))/Z
                short=root(K*power(N-b)/Z,(K*power(N-b))[:,U]/Z)
                assert short-1e-11<=true<=2*k*short+1e-11
                # Condition on all fixed bands. Pairs on either side
                # of a moving band have weight B=K A K.
                B=K@A@K
                L=H@A@H.T
                assert np.all(L<=B+1.e-12)
                assert abs(true-2*(1-np.trace(np.linalg.matrix_power(A@L,k))/Z))<1e-11
                if k==2:
                    # Explicit probability and conditional root average.
                    m=np.einsum('ij,jk,kl,li->ijkl',A,B,A,B)/Z
                    r=L/B
                    assert abs(m.sum()-1)<1e-12
                    assert abs(true-2+2*np.einsum('ijkl,jk,li',m,r,r))<1e-11
                # Test repeated odd slab covariance and its negative sign.
                J=np.multiply(K,(W-W.T))
                for delta in [b,b+w,N//2,N-b]:
                    q=np.trace(J@power(delta-b)@J@power(N-delta-b))/Z
                    assert q<=1.e-11
                count+=1
    print('multi-band layouts and odd covariances',count)


def check():
    four()
    identities()
    bridges()
    bits()
    polls()
    order()
    multi()


if __name__=="__main__":
    check()
