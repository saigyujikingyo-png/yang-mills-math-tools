#!/usr/bin/env python3
"""Finite checks for a triangular Gaussian translation and rank of its current response."""
from itertools import product
from math import erf, sqrt, log, exp, tanh
from fractions import Fraction as Q
import numpy as np

def quat(a,b):
    s=1 if a*b>0 else -1
    a,b=abs(a),abs(b)
    if a==1 or b==1:
        return s*a*b
    if a==b:
        return -s
    return s*(1 if (a,b) in ((2,3),(3,4),(4,2)) else -1)*(9-a-b)

def inv(x):
    return x if abs(x)==1 else -x

def re(x):
    return x if abs(x)==1 else 0

def act(h,x):
    return tuple(quat(quat(h,u),inv(h)) for u in x)



def setup(g,beta):
    xs=list(product(g,repeat=2))
    n=len(xs)
    PP=np.zeros((n,n))
    for u,x in enumerate(xs):
        for h in g:
            PP[u,xs.index(act(h,x))]+=1/len(g)
    assert np.array_equal(PP,PP.T) and np.array_equal(PP@PP,PP)
    D=np.stack([np.sign(i)*np.eye(4)[abs(i)-1] for i in g],axis=0)
    X=np.stack([np.concatenate([D[g.index(i)] for i in x]) for x in xs],axis=0)
    W=np.array([exp(.35*re(quat(quat(quat(a,b),inv(a)),inv(b)))) for a,b in xs])
    WE=W[:,None]*W[None,:]
    K=np.exp(beta*(X@X.T-2))
    def wrap(D):
        return WE*(PP@D@PP)
    eig,vec=np.linalg.eigh(wrap(K))
    l=eig[-1]
    psi=np.abs(vec[:,-1])
    assert np.min(psi)>1e-8
    T=wrap(K)/l
    assert np.max(abs(T@psi-psi))<1e-12
    return X, PP,K,lambda d:wrap(d)/l,T,psi,W


def pressure(g):
    num=0
    for beta in (0.4,1.5,2.9):
        X,P,K,wrap,T,psi,W=setup(g,beta)
        left=X[:,None,:]; right=X[None,:,:]
        Nmax=12
        for theta in (0.,.3,.75,.95):
            G=sqrt(theta*beta)*(left+right)
            D=sqrt((1-theta)*beta)*(left-right)
            entries=[]
            for j in range(Nmax):
                # A piecewise constant controller can see the full first feature.
                a=np.cos(np.arange(8)*.91+.73*j);a/=np.linalg.norm(a)
                q=np.sin(np.arange(8)*1.3+1.1*j);q/=np.linalg.norm(q)
                c=.35*np.cos(j)
                z=(G@a-c)/sqrt(2)
                prob=(1+np.array([erf(float(v)) for v in z.flat]).reshape(z.shape))/2
                assert prob.min()>=0 and prob.max()<=1.
                u=.1+(.5+.5*np.sin(j+1.3))
                score=u*(D@q)
                L=np.exp(-u*u/2)*(prob*np.exp(score)+(1-prob)*np.exp(-score))
                M=wrap(K*L)
                # Actual mixed transfer has a positive block with T,T.
                bound=np.linalg.eigvalsh(np.block([[T,M],[M.T,T]]))[0]
                assert bound>-5e-12
                J0=wrap(K*(2*prob-1)*score)
                assert np.max(abs(J0+J0.T))<1e-12
                entries.append(M)
            for N in (2,3,4,6,7,8,10,11,12):
                Z=np.trace(np.linalg.matrix_power(T,N))
                L=np.eye(len(X))
                for j in range(N): L=L@entries[j]
                ratio=np.trace(L)/Z
                assert 0<ratio<=1+1e-11
                num+=1
    print("finite group order",len(g),"108 cyclic ratios, 144 positive Gram blocks, checked to numerical tolerance" if num==108 else num)


def rank(g):
    beta=1.5
    X,P,K,wrap,T,psi,W=setup(g,beta)
    # An arbitrary invariant source f in the orbit coordinates.
    cols=np.unique(P,axis=1)
    cols=cols/cols.max(0)
    assert np.allclose(cols.sum(1),1)
    n=cols.shape[1]
    assert np.linalg.matrix_rank(cols)==n
    B=psi*W
    rng=np.random.default_rng(4483)
    G=rng.standard_normal(size=(48,8))
    for theta in (1/8,.5,7/8):
        score=[]
        for q in G:
            # Observation G_theta=q. The normalization cancels from each row.
            a=B*np.exp(sqrt(theta*beta)*(X@q))
            law=np.outer(a,a)*np.exp(beta*(1-theta)*(X@X.T))
            law/=law.sum()
            b=(X.T*law.sum(1)-X.T@law.T)@cols
            score.append(sqrt(beta*(1-theta))*b)
        sv=np.linalg.svd(np.vstack(score),compute_uv=False)
        assert sv[-1]<1e-13 and sv[-2]>1e-6
        assert len(sv)==n
        print("order",len(g),"theta",theta,"detected",n-1,"of",n-1,"nonconstant orbit directions")
    # Check the derivative of the exact theta=1 posterior independently.
    f=np.cos(np.arange(n)*1.5)
    f=cols@f
    for q in G[:12]:
        def post(q):
            a=B*np.exp(sqrt(beta)*(X@q))
            return a@f/a.sum()
        a=B*np.exp(sqrt(beta)*(X@q));a/=a.sum()
        grad=sqrt(beta)*((X.T@(f*a))-(X.T@a)*(a@f))
        diff=np.array([(post(q+h*1e-5)-post(q-h*1e-5))/2e-5 for h in np.eye(8)])
        assert abs(grad-diff).max()<2e-9
    print("96 derivative checks, center-invariant and charged directions kept")


def posterior():
    tests=0
    # Binary ring observed via its real paths, with one binary threshold of G_j.
    # One can also evaluate E[D_j|G_j,Z] via direct Gaussian mixture quadrature.
    from numpy.polynomial.hermite import hermgauss
    grid,w=hermgauss(86)
    grid=grid*sqrt(2)
    w=w/sqrt(np.pi)
    for N in (4,6,8):
        paths=np.array(list(product((-1.,1.),repeat=N)))
        X=paths
        Y=np.roll(X,-1,axis=1)
        for beta in (.25,.8,1.5):
            law=np.exp((beta*X*Y).sum(1));law/=law.sum()
            for theta in (.2,.5,.8):
                D=sqrt(beta*(1-theta))*(X-Y)
                coef=sqrt(beta*theta)
                means=coef*np.array([-2.,0.,2.])
                lik=np.exp(np.outer(grid,means)-.5*means**2)
                L=coef*(X+Y)
                for level in (.1,.7,.95):
                    b=level*np.tanh(X[:,0]+.35*X[:,2]-.2*X[:,1]*X[:,-1])
                    joint=law[:,None]*(1+b[:,None]*np.array([1.,-1.]))/2
                    info=(joint*np.log(joint/(law[:,None]*joint.sum(0)))).sum()
                    energy=0.
                    for j in range(N):
                        A=np.column_stack([L[:,j]==r for r in means]).astype(float)
                        assert A.sum()==len(paths)
                        B=lik@(A.T@joint)
                        R=lik@(A.T@(D[:,j,None]*joint))
                        energy+=w@(R*R/B).sum(1)
                    assert 0<=energy<=2*info+1e-9
                    tests+=1
    print(tests,"posterior bounds with all cut positions (86-point Gauss-Hermite)")


def singular():
    rng=np.random.default_rng(812)
    n=0
    for m,k,t in product((2,5,7),(1,4,6),(1,3,9)):
        G=rng.standard_normal((t,4,k,m))
        G[...,0]=G[...,-1]
        u,s,v=np.linalg.svd(G,full_matrices=False)
        s=np.where(s>1e-11,s,0)
        a=s.sum(-1).mean(-1)
        total=np.linalg.norm(a)
        H=(u*(s>0)[...,None,:])@v
        H=H*(a/total)[:,None,None,None]
        assert abs((G*H).sum()/4-total)<2e-10
        for i in range(4):
            cost=sum(h.T@h for h in H[:,i])
            assert np.linalg.eigvalsh(cost)[-1]<=1+1e-12
        n+=1
    print(n,"rectangular polar tables with a repeated exact column")


def count():
    # A forward ratio can increase on a circle because the other arc shortens.
    T=np.array([[.75,.25],[.25,.75]])
    A=np.outer([1.,1.],[1.,-1.])
    for N in (8,12):
        P=[np.linalg.matrix_power(T,k) for k in range(N)]
        seq=[np.trace(A.T@P[k]@A@P[N-k-2]) for k in range(N-1)]
        assert seq[1]>seq[0]>0
    n=0
    for eps in (Q(1,8),Q(1,16)):
        for p,r in product((Q(1,4),Q(1,2),Q(3,4)),repeat=2):
            for q in [Q(i,64) for i in range(1,65)]:
                s=p*q+r*(1-q)
                for x in (Q(1,5),Q(1,2),Q(4,5)):
                    if s<x+eps: continue
                    for j in (2,3,7):
                        assert q*p**j+(1-q)*r**j>=(x+eps/2)**j
                        n+=1
    print(n,"rational log-convex extensions and two increasing-circle examples")
    # Z2 one-loop control at beta=log L, a=1/L.
    for L in (32,128,512,2048):
        flip=Q(1,1+L*L)
        cost=Q(L)*flip**2
        assert cost<Q(1,L**3)
    print("binary flip scale checked rationally for 4 resolutions")


if __name__=="__main__":
    for g in ((1,-1),(1,-1,2,-2,3,-3,4,-4)):
        pressure(g)
        rank(g)
    posterior()
    singular()
    count()
    print("all checks passed")
