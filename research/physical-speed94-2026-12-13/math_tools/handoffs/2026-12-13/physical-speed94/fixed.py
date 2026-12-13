"""Two-dimensional SU(2) torus and symmetric anchor comparisons. Descriptive quadrature only."""
import json
from itertools import product
import numpy as np
from quarters import triangle
from circle import matrix
from triple import symmetric_three


def torus(nodes,b,h):
    th=np.pi*np.arange(1,nodes+1)/(nodes+1)
    pi=2*np.sin(th)**2/(nodes+1)
    n=np.arange(1,21)
    f=np.sin(th[:,None]*n[None,:])/np.sin(th[:,None])
    assert np.max(abs(f.T@(f*pi[:,None])-np.eye(len(n))))<5e-14
    E=(n*n-1)/3.
    K=lambda t:(f*np.exp(-t*E)[None,:])@f.T
    R=2*b+h
    rr=np.exp(-R*E)
    Z=rr.sum()
    e=rr@E/Z
    A=K(b)
    B=K(b+h)
    p=(pi[:,None]*pi[None,:])*(A*B)/Z
    assert abs(p.sum()-1)<2e-14 and A.min()>0 and B.min()>0
    # Stable remainder through sinh(log(A/B))-log(A/B).
    r=np.log(A/B)
    G=(rr@(np.sinh(h*E[:])-h*E)/Z
       if h*E[-1]<650 else
       ((np.exp(-2*b*E)-np.exp(-2*(b+h)*E)).sum()/2)/Z-h*e)
    G-=np.sum(p*(np.sinh(r)-r))
    assert abs(G-(np.sum(p*r)-h*e))<2e-14
    pred=np.exp(-R)*(np.sinh(h)-h)
    L=(b+h/2)
    bridge=K(h/2)
    assert bridge.min()>-1e-11
    O=(pi[:,None,None]*pi[None,:,None]*pi[None,None,:])*A[:,:,None]*bridge[None,:,:]*K(L)[:,None,:]/Z
    T=triangle(O,O.transpose(0,2,1))
    Tp=.5*np.exp(-2*b)*(1-np.exp(-h/2))**3
    assert T>0 and G>0
    return np.array([T,T/Tp,G,G/pred])


def anchor(T,near,L):
    T=T/np.linalg.eigvalsh(T)[-1]
    K=lambda s:np.linalg.matrix_power(T,s)
    A,B=K(near),K(L)
    P=K(L-near)
    rows=[]
    for x,y in zip(A,B):
        a=x@x
        b=x@y
        c=y@y
        rho=y*y/c
        mu=x*y/b
        obs=x[:,None]*P*y[None,:]/c
        assert abs(obs.sum()-1)<2e-13
        rivals=mu[:,None]*rho[None,:]
        u=triangle(obs,obs.T)
        v=triangle(rivals,rivals.T)
        d=2*triangle(rho,mu)
        w=1-b*b/(a*c)
        assert u<v+2e-13 and v<min(w,d)+2e-13
        rows.append([c,u,v,d,w])
    info=np.array(rows)
    full=info[:,0]@info[:,1:]/info[:,0].sum()
    top=1-np.trace(K(L+near))**2/(np.trace(K(2*L))*np.trace(K(2*near)))
    assert full[-1]<top+1e-13
    return [round(x*1e12) for x in [*full,top]]


def posterior(rng):
    # Exact enumeration of the n-sample problem with two possible noisy source laws.
    prob=rng.dirichlet(np.ones(2))
    q=rng.dirichlet(.5*np.ones(18),size=2).reshape(2,2,3,3)
    P=np.tensordot(prob,q,axes=(0,0))
    tri=lambda w:triangle(w,w.transpose(0,2,1))
    base=tri(P)
    fee=sum(w*np.sum((x-P)**2/P) for w,x in zip(prob,q))
    last=1
    for n in range(1,8):
        s=0
        for idx in product(range(2),repeat=n):
            s+=np.prod(prob[list(idx)])*tri(q[list(idx)].mean(axis=0))
        assert base-5e-13<=s<=min(base+2*fee/n,last)+5e-13
        last=s
    return True


def check():
    ans=[]
    for b,h in product((2,4,7,11),(1.,2.,6.)):
        x=torus(48,b,h)
        y=torus(64,b,h)
        assert np.max(abs(x-y))<1e-8
        if b==11: assert np.max(abs(x[[1,3]]-1))<1e-5
        ans.append([b,int(h),*[round(t*1e6) for t in x[[1,3]]]])
    a=[]
    for K in [np.asarray(matrix(i)[0],dtype=float) for i in (2,3)]+[symmetric_three()]:
        for n in (1,2,3):
            a.append(anchor(K,n,2*n))
    rng=np.random.default_rng(119)
    return dict(anchor_e12=a,torus_ratios_e6=ans,posteriors=sum(posterior(rng) for _ in range(50)))


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True))
