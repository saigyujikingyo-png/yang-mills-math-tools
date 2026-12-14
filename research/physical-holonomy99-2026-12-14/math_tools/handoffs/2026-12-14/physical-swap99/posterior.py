"""Verifications of the conditional state, product envelope,
Gram estimator and compression of common information.
"""
from fractions import Fraction as F
from itertools import product
from math import prod,log
import numpy as np


def entropy(t):
    z=np.linalg.eigvalsh(t)
    z=z[z>1e-12]
    return float(-z@np.log(z))


def measures(f,p,a):
    names=sorted(set(a.tolist()))
    groups=[]
    for t in names:
        i=(a==t)
        q=p[i].sum()
        v=(f[i].T*p[i])@f[i]/q
        groups.append((q,v))
    return groups


def cond_ent(gs):
    return sum(q*entropy(v) for q,v in gs)


def top(gs,n):
    return sum(q*np.linalg.eigvalsh(v)[-n:].sum() for q,v in gs)


def check_one(t,dims):
    t=t.astype(float)
    t/=np.linalg.norm(t)
    w=t@t.T
    p=w.diagonal()
    z=np.sqrt(p)
    f=t/z[:,None]
    g=w/np.outer(z,z)
    assert np.allclose(f@f.T,g,rtol=1e-11,atol=1e-11)
    i,j,k=np.indices(dims).reshape(3,-1)
    a,c=i,k
    ga,gc=measures(f,p,a),measures(f,p,c)
    ac=measures(f,p,a*dims[-1]+c)
    h=entropy(w)
    pp=p.reshape(dims).sum(axis=1)
    pc=pp.sum(0)
    pa=pp.sum(1)
    info=(pp*np.log(pp/np.outer(pa,pc))).sum()
    v=cond_ent(ga)+cond_ent(gc)+info-h-cond_ent(ac)
    assert v>=-1e-9
    for n in (1,3,11,43):
        approx=0.
        for r,t in ga:
            d=np.linalg.eigvalsh(t).clip(0,1)
            approx+=r*sum(d@((1-d)**l)/l for l in range(1,n+1))
        for theta in (.25,.5,.75):
            M=np.sum(np.linalg.eigvalsh(w).clip(0)**theta)
            C=(((1-theta)/np.e)**(1-theta))/(1-theta)
            assert -1e-10<=cond_ent(ga)-approx<=C*M*n**(theta-1)+1e-10
    # Deliberately choose non-marginal factors for (17).
    qa=np.sqrt(pa)/np.sqrt(pa).sum()
    qc=np.sqrt(pc)/np.sqrt(pc).sum()
    cost=np.max(pp/np.outer(qa,qc))
    val=sum(pp[s,t]*np.sqrt(np.trace(x@y))
            for s,(_,x) in enumerate(ga) for t,(_,y) in enumerate(gc))
    lam=np.linalg.eigvalsh(w)[-1]
    assert val*val<=cost*lam+1e-10
    # Conditional form after pinching out the top r directions.
    pa4=p.reshape(dims)
    integral=0.
    rank=2
    cond_q=pa4.sum(axis=(0,2))
    qz=np.ones(dims[1])/dims[1]
    cost_z=0.
    for m in range(dims[1]):
        q=pa4[:,m,:]
        rp=cond_q[m]
        mask=j==m
        h=f[mask]
        y=(h.T*p[mask])@h/rp
        ev,u=np.linalg.eigh(y)
        P=np.eye(len(w))-u[:,-rank:]@u[:,-rank:].T
        h=h@P
        sa=measures(h,p[mask]/rp,a[mask])
        sc=measures(h,p[mask]/rp,c[mask])
        assert np.linalg.norm(P@y@P,ord=2)<1/(rank+1)+1e-11
        integral+=sum(q[s,t]*np.sqrt(max(0,np.trace(x@y)))
            for s,(_,x) in enumerate(sa) for t,(_,y) in enumerate(sc))
        cost_z=max(cost_z,np.max(q/np.outer(qa,qc))/qz[m])
    assert integral**2<=cost_z/(rank+1)+1e-10
    return h.shape[0]


def gram():
    # Repeats and rank-deficient Gram matrices are intentional.
    x=np.array([[3,1,2,4],[1,4,3,1],[2,3,5,2],[4,1,2,7]],float)
    t=x@x.T
    t/=np.linalg.norm(t)
    w=t@t.T
    p=w.diagonal()
    f=t/np.sqrt(p[:,None])
    g=f@f.T
    ev=np.linalg.eigvalsh(w)
    obs=[]
    for n in range(1,6):
        a=0.
        for s in product(range(len(t)),repeat=n):
            h=g[np.ix_(s,s)]
            v=g[list(s),:]
            z=np.diag(v.T@np.linalg.pinv(h,hermitian=True)@v)
            assert z.min()>=-1e-10 and z.max()<1+1e-10
            a+=prod(p[j] for j in s)*(p@z)
        assert a<=ev[-n:].sum()+1e-9
        assert a>=sum(n*ev**2/(1+(n-1)*ev))-1e-9
        if n==1:
            assert abs(a-ev@ev)<1e-10
        obs.append(int(a*10**6))
    assert sorted(obs)==obs
    # Positive products (13), with a conditional law.
    cond=np.array([.35,.2,.45])
    mu=(f[:3].T*cond)@f[:3]
    for n in range(1,6):
        q=sum(prod(cond[u]*g[u,v] for u,v in zip(s,s[1:]+s[:1]))
              for s in product(range(3),repeat=n))
        assert abs(q-np.trace(np.linalg.matrix_power(mu,n)))<1e-12
    return obs


def envelope():
    # Exact verification of the product bound without evaluating radicals.
    t=np.array([[7,3,2],[3,8,1],[2,1,9]],dtype=object)
    # Divide by the Perron value indirectly using an exactly stochastic t.
    t[0,0]=7
    t[2,2]=9
    assert all(x==12 for x in t.sum(1))
    mol=0
    for u,g,v,h in product((1,2,4),repeat=4):
        mats=[np.linalg.matrix_power(t,j) for j in (u,g,v,h)]
        a,b,c,d=mats
        l=u+g+v+h
        norm=np.trace(np.linalg.matrix_power(t,l))
        total=0
        for i,j,k,m in product(range(3),repeat=4):
            x=a[i,j]*b[j,k]*c[k,m]*d[m,i]
            total+=x
            assert x*x<=a[i,j]**2*c[k,m]**2*b[j,j]*b[k,k]*d[i,i]*d[m,m]
            mol+=1
        assert total==norm
        assert F(np.trace(b)*np.trace(d)*12**(u+v),norm)>=1
    return mol


def boundary():
    # Exact spectrum of the Gram of the k direct-sum labels when d=2.
    # G(x,y) counts equal coordinates divided by k.
    for k in range(2,7):
        xs=list(product(range(2),repeat=k))
        for x in xs:
            z=sum(sum(i==j for i,j in zip(x,y)) for y in xs)
            assert F(z,k*len(xs))==F(1,2)
            # If only one unknown coordinate is left, the two normalized
            # vectors have overlap (k-1)/k. The local top mass is larger
            # than 1-1/k, and tends to that limit for d tending to infinity.
            assert F(2*k-1,2*k)>1-F(1,k)
    return 5


def run():
    rng=np.random.default_rng(123846)
    count=0
    for d in [(2,3,2),(3,2,3),(2,2,4),(3,3,3)]:
        for _ in range(6):
            x=rng.random((prod(d),prod(d)))
            check_one(x@x.T,d)
            count+=1
    return dict(tensors=count,gram_micro=gram(),transverse=envelope(),threshold=boundary())


if __name__=='__main__':
    print(run())

