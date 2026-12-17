"""Independent finite checks of SC2, SC7, SC9-14 and SC16-26. Offline."""
from itertools import combinations, product
from collections import defaultdict
import numpy as np

rng = np.random.default_rng(1591712)
nchecks = 0

def check(x):
    global nchecks
    assert np.all(x)
    nchecks += int(np.size(x))

def near(a, b, tolerance=2e-10):
    check(np.abs(np.asarray(a)-b) <= tolerance*(1+np.abs(b)))

def unit(a):
    return a / np.linalg.norm(a, axis=-1, keepdims=True)

def mul(a,b):
    return np.concatenate((
        a[..., :1]*b[..., :1]-(a[...,1:]*b[...,1:]).sum(-1,keepdims=True),
        a[..., :1]*b[...,1:]+a[...,1:]*b[..., :1]+np.cross(a[...,1:],b[...,1:])), axis=-1)

def inv(a):
    return a*np.array([1.,-1.,-1.,-1.])

def mv(i):
    a,b=divmod(i,2)
    return 2*b+(a^b)

def lattice(L):
    pts=list(product(range(L),repeat=4))
    index={x:i for i,x in enumerate(pts)}
    def step(x,i):
        y=list(x)
        y[i]=(y[i]+1)%L
        return tuple(y)
    def edge(x,i):
        return 4*index[x]+i
    def col(x,i):
        z=mv(i)
        for j in range(4):
            if x[j]%2:
                z^=i^j
        return z
    c=np.array([col(x,i) for x in pts for i in range(4)])
    p=np.array([(edge(x,i),edge(step(x,i),j),edge(step(x,j),i),edge(x,j))
                for x in pts for i,j in combinations(range(4),2)])
    check(np.sort(c[p]) == np.arange(4))
    check(np.bincount(c)==L**4)
    return p,c

def reals(v):
    return mul(mul(v[:,0],v[:,1]),inv(mul(v[:,3],v[:,2])))[:,0]

def staples(u,p):
    """Cyclic products of the three signed edges opposite each face entry."""
    v=u[p].copy()
    v[:,2:]=inv(v[:,2:])
    s=np.zeros_like(u)
    for i in range(4):
        opp=mul(mul(v[:,(i+1)%4],v[:,(i+2)%4]),v[:,(i+3)%4])
        np.add.at(s,p[:,i],inv(opp) if i<2 else opp)
    return s

def geometry():
    for L in [4,6,8,10]:
        p,c=lattice(L)
    L=8
    p,c=lattice(L)
    u=unit(rng.normal(size=(len(c),4)))
    s=staples(u,p)
    near((s*u).sum(),4*reals(u[p]).sum())
    J=[set() for _ in c]
    for f in p:
        for i in f:
            J[i].update(f)
    check([len(r)==19 for r in J])
    lowest=2.
    for w in rng.choice(len(p),40,replace=False):
        face=p[w]
        for i,j in combinations(range(4),2):
            e,l=face[i],face[j]
            # A private link z of l changes the second tangent plane.
            check(bool(J[l]-J[e]))
            a=np.tile(u[face],(16,1,1))
            a[:,i]=np.repeat(np.eye(4),4,0)
            a[:,j]=np.tile(np.eye(4),(4,1))
            R=reals(a).reshape(4,4)
            near(R.T@R,np.eye(4))
            near(u[e]@R@u[l],reals(u[face][None])[0])
            E=np.linalg.qr(np.stack([u[e],s[e]]).T,mode='complete')[0][:,2:]
            F=np.linalg.qr(np.stack([u[l],s[l]]).T,mode='complete')[0][:,2:]
            pair=E.T@R@F
            lowest=min(lowest,np.linalg.norm(pair))
            check(np.linalg.norm(pair)>1e-7)
            # Direct mixed derivative at a tangent pair, no normalization needed.
            a=np.tile(u[face],(4,1,1))
            a[:,i]+=np.array([1,1,-1,-1])[:,None]*E[:,0]
            a[:,j]+=np.array([1,-1,1,-1])[:,None]*F[:,0]
            near(-np.array([1,-1,-1,1])@reals(a)/4,-pair[0,0])
    # A non-generic zero pairing must be treated using the codimension step.
    near(np.eye(4)[:,:2].T@np.eye(4)[:,2:],np.zeros((2,2)))
    print("SC2/7",len(p),"faces, min sampled pairing",round(lowest,6))

def lift():
    L=6
    V=L**4
    p,c=lattice(L)
    sel=(c==0)
    u=unit(rng.normal(size=(4*V,4))*.017+np.array([1.,0.,0.,0.]))
    u[sel]=unit(rng.normal(size=(V,4))*.19+np.array([1.,0.,0.,0.]))
    S0=(1-reals(u[p])).sum()
    check(0<S0<V)
    s0=staples(u,p)[sel]
    low0=(6-np.linalg.norm(s0,axis=1)).sum()
    near(S0,(6-(u[sel]*s0).sum(1)).sum())
    check(low0<S0)
    err=0.
    for j in sorted(set(np.linspace(0,V,33).astype(int))):
        v=u.copy()
        v[(np.arange(4*V)<4*j)&~sel]=np.array([1.,0.,0.,0.])
        s=staples(v,p)[sel]
        h=np.linalg.norm(s,axis=1)
        low=(6-h).sum()
        check(low<S0)
        # Affected staples with inputs on both sides of the moving interface.
        w=p[c[p]!=0].reshape(-1,3)
        origins=p[c[p]==0]
        grouped=np.argsort(origins)
        mixed=((w[grouped].reshape(V,-1)<4*j))
        mixed=mixed.any(1)&~mixed.all(1)
        check(mixed.sum()<=8*L**3)
        check(low<=low0+6*mixed.sum()+1e-8)
        x=s/h[:,None]
        y=mul(np.array([0.,1.,0.,0.]),x)
        t=(6*V-S0)/h.sum()
        check(abs(t)<1)
        v[sel]=t*x+np.sqrt(1-t*t)*y
        near(np.linalg.norm(v,axis=1),np.ones(len(v)))
        err=max(err,abs((1-reals(v[p])).sum()-S0))
    check(err<2e-9)
    print("SC9/13/14: energy",round(S0,7),"lift error",f"{err:.2e}")

def projection(mu,labels):
    groups=defaultdict(list)
    for i,k in enumerate(labels):
        groups[k].append(i)
    P=np.zeros((len(mu),len(mu)))
    for I in groups.values():
        P[np.ix_(I,I)]=mu[I]/mu[I].sum()
    near(P.sum(1),np.ones(len(mu)))
    near(mu@P,mu)
    return P

def information():
    for m in [3,6,12,25]:
        # SC20-21 on a discrete analog with energy smearing independent of A.
        q=unit(rng.random(m))**2
        for length in [1,7,29]:
            z=rng.integers(0,length+7,m)
            joint=np.zeros((m,2*length+7))
            for i in range(m):
                joint[i,z[i]:z[i]+length]=q[i]/length
            under=joint.sum(0)
            scores=(joint**2/q[:,None]).sum(0)/np.maximum(under,1.e-15)
            check(scores<=1/length+1e-13)
            for width in [1,2,6,11]:
                check(np.sort(scores)[-width:].sum()<=width/length+1e-13)
    print("SC20/21 discrete smearing")

def tests():
    # Four binary links with a nonlinear energy. Q_i fixes all other links and
    # the total energy. The two-copy exchange really resamples at fixed sum.
    v=np.array(list(product([0,1],repeat=4)))
    n=len(v)
    e=(v[:,0]*v[:,1]+v[:,2]*v[:,3]+v[:,0]*v[:,2])
    for beta in [.07,.8,2.1]:
        mu=np.exp(-beta*e)
        mu/=mu.sum()
        I=np.eye(n)
        P=[]
        Q=[]
        for i in range(4):
            ex=[tuple(np.delete(x,i)) for x in v]
            P.append(projection(mu,ex))
            Q.append(projection(mu,list(zip(ex,e.tolist()))))
            near(Q[-1]@P[-1],P[-1])
        K=Q[0]@Q[1]@Q[2]@Q[3]@Q[2]@Q[1]@Q[0]
        near(K@e,e)
        near(mu[:,None]*K,(mu[:,None]*K).T)
        for k in range(10):
            f=rng.random(n)**4
            if k%2:
                f[::2]=0
            f/=mu@f
            g=np.sqrt(f)
            def entropy(f):
                return mu@(f*np.log(np.maximum(f,1e-300)))
            for M,N in zip(P,Q):
                check(entropy(M@f)<=entropy(N@f)+1e-12)
            d=sum(entropy(f)-entropy(M@f) for M in P)
            for steps in [1,2,5,13]:
                check((mu*g)@np.linalg.matrix_power(K,steps)@g>=np.exp(-2*steps*d)-2e-12)
            energy=sum((mu*g)@((I-r)@g) for r in Q)*2
            check((mu*g)@((I-K)@g)<=2*energy+1e-10)
        pair=[(i,j) for i in range(n) for j in range(n)]
        mm=np.kron(mu,mu)
        P2=projection(mm,[(tuple(v[i,1:]),tuple(v[j,1:]),e[i]+e[j]) for i,j in pair])
        K2=np.kron(K,K)
        T=K2@P2@K2
        near(T@(e[:,None]+e).ravel(),(e[:,None]+e).ravel())
        near(mm[:,None]*T,(mm[:,None]*T).T)
        swaps=np.arange(n*n).reshape(n,n).T.ravel()
        near(T[swaps,:],T[:,swaps])
        M=3
        num=(v[:,1]+v[:,2]+2*v[:,0])%M
        p=np.bincount(num,weights=mu)
        B=np.eye(M)[num]/np.sqrt(p)[None,:]
        a,b=np.array(list(combinations(range(M),2))).T
        Z=np.stack([(np.kron(B[:,i],B[:,j])-np.kron(B[:,j],B[:,i]))/np.sqrt(2)
                    for i,j in zip(a,b)],1)
        near((mm[:,None]*Z).T@Z,np.eye(len(a)))
        D=Z.T@(mm[:,None]*(Z-T@Z))
        check(np.linalg.eigvalsh(D)[-1]<=2*max(D.diagonal())+1e-12)
        S=(np.sqrt(mm)[:,None]*T)/np.sqrt(mm)
        lam,U=np.linalg.eigh(S)
        check(lam.min()>-1e-12 and lam.max()<1+1e-12)
        weights=np.mean((U.T@(np.sqrt(mm)[:,None]*Z))**2,axis=1)
        lam=lam.clip(0,1)
        eq=weights[lam>1-1e-9].sum()
        token=num[:,None]*M+num
        lower=0.
        for steps in [1,2,7,17,103]:
            prob=np.linalg.matrix_power(T,steps)
            score=0.
            for i,j in zip(a,b):
                support=(token.ravel()==i*M+j)
                alt=support[swaps]
                diff=(mm*support)@prob@(support.astype(float)-alt)/(p[i]*p[j])
                check(diff>=-1e-10)
                score+=diff/len(a)
            near(score,weights@(lam**steps))
            check(score>=(1-D.trace()/len(a))**steps-1e-10)
            for cutoff in [.2,.6,.97]:
                check(score-eq+1e-10>=cutoff**steps*
                      weights[(lam>=cutoff)&(lam<=1-1e-9)].sum())
            Y=1-lam**steps
            ratio=(weights@Y)**2/(weights@(Y**2))
            check(ratio>=lower-1.e-10)
            lower=ratio
        print("SC16-26 finite test",beta,"limit",round(eq,7),"eta",round(lower,7))
    check(np.allclose([(1-x)**2/((1-x)**2) for x in (0.,.9,.999999)],1.))

if __name__ == "__main__":
    geometry()
    lift()
    information()
    tests()
    print(nchecks,"finite scalar comparisons passed. No physical sampling.")
