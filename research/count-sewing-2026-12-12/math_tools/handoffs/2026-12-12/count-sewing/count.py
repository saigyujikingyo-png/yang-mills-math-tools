"""Deletion weights, conditional spectra, thresholds and the local cover."""
import itertools
import numpy as np
from math import comb,log,exp,sqrt,atanh
from numpy.polynomial.legendre import leggauss

def z2():
    # Same 2 x 2 periodic gauge quotient as strip-continuation/upper.py.
    signs=lambda n:np.array(list(itertools.product([1,-1],repeat=n)),dtype=np.int64)
    X=np.ones((32,8),dtype=np.int64)
    X[:,[2,4,5,6,7]]=signs(5)
    g=signs(4)
    idx=np.arange(8)
    L=g[:,idx//2]*g[:,(idx//2)^(1+idx%2)]
    assert len(np.unique((X[:,None,:]*L[None,:,:]).reshape(-1,8),axis=0))==256
    M=sum((X[:,2*v]*X[:,2*(v^1)+1]*X[:,2*(v^2)]*X[:,2*v+1]<0).astype(int)
          for v in range(4))
    ne=(X[:,None,None,:]*L[None,:,None,:]*X[None,None,:,:]<0).sum(axis=-1)
    E=np.exp2(-2.*ne)
    W=np.exp2(-M.astype(float))
    return W[:,None]*W[None,:]*E.mean(1)/32, W,E

def raw():
    T,W,E=z2()
    states=32
    # Full integration of the removed middle slice and both temporal gauges.
    product=np.bitwise_xor.outer(np.arange(16),np.arange(16))
    drop=np.zeros_like(T)
    for x in range(states):
        # axes B,g,h,C
        price=E[x].T[:,:,None,None]*(W[:,None,None,None]**2)*E[:,None,:,:]
        rectangle=E[x,product,:][None,:,:,:]
        O=rectangle/price
        assert np.array_equal(price*O,np.broadcast_to(rectangle,price.shape))
        drop[x]=W[x]*W*(price*O).mean(axis=(0,1,2))/states
    assert np.array_equal(drop,T)
    # Each block is exactly integrated. Keep both boundary half-weights.
    eig=np.linalg.eigvalsh(T)
    assert eig.min()>0
    base=T/eig.max()
    drop=drop/eig.max()
    strips=0
    for m in (1,2,3,4,5):
        for mask in itertools.product([0,1],repeat=m):
            C=np.eye(states)
            for bit in mask:
                C=C@(drop if bit else base@base)
            assert abs(C-np.linalg.matrix_power(base,2*m-sum(mask))).max()<1e-13
            strips+=1
    return eig/eig.max(),dict(integrated_terms=states**3*16**2,disjoint_layouts=strips)

def elementary(values):
    m=len(values)
    e=np.zeros(m+1);e[0]=1.
    for i,v in enumerate(values):
        e[1:i+2]+=e[:i+1]*v
    return e/np.array([comb(m,j) for j in range(m+1)])

def headers():
    rng=np.random.default_rng(593)
    n=0
    for m in range(1,10):
        x=np.exp(rng.normal(0,.75,size=m))
        e=elementary(x)
        naive=np.array([np.mean([np.prod(a) for a in itertools.combinations(x,r)])
                        for r in range(m+1)])
        assert np.allclose(e,naive,rtol=1e-13,atol=1e-14)
        n+=2**m
    return n

def check_table(t,m):
    # Integer spacing with an even longer original circle.
    N=2*m
    R=N*2+2
    E=-np.log(t)
    Z=lambda length:float(np.sum(t**length))
    F=np.log([Z(R-j) for j in range(N+1)])
    J=F[0]+F[-1]-2*F[m]
    Jmicro=F[m-1]+F[m+1]-2*F[m]
    curv=np.diff(F,n=2)
    assert min(curv)>-3e-13
    assert abs(curv@np.minimum(np.arange(1,N),N-np.arange(1,N))-J)<3e-12
    k=np.arange(m+1)
    kk=k[:,None]+k[None,:]
    gk=k/m
    errors=[]
    def tag(u,pr):
        # independently generate the table by summing endpoints and energy
        tab=pr[:,None]*pr[None,:]*np.exp(u*kk+F[kk])
        tab=tab/tab.sum()
        P=np.exp((E[:,None]+u)*k[None,:])*pr[None,:]
        roots=np.exp(-R*E)*P.sum(axis=1)**2
        roots=roots/roots.sum()
        p=P/P.sum(axis=1,keepdims=True)
        means=p@gk
        errors.append(abs(tab-p.T@(roots[:,None]*p)).max())
        mu=roots@means
        v=roots@((means-mu)**2)
        bias=mu-.5
        det=tab[0,0]*tab[-1,-1]-tab[0,-1]**2
        assert abs(det-tab[0,-1]**2*np.expm1(J))<3e-13
        assert det<=v+1e-13
        assert abs(gk@tab@gk-mu**2-v)<2e-13
        zz=(bias*bias+v)/pr[0]**2
        if zz<1:
            assert J<=4*atanh(zz)+1e-12
        dy=np.sum(tab*(gk[:,None]-mu)*kk)
        var=np.sum(tab*(gk[:,None]-mu)**2)
        assert abs(dy-m*(var+v))<1e-12
        assert dy>=m*(pr[0]/2-bias**2)-1e-12 and dy<=m/2+1e-12
        return mu,v,dy
    bybin=np.array([comb(m,j)/2**m for j in range(m+1)])
    priors=[bybin,np.ones(m+1)/(m+1)]
    if m>1:
        priors.append(np.array([.25]+[.5/(m-1)]*(m-1)+[.25]))
    for pr in priors:
        for u in (-3.,-.25,0.,.22,3.):
            mu,v,dy=tag(u,pr)
            if pr is bybin:
                assert abs(dy-mu*(1-mu)-(N-1)*v)<5e-13
                assert Jmicro<=4*atanh(min(.99999999999,4*(v+(mu-.5)**2)))+5e-12
    # Integrate the probability rather than the unnormalized partition.
    # Nodes r=logit p with dr=dp/(p(1-p)).
    x,ww=leggauss(80)
    Q=Qstable=0.
    coeff=np.array([comb(N,j) for j in range(N+1)])*np.exp(F)
    for p,wt in zip((1+x)/2,ww/2):
        laws=coeff*p**np.arange(N+1)*(1-p)**np.arange(N,-1,-1)
        laws/=laws.sum()
        d=np.arange(N+1)/N
        mu=laws@d
        # Conditional on the total, two separate coordinates are hypergeometric.
        v=laws@(d*(N*d-1)/(N-1))-mu**2
        Q+=wt*(N-1)*v/(p*(1-p)*mu*(1-mu))
        den=p+(1-p)*t
        tilted=t**(R-N)*den**N
        tilted/=tilted.sum()
        y=(1-t)/den
        Qstable+=wt*(N-1)*(tilted@(y-tilted@y)**2)/((tilted@(1/den))*(tilted@(t/den)))
    assert abs(Q-curv.sum())<3e-10
    assert abs(Qstable-curv.sum())<3e-12
    return len(errors),max(errors),float(abs(Qstable-curv.sum()))

def cover():
    count=0
    tight=0
    worst=0.
    for t in range(8,8*13,8):
        for U in range(2*t,2*t+32*8,8):
            pts={U//2}
            s=t
            while s<=U//2:
                pts.add(s)
                if 3*s//2<=U//2:pts.add(3*s//2)
                s*=2
            pts=sorted(pts)
            assert all(s%2==0 for s in pts) and all(2*y<=3*x for x,y in zip(pts,pts[1:]))
            for x in range(t+1,U):
                q=sum(max(0,min(x-s,2*s-x)) for s in pts)
                h=min(x-t,U-x)
                assert h<=4*q
                tight+=int(4*q==h)
                count+=1
                worst=max(worst,h/q)
    return dict(knots=count,tight=tight,ratio=worst)

def verify():
    spec,rawcount=raw()
    trials=[check_table(t,m) for m in range(1,7) for t in
            (spec,np.exp(-np.array([0,.01,.05,.125,.5])),np.array([1.,.67,.67,.5]))]
    return dict(physical=rawcount,subsets=headers(),tables=sum(n for n,_,_ in trials),
                max_entry_error=float(max(v for _,v,_ in trials)),
                slope_integrals=len(trials),integral_error=max(v for _,_,v in trials),
                tents=cover())
