"""NR: finite SU(2) checks only, not a Wilson simulation."""
import numpy as np

def mul(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:], a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]

def inv(a):
    return a*np.array([1,-1,-1,-1])

def unit(x):
    return x/np.linalg.norm(x)

rng=np.random.default_rng(62001)
basis=np.eye(4)

def qm(k):
    # Gauss-Chebyshev quadrature of second kind, normalized.
    angles=np.arange(1,513)*np.pi/513
    x=np.cos(angles)
    w=np.exp(k*(x-1))*np.sin(angles)**2*(2/513)
    return w.sum(), w@x/w.sum(), w@(1-x**2)/(3*w.sum())

def reflection():
    for beta in (1.,3.,10.,20.,100.,500.):
        for q in (.1,.3,.6,.9):
            den=qm(beta)[0]
            num=qm((1-q)*beta)[0]
            assert (num/den)**6<=(1-q)**(-9)
    # A Gram product with a common vertex, repeated for six edges.
    for i in range(12):
        p=rng.normal(size=(14,6,4))
        p/=np.linalg.norm(p,axis=-1,keepdims=True)
        g=np.einsum('iek,jek->eij',p,p)
        kernels=np.array([np.ones_like(g),2*g,4*g*g-1])
        prod=np.prod(kernels[rng.integers(0,3,size=6),np.arange(6)],axis=0)
        assert np.linalg.eigvalsh(prod)[0]>-1e-9

def star(theta):
    # Outward coordinates at a vertex. e,f and the two complementary links.
    x=np.array([unit(rng.normal(size=4)) for _ in range(6)])
    r=unit(rng.normal(size=4))
    s=mul(inv(x[1]),mul(x[0],r))
    est=mul(unit(2*r+.0001*rng.normal(size=4)),inv(unit(2*s+.0001*rng.normal(size=4))))
    assert np.linalg.norm(est-mul(inv(x[0]),x[1]))<.01
    Y=x+np.array([unit(v+.00012*rng.normal(size=4)) for v in x])
    z=rng.normal(size=(6,4))
    z/=np.linalg.norm(z)
    z[0]+=theta*basis[0]
    z[1]+=theta*mul(basis[1]-basis[0],est)
    eta=sum(mul(v,inv(w)) for v,w in zip(z,Y))
    assert np.linalg.norm(eta/theta-2*mul(basis[1],inv(x[0])))<.1
    k=np.linalg.norm(eta)
    q=unit(rng.normal(size=4))
    assert abs(eta@q-sum(v@mul(q,w) for v,w in zip(z,Y)))<1.e-9
    rad=mul(unit(z[0]),inv(Y[0]))
    perpendicular=rad-(rad@eta)*eta/(k*k)
    assert np.linalg.norm(perpendicular)>=1
    _,mean,var=qm(k)
    assert abs(var-mean/k)<1.e-12
    assert var*(perpendicular@perpendicular)>1/(6*theta)
    # The Ward matrix acts on a graph with extra edges, so Z^+ is nonlocal.
    edges=[(0,i) for i in range(1,7)]+[(1,2),(2,3),(3,4),(4,5),(5,6),(6,1)]
    src=np.vstack((z,rng.normal(size=(6,4))))
    def ward(p):
        t=np.zeros((len(edges),4,7,3))
        for j,(a,b) in enumerate(edges):
            for i,v in enumerate(basis[1:]):
                t[j,:,a,i]=mul(v,p[j])
                t[j,:,b,i]=-mul(p[j],v)
        return t.reshape(-1,21)
    M=ward(src)
    d=np.zeros_like(src)
    d[0]=unit(src[0])
    assert np.linalg.norm(M.T@d.ravel())<1.e-9
    N=ward(d)@np.linalg.pinv(M)
    assert np.linalg.norm(N)**2*np.linalg.norm(src[0])**2<=3+1.e-9

def averages():
    for _ in range(60):
        # Condition first on the full readout, then on each readout event.
        G=rng.normal(size=(12,10,10))
        S=G@G.swapaxes(1,2)/10
        p=rng.uniform(size=12)
        p/=p.sum()
        thresh=.65
        lhs=p@(np.maximum(np.linalg.eigvalsh(S)-thresh,0)**2).sum(1)
        d=np.diagonal(S,axis1=1,axis2=2)
        events=d>.5
        prob=p@events
        rhs=prob@(np.maximum((p@(events*d))/np.maximum(prob,1.e-12)-thresh,0)**2)
        assert lhs>=rhs-1e-10

if __name__=="__main__":
    reflection()
    for t in (256.,300.,400.,500.):
        for _ in range(10):
            star(t)
    averages()
    print("NR: 24 Haar ratios, 12 reflection kernels, 40 star and Ward checks, 60 conditional Jensen bounds.")
