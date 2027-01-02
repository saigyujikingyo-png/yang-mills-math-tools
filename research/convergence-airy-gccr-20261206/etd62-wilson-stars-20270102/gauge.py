"""GS finite controls. No production sampling. Run python3 -I -B gauge.py."""
from itertools import product
from math import exp, sqrt
import numpy as np

rng = np.random.default_rng(6204)
theta = np.pi*np.arange(1,161)/161
haar = 2*np.sin(theta)**2/161
cos = np.cos(theta)

def unit(shape):
    x = rng.normal(size=(*shape,4))
    return x / np.linalg.norm(x,axis=-1,keepdims=True)

def D(q):
    return haar@np.exp(q*cos)

def moments():
    for _ in range(40):
        x = unit((12,6))
        gram = np.einsum('iek,jek->eij',x,x)
        beta = rng.uniform(.1,6.,size=6)
        used = beta*rng.uniform(0,.95,size=6)
        lo,hi = np.ones((12,12)),np.ones((12,12))
        for g,a,b in zip(gram,beta,used):
            lo *= np.exp((a-b)*g)/D(a-b)
            hi *= np.exp(a*g)/D(a)
            assert exp(b)*D(a-b)/D(a) <= (1-b/a)**(-1.5)+1e-10
        assert np.linalg.eigvalsh(hi-lo)[0] >= -1e-9
    for q in np.geomspace(1.e-4,200.,80):
        w = haar*np.exp(q*(cos-1))
        w /= w.sum()
        a = w@cos
        b = w@(cos*cos)
        assert 1-a <= 1.5/q+1.e-12
        cov = np.diag([b-a*a]+[(1-b)/3]*3)
        assert np.linalg.eigvalsh(cov)[0]>0
        assert np.trace(cov)<=min(1,3/q)+1.e-12

def mul(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+a[1:]*b[0]+np.cross(a[1:],b[1:])]

def orbit():
    for r in (1,2,5):
        for _ in range(12):
            y = unit((6*r,))+unit((6*r,))
            def rotate(g):
                return np.concatenate([mul(g,v) if i%2 else mul(v,g*[1,-1,-1,-1])
                                       for i,v in enumerate(y)])
            R = np.stack([rotate(g) for g in np.eye(4)],axis=1)
            S = (y*y).sum()
            assert np.max(abs(R.T@R-S*np.eye(4)))<1e-11
            assert np.max(abs(R.T@y.ravel()-S*np.eye(4)[0]))<1e-11
            z = rng.normal(size=24*r)
            g = unit(())
            assert abs(z@rotate(g)-g@(R.T@z))<1e-11
            # Haar invariance under representative changes.
            L = np.stack([mul(v,g) for v in np.eye(4)],axis=1)
            assert abs(np.linalg.norm(L.T@R.T@z)-np.linalg.norm(R.T@z))<1.e-11

def stars():
    for n in (4,6,8,12):
        V = list(product(range(n),repeat=3))
        sets = {v:set() for v in V}
        for v in V:
            for a in range(3):
                x = list(v)
                x[a] = (x[a]+1)%n
                sets[v].add((v,a))
                sets[tuple(x)].add((v,a))
        assert all(len(x)==6 for x in sets.values())
        for parity in (0,1):
            color = [sets[v] for v in V if sum(v)%2==parity]
            assert len(set.union(*color))==3*n**3
        I = sets[(1,0,0)]
        hits = [I & sets[v] for v in V if sum(v)%2==0 and I & sets[v]]
        assert len(hits)==6 and all(len(x)==1 for x in hits)
    d = .01
    assert 12*exp(-2*sqrt(24)*d)-24*(exp(2*sqrt(24)*d)-1)**2>10
    for t in (1.,9.,27.):
        x,y = unit((6,)),unit((6,))
        z = rng.normal(size=(6,4))
        z *= d/np.linalg.norm(z)
        a = -((z-t*(x+y))**2).sum()/(2*t)
        b = -(z*z).sum()/(2*t)+(z*(x+y)).sum()-6*t-t*(x*y).sum()
        assert abs(a-b)<1e-11

def transfer():
    eps = .002
    for k in (0.,1.,7.,80.):
        u = 1/(48*(k+3))
        t = 256/u
        assert 5*t*((2-eps)**2-2*eps)-2*(u*t+1)>=18*t
        assert 1/(24*u)-1>k+1
        assert 4*3/(18*t)<1/t
        # Conditional projections onto nested orbit partitions.
        y = rng.normal(size=(4,5,7,12))
        v = y.reshape(-1,12)
        def cov(a):
            w = a.reshape(-1,12)
            w = w-w.mean(0)
            return w.T@w/len(w)
        whole = cov(v)
        coarse = cov(y.mean((1,2)))
        fine = cov(y.mean(2))
        assert np.min(np.linalg.eigvalsh(fine-coarse))>=-1.e-12
        assert np.min(np.linalg.eigvalsh(whole-fine))>=-1.e-12

if __name__=="__main__":
    moments()
    orbit()
    stars()
    transfer()
    print("GS: 40 joint kernels, 80 orbit moments, 36 quaternion stars, 4 torus, 3 tilts, 4 nested projections.")
