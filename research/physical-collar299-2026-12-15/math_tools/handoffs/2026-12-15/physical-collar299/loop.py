"""Independent finite checks of the pairing and Doob decompositions.

Real-valued matrix checks are floating point. The lower bound on the
reflection average is proved with exact rationals and integer square roots.
"""
from fractions import Fraction as F
from itertools import product
import math
import numpy as np

rng = np.random.default_rng(29903)
log = np.log


def equal(a, b, tol=3e-9):
    a, b = np.asarray(a), np.asarray(b)
    assert np.max(np.abs(a-b)) < tol, (np.min(a-b), np.max(a-b))


def kl(p, q, axis=None):
    return np.sum(p*log(p/q), axis=axis)


def clip(x, bound):
    return np.minimum(np.maximum(x, 0.), bound)


def infopair(p, bound):
    """Exact enumeration of independently paired actual joint samples."""
    p = p.reshape(len(p), -1)
    info = log(p / (p.sum(axis=1)[:, None] * p.sum(axis=0)))
    u = log(p)
    swap = (u[:, :, None, None]+u[None, None, :, :]
            -u[:, None, None, :]-u.T[None, :, :, None])
    score = np.sum(p[:, :, None, None]*p[None, None, :, :] *
                   clip(np.minimum(info[:, :, None, None], swap), bound))
    assert score <= np.sum(p*clip(info, bound))+1e-9 <= score+3+1e-9
    return info, score


def build(L, W, R):
    p = (L[:, :, None]*W[None, :, :]*R.T[:, None, :])
    equal(p.sum()/np.trace(L@W@R), 1.)
    return p/p.sum()


def perron(M):
    ev, U = np.linalg.eig(M)
    j = ev.real.argmax()
    f = abs(U[:, j].real)
    lam = ev[j].real
    equal(M@f/(lam*f), 1.)
    return lam, f


def orbit(L, W, R, b, mirror=False):
    p = build(L, W, R)
    M = L@W@R
    lam, f = perron(M)
    gamma = float(log(lam/np.trace(M)))
    D = M/lam
    y = float(log(np.linalg.norm(D)))
    for _ in range(6):
        assert y >= -1e-10
        D = D@D
        z = float(log(np.linalg.norm(D)))
        assert z <= 2*y+1e-9
        y = z
    equal(np.trace(D), 1., 2e-5)
    a, sa = infopair(p, b)
    ab, sb = infopair(p.sum(2), b)
    ac, sc = infopair(p.sum(1), b)
    assert sa <= sb+sc+clip(gamma, b)+9.00000001
    u = R@f
    v = W@u
    kernels = [L*v/(lam*f[:, None]), W*u/v[:, None], R*f/u[:, None]]
    edges = [p.sum(2), p.sum(0), p.sum(1).T]
    scores = []
    bill = 0.
    for joint, kernel in zip(edges, kernels):
        equal(kernel.sum(1), 1.)
        r = log(kernel*joint.sum(1)[:, None]/joint)
        equal(np.sum(joint*np.exp(r)), 1.)
        assert np.sum(joint*r) <= 1e-9
        bill -= np.sum(joint*r)
        scores.append(r)
    diff = a.reshape(p.shape)-ab[:, :, None]-ac[:, None, :]
    equal(diff, gamma+scores[0][:, :, None]+scores[1][None, :, :]+scores[2].T[:, None, :])
    equal(np.sum(p*diff), gamma-bill)
    if mirror:
        assert gamma <= 1e-9
    return float(np.sum(p*a.reshape(p.shape)))


def normalize(L, R, g):
    T = (L*np.exp(.5*g[:, None]), R.T*np.exp(-.5*g[:, None]))
    return [x/np.linalg.norm(x, axis=0) for x in T]


def split(A, mu):
    q = np.sqrt(mu)
    U, s, V = np.linalg.svd(A*q, full_matrices=False)
    x = U*np.sqrt(s)
    y = V.T*np.sqrt(s)/q[:, None]
    equal(x@y.T, A)
    dx = np.linalg.norm(x, axis=1)
    dy = np.linalg.norm(y, axis=1)
    equal(dx@dx, s.sum())
    equal(mu@(dy*dy), s.sum())
    return dx, dy, s.sum()


def price(L, W, R, info, b):
    p = build(L, W, R)
    nu = (p.sum((0, 2)), p.sum((0, 1)))
    marg = p.sum((1, 2))
    pc = p.sum(0)
    post = p/pc
    g = rng.normal(size=len(L))
    klinc = 0.
    gstar = g.copy()
    for _ in range(500):
        U = []
        for X, sign, y in zip((L, R.T), (1, -1), nu):
            A = X**2
            U.append(A@(y/(np.exp(sign*gstar)@A)))
        new = .5*log(U[1]/U[0])
        new -= new.mean()
        if np.max(abs(new-gstar)) < 1e-12:
            break
        gstar = new
    else:
        raise AssertionError('balancing did not converge')
    k1, k2 = normalize(L, R, g)
    j1, j2 = normalize(L, R, gstar)
    equal(j1**2@nu[0], j2**2@nu[1])
    d = -log(k1.T@k2)
    dstar = -log(j1.T@j2)
    equal(np.sum(pc*(d-dstar)), .5*(kl(j1**2, k1**2, 0)@nu[0]+kl(j2**2, k2**2, 0)@nu[1]))
    test = rng.uniform(.01, 1., p.shape)
    test /= test.sum(0)
    equal(.5*(kl(test,k1[:, :, None]**2,0)+kl(test,k2[:, None, :]**2,0)),
          d+kl(test,post,0))
    ix, sx = infopair(p, b)
    one = np.sum(p.sum(2)*infopair(p.sum(2), b)[0])
    two = np.sum(p.sum(1)*infopair(p.sum(1), b)[0])
    for single, y, arm in zip((p.sum(2),p.sum(1)), nu, (k1,k2)):
        klinc += kl(single, y*arm**2)
    equal(np.sum(pc*d), info-.5*(one+two-klinc))
    l1, r1, t1 = split(k1, nu[0])
    l2, r2, t2 = split(k2, nu[1])
    q = l1*l2/(l1@l2)
    e = log((l1@l2)*r1[:, None]*r2[None, :])+d
    loss1 = log(l1[:, None]*r1/k1)
    loss2 = log(l2[:, None]*r2/k2)
    assert min(loss1.min(),loss2.min(),e.min()) > -1e-9
    equal(ix.reshape(p.shape), e-loss1[:, :, None]-loss2[:, None, :]+log(q/marg)[:, None, None])
    equal(info+kl(marg,q)+np.sum(p*(loss1[:, :, None]+loss2[:, None, :])), np.sum(pc*e))
    assert sx <= np.sum(pc*clip(e,b))+1.00000001
    assert info <= log(t1*t2)+np.sum(pc*d)+1e-9
    assert sx <= np.sum(pc*clip(log(t1*t2)+d,b))+2.00000001


def log_bounds(x, steps=6):
    assert x > 0
    t = (x-1)/(x+1)
    assert abs(t) < F(1, 50)
    partial = sum(2*t**(2*i+1)/(2*i+1) for i in range(steps))
    rem = 2*abs(t)**(2*steps+1)/((2*steps+1)*(1-t*t))
    return partial-rem, partial+rem


def reflect():
    # Counts, traces and discriminants determined from unnormalized weights.
    mats = (np.array([[1,1],[1,2]]),np.array([[2,2],[2,1]]))
    S = 10**20
    lo, hi = F(), F()
    docs = []
    for X,Y in product(mats,repeat=2):
        T = X@Y.T
        t = int(np.trace(T))
        z = int(t*t-4*(T[0,0]*T[1,1]-T[1,0]*T[0,1]))
        docs.append((t,z))
        r = math.isqrt(z*S*S)
        lo += t*log_bounds((1+F(r,S*t))/2)[0]/36
        hi += t*log_bounds((1+F(r+1,S*t))/2)[1]/36
    assert docs == [(7,45),(8,72),(8,72),(13,153)]
    assert F(31,100000) < lo < hi < F(32,100000)
    print('CR7 rational bracket x10^16', lo*10**16//1, hi*10**16//1+1)


def sharp():
    for n in (4, 6, 8, 10, 12, 15):
        eps = n**-5
        ii, ss = np.divmod(np.arange(n*2),2)
        row = (ii[:,None] == ii)
        col = (ss[:,None] == ss)
        L = col.astype(float)+(1-eps)*row+eps*(~col)+eps*np.eye(2*n)
        W = np.where(row & (~col),1.,n**-8)
        c = n+4+(n-1)*eps**2
        equal((L**2).sum(0),c)
        equal((L.T@L)[row & ~col],4+2*(n-1)*eps)
        assert np.linalg.eigvalsh(L).min() > eps*.99
        assert np.linalg.norm(L,'nuc')/math.sqrt(2*n*c) < 3
        vals = []
        for s in (1,2):
            if s == 2:
                r,t = np.divmod(np.arange(n*n),n)
                L = (r[:,None]==r).astype(float)+eps*(np.eye(n*n)+1.)
                H = (t[:,None]==t).astype(float)+eps*(np.eye(n*n)+1.)
                W = np.eye(n*n)+n**-10
            else:
                H = L
            bc = W*(L.T@H)
            bc /= bc.sum()
            equal(bc.sum(0), 1./len(L))
            equal(bc.sum(1), 1./len(L))
            # Integrate out one endpoint at a time.
            joint = bc/(L.T@H)
            ab = L*(H@joint.T)
            ac = H*(L@joint)
            a = ab.sum(1)
            I = np.sum(ab*log(L))+np.sum(ac*log(H))-np.sum(bc*log(L.T@H))-np.sum(a*log(a))
            x,y = normalize(L,H.T,np.zeros(len(L)))
            equal((x*x)@bc.sum(1), (y*y)@bc.sum(0))
            d = np.sum(-bc*log(x.T@y))
            lp = log(np.linalg.norm(x,'nuc')*np.linalg.norm(y,'nuc')/len(L))
            equal(lp, log((x.trace()*y.trace())/len(L)))
            assert I < d+lp+1e-10
            vals.append([I,d,lp])
        if n==15:
            equal(vals[0][:2], [log(n),log(n/4)],.25)
            equal(vals[1], [2*log(n),log(n),log(n)],.001)
            print('CA9 CA10 n=15', np.round(vals,6).tolist())


def progression():
    for k in range(2,7):
        base = 2*k+1
        n = base**k
        rad = {}
        for v in product(range(k),repeat=k):
            rad.setdefault(sum(i*i for i in v), []).append(sum(i*base**j for j,i in enumerate(v)))
        d = max(rad.values(),key=len)
        s = len(d)
        twice = {2*i%n for i in d}
        assert s*(1+k*(k-1)**2) >= k**k and len(twice)==s
        assert sum((i+j)%n in twice for i in d for j in d) == s
        # Softening, by counting the eight support patterns for two differences.
        e = F(1,n**8)
        hard = (n*n-3*n*s+3*s*s-s,3*(n*s-2*s*s+s),3*(s*s-s),s)
        assert min(hard)>=0 and sum(hard)==n*n
        z = n*sum(count*e**(3-i) for i,count in enumerate(hard))
        assert 0<z-n*s<=n**3*e
        H = (s+(n-s)*e)**3
        rel = H/z*F(n,s*s)
        assert abs(rel-1)<F(5,n**6)
        if k==2:
            d1 = np.array([int(x in d) for x in range(n)])
            d2 = np.array([int(x in twice) for x in range(n)])
            I = np.arange(n)
            diff = (I-I[:,None])%n
            L, R = np.where(d1[diff],1.,float(e)), np.where(d2[diff],1.,float(e))
            p = build(L,L,R.T)
            equal(np.trace(L@L@R.T),float(z))
            equal((L@L@R.T).sum(1),float(H))
            equal(kl(p,p.sum((1,2))[:,None,None]*p.sum(0)), log(n),2e-6)
        print('CR8',k,n,s)


if __name__ == '__main__':
    reflect()
    trials = 0
    for n,m,k in product(range(2,6),repeat=3):
        for j in range(12):
            L, W, R = [np.exp(rng.uniform(-1.7,1.7,shape))
                       for shape in ((n,m),(m,k),(k,n))]
            b = (.12,1.4,7.)[j%3]
            info = orbit(L,W,R,b)
            price(L,W,R,info,b)
            orbit(L,W@W.T,L.T,b,True)
            trials += 1
    print('CA1-8 and CR1-6',trials,'direct and',trials,'reflected')
    sharp()
    progression()
