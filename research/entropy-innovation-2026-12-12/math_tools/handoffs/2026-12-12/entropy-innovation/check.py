#!/usr/bin/env python3
"""Self-contained cross-checks, no I/O or sampling. Python 3.10+, NumPy, SciPy."""
from fractions import Fraction as F
from itertools import product
from math import exp, log, sqrt, cos, erf
import numpy as np
from scipy.special import ive, logsumexp


def upper(a, b, tol=1e-10):
    if not np.all(np.asarray(a) <= np.asarray(b) + tol):
        raise AssertionError((a, b, tol))


def same(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def qchecks():
    # R51 high-subset and momentum budget, independent rational comparisons
    assert F(6, 136) - (F(1, 2)-F(3, 272))/9 < -F(1, 100)
    assert F(1, 1189) > F(1, 1200)
    assert F(8, 9)**7 < F(1, 2)
    assert 192*(F(1, 100)-F(1, 1200)) > 1
    assert F(3, 8)-F(3, 192)-F(1, 64) == F(11, 32)
    assert 1 + F(11, 32) > F(4, 3)
    assert F(3, 1)/F('2.299188') > F('1.3048')
    assert F(3, 1)/F('2.510363') > F('1.1950')
    # exp(7/4)<6 via geometric tail, so 8/exp(7/4)>4/3.
    total = term = F(1)
    for j in range(1, 12):
        term *= F(7, 4*j)
        total += term
    assert total + term*F(7, 48)/(1-F(7, 52)) < 6
    # Exact mixed partial coefficient for each support.
    count = 0
    for n in range(1, 10):
        c = [F(i+5, i+2) for i in range(n)]
        def mul(seq):
            v = F(1)
            for z in seq:
                v *= z
            return v
        for mask in range(1, 1 << n):
            terms = []
            k = mask
            while k:
                terms.append(mul(c[j] for j in range(n) if k >> j & 1))
                k = (k-1) & mask
            assert sum(terms) == mul(1+c[j] for j in range(n) if mask >> j & 1)-1
            count += 1
    # Gaussian (S2), multiplicities and order labels.
    for n in range(1, 65):
        r = F(n, 65)
        beta = r/(1-r*r)
        d = r*r/(beta*(1+r)**2)
        residual = (2*r/(1+r)-r)**2+(2*r/(1+r)-1)**2
        residual += 2*r*(2*r/(1+r)-r)*(2*r/(1+r)-1)
        assert 4*d+residual == 1-r*r
    print("rational support identities", count, "S2 Gaussian splits", 64)


def vin(T):
    return T/np.linalg.eigvalsh(T)[-1]


def entropy(logits):
    p = logits[logits > 0]
    return -p @ np.log(p)


def noisy(mu, sig, eps, tau, deg):
    # Two signals, with a genuinely correlated second signal.
    w = mu.reshape(-1)
    x, y = (s.reshape(-1) for s in sig)
    nodes, weights = np.polynomial.hermite.hermgauss(deg)
    g = (x[:, None]+tau*sqrt(2)*nodes[None, :]).reshape(-1)
    wg = (w[:, None]*weights[None, :]/sqrt(np.pi)).reshape(-1)
    L = np.log(w)[None, :] - ((g[:, None]-x[None, :])/tau)**2/2
    post = np.exp(L-logsumexp(L, axis=1)[:, None])
    nu = 1 - 0.5*wg @ ((post @ y)**2)
    d0 = exp(-2*eps**2*tau**2)
    p0 = (1-d0)/2
    def hh(p):
        return -p*np.log(p)-(1-p)*np.log1p(-p)
    h1 = hh((1-d0*abs(w @ np.exp(2j*eps*x)))/2)
    h2 = wg @ hh((1-d0*np.abs(post @ np.exp(2j*eps*y)))/2)
    return nu, h1+h2-2*hh(p0)


def rectangle(T, R, m, base):
    # A finite analogue of the exact two-wall law. Unit time spacing.
    assert np.min(T)>0 and np.linalg.eigvalsh(T)[0]>0
    l, n = R//4, R//4-m
    ks = [np.linalg.matrix_power(T, j) for j in range(R+1)]
    Z = np.trace(ks[R])
    mus = {j:ks[j]*ks[R-j].T/Z for j in range(l, R//2+1)}
    sm = {j:np.sum(mu*np.log(ks[j]/ks[R-j]))
          for j, mu in mus.items()}
    costs = {}
    for d in range(l, R//2):
        Pi = ks[d][:,:,None]*T[None,:,:]*ks[R-d-1][:,None,:]/Z
        qd = np.sqrt(mus[d])[:,:,None]*T[None,:,:]*np.sqrt(mus[d+1])[:,None,:]
        same(Pi.sum(), 1)
        same(Pi.sum(axis=2), mus[d])
        same(Pi.sum(axis=1), mus[d+1])
        upper(qd.sum(), 1)
        k = (Pi*np.log(Pi/qd)).sum()
        upper(0, k)
        same(2*k, sm[d]-sm[d+1])
        costs[d] = k
    same(sum(costs.values()), sm[l]/2)
    upper(sum(costs.values()), log(np.trace(ks[l]))-log(Z)/2)
    mapt = {}
    # U_i = b_i(X_1) - b_i(X_2), one spatial reflection of the other.
    for u, v in product(range(m+1), range(l, l+n+1)):
        f = []
        for b in (base, base[::-1]):
            f.append(((ks[u+1]*b) @ ks[v-1] - (ks[u+2]*b) @ ks[v-2])/ks[u+v])
        f = np.array(f)
        mu = mus[u+v]
        same(np.sum(f*mu,axis=(1,2)), 0)
        d = np.sum(f**2*mu, axis=(1,2))
        same(d[0], d[1])
        upper(d[0], 1)
        mapt[u,v] = d[0], f/sqrt(d[0])
    q = mapt[m,l+n][0]
    B = 1/sqrt(q)
    tau = 2.5
    eps = .28/(B+tau)
    p = eps**2*(B**2+tau**2)
    M = 2
    J = exp(-2*eps**2*tau**2)*np.sinc(2*B*eps/np.pi)**2 * log((1-p)/p)
    sec = 1/cos(2*B*eps)**2
    t, zeta = l-1, .3
    L = t/(1-zeta)
    z = np.trace(ks[t])
    tail = 2**M*exp(-L*zeta)
    table = {}
    av = np.zeros(5)
    def weight(i, k):
        return (0.5 if i in (0,k) else 1)/k
    qerr = 0
    for (u,v),(D,F1) in mapt.items():
        mu = mus[u+v]
        upper(q, D)
        upper(np.max(abs(F1)), B)
        rows = [np.stack((np.cos(eps*f),np.sin(eps*f)), axis=-1) for f in F1]
        X = np.einsum("xyi,xyj,xy->xyij", *rows, np.sqrt(mu)).reshape(*T.shape, -1)
        same((X**2).sum(), 1)
        ex = 1-np.einsum("ija,ik,kja->",X,T,X)
        ey = 1-np.einsum("ija,jk,ika->",X,T,X)
        K = X.reshape(-1, 4)
        S = entropy(np.linalg.eigvalsh(K.T @ K))
        upper(S, L*(ex+ey)+log(z*z+tail))
        nu, sn = noisy(mu, F1, eps, tau, 64)
        nu2, sn2 = noisy(mu, F1, eps, tau, 96)
        qerr = max(qerr, abs(nu-nu2),abs(sn-sn2))
        upper(M*eps**2*J*nu, sn, 1e-9)
        upper(sn, S, 1e-9)
        table[u,v] = X, ex, ey
        av += weight(u,m)*weight(v-l,n)*np.array([ex,ey,S,nu,1])
    steps = 0
    for (u,v), (X, ex, ey) in table.items():
        D, fi = mapt[u,v]
        d = u+v
        for fl in [0,1]: # right, left
            key = (u+fl,v+1-fl)
            if key not in table:
                continue
            X2, ex2, ey2 = table[key]
            D2, fi2 = mapt[key]
            Pi = ks[d][:,:,None]*T[None,:,:]*ks[R-d-1][:,None,:]/Z
            if fl:
                ov = np.einsum("ija,ik,kja->", X,T,X2)
                e = (ex+ex2)/2
                delta = fi.transpose(0,2,1)[:,:,:,None]-fi2.transpose(0,2,1)[:,:,None,:]
            else:
                ov = np.einsum("ija,jk,ika->", X,T,X2)
                e = (ey+ey2)/2
                delta = fi[:,:,:,None]-fi2[:,:,None,:]
            exact = (Pi*delta**2).sum(axis=(1,2,3))
            same(exact, 2*(1-sqrt(D2/D)))
            upper(e, 1-ov)
            upper(1-ov,costs[d]+eps**2*sec*exact.sum()/2)
            upper(exact, log(D/D2))
            steps += 1
    ex,ey,S,nu,one = av
    same(one,1)
    upper(ex+ey,2*log(z)/n+eps**2*M*sec/2*(1/m+1/n)*log(1/q))
    lhs = M*eps**2*(J*nu-L/2*sec*(1/m+1/n)*log(1/q))
    upper(lhs,(2+2*L/n)*log(z)+np.log1p(tail))
    upper(qerr, 2e-8)
    return len(table), steps, qerr


def matrices():
    tab = 0
    steps = 0
    e = 0
    for dim, boost, m in product([3,4], [1.5,3.5,7.0], [2,3]):
        b = np.linspace(-.36,.43,dim)
        b[0] += .32
        P = np.arange(1,dim**2+1).reshape(dim,dim)
        P = ((5*P+3*P.T)%11+2.)/11
        G = P.T @ P
        T = vin(G+G[::-1,::-1]+boost*dim*np.eye(dim))
        nt,ns,err = rectangle(T,32,m,b)
        tab += nt
        steps += ns
        e = max(e,err)
    print("finite rectangle nodes", tab, "edges", steps,
          "64 vs 96 Gauss-Hermite max delta < 2e-8")


def alias():
    # Exhaust the hidden triples, keeping every character.
    for L in range(2,5):
        bits = np.arange(1 << (3*L), dtype=np.int32)[:, None]
        a,b,c = np.split(1-2*((bits>>np.arange(3*L))&1), 3, axis=1)
        X = (a[:,:,None,None]*b[:,None,:,None]*c[:,None,None,:]).reshape(len(bits),-1)
        assert np.array_equal(X.T@X, len(bits)*np.eye(L**3))
        assert np.unique(X, axis=0).shape[0] == 2**(3*L-2)
    for L in [16,64,256,1024]:
        d = erf(1/(sqrt(2)*log(L)))
        print("alias L=%d, noisy nu upper %.9g" % (L,6*log(2)/(L*L*d*d)))


def sphere():
    # Continuous three-sphere variational checks, not certified eigenvalue
    # enclosures. Use sqrt-weights and a QR basis before diagonalization.
    j = np.arange(1,257)
    theta = np.pi*j/257
    t = np.cos(theta)
    s = 1-t*t
    radius = np.sqrt(s)
    degrees = np.arange(9)
    B = np.cos(theta[:,None]*degrees)
    Bt = np.sin(theta[:,None]*degrees)*degrees/radius[:,None]
    for H in [0.,.25,1.,2.,4.,6.,8.,10.,6*2.299188,6*2.510363,20.]:
        wi = s*np.exp(H*(t-1))
        wi /= wi.sum()
        W = np.sqrt(wi)[:,None]
        radial = B[:,1:] - wi @ B[:,1:]
        G = np.linalg.qr(W*radial, mode="reduced")[1]
        derivative = np.linalg.solve(G.T,(W*radius[:,None]*Bt[:,1:]).T).T
        rr = np.linalg.eigvalsh(derivative.T @ derivative)[0]
        G = np.linalg.qr(W*radius[:,None]*B, mode="reduced")[1]
        f = np.linalg.solve(G.T,(W*B).T).T
        df = np.linalg.solve(G.T,(W*(-t[:,None]*B+s[:,None]*Bt)).T).T
        aa = np.linalg.eigvalsh(df.T @ df + 2*(f.T @ f))[0]
        est = (3+sqrt(9+32*H*H/25))/2
        upper(est, min(rr,aa), 1e-7)
        if H == 0:
            same([rr,aa], [3,3])
    print("sphere 11 fields, 22 restricted Rayleigh minima checked")
    for be in [2.299188,2.510363,32.]:
        c = lambda x: 2*ive(1,x)/x
        m = ive(2,6*be)/ive(1,6*be)
        J = 6*(1-m)-2+m*m+m**4
        upper(0,J)
        z = log(c(be)/c(6*be))-be*J
        print("SU2 beta %.6f, min colour %.9f, log U/b before holonomies %.9f"
              % (be,3/be,z))


def tree(L):
    V = int(np.prod(L))
    idx = list(product(*(range(d) for d in L)))
    def move(x, j):
        return tuple((z+(i==j))%L[i] for i,z in enumerate(x))
    def plaquette(x, i, j):
        return ((x,i),(move(x,i),j),(move(x,j),i),(x,j))
    # For a yz torus indexed by (iy,iz), use a line in y at z=0
    # and all z lines rooted in it. Use the same parent rule in dual.
    def parent(y,z):
        if z:
            return (y,z-1), 2
        if y:
            return (y-1,0), 1
        return None
    rows = {}
    for x in idx:
        i,y,z = x
        if i+1 < L[0]:
            for h in [1,2]:
                rows[x,0,h] = plaquette(x,0,h)
        if i == 0 and (y or z):
            rows[x,1,2] = plaquette(x,1,2)
        if i == L[0]-1 and (y or z):
            (p,q),h = parent(y,z)
            s = (i,p,q)
            rows[s,0,h] = plaquette(s,0,h)
    assert len(rows) == 2*V-2
    def pivot(face, link):
        live = [r for r,val in rows.items() if link in val]
        assert live == [face], (live,face,link)
        rows.pop(face)
    for y,z in reversed(list(product(range(L[1]),range(L[2])))):
        if y or z:
            (p,q), h = parent(y,z)
            pivot(((L[0]-1,p,q),0,h), ((L[0]-1,y,z),0))
    for i in range(L[0]-1,0,-1):
        for y,z,h in product(range(L[1]),range(L[2]),[1,2]):
            pivot(((i-1,y,z),0,h), ((i,y,z),h))
    for y,z in product(range(L[1]),range(L[2])):
        if y or z:
            _,h = parent(y,z)
            pivot(((0,y,z),1,2), ((0,y,z),3-h))
    assert not rows
    return 2*V-2


def finite_group():
    # Small exactly enumerable Z2 example, algebra audit only. Every
    # plaquette uses 4 distinct links even on this 2^3 graph.
    v = list(product([0,1],repeat=3))
    def move(x,h):
        return tuple(j^(h==i) for i,j in enumerate(x))
    edges = list(product(v,range(3)))
    tree_edges = {(x,x.index(1)) for x in v if any(x)}
    free = [e for e in edges if e not in tree_edges]
    n = len(free)
    assert n == 17
    def bit(e):
        if e in tree_edges:
            return 0
        return 1<<free.index(e)
    faces = [bit((x,i))^bit((move(x,i),j))^bit((move(x,j),i))^bit((x,j))
             for x in v for i in range(3) for j in range(i+1,3)]
    ids = np.arange(1<<n, dtype=np.uint32)
    parity = np.zeros(1<<n, dtype=np.int16)
    for j in range(n):
        parity ^= ((ids>>j)&1).astype(np.int16)
    nw = np.bincount(sum(parity[ids&f] for f in faces))
    dh = np.arange(256, dtype=np.int64)
    ng = np.bincount(sum(((dh>>v.index(x))^(dh>>v.index(move(x,i))))&1
                         for x,i in edges))
    def poly(hist,t):
        return sum((int(a)*t**j for j,a in enumerate(hist)), F(0))/sum(map(int,hist))
    assert nw[0] == 8
    for t in [F(1,2), F(1,8), F(1,64)]:
        c = (1+t)/2
        ws = poly(nw,t)
        kd = poly(ng,t)/c**len(edges)
        assert ws <= c**(n-3)
        assert kd <= c**(-n)
        assert ws*kd <= c**(-3)
    print("Z2 exact check: 131072 gauge classes x 3 rational couplings")


def capacity_example():
    # Exact arithmetic for the lower certificate in EXAMPLE.md.
    a = F(1,2**20)
    M = 64**3
    exponent = (1+a/4)/(1-a/8)
    assert exponent <= F(21,20)
    # e < 11/4 from 1/3! onward, ratio <=1/4, exp(1/20)<=20/19.
    assert F(5,2) + F(1,6)*F(4,3) < F(11,4)
    assert F(11,4)*F(20,19) < 3
    assert F(11,4)**7 < 39**2
    term = total = F(1)
    for j in range(1,6):
        term *= F(9,8*j)
        total += term
    assert total>3
    assert F(4,3)/a > M
    J = F(7,2)*F(79,80)**3
    fee = F(8,3)*(F(1,4)+F(1,12))*F(9,8)/F(77,80)**2
    lb = (F(M,160)*(J-fee)-1)/F(26,9)
    assert lb > F(M,210)
    print("positive capacity: log Z(4) >", M, "/210, exact threshold")


def main():
    qchecks()
    capacity_example()
    matrices()
    alias()
    sphere()
    sizes = [(4,4,4),(4,5,6),(5,6,7),(6,6,6),(4,9,5),(8,8,8)]
    print("magnetic tree", len(sizes), "boxes,", sum(tree(z) for z in sizes), "private pivots")
    finite_group()
    print("PASS. Finite checks only. No production sampling or limit interchange.")


if __name__ == "__main__":
    main()
