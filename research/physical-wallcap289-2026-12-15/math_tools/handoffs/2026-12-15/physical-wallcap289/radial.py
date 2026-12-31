"""Finite checks for RC1–11. No Wilson Monte Carlo."""
from collections import Counter
import math
import numpy as np

seed = 287290
rng = np.random.default_rng(seed)


def unit(shape):
    x = rng.normal(size=(*shape, 4))
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def conj(x):
    return x * np.array([1, -1, -1, -1])


def mul(a, b):
    r, x, y, z = np.moveaxis(a, -1, 0)
    s, u, v, w = np.moveaxis(b, -1, 0)
    return np.stack((r*s-x*u-y*v-z*w, x*s+r*u+y*w-z*v,
                     y*s+r*v+z*u-x*w, z*s+r*w+x*v-y*u), axis=-1)


def prod(fs):
    q = np.array([1., 0., 0., 0.])
    for f in fs:
        q = mul(q, f)
    return q


def axis(a, n=1):
    q = np.zeros(4)
    q[0] = math.cos(a)
    q[n] = math.sin(a)
    return q


def norm2(x):
    return (x*x).sum(axis=-1)


def signs():
    e = 1e-3
    H = [axis(e, 1), axis(e, 2), axis(-e, 1), axis(-e, 2)]
    V = lambda y, z: H[z % 4] if y % 2 == 0 else conj(H[z % 4])
    for y in range(2):
        for z in range(4):
            p = mul(V(y, z), conj(V(y, z+1)))
            n = mul(conj(V(y-1, z)), V(y-1, z-1))
            M = np.stack([p[1:], n[1:]])
            K = 4 * (norm2(M).sum()*np.eye(3) - M.T @ M)
            assert np.linalg.eigvalsh(K).min() > 7.9*e*e
            for t in range(1, 15):
                assert norm2(prod(V(y+h,z) for h in range(t))-np.array([1,0,0,0])) <= 1.01*e*e
    return 8*14


def face():
    n = 12000
    A = rng.uniform(0.01, 0.25, n)
    def rot():
        f = rng.normal(size=(n, 3))
        f /= np.linalg.norm(f, axis=1, keepdims=True)
        a = rng.uniform(-1, 1, n)*A
        return np.concatenate([np.cos(a)[:,None], np.sin(a)[:,None]*f], axis=1)
    U, W = rot(), rot()
    Y, Z = unit((n,)), unit((n,))
    v0 = 1 - mul(Y, conj(Z))[:,0]
    vp = 1 - prod((U, Y, conj(W), conj(Z)))[:,0]
    vm = 1 - prod((conj(U), Y, W, conj(Z)))[:,0]
    assert (vp + vm - 2*v0 >= -2*A*A*v0 - 1e-13).all()
    return n


def arcs():
    d, width = 9, 29
    j, t, y = unit((3,d+1,2*d+1,width))
    # Shift time by d. Vary all three sets of edges independently.
    mixed_j = norm2(mul(j[:-1,:,:-1], y[1:,:,:-1])-mul(y[:-1,:,:-1], j[:-1,:,1:]))
    mixed_t = norm2(mul(t[:,:-1,:-1], y[:,1:,:-1])-mul(y[:,:-1,:-1], t[:,:-1,1:]))
    normal = norm2(mul(j[:-1,:-1], t[1:,:-1])-mul(t[:-1,:-1], j[:-1,1:]))
    g = unit((width,))
    coverage = Counter()
    n = 0
    for r in range(1, d+1):
        a, b = d-r, d+r
        P = [('j', h, a) for h in range(r)] + [('t',r,h) for h in range(a,b)]
        P += [('j',h,b) for h in reversed(range(r))]
        C = prod([*j[:r,a], *t[r,a:b], *conj(j[:r,b][::-1])])
        H = prod(t[0,a:d])
        W = prod(t[0,a:b])
        G = prod((H,g,conj(H)))
        W1 = prod((H, g, prod(t[0,d:b])))
        assert np.max(np.abs(mul(G,W)-W1)) < 1e-12
        assert (norm2(C-W) <= 2*r*r*normal[:r,a:b].sum(axis=(0,1)) + 1e-11).all()
        for q in range(d, d+4):
            Y0 = prod(y[0,a,l:l+width-q] for l in range(q))
            Y1 = prod(y[0,b,l:l+width-q] for l in range(q))
            def D(F):
                return norm2(mul(F[:-q],Y1)-mul(Y0,F[q:]))
            rhs = mixed_j[:r,[a,b]].sum() + mixed_t[r,a:b].sum()
            assert D(C).sum() <= 4*r*q*q*rhs + 1e-10
            assert (norm2(mul(G[:-q],Y0)-mul(Y0,G[q:])) <=
                    2*(D(W)+D(W1)) + 1e-11).all()
            for i in range(width-q):
                for edge in P:
                    for l in range(i,i+q):
                        coverage[q, i%q, edge, l] += 1
            n += width-q
    assert max(coverage.values()) == 1
    return n, len(coverage)


def scales():
    # Discrete shell sums. r very large is evaluated in log coordinates.
    samples = []
    for m in (24, 48, 96, 160, 240):
        A, delta = 1/(4*m), 1
        w = 2**m
        q = int(w / math.sqrt(math.log(w)))
        # c1 = 1. On the central log interval q*alpha is in [0.24,0.51].
        assert q <= w/4
        rmax = 2**(3*m//4)
        assert rmax <= q
        val = 0
        for n in range(m//4, 3*m//4):
            r = 2**n
            alpha = delta * min(math.log1p(r), math.log(w/(1+r))) / (w * math.sqrt(math.log(w)))
            P = axis(A, 2)
            T = axis(q*alpha)
            d2 = norm2(mul(P,T)-mul(T,P))
            assert 0.24 < q*alpha < 0.51
            assert abs(d2 - 4*math.sin(A)**2*math.sin(q*alpha)**2) < 1e-17
            val += w*w*d2/(q*q)
        samples.append(round(val / (A*A*math.log(w)**2), 5))
    assert min(samples) > 0.25 and max(samples) < 0.70
    return samples


def proj():
    n = 30000
    a, b = rng.normal(size=(2, n, 3))
    r, R = np.sort(rng.uniform(0, 3, size=(2,n)), axis=0)
    def project(x, r):
        return x*np.minimum(1, r / np.linalg.norm(x, axis=1))[:,None]
    lhs = norm2(project(a,r)-project(b,R))
    rhs = 2*norm2(a-b)+2*(r-R)**2*(norm2(a) > r*r)
    assert (lhs <= rhs+1e-13).all()
    return n


if __name__ == "__main__":
    assert __debug__
    print("seed", seed)
    print("alternating products", signs())
    print("signed mixed faces", face())
    print("arc shifts and distinct GP rows", arcs())
    print("dyadic normalized wall sums", scales())
    print("variable projections", proj())
