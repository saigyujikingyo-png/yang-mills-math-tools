"""CU. Finite controls only. No claim of production sampling."""
from itertools import combinations
from math import exp, log, sqrt, atan, pi
import numpy as np


def power(a, t):
    x, v = np.linalg.eigh(a)
    return (v*np.maximum(x, 0)**t)@v.T


def resp(a, h, q):
    x, u = np.linalg.eigh(a)
    assert x.min() > 0
    h = u.T@h@u
    z = (x**q).sum()
    p = x**q/z
    S = -p@np.log(p)
    c = np.diag(h)/x
    y = x**(q/2-1)
    D = y@(h*h)@y/z-(c@p)**2
    assert D >= (p@((c-c@p)**2))-1e-9
    deriv = -q*q*((np.log(x)-p@np.log(x))*p)@c
    return S, D, deriv


def poly(a,h,q,l):
    n = np.linalg.norm(a)
    X = a/n
    Y = (h-X*(X*h).sum())/n
    W = X@X
    d = np.linalg.norm(Y)
    eye = np.eye(len(W))

    def P(t):
        e = 1.
        p = eye.copy()
        for i in range(1,l+1):
            p -= (t/i)*e*np.linalg.matrix_power(eye-W,i)
            e *= (1-t/i)
        assert 0 <= e <= (1+l)**(-t)+1e-14
        return p, e

    P1, e1 = P((q-2)/4)
    P2, e2 = P((q-2)/2)
    B = np.trace(W@P2)
    L = np.trace(Y@X@P2)
    N = np.trace(Y@P1@Y@P1)
    b = max(np.trace(W@W), B-e2)
    return N/b - max(0,abs(L)-e2*d)**2/B**2


def test():
    rng = np.random.default_rng(6004)
    nodes, weights = np.polynomial.legendre.leggauss(20)
    w = weights/2
    times = .5+nodes/2
    for size in (3,5,9):
        x = rng.normal(size=(size,4))
        gram = x@x.T/6
        T = np.exp(gram)
        for r in (3,4):
            P = power(T, (r-1)/2)
            make = lambda t: P@np.exp(t*gram)@P
            target = np.linalg.matrix_power(T,4*r)
            A = 2*log(np.trace(target))-log(np.trace(target@target))
            length = 0.
            for t,wt in zip(times,w):
                a = make(t)
                h = P@(gram*np.exp(t*gram))@P
                for k in (2,4,6):
                    H = np.linalg.matrix_power(a,k//2-1)
                    R = H@a
                    D = np.trace(h@H@h@H)/np.trace(R@R)-(np.trace(h@H@R)/np.trace(R@R))**2
                    assert abs(D-resp(a,h,k)[1])<1e-10
                s = sd = J = 0.
                for q,wq in zip(times+3,w):
                    S,D,ds = resp(a,h,q)
                    s += wq*(q-3)*S
                    sd += wq*(q-3)*ds
                    J += wq*q**3*D
                assert sd**2 <= max(0,2*s-resp(a,h,4)[0])*J+1e-10
                length += wt*sqrt(max(0,J))
                for q in (3.,3.75,4.):
                    _,D,ds = resp(a,h,q)
                    second = poly(a,h,q,10)
                    assert D-1e-10 <= second <= poly(a,h,q,3)+1e-10
                    diff = (resp(make(t+1e-5),h,q)[0]-resp(make(t-1e-5),h,q)[0])/2e-5
                    assert abs(ds-diff)<2e-8
            assert A <= length**2+1e-8
    for n in (4,100,10**6):
        assert atan(sqrt(n))<pi/2
    for side in (12,64,1024):
        for k in range(4):
            V = 2**k*side**3
            z = .5*V**(-.25)
            eps = exp(V*z**4/(1-z))-1
            assert eps<1/7 and (eps/(1-eps))**2<1/36
    # Three-dimensional spatial torus, all nonempty sets up to three edges.
    E = [(x, x[:j]+((x[j]+1)%4,)+x[j+1:]) for x in np.ndindex(4,4,4) for j in range(3)]
    # Translate and permute the first designated edge to E[0].
    count = 0
    for n in range(3):
        for a in combinations(E[1:],n):
            v = sum((E[0],)+a,())
            assert any(v.count(i)==1 for i in v)
            count += 1
    print(f"CU: 6 paths, 360 integer responses, 360 derivatives and polynomial bounds, 12 openings, {count} leaf tests.")


if __name__=="__main__":
    test()
