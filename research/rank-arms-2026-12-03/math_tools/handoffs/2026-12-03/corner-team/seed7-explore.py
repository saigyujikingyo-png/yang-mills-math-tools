"""Finite-matrix identities and a nearest-neighbour spectral stress test."""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import asinh, exp, log, pi, sin, sinh, sqrt

import numpy as np


def adj(x):
    return x.conj().T


def hs2(x):
    return np.vdot(x, x).real


def same(a, b):
    assert np.allclose(a, b, atol=2e-11, rtol=2e-10), (a, b)


def windows():
    for n in range(-24, 25):
        x = Fraction(n, 3)
        a = {b for b in range(-20, 20) if b <= x < b + 2}
        assert len(a) == 2
        for k in range(-3, 4):
            y = x + Fraction(k, 3)
            assert any(b <= y < b + 2 for b in a)


def finite(rng, n=7, labels=5):
    P, w, eta = 16., .25, .135
    tau, late, V = 1., 3., P/4
    h = lambda u: P/2-u-w
    # A real discrete heat kernel with strictly positive entries at positive time.
    lap = np.diag(rng.uniform(.03, .18, size=n))
    for i in range(n):
        b = np.zeros(n)
        b[i], b[(i+1) % n] = 1., -1.
        lap += rng.uniform(.16, .40) * np.outer(b, b)
    e, basis = np.linalg.eigh(lap)
    T = lambda t: (basis * np.exp(-t*e)) @ basis.T
    Z = np.trace(T(P))
    gamma = T(P)/Z
    G4 = np.kron(np.eye(labels), T(P/4)/Z**.25)
    weights = rng.dirichlet(np.ones(labels))
    words = []
    for j in range(labels):
        a = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
        words.append(T(w/2) @ (a+adj(a))/sqrt(n) @ T(w/2))

    def all_matrices(v):
        D = [sqrt(p)*T((v-w)/2)@x@T(h(v)/2)/Z**.25
             for x, p in zip(words, weights)]
        B = np.hstack(D)
        R = B @ adj(B)
        S = adj(B) @ B
        same(hs2(R), hs2(S))
        rho = (G4 @ S @ G4).reshape(labels,n,labels,n)
        M = np.einsum('iaja->ij', rho)
        arm = np.array([sqrt(p)*T((v-w)/2)@x@T((P-v-w)/2)
                        for x, p in zip(words, weights)])
        kernel = T(P/2)
        assert np.min(kernel) > 0
        a = arm/kernel
        Mx = np.einsum('iyx,jyx,yx->xij', a.conj(), a, kernel**2)/np.diag(T(P))[:,None,None]
        same(Mx, np.einsum('ixjx->xij', rho)/np.diag(gamma)[:,None,None])
        same(np.einsum('x,xij->ij', np.diag(gamma), Mx), M)
        same(np.trace(M), sum(p*np.trace(T(P-v-w)@x@T(v-w)@x)/Z
                              for p, x in zip(weights, words)))
        assert sum(q*hs2(m) for q, m in zip(np.diag(gamma), Mx)) <= hs2(R)+1e-10
        # Restrict to a fixed energy-difference band in the same basis.
        ay = np.array([basis.T @ x @ basis for x in arm])
        band = abs(e[:,None]-e[None,:]) <= .37
        low = ay[:,band]
        N = low.conj() @ low.T/Z
        assert np.linalg.eigvalsh(M-N).min() > -1e-11
        assert hs2(N) <= hs2(M)+1e-11
        return M, Mx, hs2(R)

    M, Mx, K = all_matrices(tau)
    U, Ux, _ = all_matrices(late)
    assert np.linalg.eigvalsh((M-U).real).min() > -1e-11
    # Per-input coherent output cover, including non-diagonal projectors.
    prob = np.exp(-P*e)/Z
    ribbon = np.zeros((n,n), dtype=complex)
    row_sum = np.zeros_like(ribbon)
    low_mass = 0.
    rows = []
    for i, ei in enumerate(e):
        vec = np.array([sqrt(p)*basis.T@x@basis[:,i] for p,x in zip(weights,words)]).T
        vec *= np.exp(((tau+w)*ei-(tau-w)*e[:,None])/2)
        cov = vec@adj(vec)
        mask = (e <= ei+.37)
        small = vec*mask[:,None]
        left, sig, _ = np.linalg.svd(small, full_matrices=False)
        left = left[:,sig>1e-11]
        proj = left@adj(left)
        same(np.trace(proj@cov),hs2(small))
        low_mass += prob[i]*hs2(small)
        ribbon += prob[i]*proj
        row_sum += sqrt(prob[i])*cov
        rows.append(proj)
    vals, z = np.linalg.eigh(ribbon)
    cover = (z*np.sqrt(vals.clip(min=0)))@adj(z)
    same(hs2(row_sum),K)
    for p, proj in zip(prob,rows):
        assert np.linalg.eigvalsh(cover-sqrt(p)*proj).min() > -1e-9
    assert low_mass <= np.trace(cover@row_sum).real+1e-10
    assert low_mass**2 <= K*hs2(cover)+1e-10
    lam = P**-1.5/sqrt(labels)
    cost, signal = 0., 0.
    for prob, m, u in zip(np.diag(gamma), Mx, Ux):
        d, z = np.linalg.eigh(m+lam*np.eye(labels))
        root = (z*d**-.5)@adj(z)
        q = root@u@root
        signal += prob*np.trace((m+lam*np.eye(labels))@q).real
        cost += prob*hs2(q)
    same(signal, np.trace(U))
    ratio = signal / ((sqrt(K)+lam*sqrt(labels))*sqrt(cost))
    assert ratio <= 1+1e-10

    def W(x,y,u):
        return T(h(u)/2)@x@T(u-w)@y@T(h(u)/2)/sqrt(Z)

    def mixed(u,v,b):
        outer = (b*eta <= e) & (e < (b+2)*eta)
        low = e < (b+1)*eta-4*eta
        pi_b = (basis*outer)@basis.T
        rr = sum(p*x@T((h(u)+h(v))/2)@pi_b@x for p,x in zip(weights,words))
        mat = T((u-w)/2)@rr@T((v-w)/2)/sqrt(Z)
        return basis.T@mat@basis, outer, low

    def raw(u,v):
        out = np.zeros((n,n),dtype=complex)
        for px,x in zip(weights, words):
            for py,y in zip(weights, words):
                a = basis.T@W(x,y,u)@basis
                c = basis.T@W(x,y,v)@basis
                out += px*py*a*c.conj()
        return out

    uv = raw(tau,late)
    diag = raw(tau,tau).real
    same(diag.sum(), K)
    grand, tail = 0., 0.
    for b in range(int(np.floor(e[0]/eta))-1, int(np.floor(e[-1]/eta))+1):
        mat, outer, low = mixed(tau,late,b)
        same(hs2(mat), uv[np.ix_(outer,outer)].sum())
        bu = mixed(tau,tau,b)[0]
        bv = mixed(V,V,b)[0]
        grand += hs2(bu)
        assert hs2(bu[np.ix_(low,low)]) <= exp(-6*(V-tau)*eta)*hs2(bv)+1e-11
        tail += hs2(mat[low,:])
    assert grand <= 2*K+1e-10
    lv = raw(late,late).real.sum()
    mac = raw(V,V).real.sum()
    assert tail <= 2*exp((late-tau)*eta-3*(V-tau)*eta)*sqrt(mac*lv)+1e-10
    shift = 0.
    for sign in (-1.,1.):
        for px,x in zip(weights, words):
            for py,y in zip(weights, words):
                a = x@T(tau-w)@y
                shift += px*py*np.trace(T(h(tau)+sign*V)@a@T(h(tau)-sign*V)@adj(a)).real/Z
    delta = e[:,None]-e[None,:]
    same(shift, (diag*2*np.cosh(V*delta)).sum())
    assert diag[abs(delta)>eta].sum() <= exp(-V*eta)*shift+1e-10
    assert K <= grand+exp(-V*eta)*shift+1e-10
    return ratio


def two_signs():
    m = np.array([[.5,-.5],[-.5,.5]])
    same(np.trace(m), 1)
    same(np.trace(m@m), 1)
    same(np.trace(m@np.ones((2,2))/2), 0)
    same(np.trace(m@np.eye(2)/sqrt(2)), 1/sqrt(2))


def levels(P, gap):
    """One-particle lattice energies, grouped by cubic symmetry."""
    table = []
    for i,j,k in combinations_with_replacement(range(P//2+1), 3):
        xyz = (i,j,k)
        mult = (1 if i == k else 3 if i == j or j == k else 6)
        mult *= 2**sum(0 < n < P//2 for n in xyz)
        m2 = sinh(gap/2)**2+sum(sin(pi*n/P)**2 for n in xyz)
        table.append((2*asinh(sqrt(m2)), mult))
    e, mult = np.array(table).T
    assert mult.sum() == P**3
    return e, mult


def pressure(P, gap):
    e, mult = levels(P,gap)
    t, tau = 2*round(log(P)), 4.
    a = np.sinh(e)/(2*(-np.expm1(-P*e)))
    m = lambda v: a*(np.exp(-v*e)+np.exp(-(P-v)*e))
    cost0 = np.dot(mult,(m(tau+t/2)/m(tau))**2)
    cost1 = np.dot(mult,(m(tau+t/2)/(m(tau)+1))**2)
    F = lambda v: -np.dot(mult,np.log(-np.expm1(-v*e)))
    logX = F(t)+F(2*P-t)-2*F(P)
    assert 0 < cost1 <= cost0 <= P**3+1e-9
    return logX,cost0,cost1


def rank_pair(P,gap,window=.75):
    e, mult = levels(P,gap)
    tau = 4.
    a = np.sinh(e)/(2*(-np.expm1(-P*e)))
    plus, minus = a*np.exp(-tau*e), a*np.exp(-(P-tau)*e)
    keep = (e[:,None]+e[None,:] <= window)
    diff = (abs(e[:,None]-e[None,:]) <= window)
    val = (np.outer(plus,plus)+np.outer(minus,minus))*keep
    val += (np.outer(plus,minus)+np.outer(minus,plus))*diff
    weight = np.outer(mult,mult).ravel()
    order = np.argsort(-val.ravel())
    val, weight = val.ravel()[order], weight[order]
    cdf = np.cumsum(val*weight)
    j = np.searchsorted(cdf,cdf[-1]/2)
    prev = cdf[j-1] if j > 0 else 0
    half = int(weight[:j].sum()+np.ceil((cdf[-1]/2-prev)/val[j]))
    exact = int(weight[val>0].sum())
    assert 0 < half <= exact <= P**6
    return exact, half, cdf[-1]/P**6


if __name__ == "__main__":
    windows()
    two_signs()
    rng = np.random.default_rng(20261207)
    print("32 window and conditional Gram trials, largest quotient in (12)",
          "%.8f" % max(finite(rng) for _ in range(32)))
    print("P    gap     logX        unreg_D         reg_D")
    for P in (16,32,64,128):
        for gap in (.7,1/P):
            print("%3d %7.4g   %11.5g  %13.6g  %13.6g" % (P,gap,*pressure(P,gap)))
    print("P    gap    exact_rank   half_rank  relative_rank     trace")
    for P in (16,24,32,40):
        for gap in (.7,1/P):
            exact, half, total = rank_pair(P,gap)
            print("%3d %7.4g %11d %11d %13.5g  %12.5g" % (P,gap,exact,half,half/P**6,total))
    a = log((1+exp(-.5))*(1+exp(-1.5))/(1+exp(-1))**2)
    print("spectator log X_(P/2) / P^3 =", "%.9f" % a)
