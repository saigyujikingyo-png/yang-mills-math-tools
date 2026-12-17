"""Representation ring, elementary counterchecks and finite shape controls."""
from fractions import Fraction as R
from itertools import product
from math import exp, factorial, fsum, log, pi, prod, sqrt, tanh
import numpy as np


def wilson(beta, N):
    # Dimension times I_n(beta)/I_1(beta), evaluated by a positive series.
    n = np.arange(1, N+1, dtype=float)
    term = np.cumprod((beta/2)/n)
    vals = term.copy()
    for j in range(1, 120):
        term *= (beta/2)**2/(j*(n+j))
        vals += term
    return n*(vals/vals[0])


def curvature(w):
    n = np.arange(1, len(w)+1, dtype=float)
    return np.dot(w, n*(n*n-1)) / (3*np.dot(w, n))


def square(w):
    # SU(2) Clebsch-Gordan. No truncation here.
    out = np.zeros(2*len(w)-1)
    for i, ai in enumerate(w):
        for j in range(i+1):
            out[i-j:i+j+1:2] += ai*w[j]*(1 if i == j else 2)
    return out


def mk(w):
    x = square(square(w))[:len(w)]
    n = np.arange(1, len(w)+1, dtype=float)
    return n*(x/(x[0]*n))**4


def flow():
    # Uniform absolute majorants. I_n(3) <= 3*(3/2)^n/n!,
    # I_n(12) <= 9*6^n/n! for n>=21. First term times two bounds each tail.
    assert sum(R(3**(1+2*k), factorial(k)*factorial(1+k)) for k in range(5)) > 50
    e0 = R(2*21**2*3*4, 3*factorial(21))*R(3, 2)**21
    delta = e0*3**6
    e1 = 2*21**2*(R(9*6**21, 50*factorial(21))/(1-delta)**4)**4
    assert delta < R(1, 10**9)
    assert e1 < ((1-delta)/(1+delta))**4/3**24
    grid = sorted(set([1.5+j/20 for j in range(31)] + [2.299188, 2.510363]))
    samples = []
    print('MK K=20,35,50. beta, kappa1, B1 and kappa2 at K=50')
    maxdiff = 0.
    for beta in grid:
        vals = []
        for N in [20, 35, 50]:
            n = np.arange(1,N+1,dtype=float)
            w1 = mk(wilson(beta, N))
            w2 = mk(w1)
            assert (w1 >= 0).all() and (w2 >= 0).all()
            expected = n*(wilson(4*beta, N)/n)**4
            assert max(abs(w1-expected)) < 1e-11
            vals.append([curvature(w1), curvature(w2)])
        maxdiff = max(maxdiff, np.max(np.ptp(vals, axis=0)))
        first, second = vals[-1]
        drift = (beta-first)*pi*pi/log(2)
        samples.append(drift)
        if beta in (1.5, 2., 2.299188, 2.510363, 3.):
            print(f'MK {beta:.6f} {first:.8f} {drift:.8f} {second:.8f}')
    assert min(samples)>5.79 and max(samples)<5.81
    print('MK grid B1 range', f'{min(samples):.7f}', f'{max(samples):.7f}',
          'max spread kappa1,2', f'{maxdiff:.4g}')
    # A broad numerical diagnostic of the formal weak-coupling expansion.
    b = 40.
    n = np.arange(1, 100, dtype=float)
    w1 = n*(wilson(4*b, len(n))/n)**4
    w2 = mk(w1)
    firstdiff = b-curvature(w1)
    seconddiff = curvature(w1)-curvature(w2)
    assert abs(firstdiff-13/32)<.001 and abs(seconddiff-(.25+5/512))<.004
    print('MK beta=40 N=99 diagnostic drops', f'{firstdiff:.7f}', f'{seconddiff:.7f}',
          'target', f'{11*log(2)/(3*pi*pi):.7f}')


def heat(x, y, j):
    # Three independent photons. Unit Z, t=j*x/2, g=1.
    t = j*x/2
    def flux(w):
        a = pi*t*w*w/(x*y)
        return fsum(exp(-a*m*m) for m in range(-100, 101))**6
    sectors = prod(flux(w) for w in (x,y,1))
    modes = (sqrt((a/x)**2+(b/y)**2+c*c)
             for a,b,c in product(range(-6,7),repeat=3) if (a,b,c)!=(0,0,0))
    waves = exp(-6*fsum(log(1-exp(-2*pi*t*k)) for k in modes))
    return sectors*waves, sectors


def controls():
    # The U(1) Wilson magnetic comparison and finite Maxwell sums of C36-C39.
    u, v = 1/tanh(pi/32), 1/tanh(3*pi/32)
    q = 4*u*v/(u+v)**2
    assert 0 < q**3 < q < 1
    ranks = {}
    for x in (48,96):
        for y in (x,2):
            (a,f), (b,g), (c,h) = [heat(x,y,j) for j in (1,2,3)]
            assert a*c>b*b
            ranks[x,y] = a*a/b
            if x == y:
                assert abs(f*h/g**2-64/27)<1e-9
    ratios = (ranks[96,96]/ranks[48,48], ranks[96,2]/ranks[48,2])
    assert np.allclose(ratios, (8,1), rtol=1e-8)
    # Positive finite heat table with non-degenerate energies.
    z = lambda t: 1+3*exp(-t/2)
    assert z(1)*z(32)>z(16.5)**2
    assert z(1)**2/z(2)<4
    # Adjoint Dirac Nf=2, in powers of g^2/(16 pi^2).
    ca = 2
    b0 = ca*R(11-4*2,3)
    b1 = ca**2*(R(34,3)-2*(R(20,3)+4))
    assert (b0,b1,-b0/b1) == (2,-40,R(1,20))
    # Every external field pattern of a length-six pinned Ising chain.
    for s in product((-1,0,1), repeat=7):
        A = np.diag([2**(1-s[0]), 2**(1+s[0])])
        for t in s[1:]:
            A = A @ [[4,1],[1,4]] @ np.diag([2**(1-t), 2**(1+t)])
        assert A[0,0]*A[1,1]-A[0,1]*A[1,0] == 4**7*15**6
    # A small slow weight is concealed by a beta^{-1} apparent rate.
    L,beta = 1024,16.
    eta = L**-2
    C = lambda t:(1-eta)*exp(-t/beta)+eta*exp(-t/L**2)
    rate = lambda t:log(C(t)/C(t+1))
    assert rate(0)>.999/beta and abs(rate(32*beta)*L**2-1)<.002
    # Purity need not control the second moment needed by the direct bound.
    for T in (50,100,1000,10000):
        a=T**-.5
        atoms = [(1,a),(T**3,(1-a)/T**3)]
        p = sum(k*r*r for k,r in atoms)
        w = sum(k*r*(-np.expm1(T*np.log1p(-r))) for k,r in atoms)
        second = sum(k*r**3 for k,r in atoms)
        assert T*p**2/(p+(T-1)*second)<=w<=a+T**-2
        assert 1<=T*p<=1+T**-2
    # D3a on an exact finite weighted spectrum with a long thermal plateau.
    for n in (2, 12, 40):
        z = lambda t: log(1 + (2**n - 1)*exp(-t*2**-25))
        J = lambda a, b: (z(a)+z(b))/2-z((a+b)/2)
        logp = lambda t: z(2*t)-2*z(t)
        loss = sum(4*J(t,3*t)+2*J(2*t,4*t) for t in [4,8,16,32])
        assert abs(loss-(logp(64)-logp(4))) < 1e-12
        assert abs(logp(64)+n*log(2)) < 1e-10
    # A finite Hilbert space check of the projection product estimate.
    rng = np.random.default_rng(345318)
    a = np.eye(10)
    losses = np.zeros((10,10))
    for _ in range(15):
        u = rng.standard_normal(10)
        m = np.outer(u,u)/(u @ u)
        a = (np.eye(10)-m) @ a
        losses += m
    assert np.linalg.eigvalsh(2*losses-np.eye(10)+(a+a.T)*.5).min()>-1e-10
    print(f'compact U1 {q:.7f},{q**3:.7f} Maxwell X ratios {ratios[0]:.6f},{ratios[1]:.6f}'
          f' adjoint b0,b1 {b0},{b1} Ising {3**7} two-mode rates {rate(0):.7g},{rate(32*beta):.7g}')
