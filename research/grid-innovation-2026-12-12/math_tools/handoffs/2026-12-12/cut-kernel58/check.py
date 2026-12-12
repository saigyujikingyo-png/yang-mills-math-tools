"""Finite checks for cut-kernel58, without data files or network access.

This script checks constants, discrete costs, exact finite matrix identities,
and two reduced scalar/angular calculations. It does not prove the limiting
estimates in the notes or sample the four-dimensional Wilson measure.
"""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import re
from math import ceil, comb, cos, cosh, exp, expm1, log, pi, sin, sqrt, tanh

import numpy as np
from scipy.integrate import quad


def check_notes():
    root = Path(__file__).resolve().parent
    index = (root / 'README.md').read_text()
    contracts = dict(CENTER=(8,'N',1,15), WILSON=(7,'W',1,16),
                     THERMAL=(9,'',11,32), SPECTRAL=(4,'',1,9),
                     EIGEN=(4,'',10,11), REPLICA=(4,'R',1,6),
                     MOMENTUM=(4,'M',1,3), RECTANGLE=(4,'C',1,5))
    for name, (n,letter,begin,end) in contracts.items():
        p = root / (name+'.md')
        assert ']('+p.name+')' in index, p
        doc = p.read_text()
        assert doc.startswith('# '), p
        sections = [int(i) for i in re.findall(r'^## (\d+)',doc,re.M)]
        assert sections == list(range(1,n+1)), (p,sections)
        tags = re.findall(r'\\tag\{([A-Z]?\d+)\}',doc)
        assert tags == [letter+str(i) for i in range(begin,end+1)], (p,tags)
        for a,b in [(r'\[',r'\]'),(r'\(',r'\)'),('{','}')]:
            assert doc.count(a)==doc.count(b),(p,a,b)
        for dest in re.findall(r'\]\(([^()]+\.(?:md|py))\)',doc):
            assert (root/dest).is_file(), (p,dest)
    print("eight notes, continuous sections, equation labels and links passed")


def check_geometry():
    gamma = 3 * pi**2 / 11
    d = 1 - cos(pi / 6)
    bmin, bmax, delta, tau = .006, .020, .006 / 45, 1e-6
    assert 20 * d + bmin + 2e-8 < gamma < 20 * d + bmax - 2e-8
    assert 2 + .6 + .02 < gamma < 2 + .8 - .02
    assert min(2 * d, sqrt(3) - 1.5) > bmax + delta
    assert 64 * (d - 1e-8) > 6 and 64e-8 + 1e-10 < tau
    assert delta > 3 * tau + 2e-8 and 2 * sqrt(10) * 1e-10 < 1e-9
    assert 10**22 * 288 / pi**2 * 1e-20 > 100
    assert 2 * sqrt(10) * (27 * bmax / 45) < 1
    assert (0.99 / 1.01)**4 > .92 and 1 / tanh(2.5) < 1.02
    assert 1 + 2 * .01 < gamma / 2
    for k in range(7):
        assert 1 - cos(k * pi / 6) >= k * d + (sqrt(3) - 1.5) * (k >= 2) - 1e-15
    b = lambda lam: lam + 1 - 1 / (4 * lam)
    assert b(2/3) < gamma / 2 < b(3/4)
    for lam in np.linspace(2/3, 3/4, 17):
        r = sqrt(1 - 1 / (4 * lam**2))
        assert 1 + 1 / (4 * lam) - r < b(lam)
        assert abs(lam + lam * (1 - r**2) + 1 - sqrt(1 - r**2) - b(lam)) < 2e-15
    print("geometry", f"gamma={gamma:.12f}", f"gamma-20d={gamma-20*d:.12f}")


def count_monotone_paths():
    # Counts distinguish labelled coordinates. At a node (a,b,c) the counts
    # of coordinates at levels 2, 3, 4 are a,b,c. Each magnetic payment is
    # measured in integer units of b_magnetic / 45.
    counts = defaultdict(Counter)
    counts[(10, 0, 0)][0] = 1
    for level in range(20):
        for a in range(11):
            for b in range(11 - a):
                c = 10 - a - b
                if b + 2*c != level:
                    continue
                for i in range(a + 1):
                    for j in range(b + 1):
                        if i + j == 0:
                            continue
                        A, B, C = a - i, b + i - j, c + j
                        payment = 45 - comb(A, 2) - comb(C, 2) + A*C
                        ways = comb(a, i) * comb(b, j)
                        for old, npaths in counts[(a, b, c)].items():
                            counts[(A, B, C)][old + payment] += ways * npaths
    for endpoint in [(0, 10, 0), (0, 0, 10)]:
        fees = counts[endpoint]
        assert min(fees) == 45 and fees[45] == 1
        assert sorted(fees)[1] == 54
        print("monotone paths", endpoint, "two lowest fees", sorted(fees)[:2],
              "number at lowest fee", fees[45], "all paths", sum(fees.values()))


def check_center_paths():
    m, eps, K = 16, 1e-10, 1e23
    d = 1-cos(pi/8)
    gamma = 3*pi*pi/11
    assert .24+2e-8 < gamma-2*m*d < .27-2e-8
    assert 2*sqrt(17)*eps < 1e-9 and 32*K*eps**2/pi**2 > 100
    assert sqrt(16*(.27*4*15/120)**2 + (.27*2*64/120)**2)*eps < 1e-9
    assert 96*(d-1e-8) > 6 and 96e-8+1e-9 < 2e-6
    assert gamma > 2 and 2*d > .14
    for k in range(9):
        assert 1-cos(k*pi/8) >= k*d+.14*(k>=2)-1e-15
    for j in range(1,m+1):
        assert .14*j-.27*comb(j,2)/120 >= .24/120
    # Acyclic shortest and second-shortest cost dynamic program.
    # Monotone paths run through the three successive coordinate labels.
    fees = {(m,0,0): [0]}
    for level in range(2*m):
        for a in range(m+1):
            for b in range(m+1-a):
                c = m-a-b
                if b+2*c != level:
                    continue
                for i in range(a+1):
                    for j in range(b+1):
                        if i+j==0:
                            continue
                        A,B,C = a-i,b+i-j,c+j
                        toll = comb(m,2)-comb(A,2)-comb(C,2)+A*C
                        update = set(fees.get((A,B,C),[]))
                        update.update(f+toll for f in fees[(a,b,c)])
                        fees[(A,B,C)] = sorted(update)[:2]
    assert fees[(0,0,m)] == fees[(0,m,0)] == [120,135]
    print("independent center symmetry", f"gamma-32d={gamma-32*d:.12f}",
          "two lowest monotone fees", fees[(0,0,m)])


def check_rectangle():
    for p,t in [(.92,.35),(.999,.007)]:
        for w in np.linspace(-1,1,17):
            V = (w-t*p*p)/(1+t*w)
            q = p*p*(1-t*t)/(1-t*t*p**4)
            direct = p*p*(w-t)/(1+t*p*p*w)
            remainder = (t*p*p*(1-p*p)*(1+t*t*p*p)*(w*w-1)
                         / ((1+t*w)*(1+t*p*p*w)*(1-t*t*p**4)))
            assert abs(direct-q*V-remainder)<1e-14
            A, B = .73, t/.73
            pred = (A+B*w)/(1+t*w)
            mean = (A+t*p*p*B)/(1+t*t*p*p)
            assert abs(pred-mean-(B-t*A)/(1+t*t*p*p)*V)<1e-14
    # The limiting two-state rectangle calculation in (N13)-(N15).
    g0,D,T,R = .7,.83,1.7,20.
    A = np.array([[-.5,.5],[.5,-.5]])
    B = np.array([[-.5,-.5],[-.5,-.5]])
    transfer = lambda t: np.diag([1.,exp(-g0*t)])
    J = (A@transfer(D)@A-B@transfer(D)@B)/2
    C = -(1+exp(-g0*D))/4
    assert np.max(abs(J-C*np.array([[0,1],[1,0]]))) < 1e-15
    num = np.trace(J@transfer(T-D)@J@transfer(R-T-D))
    den = np.trace(transfer(R))
    thermal = C*C*(exp(-g0*(T-D))+exp(-g0*(R-T-D)))/(1+exp(-g0*R))
    assert abs(num/den-thermal)<1e-15
    print("neutral rectangle", f"matrix element={C:.9f}",
          f"finite-circle moment={thermal:.9f}",
          f"long-circle moment={C*C*exp(-g0*(T-D)):.9f}")


def check_positive_loops():
    rng = np.random.default_rng(583)
    def mul(q, p):
        return np.r_[q[0]*p[0] - q[1:] @ p[1:],
                     q[0]*p[1:] + p[0]*q[1:] + np.cross(q[1:], p[1:])]
    def power(q, n):
        out = np.array([1., 0., 0., 0.])
        for _ in range(n):
            out = mul(out, q)
        return out
    maxerr = 0.
    for _ in range(60):
        u, v, h = rng.normal(size=(3, 4))
        u /= np.linalg.norm(u)
        v /= np.linalg.norm(v)
        h /= np.linalg.norm(h)
        a, b = np.arccos([u[0], v[0]])
        u3, v3 = power(u, 3), power(v, 3)
        pair = (mul(u3, v3)[0] + mul(u3, v3 * [1, -1, -1, -1])[0]) / 2
        h2, u4, v4 = power(h, 2), power(u, 4), power(v, 4)
        triple = 0.
        for signs in product([-1,1],repeat=3):
            hs,us,vs = [q*[1,s,s,s] for q,s in zip((h2,u4,v4),signs)]
            triple += mul(mul(hs,us),vs)[0]/8
        target = cos(2*np.arccos(h[0]))*cos(4*a)*cos(4*b)
        maxerr = max(maxerr, abs(pair - cos(3*a)*cos(3*b)),
                     abs(triple-target), abs(power(u, 16)[0]-cos(16*a)),
                     abs(power(u, 12)[0] - cos(12*a)))
    assert maxerr < 3e-14
    print("positive Wilson loops", f"max error={maxerr:.2e}")


def check_sphere():
    max_ratio = 0.
    for u in [0., .001, .1, 1., 10., 100., 1e4, 1e6]:
        n = ceil(pi * sqrt(1+u))
        for phi in np.linspace(0, pi/n, 301):
            density = n*sin(n*phi)/sin(phi) if phi else n*n
            kernel = 2*u*exp(u*(cos(phi)-1))/(-expm1(-2*u)) if u else 1.
            assert kernel >= exp(-.5001)*(1+u)
            assert density <= n*n * (1+1e-13)
            max_ratio = max(max_ratio, density / kernel)
    assert max_ratio < 30
    print("sphere geodesic segments", f"largest sampled density ratio={max_ratio:.6f}")


def check_thin_layer():
    # For r with Gaussian scale 1/sqrt(K beta), the posterior competition
    # factor is sech^2(ell beta r). Here B = beta/K. Change variables to
    # ell beta r before integrating, so rapid oscillation is not sampled.
    ell = sqrt(10) / 2
    target = 2 / (ell * sqrt(pi))
    rows = []
    for B in [1., 100., 1e4, 1e6]:
        val = quad(lambda z: exp(-z*z/(ell*ell*B)) / cosh(z)**2,
                   -32, 32, epsabs=1e-12, epsrel=1e-12)[0]
        ratio = val / (ell*sqrt(pi*B))
        rows.append(sqrt(B) * ratio)
    assert all(x < y for x, y in zip(rows, rows[1:]))
    assert abs(rows[-1] - target) < 1e-6
    print("thin-layer surrogate", np.round(rows, 8), f"limit={target:.8f}")


def check_equal_arcs():
    # A three-node radial discretization used only for the algebra of
    # (20),(22),(23),(27),(28). It is not the ten-loop saddle estimate.
    x = np.array([pi/3, 0., -pi/3])
    u = np.sin(x)
    s = np.array([1., 1., -1.])
    previous = None
    rows = []
    for beta in [2., 3., 4., 5.]:
        dx = x[:, None] - x[None, :]
        L = np.exp(-2*beta*(1-np.cos(dx))) * (
            -np.expm1(-2 * beta * np.outer(np.cos(x), np.cos(x))))**2
        M = np.exp(-.5*beta*np.array([0., .7, 0.]))
        T = M[:, None] * L * M[None, :]
        vals, eig = np.linalg.eigh(T)
        vals /= vals[-1]
        psi = np.abs(eig[:, -1])
        p = vals[-2]
        e = eig[:, -2] / psi
        if e[0] < 0:
            e *= -1
        pi0 = psi**2
        P = T * psi[None, :] / psi[:, None] / np.linalg.eigvalsh(T)[-1]
        assert np.max(np.abs(P @ e - p*e)) < 1e-12
        n = ceil(5 / (-log(p)))
        t = p**n
        def k(nsteps):
            return ((eig * (vals**nsteps)) @ eig.T) / np.outer(psi, psi)
        kn = k(n)
        assert np.max(abs(kn - (1 + t*np.outer(e,e)))) < 5e-12
        # Build the exact joint mass in two different orders.
        flatk = kn.ravel()
        product_law = np.kron(pi0[:, None] * P, pi0[:, None] * P)
        mu = product_law * np.outer(flatk, flatk)
        mu /= mu.sum()
        Tn = kn * np.outer(psi, psi)
        direct = np.outer(Tn.ravel(), Tn.ravel()) * np.kron(T, T)
        direct /= direct.sum()
        assert np.max(abs(mu - direct)) < 1e-13
        w = mu.sum(axis=1)
        Pn = mu / w[:, None]
        assert np.linalg.norm(Pn @ np.ones(9) - 1) < 1e-13
        e0, en = np.repeat(e, 3), np.tile(e, 3)
        t_arr = 1 + t*e0*en
        energy = []
        for sigma in [1, -1]:
            v = (e0 + sigma*en)/t_arr
            q = p*(1+sigma*t)/(1+sigma*t*p*p)
            exact = p*(e0+sigma*en)/(1 + t*p*p*e0*en)
            err = (p*t*(1-p*p)*(e0 + sigma*en)*(e0*en-sigma)
                   / (t_arr*(1+t*p*p*e0*en)*(1+sigma*t*p*p)))
            assert np.max(abs(Pn @ v - exact)) < 2e-12
            assert np.max(abs(Pn @ v - q*v - err)) < 2e-12
            # Each odd, endpoint parity block is isolated algebraically.
            swap = np.eye(9).reshape(3, 3, 9).swapaxes(0,1).reshape(9, 9)
            flip = np.eye(9)[::-1]
            proj = (np.eye(9)-flip) @ (np.eye(9)+sigma*swap) / 4
            sym = mu / np.sqrt(np.outer(w,w))
            lam = np.linalg.eigvalsh(proj @ sym @ proj)[-1]
            energy.append(-log(lam)/(-log(p)))
            assert abs(lam-q) < 4*(1-p)**1.5
        ell1, ell2 = n//6, n//3
        num = lambda l: (k(l) * (u*pi0)) @ k(n-l)
        f = ((num(ell1)-num(ell2))/kn).ravel()
        expected = (e @ (pi0 * u)) * (
            (p**ell1-p**ell2)*e0 - (p**(n-ell2)-p**(n-ell1))*en) / t_arr
        # At the coarsest beta the two shorter arcs still see the third
        # eigenvector. Include it explicitly before checking exact equality.
        third = np.outer(eig[:, 0]/psi, eig[:, 0]/psi)
        def remainder(l):
            left = vals[0]**l * third
            right = vals[0]**(n-l) * third
            return (left * (u*pi0)) @ k(n-l) + ((k(l)-left) * (u*pi0)) @ right
        corrected = (t_arr*expected + (remainder(ell1)-remainder(ell2)).ravel()) / kn.ravel()
        assert np.max(abs(f-corrected)) < 3e-12
        if beta >= 3:
            assert np.max(abs(f-expected)) < 3e-12
        # No sign approximation is used for the finite thermal law.
        assert np.sum(pi0*(e-s)**2) < .2
        dist = max(abs(energy[0] - tanh(2.5)), abs(energy[1] - 1/tanh(2.5)))
        if previous:
            assert dist < previous
        previous = dist
        rows.append((beta,n,*energy))
    assert previous < 2e-6
    print("equal arcs (beta, n, scaled energies)")
    for row in rows:
        print("  %g %d %.10f %.10f" % row)


def check_replica_matrices():
    # Finite-support priors, with derivatives of the electric kernel on the
    # ambient product of spheres evaluated exactly at the supporting atoms.
    m, n, k = 2, 17, 4
    rng = np.random.default_rng(584)
    x = rng.normal(size=(n,m,4))
    x /= np.linalg.norm(x, axis=2, keepdims=True)
    weights = np.exp(.4*rng.normal(size=n))
    beta = 1.4
    dots = np.einsum("iad,jad->ija", x, x)
    tangent = x[None,:,:,:] - dots[:,:,:,None]*x[:,None,:,:]
    mu = np.outer(weights,weights)*np.exp(beta*dots.sum(axis=2))
    mu /= mu.sum()
    pi0 = mu.sum(axis=1)
    P = mu/pi0[:,None]
    Bop = mu/np.sqrt(np.outer(pi0,pi0))
    vals, vecs = np.linalg.eigh(Bop)
    assert vals[0] > -1e-13 and abs(vals[-1]-1)<1e-13
    def grads(V):
        centered = V[None,:,:]-(P@V)[:,None,:]
        return beta*np.einsum("ij,ijb,ijad->ibad", P, centered, tangent)
    s = np.where(x[:,0,0] < 0, -1., 1.)
    flips = s[:,None] != s[None,:]
    r = (P*flips).sum(axis=1)
    F, G = pi0@r, pi0@(r*r)
    assert 0 <= G <= F/2
    assert abs(pi0@((s-P@s)**2)-4*G) < 1e-13
    assert abs(pi0@(s*s-(P@s)**2)-4*(F-G)) < 1e-13
    plus = np.einsum("ij,ijad->iad", P*flips, tangent)/r[:,None,None]
    minus = np.einsum("ij,ijad->iad", P*(~flips), tangent)/(1-r)[:,None,None]
    g = grads(s[:,None])[:,0,:,:]
    assert np.max(abs(g+2*beta*(s*r*(1-r))[:,None,None]*(plus-minus))) < 1e-13
    Qs = np.einsum("i,iad,iad", pi0, g, g)/beta
    assert Qs <= 16*m*beta*G
    labels = np.arange(n)%k
    S = np.eye(k)[labels]
    r = (P*(labels[:,None]!=labels[None,:])).sum(axis=1)
    def lap(A):
        W = (A+A.T)/2
        return np.diag(W.sum(axis=1))-W
    LA = lap(S.T@mu@S)
    LB = lap(S.T@(r[:,None]*mu)@S)
    delta = 1-vals[-k-1]
    proj = vecs[:,-k:]@vecs[:,-k:].T
    U = (proj@(np.sqrt(pi0)[:,None]*S))/np.sqrt(pi0)[:,None]
    E = U.T@(pi0[:,None]*(U-P@U))
    grad = grads(U)
    Q = np.einsum("i,ibad,icad->bc", pi0, grad, grad)/beta
    rhs = m*beta*(sqrt(8)+2/sqrt(delta))**2 * LB
    assert np.linalg.eigvalsh(E-LA+2*LB/delta)[0] > -1e-12
    assert np.linalg.eigvalsh(rhs-Q)[0] > -1e-12
    print("two-replica identities and matrix bounds", f"F={F:.7f}", f"G={G:.7f}",
          f"Q(s)={Qs:.7f}", f"delta={delta:.7f}")


def check_spatial_momentum():
    # The first-position projection is exact on independent signs.
    N, k = 7, 2
    q = 2*pi*k/N
    c = np.cos(q*np.arange(N))/sqrt(N)
    assert abs(c @ c - .5) < 2e-15
    states = np.asarray(list(product([-1., 1.], repeat=N)))
    def Bk(v):
        return sum(np.exp(1j*q*t)*np.sin(np.roll(v,-t,axis=1)@c)
                   for t in range(N))/N
    full = Bk(states)
    assert np.max(abs(full)) <= 1
    assert np.max(abs(Bk(np.roll(states,-1,axis=1))-np.exp(-1j*q)*full)) < 2e-15
    mass = np.prod(np.cos(c))
    assert mass >= .75
    unprojected = states.T @ np.sin(states @ c) / len(states)
    assert np.max(abs(unprojected - mass*np.tan(c))) < 1e-14
    first = states.T @ full / len(states)
    expected = sum(np.exp(1j*q*t) * np.roll(mass*np.tan(c), t)
                   for t in range(N))/N
    assert np.max(abs(first-expected)) < 2e-15
    linear = mass*np.exp(1j*q*np.arange(N))/(2*sqrt(N))
    assert np.linalg.norm(first-linear) < 1/N
    print("single momentum", f"first-order norm={np.linalg.norm(first):.7f}",
          f"linearization error={np.linalg.norm(first-linear):.7f}")


if __name__ == "__main__":
    check_notes()
    check_geometry()
    count_monotone_paths()
    check_center_paths()
    check_rectangle()
    check_positive_loops()
    check_sphere()
    check_thin_layer()
    check_equal_arcs()
    check_replica_matrices()
    check_spatial_momentum()
    print("cut-kernel58 finite checks passed")

