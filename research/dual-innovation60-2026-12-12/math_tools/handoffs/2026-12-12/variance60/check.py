#!/usr/bin/env python3
"""Deterministic finite checks for variance60. Uses NumPy and SciPy."""
from fractions import Fraction as Rat
from itertools import product
from math import comb, cos, erf, factorial, exp, log, pi, sin, sqrt
from pathlib import Path
import re
import numpy as np
from scipy.fft import dctn, idctn
from scipy.integrate import quad
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parent


def close(x, y, tol=2.e-9):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def notes():
    for name, a, b in [("MOMENT", 1, 10), ("PARITY", 11, 11),
                       ("AUDIT", 12, 14), ("SCALES", 15, 20), ("WILSON", 21, 25),
                       ("TUBE", 26, 33), ("LOCAL", 34, 38), ("TILT", 39, 45),
                       ("CROSSNOTE", 46, 57)]:
        text = (ROOT/f"{name}.md").read_text()
        tags = re.findall(r"\\tag\{(\d+)\}", text)
        assert tags == [str(j) for j in range(a, b+1)], (name, tags)
    for path in ROOT.glob("*.md"):
        for target in re.findall(r"\]\(([^)]+\.md)\)", path.read_text()):
            assert (path.parent/target).is_file(), (path.name, target)
    print("notes: all equations (1)-(57) and local links present")


def moment_gram(moment, n, s):
    # P_{s,i} are the backward heat monomials e^{-s Delta/2} z^i.
    out = np.empty((n+1, n+1))
    for i in range(n+1):
        for j in range(n+1):
            out[i, j] = sum(comb(i,k)*comb(j,k)*factorial(k)*s**k*moment[i+j-2*k]
                            for k in range(min(i, j)+1))
    return out


def gram_checks():
    n = 7
    prior = np.array([-1.4, -.37, .7, 1.25])
    weights = np.array([.22, .31, .13, .34])
    moments = np.array([weights@(prior**j) for j in range(2*n+1)])
    s0 = .73
    g0 = moment_gram(moments, n, s0)
    # Verify the expansion around a nonzero terminal time by comparing every entry.
    for delta in [.04, 1.2, 2.8]:
        shifted = np.empty_like(g0)
        for i in range(n+1):
            for j in range(n+1):
                shifted[i, j] = sum(comb(i,k)*comb(j,k)*factorial(k)*delta**k*g0[i-k,j-k]
                                    for k in range(min(i,j)+1))
        close(shifted, moment_gram(moments, n, s0+delta))
    nodes, quadrature = roots_legendre(120)
    nodes, quadrature = (1+nodes)/2, quadrature/(2*s0)
    g = np.array([moment_gram(moments, n, s0/x) for x in nodes])
    estimates = []
    for k in range(2, n+1):
        jmat = np.einsum("t,tij->ij", quadrature, np.linalg.inv(g[:, :k+1, :k+1]))
        v = np.zeros(k+1)
        v[:3] = [.4, .6, -.2]
        multiplier = np.linalg.solve(jmat, v)
        control = np.linalg.solve(g[:, :k+1, :k+1], np.tile(multiplier, (len(nodes), 1)))
        close(quadrature@control, v)
        cost = v@multiplier
        close(np.einsum("t,ti,tij,tj->", quadrature, control,
                        g[:, :k+1, :k+1], control), cost)
        estimates.append(cost)
    v = v[:3]
    dv = np.array([v[1], 2*v[2]])
    base = s0*v@g0[:3,:3]@v+s0*s0*dv@g0[:2,:2]@dv
    assert np.max(np.diff(estimates)) <= 1.e-8
    assert base < estimates[-1] <= estimates[0] < 3*s0*v@g0[:3,:3]@v
    print("moment dictionary: base %.8f; nested upper bounds" % base, np.round(estimates, 8))


def affine_checks():
    for x in [.001, .01, .2, 1., 3., 10., 100., 1000.]:
        value = quad(lambda u: u/(1+x*u), 0., 1., epsabs=1.e-13)[0]
        exact = (x-np.log1p(x))/(x*x)
        close(value, exact, 1.e-10)
        assert 1. <= 1./(value*(x+2.)) <= 9./8.
        left = 1.-8./9.*x*(x+4)/(x+2)**2-1./(x+1)
        close(left, x*(x-2)**2/(9*(x+1)*(x+2)**2))
    # HEAT: S~N(0,1), s0=1, V(z)=z.
    f = lambda s: 4./(1+s)
    a = lambda s: 4./s/(1+s)**3
    cost = quad(a, 1., np.inf)[0]
    close(cost/2., 2*log(2)-1.25)
    psi = lambda s: (s-1.)/s
    dpsi = lambda s: 1./s**2
    cross = quad(lambda s: a(s)*psi(s), 1., np.inf)[0]
    quadterm = quad(lambda s: f(s)*dpsi(s)**2+a(s)*psi(s)**2, 1., np.inf)[0]
    improved = (3.+cost-cross*cross/quadterm)/2.
    exact = 1./(2-2*log(2))
    assert exact <= improved < (3.+cost)/2.
    assert cost/2. <= 2*exact-3.
    print("affine: exact %.9f, damped %.9f, original %.9f" %
          (exact, improved, (3.+cost)/2.))


def parity_checks():
    def log_loss(b):
        val = quad(lambda x: 2.*exp(-x*x/(2*b))/np.cosh(x), 0., 48.)[0]
        return -.5*b-.5*log(2*pi*b)+log(val)
    for logn in [80., 800., 8000.]:
        beta = 2*logn+4*log(logn)
        change = 4*log(logn)/logn
        nloss0 = exp(logn+log_loss(beta))
        nloss1 = exp(logn+log_loss(beta/(1+change)))
        assert beta*nloss0 < .01 and nloss1 > 50
        lower = (1.-nloss0)**2/(change+exp(-nloss1))
        print("parity: log n=%g  n e0=%.3g  n e1=%.3g  inverse/s0 >= %.3f" %
              (logn, nloss0, nloss1, lower))


def scales():
    # Check every exponent in (18), cubic moments and all finite shell costs.
    for denominator in [16, 40, 100]:
        for j in range(1, denominator//2):
            alpha = Rat(j, denominator)
            s = (Rat(1,2)-alpha)/6
            a = -Rat(1,2)+s
            rhs = max(-4*alpha, 2*a, a-3*alpha, -1, 1+2*a-2*alpha,
                      1+4*a, 2*a+2*alpha-1)
            assert rhs <= -2*alpha+4*s
            cubic = max(s-alpha, -Rat(1,2)+2*s, -1+s+alpha)
            assert cubic <= -alpha+2*s
            assert cubic-Rat(3,2) <= -1-2*alpha+4*s
    for theta in [Rat(1,32), Rat(1,80), Rat(1,200)]:
        for j in range(int(Rat(1,2)/theta)):
            x, y = j*theta, (j+1)*theta
            assert 4*y+2*(-1-2*x+2*theta) == -2+8*theta
    for beta in [1.e3, 1.e6]:
        # The two beta +/- 2 labels use the exact tilted S^3 Haar marginal.
        def expectation(sign):
            rate = 2+2*sign/beta
            def w(z):
                return np.sqrt(z*(2-z/beta))*exp(-rate*z)
            return quad(lambda z: z*w(z), 0., 60.)[0]/quad(w, 0., 60.)[0]
        scaled = beta*(expectation(-1)-expectation(1))
        assert abs(scaled-1.5) < .003
    print("scales: shell exponents, coloring cancellation and shifted Gamma coefficient verified")


def quaternion_product(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:], a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def gauge_and_path():
    # Signed coordinate unit quaternions already project linear maps to scalars.
    unit = np.vstack((np.eye(4), -np.eye(4)))
    maps = []
    for a, b in product(unit, repeat=2):
        rot = np.stack([quaternion_product(a, quaternion_product(v, b))
                        for v in np.eye(4)], axis=1)
        maps.append(rot)
    maps = np.array(maps)
    block = np.arange(16.).reshape(4,4)/7
    close(np.mean(maps.transpose(0,2,1)@block@maps, axis=0), np.trace(block)*np.eye(4)/4)
    x = np.array([.7, .2, .4, .1])
    x /= np.linalg.norm(x)
    y = np.array([.1, -.3, .2, .8])
    y /= np.linalg.norm(y)
    rot_x, rot_y = maps@x, maps@y
    s, d = rot_x+rot_y, rot_x-rot_y
    close((s.T@s+d.T@d)/len(s), np.eye(4))
    close(np.einsum("ni,ij,nj->", d, block, s)/len(s), 0.)
    # A two-point/coordinate cubature suffices for all squared path products.
    fixed = [x+y, x-y, 1.1*y]
    for noise in [.031, .5]:
        total = 0.
        for sample in product(unit, repeat=len(fixed)):
            z = np.array([1., 0., 0., 0.])
            for base, fluctuation in zip(fixed, sample):
                z = quaternion_product(z, base/2+sqrt(noise)*fluctuation)
            total += z@z
        close(total/len(unit)**len(fixed), np.prod([base@base/4+noise for base in fixed]))
    for u in [1.e-3, .01, .05, .2, .7, 1.]:
        value = quad(lambda x: exp(-u/x), 0., 1.)[0]
        assert value >= max(.5*exp(-2*u), 1.-u+u*log(u))-1.e-12
    print("Wilson geometry: half-frame averaging, quaternionic cubic Gram and path integrals verified")



def signed_gaussians():
    # Each independent sign flip acts on one input component.
    for beta in [.35, .83, 1.4, 3.]:
        sig = np.array([.36, -.57, .79, 1.03])
        # S->-S changes the mean by 2S, and V = product sign(z_i).
        corr = np.prod([erf(t*sqrt(beta/2)) for t in sig])**2
        affinity = np.prod(-np.expm1(-beta*sig**2))
        assert 0. < corr < affinity < 1.
        exact = []
        for t in sig:
            a = sqrt(beta)*t
            value = quad(lambda z: exp(-.5*(z-a)**2)*np.tanh(a*z)**2
                         /sqrt(2*pi), -12., 12.)[0]
            exact.append(value)
        assert corr <= np.prod(exact) <= affinity
    # Verify that conjugated endpoint rotations can be used independently,
    # allowing non-flat quaternions and a second endpoint on each input edge.
    rng = np.random.default_rng(60)
    def unitvec():
        u = rng.normal(size=4)
        return u/np.linalg.norm(u)
    def close_to_unit():
        u = np.array([1., 0., 0., 0.])+.002*rng.normal(size=4)
        return u/np.linalg.norm(u)
    def conj(x):
        return x*np.array([1., -1., -1., -1.])
    def at(q, left, right):
        return quaternion_product(left, quaternion_product(q, conj(right)))
    length, m, width = 15, 3, 3
    graph = [( (i,j), (i+1,j)) for i in range(m*length) for j in range(width)]
    graph += [((i,j), (i,j+1)) for i in range(m*length+1) for j in range(width-1)]
    h = {v: unitvec() for edge in graph for v in edge}
    x = {e: at(close_to_unit(), conj(h[e[0]]), conj(h[e[1]])) for e in graph}
    y = {e: at(close_to_unit(), conj(h[e[0]]), conj(h[e[1]])) for e in graph}
    s = {e:x[e]+y[e] for e in graph}
    used = set()
    for j in range(m):
        p = {v: min(1., max(0., v[0]/length-j)) for v in h}
        g = {v: at(np.array([cos(pi*t), sin(pi*t), 0., 0.]), conj(h[v]), conj(h[v]))
             for v,t in p.items()}
        cost, phase, frame, diff = 0., 0., 0., 0.
        for e in graph:
            a,b = e
            delta = at(s[e], g[a], g[b])-s[e]
            if p[a] == p[b] and p[a] in (0., 1.):
                close(delta, np.zeros(4))
                continue
            assert e not in used
            used.add(e)
            cost += delta@delta
            phase += (p[a]-p[b])**2
            z = at(x[e], h[a], h[b])-np.array([1., 0., 0., 0.])
            frame += z@z
            diff += (x[e]-y[e])@(x[e]-y[e])
        close(phase, width/length)
        assert cost <= 3*(4*pi*pi*phase+16*frame+4*diff)
    # Scalar damping in (33): the exact cost M^2/J is at most M^2(2s0+h s0^2).
    for s0 in [.04, 1., 2.]:
        for h in [0., .7, 3., 16.]:
            j0 = quad(lambda s: exp(-h*(s-s0))/s**2, s0, np.inf)[0]
            assert 1./j0 <= 2*s0+h*s0*s0+1.e-11
    print("tube: signed Gaussian products, disjoint quaternion twists and damping verified")


def free_box_projection():
    # Free box Neumann projection as in (37)-(38), using positive forward edges.
    def d0(x):
        out = np.zeros((4,)+x.shape)
        for i in range(4):
            edge = [slice(None)]*4
            edge[i] = slice(None, -1)
            out[(i,)+tuple(edge)] = np.diff(x, axis=i)
        return out
    def divadj(edges):
        out = np.zeros(edges.shape[1:])
        for i in range(4):
            out += np.roll(edges[i], 1, axis=i)-edges[i]
        return out
    rng = np.random.default_rng(38)
    sizes = []
    for n in [8, 12, 16]:
        shape = (n,)*4
        lam = sum(np.reshape((2.*np.sin(pi*np.arange(n)/(2*n)))**2,
                             tuple(n if j == i else 1 for j in range(4))) for i in range(4))
        lam.ravel()[0] = 1.
        def project(edges):
            tmp = dctn(divadj(edges), type=2, norm="ortho")/lam
            tmp.ravel()[0] = 0.
            return edges-d0(idctn(tmp, type=2, norm="ortho"))
        t = (np.arange(n)+.5)/n
        bump = np.maximum(.96**2-(2*t-1)**2, 0.)**4
        bump[[0,-1]] = 0.
        weights = np.einsum("i,j,k,l->ijkl", bump, bump, bump, bump)/n**4
        b = np.stack([(i+1)*weights for i in range(4)])
        bp = project(b)
        close(divadj(bp), 0.)
        y = rng.normal(size=b.shape)
        for i in range(4):
            edge = [slice(None)]*4
            edge[i] = -1
            y[(i,)+tuple(edge)] = 0.
        a = project(y)
        close(np.sum(b*a), np.sum(bp*(a+d0(rng.normal(size=shape)))))
        norm0 = n**4*np.abs(bp).max()
        norm1 = n**5*max(np.abs(np.diff(bp, axis=i)).max() for i in range(1,5))
        sizes.append((round(norm0, 3), round(norm1, 3)))
        assert norm0 < 10. and norm1 < 30.
    print("free box: divergence and both cancellations verified, rescaled sizes", sizes)


def soft_tilt_check():
    # Atomic surrogate with a frustrated 4-cycle, exact averaging over all vertex signs.
    spin = np.array(list(product([-1., 1.], repeat=4)))
    energy = (spin[:, None, :] * np.roll(spin[:, None, :], -1, axis=2) * spin[None,:,:]-1.)**2
    energy = energy.sum(axis=2)
    exact = energy.min(axis=0)
    b = 15.
    soft = -np.log(np.mean(np.exp(-b*energy), axis=0))/b
    assert np.all(exact <= soft) and np.all(soft-exact <= log(len(spin))/b)
    mass = np.arange(1., 1.+len(spin))
    mass /= mass.sum()
    def tilted(t):
        num = mass*np.exp(t*soft)
        return num/num.sum()
    top = .11
    kl = tilted(top)@np.log(tilted(top)/mass)
    assert kl <= top*np.max(soft)
    close(quad(lambda t: tilted(t)@soft, 0., top)[0], log(mass@np.exp(top*soft)))
    # Cost exponents: axial tree (31) and Coulomb assembly (43).
    for j in range(26):
        delta = Rat(j,100)
        ell = (1-delta)/2
        assert 1+2*delta-ell == ell+3*delta == (1+5*delta)/2
        assert ((1+5*delta)/2 < 1) == (j < 20)
        assert Rat(1,2)+2*delta <= 1
        assert (Rat(1,2)+2*delta < 1) == (j < 25)
    print("tilt: soft minimum, pressure derivative and tube width thresholds verified")



def lagrange(nodes, x):
    weights = []
    for z in nodes:
        a = Rat(1)
        for r in nodes:
            if r != z:
                a *= Rat(x-r, z-r)
        weights.append(a)
    return weights


def series_product(left, right):
    out = {}
    for s, u in left.items():
        for t, v in right.items():
            out[s+t] = out.get(s+t, Rat(0)) + u*v
    return out


def l1(poly):
    return sum(map(abs, poly.values()), Rat(0))


def check_difference_division(poly, n, order):
    # Divide exactly by (1-X)^order and multiply back.
    a = [poly.get(i, Rat(0)) for i in range(n+1)]
    for _ in range(order):
        for j in range(1, len(a)):
            a[j] += a[j-1]
        assert a.pop() == 0
    assert sum(map(abs,a)) <= comb(n+order,order)*l1(poly)
    for _ in range(order):
        a = [a[0]]+[a[j]-a[j-1] for j in range(1, len(a))]+[-a[-1]]
    assert a == [poly.get(i, Rat(0)) for i in range(n+1)]


def time_extrapolation():
    for m in [1,2,3,4,8,16,32,64]:
        nodes = [(4*j+1)**2 for j in range(m)]
        weights = lagrange(nodes, 0)
        assert sum(weights) == 1
        assert sum(map(abs, weights)) <= 2
        assert all(w*w*(j+1)**3 <= 4 for j,w in enumerate(weights))
    for k,m in [(2,1),(4,2),(6,3),(8,4),(8,3),(10,2)]:
        hs = [(4*j+1)**2 for j in range(m)]
        filt = {0:Rat(1), **{n:-u for n,u in zip(hs,lagrange(hs,0))}}
        q = (k+m-1)//m
        p = {0:Rat(1)}
        for _ in range(q):
            p = series_product(p, filt)
        assert p[0] == 1 and l1(p) <= 3**q
        assert max(p) <= 16*q*m*m <= 32*k*m
        for a in range(k):
            assert sum(v*n**a for n,v in p.items()) == 0
        r, N = k//2, 16*q*m*m
        nodes = [j*N//r for j in range(r)]
        b = {z:{} for z in nodes}
        for n,v in p.items():
            row = {n:v}
            for z,w in zip(nodes, lagrange(nodes,n)):
                row[z] = row.get(z, Rat(0))-v*w
                b[z][n] = v*w
            check_difference_division(row, max(row)+r, r)
            assert all(row.get(z, Rat(0))+b[z][n] == (v if n==z else 0)
                       for z in nodes)
        for col in b.values():
            check_difference_division(col, max(col)+r, r)
    for k in [2,8,20,48,128]:
        for m in range(1,k+1):
            for delta in [Rat(1,2*m), Rat(1,m)]:
                assert (k*m)**3*delta**8 <= Rat(k,m)**3
    for k in [2,4,8,16]:
        basic = [(4*j+1)**2 for j in range(k)]
        for n, lam in [(17,23), (5601,341), (456782,239900)]:
            nodes = [n+lam*h for h in basic]
            weights = lagrange(nodes,0)
            assert sum(weights) == 1
            for a in range(1,k):
                assert sum(u*t**a for u,t in zip(weights,nodes)) == 0
            price = sum(log(1+n/(lam*h)) for h in basic)
            assert price <= pi*sqrt(n/lam)
            for u,v,h in zip(weights,lagrange(basic,0),basic):
                close(log(abs(float(u/v))), price-log(1+n/(lam*h)))
    print("CROSSNOTE: rational extrapolation, two-axis division, shifted nodes and H envelope verified")



def dyadic_replication():
    # Single-lattice units. Includes real gaps, a singular T and nonsymmetric C.
    rng = np.random.default_rng(56)
    eig = np.array([1., .993, .979, .94, .72, 0.])
    def K(g):
        return np.diag(eig**float(g))
    def schatten_p_power(C, g, p):
        a = K(g/2)@C@K(g/2)
        return sum(np.linalg.svd(a, compute_uv=False)**p)
    for p in [2,4,8,16,32,64]:
        for s in [0,1,p//2,p-1]:
            g0 = Rat(5*p+s,p)
            C = .02*(rng.normal(size=(6,6))+1j*rng.normal(size=(6,6)))
            C[0,0] += .995
            original = C.copy()
            start = schatten_p_power(C, g0, p)
            g = g0
            interior = []
            phase = 0
            r = p
            while r > 1:
                assert abs(g-g0) <= Rat(1,2)
                gp = round(2*g-g0)
                gn = 2*g-gp
                assert abs(gp-g0) <= Rat(3,2) and gp >= Rat(5,2)
                assert abs(gn-g0) <= Rat(1,2) and gn >= Rat(7,2)
                A = K(gn/2)@C@K(Rat(gp,2))
                B = K(gn/2)@C.conj().T@K(Rat(gp,2))
                before = schatten_p_power(C,g,r)
                close(np.trace(np.linalg.matrix_power(A@B,r//2)), before, 2.e-8)
                opts = [C@K(gp)@C.conj().T, C.conj().T@K(gp)@C]
                vals = [schatten_p_power(y, gn, r//2) for y in opts]
                if r == p:
                    phase = int(vals[1] > vals[0])
                    C = opts[phase]
                else:
                    close(opts[0], opts[1])
                    C = opts[0]
                assert max(vals)+1.e-9 >= before
                interior = interior+[gp]+interior
                r //= 2
                g = gn
                assert r*(sum(interior)+g) == p*g0
            assert g.denominator == 1
            gaps = interior+[int(g)]
            assert len(gaps) == p and sum(gaps) == p*g0
            accum = np.eye(6)
            for j, dg in enumerate(gaps):
                a = original if (j+phase)%2 == 0 else original.conj().T
                accum = accum@a@K(dg)
            finish = np.trace(accum)
            close(np.trace(C@K(g)), finish)
            assert finish.real+1.e-9 >= start and abs(finish.imag) < 1.e-9
        # Ordinary and diagonal axes can both use exact total length R.
        for step in [1,2]:
            R = 4*(4001*p+1)
            L = Rat(R,p)
            l = 2*step*(L//(16*step))
            g0 = L/4-l
            assert g0 >= 4*step and 4*p*(l+g0) == R
            assert 2*(L/Rat(16))+2*(L/Rat(32)) + L/4 + 8*step < L
            assert Rat(1,4)+Rat(3,4) == 1
    print("dyadic: (55)-(57) singular transfer, complex insertions and exact circle lengths verified")


if __name__ == "__main__":
    notes()
    gram_checks()
    affine_checks()
    parity_checks()
    scales()
    gauge_and_path()
    signed_gaussians()
    free_box_projection()
    soft_tilt_check()
    time_extrapolation()
    dyadic_replication()
    print("all finite checks passed")
