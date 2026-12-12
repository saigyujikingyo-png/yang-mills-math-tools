"""Finite checks for conditional signal bounds and kinetic spectral filters."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import asin, cosh, exp, factorial, pi, sqrt

import numpy as np


def close(a, b, tol=3e-10):
    assert np.allclose(a, b, atol=tol, rtol=tol), (a, b)


def box():
    size = 6
    sites = list(product(range(size), repeat=4))

    def shift(v, mu):
        return tuple((x + (mu == j)) % size for j, x in enumerate(v))

    for rank in (1, 2, 3, 4):
        def inside(v):
            return all(1 <= v[j] <= 3 for j in range(rank))

        incidence = defaultdict(list)
        normals, inner = set(), set()
        exterior_multiplicity = Counter()
        for v in sites:
            for mu in range(4):
                w = shift(v, mu)
                if inside(v) and inside(w):
                    inner.add((v, mu))
                if inside(v) != inside(w):
                    normals.add((v, mu))
                    exterior_multiplicity[v if inside(w) else w] += 1
        assert max(exterior_multiplicity.values()) == 1
        p_in, p_out = Counter(), Counter()
        for v in sites:
            for i, j in combinations(range(4), 2):
                edges = {(v,i), (v,j), (shift(v,i),j), (shift(v,j),i)}
                assert len(normals & edges) in (0, 2)
                if edges & inner and not edges <= inner:
                    assert len(edges & inner) == 1 and len(edges & normals) == 2
                    p_in.update(edges & inner)
                    p_out.update(edges - inner - normals)
                    continue
                free = edges - normals
                assert len(free) >= 2
                for e in free:
                    incidence[e].append(free - {e})
        assert len(incidence) == 4 * size**4 - len(normals)
        assert max(p_in.values()) <= 3 and max(p_out.values()) == 1
        assert min(map(len, incidence.values())) >= 3
        print("Geometry rank, normal links, crossed faces, worst inner multiplicity",
              rank, len(normals), sum(p_in.values()), max(p_in.values()))


def bessel(n, x):
    term = (x/2)**n / factorial(n)
    total = term.copy()
    for j in range(1, 105):
        term = term * x**2/(4*j*(n+j))
        total += term
    return total


def pair_fisher():
    # S^3, h and k along one common axis. The spherical projection has
    # density proportional to sqrt(1-z^2), use Gauss-Chebyshev type II.
    i = np.arange(1, 401)
    z = np.cos(i * pi / 401)
    weight = np.sin(i * pi / 401)**2
    err = 0
    for beta, h, k in product((.25, 1., 3., 9.), (-10., -1., 0., 3.), (0., 2., 5.)):
        h, k = h*beta, k*beta
        t = np.sqrt(h*h + beta*beta + 2*beta*h*z)
        i1 = bessel(1, t)
        r = bessel(2, t)/i1
        a = r/t
        dr = 1 - 3*a - r*r
        assert (dr >= -1e-12).all() and np.all(dr <= a+1e-12)
        density = weight * np.exp(k*z) * 2*i1/t
        density /= density.sum()
        cos = (h*z + beta)/t
        trace = 3*a + (dr-a)*(1-cos**2)
        laplacian = -3*(k*z+beta*r*cos) + beta**2*trace
        fish = (1-z**2)*(k+beta*h*a)**2
        err = max(err, abs(density @ (laplacian + fish)))
        assert density @ a <= 9/beta
    assert err < 1e-8, err
    print("48 two-link spherical Fisher identities, worst residual", err)


def transfer():
    # Real periodic two-state transfer, exact linear odd-even heat bath.
    n = 80
    theta = 2*pi*np.arange(n)/n
    gap_steps = 23
    coupling = 1.42
    q = np.tanh(coupling)
    rho = np.tanh(2*coupling)
    x = (1 - rho*np.cos(theta))/2
    lag = np.arange(n)
    cov = (q**lag + q**(n-lag)) / (1 + q**n)
    spectrum = np.fft.fft(cov).real
    g, f = np.zeros(n), np.zeros(n)
    g[:2] = [.5, -.5]
    f[gap_steps:gap_steps+2] = [-.5,.5]
    gg, ff = np.fft.fft(g), np.fft.fft(f)
    mass = np.abs(gg)**2 * spectrum/n
    cross = gg.conj() * ff * spectrum/n
    close(mass, np.abs(ff)**2 * spectrum/n)
    measured = cross.sum().real
    assert measured > 0
    eta = .048
    z = (1+eta-2*x)/(1-eta)
    for k in range(1, gap_steps-1):
        value = np.cosh(2*k*np.arctanh(np.sqrt(eta)))
        poly = np.polynomial.chebyshev.chebval(z, [0]*k+[1])
        close(cross @ poly, measured * value)
        assert mass[x<eta].sum() >= measured - 1/value - 1e-11
    close(2*x.min(), 1-1/np.cosh(-np.log(q)))
    # Joint-frequency bound with the two independent shifts in (683).
    a, t = .025, 2.
    j = np.arange(int(t/a), int(2*t/a))
    l = np.arange(4, int(1/a)+1)
    rng = np.random.default_rng(681)
    for _ in range(120):
        angle, psi = rng.uniform(-pi, pi), rng.uniform(.002, pi)
        h = (np.exp(-1j * angle * j[:, None])
             * np.cos((j[:, None] - l[None, :]) * psi)).mean()
        bound = .5 * min(1, 2*pi*a/psi) * sum(
            min(1, pi*a/(t*abs((angle+sign*psi+pi) % (2*pi)-pi)))
            for sign in (-1, 1)
        )
        assert abs(h) <= bound + 1e-12
    print("Exact odd-even two-state heat bath and 120 dispersion estimates")


def abel():
    # Piecewise-linear envelopes represented by their slope jumps.
    nodes, wt = np.polynomial.legendre.leggauss(80)
    def quad(fun, left, right):
        mid = (left+right)/2
        return (right-left)/2*(wt @ fun(mid+nodes*(right-left)/2))

    for slopes, points in [([.5],[1.5]), ([3.2],[2.3]), ([.8,.9,.2],[1.3,2.5,5.])]:
        h = np.asarray(slopes)
        b = np.asarray(points)
        def mass(cut):
            return 2/pi * (h @ np.sqrt(np.maximum(0, b-cut)))

        left, right = 0., max(b)
        for _ in range(90):
            mid = (left + right)/2
            if mass(mid) > 1:
                left = mid
            else:
                right = mid
        ell = right if mass(0.) > 1 else 0.
        moment = 0.
        for c, z in zip(h, b):
            if z > ell:
                # y=z sin^2 theta resolves both endpoint square roots.
                moment += 4*c*z/pi * quad(lambda w: np.sin(w)**2,
                    np.arcsin(np.sqrt(ell/z)), pi/2)
        harmonic = 2*sqrt(ell)
        for c, z in zip(h, b):
            if z > ell:
                harmonic += 2*c/pi * (z*np.arccos(sqrt(ell/z))-sqrt(ell*(z-ell)))
        close(moment, harmonic)
        for x in np.linspace(0, max(b), 200):
            real = 0.
            for c, z in zip(h, b):
                if z > max(ell, x):
                    angle = np.arcsin(sqrt((max(ell,x)-x)/(z-x)))
                    real += 4*c*(z-x)/pi * quad(lambda v: np.sin(v)**2, angle, pi/2)
            limit = h @ np.maximum(0, b-x)
            assert real <= limit + 1e-10
            if x >= ell:
                close(real, limit)
        if len(h) == 1:
            c, u = h[0], h[0]*b[0]
            r = min(1, pi/(2*sqrt(c*u)))
            close(moment, 2*u/pi*(asin(r)+r*sqrt(1-r*r)))
        print("Abel cut, degree mass and rate", ell, mass(ell), moment)


def sharp_chain():
    # Exact minimax on a finite grid by dual interpolation. This finite grid
    # checks the Jacobi lift identity; it is not the continuum minimax proof.
    d, m = 4., 5
    eps, a = 1/d, d/(2*m)
    grid = np.linspace((2*a)**4, 1-eps, 19)
    moments = [(.4, .25), (1.4, 1.2)]
    def weight(t):
        return 1 + sum(np.exp(d*(u-c*t/(4*a*a))) for c,u in moments)

    value = 0.
    for sub in combinations(grid, m+1):
        pts = np.array(sub)
        interp = np.prod(pts[None,:] / (pts[None,:]-pts[:,None]+np.diag(pts)), axis=1)
        trial = 1 / (abs(interp) @ weight(pts))
        if trial > value:
            value, z, ell = trial, pts, interp

    q_nodes = (-1.)**np.arange(m+1) * value * weight(z)
    # Evaluate by barycentric interpolation on the rest of the grid.
    for zz in grid:
        if min(abs(zz-z)) < 1e-12:
            continue
        coeff = np.prod((zz-z[None,:]) / (z[:,None]-z[None,:]+np.diag(zz-z)), axis=1)
        assert abs(coeff@q_nodes) <= value*weight(zz)*(1+1e-8)
    close(ell @ q_nodes, 1.)
    reset = np.sqrt(1-z)
    xm = (1-reset)/2
    x = np.r_[xm, 1-xm[::-1]]
    half_mass = z*abs(ell)/reset
    k = 1/(2*half_mass.sum())
    mass = k*np.r_[half_mass, half_mass[::-1]]
    gamma2 = value*sqrt(eps)/(2*k)
    n = len(x)
    rows = [np.sqrt(mass)]
    for _ in range(1,n):
        row = -x*rows[-1]
        for _ in range(2):
            for prev in rows:
                row = row - prev*(row@prev)
        rows.append(row/np.linalg.norm(row))
    o = np.stack(rows)
    h = (o*x)@o.T
    j = 2*h
    close(j.diagonal(), 1.)
    close(j[::-1, ::-1], j)
    assert np.max(np.diag(j,k=1)) < 0
    close(o[-1], np.sqrt(mass)*(-1.)**np.arange(n))
    close(j[np.abs(np.arange(n)[:,None]-np.arange(n))>1], 0.)
    cov = np.linalg.inv(j)
    f = np.eye(n)[0]*sqrt(gamma2)
    g = np.eye(n)[-1]*sqrt(gamma2)
    var, static = g@cov@g, f@cov@g
    close(static, value*sqrt(eps))
    assert var <= 1
    even, odd = np.eye(n), np.eye(n)
    even[::2] -= j[::2]
    odd[1::2] -= j[1::2]
    ave = (even+odd)/2
    close(ave, np.eye(n)-h)
    for degree in range(2*m+1):
        close(f @ cov @ np.linalg.matrix_power(ave.T, degree) @ g, static)
    # Sine correlation conditional on each sweep sequence.
    for degree in range(7):
        total = linear = 0.
        for moves in product((even, odd), repeat=degree):
            seq = np.eye(n)
            for move in moves:
                seq = move @ seq
            lag = g @ cov @ seq.T @ g
            assert -1e-12 <= lag <= var+1e-12
            linear += lag
            total += exp(-var) * np.sinh(lag)
        assert total <= linear + 1e-10
    for c,u in moments:
        correlation = gamma2*((mass/(2*x)) @ np.exp(-d*c*x/(a*a)))
        assert correlation <= exp(-u*d)
    print("Paired Jacobi lift, bounded sine endpoint covariance",
          n, exp(-var)*np.sinh(static))


def homogeneous():
    for n in (8, 12, 30):
        for a in (.3, .5):
            mu = .75
            eye = np.eye(n)
            q = 2*cosh(a*mu)*eye - np.roll(eye,1,0)-np.roll(eye,-1,0)
            cross = -q[::2,1::2]/q[0,0]
            singular = np.linalg.svd(cross, compute_uv=False)
            close(singular.max(), 1/cosh(a*mu))
            close(np.linalg.eigvalsh(q/q[0,0]).min(), 1-singular.max())
    print("Homogeneous Gaussian odd-even rate calibration")


def main():
    box()
    pair_fisher()
    transfer()
    abel()
    sharp_chain()
    homogeneous()


if __name__ == "__main__":
    main()
