"""Offline independent checks for PM154. No data files and no network."""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from itertools import combinations, product
from math import comb, exp, expm1, log, log1p, pi, sqrt
from pathlib import Path
import re

import numpy as np
from scipy.special import ive, roots_chebyu
from scipy.linalg import expm


rng = np.random.default_rng(322154)


def close(a, b, tol=3e-10):
    if not np.allclose(a, b, atol=tol, rtol=tol):
        raise AssertionError((a, b))


def text_checks():
    source = Path(__file__).with_name("README.md").read_text()
    assert list(map(int, re.findall(r"\\tag\{PM(\d+)\}", source))) == list(range(1, 45))
    assert source.count(r"\[") == source.count(r"\]")
    assert source.count(r"\(") == source.count(r"\)")
    # The affine and curvature coefficients use different powers of k.
    for k in (8, 36, 88):
        vol = 4 * 8 * 32 * k**3
        d = 31 * k // 4
        assert vol * k // 2 == 512 * k**4
        assert vol**2 * d**2 // 2 == 2**15 * 31**2 * k**8
        assert 3 * k * vol == 3072 * k**4
        assert 4 * vol - 4 + 6 + 2 * (vol - 1) == 6 * vol
        h = {j: log1p(2 * exp(-0.17 * j)) for j in range(1, 4 * k + 1)}
        m = {i: (h[i] - h[i-2]) / vol for i in range(k+2, 4*k+1, 2)}
        widths = {j: np.mean([m[i] for i in range(j*k+2, (j+1)*k+1, 2)])
                  for j in (1, 2, 3)}
        for j in (1, 2):
            close((h[j*k] - 2*h[(j+1)*k] + h[(j+2)*k]) / 2,
                  k * vol * (widths[j+1]-widths[j]) / 4)
    assert 6 * 15 / 512 == 45 / 256
    assert 12 * 128 * 15 / 2**17 == 45/256
    print("PM1-44 tags, SH44a/46 and physical factors verified")


def conditional_chain(P, Q, check_order=True):
    """Binary coordinates in the supplied order, with exact finite sums."""
    p, q = np.ravel(P), np.ravel(Q)
    assert abs(p.sum()-1) < 1e-10 and abs(q.sum()-1) < 1e-10
    s = np.sqrt(p*q).sum()
    r = np.sqrt(p*q) / s
    mixture = (p+q)/2
    d = len(p).bit_length()-1
    assert len(p) == 2**d
    cum = np.zeros_like(p)
    reverse = forward = triangular = stopped = coins = pred = 0.
    for j in range(d):
        def cond(mu):
            joint = mu.reshape(2**j, 2, -1).sum(axis=-1)
            old = joint.sum(axis=1)
            return old, joint / old[:, None]

        def kl(a, b):
            return (a*np.log(a/b)).sum(axis=1)

        P0, ph = cond(p)
        Q0, qh = cond(q)
        R0, rh = cond(r)
        _, mh = cond(mixture)
        reverse += R0 @ (kl(rh, ph) + kl(rh, qh)) / 2
        assert np.all(R0[:, None]*rh <=
                      np.sqrt((P0*Q0)[:, None]*ph*qh)/s + 1e-12)
        forward += (P0 @ kl(ph, mh) + Q0 @ kl(qh, mh)) / 2
        di = 0.5 * ((ph-qh)**2/(ph+qh)).sum(axis=1)
        close(di, 1-2*(ph*qh/(ph+qh)).sum(axis=1))
        # On the short-circle path, the first accepted label has this mean.
        close(di, (ph*(ph-qh)/(ph+qh)).sum(axis=1))
        u = Q0/P0
        u1 = u[:, None]*qh/ph
        charge = 2*u/(1+u) - (ph*2*u1/(1+u1)).sum(axis=1)
        rhs = (2*u**2/(1+u)**2)*np.sum((ph-qh)**2/(ph+u[:, None]*qh), axis=1)
        close(charge, rhs)
        assert np.all(charge <= 4*di+1e-12)
        interior = (u >= 1/3) & (u <= 3)
        assert np.all(charge[interior] >= di[interior]/4-1e-12)
        triangular += P0 @ charge
        coins += P0 @ di
        gap = np.repeat(di, len(p)//len(di))
        stopping = (cum < 1) & (cum+gap >= 1)
        stopped += 2*p[stopping].sum()
        cum += gap
        pred += 4 * (p @ np.where(cum < 1, gap, 0))
    C = p @ np.minimum(1, cum)
    close(-log(s), reverse)
    true_js = ((p*np.log(p/mixture)).sum()+(q*np.log(q/mixture)).sum())/2
    close(true_js, forward)
    assert log(2)*(1-s)-1e-12 <= forward <= 1-s+1e-12
    close(triangular, 1-2*(p*q/(p+q)).sum())
    assert C/20-1e-12 <= 1-s <= 6*C+1e-12
    assert triangular <= pred+stopped+1e-11
    close(p @ cum, coins)
    if check_order:
        ordering = rng.permutation(d)
        shaped = (2,)*d
        conditional_chain(q.reshape(shaped).transpose(ordering),
                          p.reshape(shaped).transpose(ordering), False)


def three_circles():
    # The local derivative, its time reflection, and the three two-slice laws
    # are computed separately on a finite strictly positive kernel.
    x = np.arange(8)
    score = -1.3*(x[:, None]-x[None, :])**2 - 0.017*(x[:, None]+x[None, :])
    power = np.linalg.matrix_power
    for beta in (0.60, 1.25, 2.15):
        t0 = np.exp(beta*score)
        t = t0 / np.linalg.eigvalsh(t0)[-1]
        ins = t * score
        for k, l in ((4, 128), (8, 24), (16, 56)):
            m, alpha = (k+l)//2, l/k

            def read(n):
                z = np.trace(power(t, n))
                mean = np.trace(power(t, n-1)@ins)/z
                c = power(t, n//2-1) @ (ins-mean*t)
                return z, mean, np.trace(c@c)/z

            z0, p0, c0 = read(k)
            z1, p1, c1 = read(l)
            zm, pm, cm = read(m)
            s = zm / sqrt(z0*z1)
            h0, h1 = power(t, k//2)/sqrt(z0), power(t, l//2)/sqrt(z1)
            close((h0*h1/s).sum(), 1)
            conditional_chain(h0**2, h1**2)
            f, g = p0-pm, alpha*(p1-pm)
            d = 1-s*s
            residual = np.array([[c0-s*s*f*f/d, s*alpha*cm+s*f*g/d],
                                 [s*alpha*cm+s*f*g/d, alpha**2*c1-s*s*g*g/d]])
            assert np.linalg.eigvalsh(residual)[0] >= -1e-12
            assert s*s*(f+g)**2/(2*(1-s)) <= c0+alpha**2*c1-2*alpha*s*s*cm+1e-12

            def curv(b):
                eig = np.linalg.eigvalsh(np.exp(b*score))
                eig /= eig[-1]
                z = lambda n: log(np.sum(eig**n))
                return (z(k)+z(l))/2-z(m)

            eps = 2e-5
            close((curv(beta+eps)-curv(beta-eps))/(2*eps), (f+g)*k/2, 5e-8)
    for scale in (0.012, 0.4, 2., 10.):
        for d in (4, 9, 12):
            a, b = np.exp(scale*rng.normal(size=(2, 2**d)))
            conditional_chain(a/a.sum(), b/b.sum())
    for N in (8, 40, 1000, 10**6):
        lost = (1 - (sqrt(3)/2)**N)/N
        assert 1/(20*N) <= lost <= 1/N
        assert (N/4)/N == 0.25
    print("Three circles, SH41 projection, chain rules and clipping verified")


def edge_order(shape):
    # Coordinate x, positive direction j. All base planes are at coordinate 0.
    dim = len(shape)
    zero = (0,)*dim
    nodes = list(product(*map(range, shape)))

    def next_x(x, j):
        a = list(x)
        a[j] = (a[j]+1) % shape[j]
        return tuple(a)

    def face(x, j, k):
        return frozenset(((x, j), (x, k), (next_x(x, j), k), (next_x(x, k), j)))

    tree = [(x, j) for x in nodes for j in range(dim)
            if not any(x[:j]) and x[j] != shape[j]-1]
    wraps = [(zero[:j]+(shape[j]-1,)+zero[j+1:], j) for j in range(dim)]
    assert len(tree) == len(nodes)-1
    known = set(tree+wraps)
    all_faces = {face(x, j, k) for x in nodes for j, k in combinations(range(dim), 2)}
    assert len(all_faces) == len(nodes)*dim*(dim-1)//2
    added, reference = [], []

    def add(edge, plaquette):
        assert edge not in known
        assert plaquette in all_faces and set(plaquette)-known == {edge}
        added.append(edge)
        reference.append(plaquette)
        known.add(edge)

    for j in reversed(range(dim)):
        for a in range(1, shape[j]):
            for tail in product(*map(range, shape[j+1:])):
                x = zero[:j]+(a-1,)+tail
                for k in range(j+1, dim):
                    add((next_x(x, j), k), face(x, j, k))
        for tail in sorted(product(*map(range, shape[j+1:])), key=sum):
            if not any(tail):
                continue
            k = next(i for i in range(j+1, dim) if tail[i-j-1])
            child = zero[:j]+(shape[j]-1,)+tail
            parent = child[:k]+(child[k]-1,)+child[k+1:]
            add((child, j), face(parent, j, k))
    assert len(known) == dim*len(nodes) and len(reference) == len(set(reference))
    assert len(added) == (dim-1)*(len(nodes)-1)
    return wraps+added, reference, all_faces


def pressure():
    for sides in ((4, 5, 7), (5, 4, 6, 4), (4, 4, 5, 7)):
        edge_order(sides)
    # Small Z2 gauge check with the tree set to 1. This checks the entropy
    # algebra, not the SU(2) Haar bounds.
    edges, refs, faces = edge_order((2, 2, 2))
    d = len(edges)
    idx = {edge: j for j, edge in enumerate(edges)}
    states = np.arange(2**d)
    bits = (states[:, None] >> np.arange(d-1, -1, -1)) & 1

    def cost(p):
        return 2*(bits[:, [idx[e] for e in p if e in idx]].sum(axis=1) % 2)

    S = sum(map(cost, faces))
    for beta in (.15, 1.1):
        raw = np.exp(-beta*S)
        p = raw/raw.sum()
        logz = beta*len(faces)+log(raw.mean())
        loop = p.reshape(8, -1).sum(axis=1)
        Dloop = np.dot(loop, np.log(8*loop))
        neg = Dloop + beta * np.dot(p, sum(map(cost, faces-set(refs))))
        normalization = (1+exp(-2*beta))/2
        for i, ref in enumerate(refs, start=3):
            joint = p.reshape(2**i, 2, -1).sum(axis=-1)
            predictive = joint / joint.sum(axis=1)[:, None]
            cp = cost(ref).reshape(2**i, 2, -1)
            assert np.all(cp == cp[:, :, :1])
            predictive_ref = np.exp(-beta*cp[:, :, 0])/(2*normalization)
            kl = np.sum(joint*np.log(predictive/predictive_ref))
            assert kl > -1e-12
            neg += kl
            # Conditional mean of the single-link heat bath, spin bit 0.
            heat = p.reshape(2**i, 2, -1)
            local = heat[:, 0, :] / heat.sum(axis=1)
            close((local*heat.sum(axis=1)).sum(axis=1), joint[:, 0])
        close(logz, beta*len(faces)+len(refs)*log(normalization)-neg)
    print("Periodic spatial and spacetime trees, exact finite gauge entropy verified")


def c(s):
    if s == 0:
        return 1.
    return 2*ive(1, s)/s


def su2():
    z, wt = roots_chebyu(768)
    wt *= 2/pi
    for b in (.03, 1., 8., 100., 300.):
        B = 1/c(6*b)
        F = b*(1-z)
        close(wt @ np.exp(-F), c(b))
        assert B * (wt @ (1+F)**-2) < 120
        assert B * c(b/2) < 50
        coeff = np.array([ive(j, 6*b) for j in range(1, 13)])
        assert np.all(np.diff(coeff[1:]/coeff[:-1]) < 0)
        assert coeff[1]/coeff[0] < exp(-.05/(1+b))
        # Heat-bath mixtures at the same reference direction.
        K = lambda u: np.exp(-u*F)/c(u*b)
        p = 0.72*K(6) + 0.28*K(2)
        q = 0.36*K(4) + 0.64*K(1)
        close(wt @ p, 1)
        close(wt @ q, 1)
        h = np.sqrt(p)*np.sqrt(q)
        s = wt @ h
        mask = p > 0
        assert wt[mask] @ ((h[mask]/s)*np.sqrt(B)/np.sqrt(p[mask])) < 12/s
        d = 1 - wt @ (2*q*(p/(p+q)))
        rho = (1+F)**-2
        assert 2*B*(wt @ (rho*p/(p+q))) < 240
        close(p @ (wt*(p-q)/(p+q)), d)
        x = (p+q)/(2*B)
        angle = 2*np.arcsin(np.sqrt(x/2))
        for m in (2, 5, 13, 64, 512):
            R = (np.sin(m*angle)/(m*np.sin(angle)))**2
            assert np.max(R) <= 1+1e-10 and np.max(R*x) <= 1/m**2+1e-12
            err = 2*q*(p/(p+q))*R
            assert err.max() <= B/m**2+1e-9
            dm = 1 - wt @ (2*q*(p/(p+q))*(1-R))
            close(dm-d, wt @ err)
            assert dm-d <= 1000*(1+log(m))**1.5/m**2
        # k*k(g)/k(g) by integrating exp(beta*<1+g,h>) with Haar weight.
        for dot in (-1., -.7, 0., .5, 1.):
            u = sqrt(2+2*dot)
            ratio = c(b*u)/c(b)*exp(b*(u-u*u/2))
            integral = wt @ np.exp(b*(u*z-(1+dot)))/c(b)
            close(ratio, integral, 8e-10)
            assert ratio >= c(2*b)/c(b)-1e-11
    for _ in range(220):
        e, f = rng.normal(size=(2, 4))
        e /= np.linalg.norm(e)
        f /= np.linalg.norm(f)
        u, v = np.exp(rng.uniform(-5, 8, size=2))
        w = np.linalg.norm((u*e+v*f)/2)
        L = lambda t: log(c(t))+t
        hell = -expm1(L(w)-(L(u)+L(v))/2)
        metric = (u-v)**2/((1+u)*(1+v)) + u*v/(1+u+v)*sum((e-f)**2)
        assert .001*min(1., metric) <= hell <= 2*min(1., metric)
    print("SU(2) heat baths, Haar estimates, force comparison and polynomial errors verified")


def truncation():
    for p in (.0002, .002, .02, .1, .33, .9, .99999):
        j = np.arange(1, int(44/p)+2, dtype=float)
        # P(the j-th failed draw is counted), and E[Y^2] by increments.
        keep = (1-p)**j / np.sqrt(j)
        close(keep @ (1/np.sqrt(j)), -log(p))
        second = keep @ (2*np.cumsum(1/np.sqrt(j))/np.sqrt(j)-1/j)
        work = np.sum((1-p)**(j-1)/np.sqrt(j))
        assert second <= 4*work and work < 3/sqrt(p)
        for m in (3, 45, 192, 600):
            k = np.arange(1, m+1)
            finite = log(4)+2*sum(np.cos(k*np.arccos(1-2*p))/k)
            assert abs(finite+log(p))*m*sqrt(p) < 3
    # PM24 scale test on the actual SU(2) radial law. On the shell F in
    # [log m,1.5 log m] the density of sigma*K is bounded by 1 / shell volume.
    for m in (128, 512, 8192, 2**17):
        beta = float(m*m)
        weight = 1e-5*log(m)**1.5/m**2
        lower = (log(m)/beta)**1.5 / pi
        # Large-argument normalization lower bound for B = 1/c(6 beta)
        # follows directly by dropping sqrt(1+z) to its upper bound sqrt(2).
        bmin = sqrt(pi/2)*(6*beta)**1.5
        assert weight/(lower*bmin) < .001/m**2
        assert weight*m**1.5 < 1
    print("Random truncation, deterministic log integral and residual scales verified")


def increment_variance():
    # A strictly positive finite transfer with its top eigenvalue scaled to 1.
    adj = rng.uniform(.1, .9, (6, 6))
    adj += adj.T
    generator = adj - np.diag(adj.sum(axis=1)+rng.uniform(.1, 3.0, size=6))
    generator -= np.linalg.eigvalsh(generator)[-1]*np.eye(len(adj))
    for k in (8, 16, 32, 64, 128):
        T = expm(generator/k)
        powers = [np.eye(len(adj))]
        for _ in range(32*k):
            powers.append(powers[-1] @ T)
        z = np.trace(np.stack(powers), axis1=1, axis2=2)
        r0, r1 = k//2, 16*k
        exact = .5*log(z[k]*z[32*k])-log(z[33*k//2])
        total = 0
        surrogate = 0
        worst = 0
        for r in range(r0+1, r1):
            s = r-1
            excess = (log(z[2*s])+log(z[2*s+4]))/2-log(z[2*s+2])
            weight = min(r-r0, r1-r)
            i = (s-1)//2
            j = s-1-i
            major = np.outer(powers[2*i].diagonal(), powers[2*j].diagonal())
            assert (powers[s+2]*major-powers[s]**3).min() >= -1e-12
            mu = powers[s]**2/z[2*s]
            Y = (powers[s+2]/powers[s])*sqrt(z[2*s]/z[2*s+4])
            close((mu*Y**2).sum(), 1)
            close((mu*Y).sum(), exp(-excess))
            assert (mu/Y).sum() <= sqrt(z[2*s+4]/z[2*s])*z[2*i]*z[2*j]/z[2*s]+1e-11
            A = np.log(Y)
            local = (mu*(A-(mu*A).sum())**2).sum()/2
            worst = max(worst, abs(excess-local))
            total += weight*excess
            surrogate += weight*local
        close(exact, total, 2e-9)
        assert k**3*worst < 20
        assert k*abs(surrogate-exact) < 2.
    print("Three-step comparison and one-circle variance at k=128",
          f"J={exact:.8g}, surrogate={surrogate:.8g}")


def spectral_checks():
    # A repeated flat band and a separated pair. The variance is of order 1/h.
    for h in (1, 3, 10**4, 10**8):
        energies = np.array([-.5, 0., 2.])
        for t in np.linspace(1, 4, 11):
            w = np.array([1., h, 2.])*np.exp(-t*energies)
            w /= w.sum()
            var = np.dot(w, (energies-w@energies)**2)
            assert var >= min(w[0], w[2])*(1.25**2)-1e-14
            assert .001 <= h*var < 20.
        z = np.log1p((np.exp(.5*np.arange(1, 5))+2*np.exp(-2.*np.arange(1, 5)))/h)
        q1, q2 = np.diff(z, n=2)/2
        assert .001 < q2/q1 < 100.
    def free(w):
        return 2*log(-expm1(-16.5*w))-log(-expm1(-w))-log(-expm1(-32*w))
    for x in (1, 4, 64, 1e8):
        assert free(pi/x) > 0
        close(free(2*pi/x*x/4), free(pi/2))
    close(free(pi/1e9), log(33**2/128))
    assert 24*exp(-pi) > 8*exp(-pi) > 4*exp(-pi) > .005
    print("SH45-47 band and free longitudinal controls verified")


def empirical_predictors():
    """PM34 for all empirical counts on two independent finite mixtures."""
    f = lambda a, b: .5*(a-b)**2/(a+b)
    for m in (1, 2, 4, 7, 16):
        def predictions():
            a, b = rng.dirichlet(np.ones(5), size=2)
            alpha = rng.random()
            counts = np.arange(m+1, dtype=float)
            mass = np.asarray([comb(m, i)*alpha**i*(1-alpha)**(m-i)
                               for i in range(m+1)])
            draws = b[None, :]+(counts/m)[:, None]*(a-b)[None, :]
            mean = alpha*a+(1-alpha)*b
            return mass, draws, mean, max(a.max(), b.max())
        for _ in range(8):
            pw, pb, p, bp = predictions()
            qw, qb, q, bq = predictions()
            W = np.outer(pw, qw)
            B = max(bp, bq)
            point = f(pb[:, None, :], qb[None, :, :])
            loss = point.sum(axis=-1)
            d = f(p, q).sum()
            u = (p-q)/(p+q)
            lin = ((pb-p)@(u-.5*u**2))[:, None]+((qb-q)@(-u-.5*u**2))[None, :]
            assert np.min(loss-d-lin) >= -1e-13
            close((W*lin).sum(), 0)
            assert (W*lin**2).sum() <= 4.5*d/m+1e-13
            bias = np.einsum('ij,ijk->k', W, point)-f(p, q)
            assert np.all((bias >= -1e-13) & (bias <= np.minimum(2*p, B/m)+1e-13))

    # Dyadic level telescoping, including duplicated last scale and optional
    # negative Monte Carlo totals. Compare means and variances before clipping.
    for size in (7, 32, 127, 1536):
        layers = [(2.**(-j), False) for j in range(1, (size-1).bit_length()+1)]
        layers.append((layers[-1][0], True))
        eps = .067
        hmax = int(np.ceil(-np.log2(eps)))
        for scale in (.01/size, 1/size, 1.):
            di = np.minimum(1, scale*rng.exponential(size=size))
            S = di.sum()
            totals = predictionsum = variance = budget = 0.
            for z, bottom in layers:
                phi = lambda x: np.clip(x if bottom else x-z, 0, z)
                totals += phi(di).sum()
                prev = np.zeros(size)
                for h in range(hmax+1):
                    delta = 2.**(-h)
                    shifts = (di+z)*delta*rng.uniform(-.125, .125, size=size)
                    cur = phi(di+shifts)
                    n = int(np.ceil((hmax+1)*size*z*(delta/eps)**2))
                    predictionsum += (cur-prev).sum()
                    variance += size**2/n*(cur-prev).var()
                    budget += n/(z*delta**2)
                    if not bottom:
                        assert np.all(cur[di < z/2] == 0)
                    assert np.all(cur[di > 4*z] == z)
                    prev = cur
            close(totals, S)
            assert abs(predictionsum-S) <= 2*eps*(1+S)
            assert variance <= 20*eps**2*(1+S)
            assert budget < 9*size*len(layers)*(hmax+1)**2/eps**2
            for test in (-2, 0, .2, 1, 17):
                assert abs(np.clip(test, 0, 1)-min(1, S))*max(1, S) <= abs(test-S)+1e-12
    print("Empirical predictor bias, variance and two precision sums verified")


def short_slice():
    # Two cuts around each marked slice. At k=4*b the two inner bands meet.
    count = 8
    pos = np.arange(count)
    T = np.exp(-.23*(pos[:, None]-pos[None, :])**2)
    T /= np.linalg.eigvalsh(T)[-1]
    power = np.linalg.matrix_power

    def cond(a, j):
        v = a.reshape(len(a), 2**j, 2, -1).sum(axis=-1)
        return v / v.sum(axis=-1, keepdims=True)

    def divergence(p, q):
        return .5*((p-q)**2/(p+q)).sum(axis=-1)

    for b in (1, 2, 4):
        k, l = 4*b, 32*4*b
        B = power(T, b)
        kernel = B[:, :, None]*B[:, None, :]  # x,u,w
        P = power(T, k//2)**2/np.trace(power(T, k))
        Q = power(T, l//2)**2/np.trace(power(T, l))
        H = 1-np.sqrt(P*Q).sum()
        close(np.diag(power(T, k))/np.trace(power(T, k)), P.sum(axis=1))
        for mask in (np.ones_like(T, dtype=bool),
                     pos[:, None]+pos[None, :] < 11,
                     (pos[:, None]*2+pos[None, :]) % 7 != 1):
            def wall_event(t):
                C = power(T, t//2-2*b)
                L = (kernel*mask[None, :, :]) @ C
                weights = np.einsum('xij,yji->xy', L, L) / np.trace(power(T, t))
                return weights.sum(), weights/weights.sum()

            a, PG = wall_event(k)
            cprob, QG = wall_event(l)
            if mask.all():
                close(P, PG)
                close(Q, QG)
            HG = 1-np.sqrt(PG*QG).sum()
            assert H <= 1-sqrt(a*cprob)*(1-HG)+1e-12
            # Pointwise comparison, including the second slice when the
            # entire first slice has been revealed.
            candidates = kernel[:, mask].T
            charges = np.zeros(count)
            for j in range(3):
                h = cond(candidates, j)
                diam = divergence(h[:, None], h[None, :]).max(axis=(0, 1))
                charges += np.repeat(diam, count//len(diam))
                for step in (j, 3+j):
                    p = cond(PG.reshape(1, -1), step)[0]
                    q = cond(QG.reshape(1, -1), step)[0]
                    assert np.all(divergence(p, q) <= np.tile(diam, 2**(step-j))+1e-12)
            price = P.sum(axis=1) @ np.minimum(1., charges)
            assert H <= 1-sqrt(a*cprob)+12*sqrt(cprob/a)*price+1e-12
    # Independent two-staple experiment. D changes, the scaled separation
    # of the two clipped sums and pairwise query affinity remain controlled.
    z, wt = roots_chebyu(256)
    wt *= 2/pi
    k2, k3 = (np.exp(-t*(1-z))/c(t) for t in (2., 3.))
    p = (k2+k3)/2
    for D in (1, 11, 1024, 16384):
        eps = .03125
        x, y = .125/sqrt(D), (.125+eps)/sqrt(D)

        def charge(theta):
            return D*theta**2/2 * (wt @ ((k3-k2)**2/(2*p+theta*(k3-k2))))

        assert .001*eps < charge(y)-charge(x) < eps and charge(y) < 1
        gap = 1-sqrt((.5+x)*(.5+y))-sqrt((.5-x)*(.5-y))
        assert .1 < gap*D/eps**2 < 1.
    print("Short-slice diameters, exceptional walls and query lower bound verified")


def wall_response():
    for _ in range(120):
        p, q = rng.dirichlet(np.ones(9), 2)
        m, M = min(p/q), max(p/q)
        bound = (1-m)*(M-1)/((1+m)*(M+1))
        assert .5*np.sum((p-q)**2/(p+q)) <= bound+1e-13
        assert bound <= np.tanh(.25*log(M/m))**2+1e-13

    # Conditional hidden quaternion H with density proportional to
    # exp(beta <x,H> + beta <z,H>), no x-z face. Vary one fixed wall link.
    def hidden(theta):
        u = np.linalg.norm(theta)
        e = theta/u
        A = ive(2, u)/ive(1, u)
        dv = 1 - A*A - 3*A/u
        return A*e, A/u*np.eye(4)+(dv-A/u)*np.outer(e, e)

    for beta in (.15, 1., 12., 110.):
        for _ in range(20):
            x, z, v = rng.normal(size=(3, 4))
            x /= np.linalg.norm(x)
            z /= np.linalg.norm(z)
            v -= (v@z)*z
            v /= np.linalg.norm(v)
            P = np.eye(4)-np.outer(x, x)
            Pz = np.eye(4)-np.outer(z, z)
            def response(t):
                mean, _ = hidden(beta*(x+np.cos(t)*z+np.sin(t)*v))
                return beta*(P @ mean)
            _, covariance = hidden(beta*(x+z))
            direct = beta**2 * P @ covariance @ Pz @ v
            h = 1e-5
            close((response(h)-response(-h))/(2*h), direct, 2e-7)
    print("PM42-44 likelihood oscillation and local wall force derivative verified")


if __name__ == "__main__":
    text_checks()
    three_circles()
    pressure()
    su2()
    truncation()
    increment_variance()
    empirical_predictors()
    short_slice()
    wall_response()
    spectral_checks()
    print("PM154 checks passed.")
