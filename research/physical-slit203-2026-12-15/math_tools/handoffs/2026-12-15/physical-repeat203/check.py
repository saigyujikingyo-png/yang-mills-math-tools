"""DR finite audits. Python/NumPy only. No production Wilson trajectories."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Existing Mathlib cache required for --lean')
    path = HERE / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Repeat203\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((n, '') for n in re.findall(
        r"'Repeat203\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = re.findall(r'^theorem (\w+)', path.read_text(), re.MULTILINE)
    assert len(results) == len(set(expected)) == 74
    assert sorted(n for n, _ in results) == sorted(expected)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def close(x, y, tol=3e-10):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def normalize(x):
    return x/x.sum()


def rows(x):
    return x/x.sum(axis=1, keepdims=True)


def entropy_flow(rng):
    """DR4/7/8. Integrate Q_s h by spectral calculus and check a separate quadrature."""
    n_cases = 0
    p = np.array([[F(6, 5), -F(1, 5), 0, 0],
                  [0, 2, -1, 0], [0, 0, F(3, 2), -F(1, 2)]], dtype=object)
    weights = np.array([F(30, 35), F(3, 35), F(2, 35)], dtype=object)
    assert sum(weights) == 1
    assert (weights @ p).tolist() == [F(36, 35), 0, 0, -F(1, 35)]
    assert weights @ [F(3, 5), 0, 1] == F(4, 7)
    xs, qs = np.polynomial.legendre.leggauss(60)
    for n, d, time in product((3, 6, 9), (2, 4, 8), (.05, .3, .9)):
        for _ in range(3):
            mu = normalize(rng.random(n)+.4)
            sq = np.sqrt(mu)
            f = rows(np.exp(rng.normal(size=(n, d))))
            pi = mu@f
            h = f/pi
            u = rng.integers(0, 3, n)
            # w(U,y) is the actual conditional expectation of h over the band.
            w = np.stack([normalize(mu*(u == j))@h for j in u])
            a = rng.uniform(.03, 1., (n, n))/n**2
            a += a.T.copy()
            L = np.diag(a.sum(axis=1))-a
            H = L/np.outer(sq, sq)
            lam, V = np.linalg.eigh(H)
            lam[0] = 0.

            def kernel(z):
                return (V*z)@V.T * (sq[None, :]/sq[:, None])

            def dirichlet(x):
                return np.sum((L@x)*x*pi[None, :])

            def ent(g):
                return mu@(g*np.log(g))@pi

            s = time
            P = kernel(np.exp(-s*lam))
            joint = mu[:, None]*P
            ht = P@h
            close(joint, joint.T)
            direct = np.einsum('ij,ik,ijk,k->', joint, h,
                               np.log(h[:, None, :]/w[None, :, :]), pi)
            kl = mu@(ht*np.log(ht/w))@pi
            close(direct, ent(h)-ent(ht)+kl)
            moment = np.einsum('ij,ik,jk,k->', joint, h**(36/35), w**(-1/35), pi)
            assert direct <= 35*math.log(moment)+1e-11
            assert mu@(ht**(36/35)*w**(-1/35))@pi <= moment+1e-11
            coef = np.ones(n)
            coef[1:] = -np.expm1(-s*lam[1:])/(s*lam[1:])
            mean = kernel(coef)@h
            close(mean@pi, 1.)
            close(mu@mean, 1.)
            integrated = 0.
            fisher = 0.
            for x, q in zip(xs, qs):
                b = kernel(np.exp(-(x+1)*s*lam/2))@h
                integrated += q*b/2
                rate = np.sum((L@b)*np.log(b)*pi[None, :])
                assert 4*dirichlet(np.sqrt(b)) <= rate+1e-11
                fisher += q*rate/2
            close(integrated, mean)
            close(fisher*s, ent(h)-ent(ht))
            assert 4*dirichlet(np.sqrt(mean)) <= fisher+1e-11
            phi = np.sqrt(mean*pi)
            rho = np.sum(joint*(phi@phi.T))
            assert rho >= math.exp(-time*dirichlet(np.sqrt(mean)))-1e-11
            n_cases += 1
    return n_cases


def tilted_mixtures(rng):
    """Subprobability clipping and the noncommuting covariance comparison DR15--17."""
    tests = caps = noncommuting = 0
    for a, n, r, d in product((3, 7), (5, 13), (2, 4), (3, 8)):
        for _ in range(10):
            q = rows(rng.random((r, a))**2)
            sig = normalize(rng.random((r, n))**3)
            pi = sig.sum(0)
            model = q.T@sig
            real = .91*model + .09*rows(rng.random((n, a))).T*pi
            mu = real.sum(1)
            mass = np.minimum(model, real)
            R = q.sum(0)/mu
            bound = float(np.median(R))
            mass[R > bound] = 0.
            caps += int((R > bound).sum())
            assert 1.-mass.sum() <= abs(model-real).sum()/2+r/bound+1e-12
            F0 = np.sqrt(rows(rng.random((n, d))**6))
            C = F0.T@(pi[:, None]*F0)
            C_a = np.stack([F0.T@(row[:, None]*F0) for row in mass/mu[:, None]])
            assert np.min(np.linalg.eigvalsh(bound*C-C_a)) >= -1e-11
            assert np.min(np.linalg.eigvalsh(C-np.einsum('a,aij->ij', mu, C_a))) >= -1e-11
            noncommuting += int(np.linalg.norm(C_a@C-C@C_a) > 1e-5)
            purity = mu@np.sum(C_a*C_a, axis=(1, 2))
            direct = np.einsum('ai,aj,ij,a->', mass, mass, (F0@F0.T)**2, 1/mu)
            close(purity, direct)
            assert purity <= bound*np.sum(C*C)+1e-10
            # Each race only credits winners with r_i <= k p_i.
            rtab = rows((F0**2)*rng.uniform(.15, 2., F0.shape))
            k = 1.09
            ok = rtab <= k*F0**2
            wins = rtab*ok
            one = np.minimum(wins[:, None, :], wins[None, :, :]).sum(2)
            dual = np.einsum('ai,aj,ij,a->', mass, mass, one**2, 1/mu)
            assert dual <= k*k*purity+1e-10
            tests += 1
    assert caps and noncommuting
    return tests, caps, noncommuting


def races_exact():
    """Exact two-clock and trimmed winner bounds, including zero entries."""
    trials = hashes = low = 0
    for n in (4, 7, 9):
        grid = [[F(i, n), F(j, n), F(n-i-j, n)] for i in range(n+1)
                for j in range(n+1-i)]
        for p in grid:
            for q in grid:
                tv = sum(abs(x-y) for x, y in zip(p, q))/2
                both = sum(1/sum(max(x/a, y/b) for x, y in zip(p, q))
                           for a, b in zip(p, q) if a*b)
                assert both >= (1-tv)/(1+tv)
                assert both**2 >= 1-4*tv
                affinity = sum(math.sqrt(float(a*b)) for a, b in zip(p, q))
                assert float(both**2)+1e-12 >= affinity**4/16
                low += int(both == 0)
                trials += 1
    # Enumerate all maps of the four ordered winner pairs to two or three labels.
    for M, a, b in product((2, 3, 4), range(1, 5), range(1, 5)):
        v = [F(a, 16), F(b, 16), F(2, 16), F(3, 16)]
        m = sum(v)
        error = 0
        for label in product(range(M), repeat=4):
            error += sum((sum(x for x, j in zip(v, label) if i == j)-m/M)**2 for i in range(M))
            hashes += 1
        assert error/M**4 == (1-F(1, M))*sum(x*x for x in v)
    return trials, hashes, low


def hash_split(rng):
    """Check recombination of two sets of clocks and the joint hash table."""
    tests = retained = changed = 0
    for n, k in product((3, 6, 13), (1, 2, 4)):
        for _ in range(80):
            laws = np.stack([rows(rng.uniform(.01, 1., (k, n))**6) for _ in range(2)])
            w = laws.sum(1)
            old, fresh = rng.exponential(size=(2, 2, n))
            A, B = rng.integers(0, 101, size=(2, n, n))
            for ps, omit in ((laws[0], w[0] < w[1]), (laws[1], w[0] >= w[1])):
                clocks = np.where(omit, fresh, old)
                h = np.where(omit[:, None], B, A)
                i, j = np.argmin(old[:, None, :]/ps, axis=2)
                x, y = np.argmin(clocks[:, None, :]/ps, axis=2)
                event = omit[i] | omit[j] | omit[x] | omit[y]
                same = A[i, j] == h[x, y]
                assert np.all(event | same)
                retained += int((~event).sum())
                changed += int((~same).sum())
                # Any r-winner inside the time and likelihood budgets is in the p-list
                # unless the number of early p arrivals exceeds the cap.
                orig = rows(rng.uniform(.2, 1., ps.shape)*ps)
                for clock, win in zip(old, (i, j)):
                    u = clock/ps
                    z = clock/orig
                    ids = np.arange(k)
                    good = (ps[ids, win] <= 1.5*orig[ids, win]) & (u[ids, win] <= 2)
                    early = (z <= 3).sum(1)
                    ranks = (z <= z[ids, win][:, None]).sum(1)
                    assert (ranks[good] <= early[good]).all()
                tests += 1
    assert changed and retained
    return tests, retained, changed


def max_volume_basis(B, rank):
    """Enumerate vertices in the rank-plane section of the l1 ball."""
    n = len(B)
    if rank == 0:
        return np.zeros((n, 0))
    V = np.linalg.svd(B, full_matrices=False)[0][:, :rank]
    vertices = []
    for zero in combinations(range(n), rank-1):
        if zero:
            _, s, T = np.linalg.svd(V[list(zero)])
            if s[-1] < 1e-10:
                continue
            x = T[-1]
        else:
            x = np.ones(1)
        vertices.append(x/np.linalg.norm(V@x, 1))
    vi = np.array(vertices)
    sets = np.array(list(combinations(range(len(vi)), rank)))
    det = abs(np.linalg.det(vi[sets]))
    U = vi[sets[det.argmax()]].T
    # Cramer's rule gives absolute coordinate at most one on every vertex.
    assert abs(np.linalg.solve(U, vi.T)).max() <= 1.+2e-9
    basis = V@U
    co = np.linalg.solve(U, V.T@B)
    close(basis@co, B)
    assert (abs(co) <= abs(B).sum(0)+1e-9).all()
    return basis


def rank_and_lists(rng):
    audited = active = negative = heavy = light = 0
    for n in (4, 5, 6):
        for trial in range(28):
            # True joint data conditional on two alternative observations, with routes
            # allowed to depend on both endpoints and both observations.
            base = rng.random((2, 2, n, n))
            base += np.eye(n)*rng.uniform(5., 23.)
            base = normalize(base)
            route = rng.integers(0, 2, size=base.shape)
            labels = np.zeros((n, n+1), dtype=bool)
            labels[np.arange(n), np.arange(n)] = True
            labels[:, n] = True
            # The last label always overlaps and must be discarded as heavy.
            hit = np.ones_like(base, dtype=bool)
            covered = np.zeros_like(base, dtype=bool)
            gamma = 1.5/n
            tau = gamma  # after deleting the final label, at most one light slot remains
            weighted_rank = error = 0.
            info = []
            for axis in (0, 1):
                B0 = base.swapaxes(0, axis)
                R0 = route.swapaxes(0, axis)
                for a in range(2):
                    m = B0[a].sum()
                    U = B0[a].sum(0)/m
                    law = U.sum(1)
                    ok = (law@labels) <= gamma
                    heavy += int((~ok).sum())
                    light += int(ok.sum())
                    event = (labels[:, ok].astype(int) @ labels[:, ok].astype(int).T) > 0
                    assert max(law@event) <= tau+1e-10
                    hit.swapaxes(0, axis)[a] &= event
                    covered.swapaxes(0, axis)[a] |= (R0[a] == axis) & event
                    I = np.log(U/np.outer(law, U.sum(0)))
                    info.append((axis, a, I))
                    C = ((R0[a] == axis)*B0[a]).sum(0)/m
                    if trial % 4 == 0:
                        r = np.linalg.matrix_rank(C)
                        B = C.copy()
                    else:
                        u, s, v = np.linalg.svd(C)
                        k = min(rng.integers(1, 4), np.linalg.matrix_rank(C))
                        B = (u[:, :k]*s[:k])@v[:k]
                        r = np.linalg.matrix_rank(B)
                        if r <= 3:
                            basis = max_volume_basis(B, r)
                            row_caps = np.abs(basis).sum(1)
                            close(row_caps.sum(), r)
                            assert np.all(np.abs(B) <= row_caps[:, None]*np.abs(B).sum(0)+1e-9)
                            H = 1.2
                            lhs = C[event].sum()
                            rhs = r/H+np.abs(B-C).sum()+H*tau*np.abs(B).sum()
                            assert lhs <= rhs+2e-10
                    # DR53--54. The row scaling is applied before the acceptance matrix.
                    cost = np.abs(C-B).sum()
                    norms = np.abs(B).sum(1)
                    scale = np.minimum(1., law/np.maximum(norms, 1e-30))
                    cut = scale[:, None]*B
                    assert abs(cut-B).sum() <= cost+1.e-10
                    RB = event.T@cut
                    assert np.max(abs(RB).sum(1)) <= tau+1.e-10
                    assert abs(np.trace(RB)) <= r*tau+1.e-10
                    assert C[event].sum() <= r*tau+2*cost+1.e-10
                    uniform_scale = np.minimum(1., 1./(n*np.maximum(norms, 1e-30)))
                    clipped = uniform_scale[:, None]*B
                    tv = np.abs(law-1./n).sum()/2
                    assert abs(clipped-B).sum() <= cost+tv+1.e-10
                    assert np.trace(C) <= r/n+2*cost+tv+1.e-10
                    weighted_rank += m*r
                    error += m*np.abs(B-C).sum()
                    negative += int(B.min() < -1e-9)
            p = base[hit].sum()
            assert p <= base[covered].sum()+1e-12
            assert weighted_rank+1e-10 >= max(0., p-error)**2/(4*tau*(1+error))
            assert weighted_rank*tau+2*error+1e-10 >= p
            active += int(p > error)
            for u in (.2, 1., 3.):
                all_good = np.ones_like(hit)
                for axis, a, I in info:
                    all_good.swapaxes(0, axis)[a] &= I >= -math.log(2*tau)-u
                assert base[all_good].sum() >= p-math.exp(-u)-1e-12
                audited += 1
    assert active > 15 and negative and heavy and light
    return audited, active, negative, heavy, light


def prune_rare():
    """A TV error much larger than 1/M cannot be multiplied by the testing threshold."""
    trials = 0
    for M, v in product((127, 1021, 4093), (5, 9, 15, 32)):
        exceptional = F(1, v)
        p = [exceptional]+[(1-exceptional)/(M-1)]*(M-1)
        tv = sum(abs(t-F(1, M)) for t in p)/2
        kept = [j for j, t in enumerate(p) if t <= F(2, M)]
        removed = 1-sum(p[j] for j in kept)
        assert removed <= 2*tv
        # A second report concentrated on the heavy slot breaks the naive bound.
        assert max(p) > F(2, M)
        assert max(p[j] for j in kept) <= F(2, M)
        independent = sum(p[j]*p[j] for j in kept)
        assert independent <= F(2, M)
        trials += 1
    return trials


def bridge_derivative(rng):
    """One-layer Gaussian bridge under a tilted endpoint law; no lattice sampling."""
    n = 0
    worst = 0.
    quadrature_x, quadrature_w = np.polynomial.hermite.hermgauss(96)
    for _ in range(10):
        x = np.array([-.37, .03, .44])
        y = rng.uniform(-.61, .61, size=4)
        a, b = rng.random(3)+.2, rng.random(4)+.2
        beta = rng.uniform(.37, 1.14)
        f = rng.normal(size=(3, 2))
        f /= np.linalg.norm(f, axis=1, keepdims=True)
        K = normalize(np.outer(a, b)*np.exp(-beta/2*(x[:, None]-y)**2))
        outer = np.sum((K.T@f)**2/K.sum(0)[:, None])
        weight = (K[:, :, None]*quadrature_w[None, None, :]/math.sqrt(math.pi)).reshape(-1)

        def moments(t):
            z = ((1-t)*x[:, None, None]+t*y[None, :, None]
                 + math.sqrt(2*t*(1-t)/beta)*quadrature_x).reshape(-1)
            prob = rows(a*np.exp(-beta/(2*t)*(z[:, None]-x)**2))
            h = prob@f
            derivative = beta/t*((prob*x)@f - h*(prob@x)[:, None])
            return weight@(h*h).sum(1), weight@(derivative*derivative).sum(1)/beta

        for t in (.28, .38, .5, .64, .73):
            m, energy = moments(t)
            dt = 2e-4
            d = (moments(t-2*dt)[0]-8*moments(t-dt)[0]+8*moments(t+dt)[0]
                 -moments(t+2*dt)[0])/(12*dt)
            worst = max(worst, abs(d+energy))
            assert outer-1e-8 <= m <= 1.+1e-8
            close(d, -energy, 2e-7)
            n += 1
        ts, ws = np.polynomial.legendre.leggauss(24)
        integral = sum(w/4*moments(.5+t/4)[1] for t, w in zip(ts, ws))
        close(integral, moments(.25)[0]-moments(.75)[0], 2e-7)
        assert integral <= 1.-outer+1e-8
    return n, float(worst)


def two_arms(rng):
    """Enumerate inhomogeneous cyclic transfers; both arms are exposed jointly."""
    checked = shift = 0
    for n in (8, 10, 12):
        bits = np.array(list(product((0, 1), repeat=n)))
        for _ in range(9):
            transfer = np.exp(rng.normal(size=(n, 2, 2)))
            p = normalize(np.prod([transfer[j, bits[:, j], bits[:, (j+1) % n]]
                                   for j in range(n)], axis=0))
            tag = bits[:, 0]
            f = np.eye(2)[tag]
            masses = [1.]
            for j in range(1, n//2):
                boundary = 2*bits[:, j]+bits[:, n-j]
                q = np.bincount(boundary, weights=p)
                posterior = np.array([p[boundary == i]@f[boundary == i]/q[i] for i in range(4)])
                g = posterior[boundary]
                full = bits[:, j:n-j+1]
                keys = full @ (2**np.arange(full.shape[1]))
                probs = np.bincount(keys, weights=p)
                true_predict = np.bincount(keys, weights=p*tag)/probs
                close(g[:, 1], true_predict[keys])
                mass = p@(g*g).sum(1)
                assert mass <= masses[-1]+1e-12
                masses.append(mass)
                close(p@((g-f)**2).sum(1), 1.-mass)
                # One arm alone generically has lower predictive quality.
                marginal = np.bincount(bits[:, j], weights=p)
                one = np.bincount(bits[:, j], weights=p*tag)/marginal
                single = marginal@(one**2+(1.-one)**2)
                shift += int(single < mass-1e-7)
                checked += 1
            close(np.diff(masses).sum(), masses[-1]-1.)
    assert shift > 10
    return checked, shift


def reduced_planes(p):
    """One canonical RREF generator per two-plane in the four-dimensional toy sum."""
    for i, j in combinations(range(4), 2):
        free = [(k, l) for k, pivot in enumerate((i, j)) for l in range(pivot+1, 4) if l != j]
        for v in product(range(p), repeat=len(free)):
            g = np.zeros((2, 4), dtype=int)
            g[0, i] = g[1, j] = 1
            for val, (k, l) in zip(v, free):
                g[k, l] = val
            yield g


def gaussian_sums():
    """DR33--35 in dimension four, all two-planes. No asymptotic rate is fitted."""
    p = 5
    r = np.arange(-10, 11)
    ints = np.arange(-45, 46)
    residues = (np.arange(p)[:, None]+p*r)**2/p
    all4 = np.array(list(product(range(p), repeat=4)))
    all2 = np.array(list(product(range(p), repeat=2)))
    a = 2*math.pi
    v = np.exp(-a*residues).sum(1)
    v2 = np.exp(-math.pi**2/a*residues).sum(1)
    values = []
    for G in reduced_planes(p):
        plane = (all2@G) % p
        perp = all4[((all4@G.T) % p == 0).all(1)]
        assert len(perp) == len(plane) == p**2
        raw = np.prod(v[plane], axis=1).sum()
        dual = np.prod(v[perp], axis=1).sum()
        close(raw, (math.pi/a)**2*np.prod(v2[perp], axis=1).sum())
        values.append((raw-1, dual-1))
    values = np.asarray(values)
    assert len(values) == (p*p+1)*(p*p+p+1)
    main = np.exp(-a*p*ints**2).sum()**4
    all_terms = np.exp(-a/p*ints**2).sum()**4
    expected = main-1+(all_terms-main)/(p**2+1)
    close(values.mean(0), expected)
    assert values.sum(1).min() <= 2*expected <= 2*(main-1+all_terms/p**2)
    # Evaluate the rigorous expectation's elementary upper estimate at larger T.
    exponents = []
    for T, p in ((16, 17), (32, 37), (64, 67), (128, 131), (256, 257)):
        x, y = math.exp(-a*p), math.exp(-math.pi*p/2)
        estimate = math.expm1(T*math.log1p(2*x/(1-x))) + 2.**(-T/2)*(1+2*y/(1-y))**T
        assert estimate < math.exp(-.30*T)
        exponents.append(-math.log(estimate)/T)
    return len(values), float(values.sum(1).min()), min(exponents)


def plaquette_fourier():
    """Finite circle Fourier convolution, cyclic conditioning, and the continuum detour."""
    n = 4096
    angle = 2*math.pi*np.arange(n)/n
    a = math.pi/4
    lag = np.arange(-29, 30)
    expected_heat = math.log(np.exp(-a*lag**2).sum())
    checked = 0
    errors = []
    for area in (8, 32, 128, 512, 2048, 8192):
        raw = normalize(np.exp((np.cos(angle)-1)*area/(2*a)))
        k = np.fft.fft(raw).real
        assert k.min() > -1e-12
        h = k**area
        h /= h.sum()
        close(h.sum(), 1.)
        theta = np.sum(k**area)
        errors.append(abs(expected_heat-math.log(theta)))
        for fraction in (1/8, 1/4, 1/2):
            m = int(fraction*area)
            part = np.fft.ifft(k**m).real
            rest = np.fft.ifft(k**(area-m)).real
            both = normalize(part*rest)
            close(np.sum(part*rest)*n, theta)
            for ell in (1, 2, 3):
                measured = both@np.cos(ell*angle)
                Fourier = (k**(area-m)) @ np.roll(k, -ell)**m/theta
                close(measured, Fourier)
                limit = (np.exp(-a*lag**2)*np.exp(-a*fraction*(2*lag*ell+ell**2))).sum()
                limit /= np.exp(-a*lag**2).sum()
                assert limit >= math.exp(-a*fraction*ell**2)-1e-12
                if area == 8192:
                    close(limit, measured, 2e-4)
                checked += 1
    assert np.all(np.diff(errors) < 0) and errors[-1] < 2e-4
    return checked, errors[-1]


def gauge_geometry(rng):
    """Charge sectors, detour sign and finite gauge shifts on an abelian toy grid."""
    checked = 0
    for N, n, d in product((4, 6, 10), (5, 9, 13), (1, 3)):
        a = math.pi/4
        beta = 2*math.pi**2*n*N/a
        A, B = rng.normal(size=(2, N, n, d))
        plaquettes = A+np.roll(B, -1, axis=1)-np.roll(A, -1, axis=0)-B
        theta = rng.normal(size=(N, n, d))
        Ag = A+theta-np.roll(theta, -1, axis=1)
        Bg = B+theta-np.roll(theta, -1, axis=0)
        close(Ag[0].sum(0), A[0].sum(0))
        close(Ag+np.roll(Bg, -1, axis=1)-np.roll(Ag, -1, axis=0)-Bg, plaquettes)
        shifts = rng.normal(size=(n, d))
        Ashift = A+shifts[None, :, :]
        close(Ashift+np.roll(B, -1, axis=1)-np.roll(Ashift, -1, axis=0)-B, plaquettes)
        for L in range(1, n):
            for j in range(1, N//2+1):
                detour = A[0, L:].sum(0)+A[j, :L].sum(0)+B[:j, 0].sum(0)-B[:j, L].sum(0)
                close(A[0].sum(0)-detour, plaquettes[:j, :L].sum((0, 1)))
                angle = rng.integers(-3, 4, size=d)
                en = N*N/beta*(L/(N/2))*4*math.pi**2*(angle@angle)
                close(en, 4*a*L/n*(angle@angle))
                # Add a zero-column-sum fluctuation to an arbitrary charge derivative.
                q = rng.normal(size=(N, n, d))
                q = q-q.mean(0)+2*math.pi*angle/N
                close(q.sum(0), np.broadcast_to(2*math.pi*angle, (n, d)))
                assert N*N/beta*np.sum(q*q) >= 2*a*(angle@angle)-1e-10
                checked += 1
    return checked


def controls():
    n = 0
    for L in (16, 32, 64, 128, 256):
        x = np.arange(L)
        a = 2*math.pi/L
        b = math.pi/2
        low = np.stack([np.sin(a*x), np.cos(a*x)])
        high = np.stack([np.sin(b*x), np.cos(b*x)])
        close((low*low).sum(0), (high*high).sum(0))
        for k, z in ((a, low), (b, high)):
            freq = 2*np.sum((z-np.roll(z, 1, axis=1))**2)/L
            close(freq, 8*math.sin(k/2)**2)
        Y = 8.
        close(2*math.pi/Y*Y, 2*math.pi)
        assert Y*2*math.pi/L < 2*math.pi
        n += 1
    return n


def pathwise(rng):
    """Finite reversible skeletons and exact lower/upper race envelopes on paths."""
    chains = paths = caps = changed = retained = certificates = 0
    for n, d in ((3, 5), (4, 8), (5, 11)):
        mu = normalize(rng.random(n)+.2)
        y = np.sqrt(rows(rng.random((n, d))))
        words = np.array(list(product(range(n), repeat=5)))
        phi = y[words]
        laws, D = [], []
        for experiment in range(6):
            proba = mu[words[:, 0]].copy()
            reverse = mu[words[:, -1]].copy()
            budget = np.zeros(d)
            for t in range(4):
                v = rng.random((n, n))
                L = np.diag((v+v.T).sum(0))-(v+v.T)
                time = rng.uniform(.001, .06)
                L *= time/n**2
                lam, V = np.linalg.eigh(L/np.sqrt(np.outer(mu, mu)))
                P = (V*np.exp(-lam))@V.T*np.sqrt(mu[None, :]/mu[:, None])
                proba *= P[words[:, t], words[:, t+1]]
                reverse *= P[words[:, t+1], words[:, t]]
                budget += np.sum(y*(L@y), 0)
            close(proba, reverse)
            close(proba.sum(), 1.)
            sup = np.max((phi-phi[:, :1])**2, 1)
            excess = proba@sup
            assert (excess <= 20*budget+1e-10).all()
            laws.append(proba)
            D.append(excess)
            chains += 1
            paths += len(proba)
        A = 2.3
        pi = mu@(y**2)
        deletion = (2*pi[None, :]+2*np.array(D) > A*pi).any(0)
        assert pi[deletion].sum() <= (2+2*np.max(np.sum(D, 1)))*len(D)/A+1e-10
        z = np.maximum(0., y-A**2*np.sqrt(pi))
        z[:, deletion] = 0.
        for px in laws:
            close((px@z[words[:, 0]]), mu@z)
            assert ((px@z[words].max(1)) <= np.sqrt(pi)/A+1e-10).all()
            assert 1.-mu@np.sum(z*z, 1) <= pi[deletion].sum()+2*A*A*np.linalg.norm(mu@y)+1e-10
            caps += 1
    # For clock certificates, use positive smooth paths in several dimensions.
    for n in (3, 9, 31):
        for _ in range(45):
            z = rng.uniform(.05, .95, size=(2, 1, n))**2
            z = z*(1.+rng.uniform(-.08, .08, size=(2, 15, n)))
            z /= np.linalg.norm(z, axis=2, keepdims=True)
            lo = z.min(1)**2
            hi = z.max(1)**2
            T = 3.
            rates = lo+hi.sum(1)[:, None]-hi
            exact = np.sum(lo*(-np.expm1(-T*rates))/rates, 1)
            lower = lo.sum(1)/hi.sum(1)*(-np.expm1(-T*hi.sum(1)))
            assert (exact >= lower-1e-12).all()
            old, fresh = rng.exponential(size=(2, 2, 9, n))
            for side in (0, 1):
                omitted = hi[side] < hi[1-side] if side == 0 else hi[side] <= hi[1-side]
                new = np.where(omitted, fresh, old)

                def evaluate(clock):
                    time = clock/lo[side]
                    upper = clock/hi[side]
                    all_other = np.where(np.eye(n, dtype=bool), np.inf,
                                         upper[..., None, :]).min(-1)
                    proof = (time <= T) & (time < all_other)
                    assert np.all(proof.sum(-1) <= 1)
                    j = np.argmax(proof, -1)
                    passed = proof.any(-1)
                    winners = np.argmin(clock[..., None, :]/z[side]**2, -1)
                    assert (winners[passed] == j[passed][:, None]).all()
                    return passed

                before, after = evaluate(old), evaluate(new)
                affected = ((np.minimum(old, new) <= T*hi[side]) & omitted).any(-1)
                assert np.all((before == after) | affected)
                retained += int((~affected).sum())
                changed += int((before != after).sum())
                certificates += int(before.sum())
    assert changed and retained and certificates
    return chains, paths, caps, certificates, changed, retained


def structure():
    readme = (HERE / 'README.md').read_text()
    tags = [int(x) for x in re.findall(r'\\tag\{DR(\d+)\}', readme)]
    assert tags == list(range(1, 57))
    for left, right in ((r'\[', r'\]'), (r'\(', r'\)'), (r'\begin{split}', r'\end{split}')):
        assert readme.count(left) == readme.count(right)
    links = re.findall(r'\]\(([^)]+)\)', readme)
    assert all((HERE / dest).is_file() for dest in links if '://' not in dest)
    return len(tags), len(set(links))


def main():
    rng = np.random.default_rng(20261221203)
    print('Entropy, reversibility, averaged Fisher budget', entropy_flow(rng))
    print('Clipped covariances, deletions, noncommuting cases', tilted_mixtures(rng))
    print('Exact races, ordered hashes, disjoint cases', races_exact())
    print('Two-clock splits, preserved, changed', hash_split(rng))
    print('Readout trials, active inequalities, signed fits, heavy and light slots', rank_and_lists(rng))
    print('Heavy posterior pruning', prune_rare())
    print('Bridge derivative checks and largest residual', bridge_derivative(rng))
    print('Two-arm projections and strict one-arm losses', two_arms(rng))
    print('Toy planes, best paired excess, large-dimension exponent', gaussian_sums())
    print('Plaquette conditionings and final heat-log error', plaquette_fourier())
    print('Gauge/rectangle/charge checks', gauge_geometry(rng))
    print('Free paired-mode controls', controls())
    print('Path skeletons, histories, cap checks, certificates, changes, unchanged', pathwise(rng))
    print('Equation tags and local references', structure())


if __name__ == '__main__':
    assert sys.flags.optimize == 0
    assert sys.argv[1:] in ([], ['--lean'])
    if '--lean' in sys.argv:
        lean()
    main()
