"""Offline PVT tests. No external inputs or Wilson samples."""
from fractions import Fraction as Frac
from itertools import combinations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    path = here / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Pivot263\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Pivot263\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert sorted(name for name, _ in results) == sorted(names)
    assert len(names) == len(set(names)) == 23
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('PVT Lean', len(names), 'OK')


TOL = 2e-9
WORST = 0.
COUNT = 0


def check(x, y, tol=TOL):
    global WORST, COUNT
    a, b = np.asarray(x), np.asarray(y)
    scale = max(1., float(np.max(np.abs(a))), float(np.max(np.abs(b))))
    error = float(np.max(np.abs(a-b))) / scale
    assert error < tol, (error, x, y)
    WORST = max(WORST, error)
    COUNT += 1


def norm2(X):
    return np.vdot(X, X).real


def trace_norm(X):
    return np.linalg.svd(X, compute_uv=False).sum()


def power(X, f):
    eig, V = np.linalg.eigh(X)
    return (V*f(eig)) @ V.T


def root(X):
    return power(X, lambda x: np.sqrt(np.maximum(0., x)))


def test_detector():
    """PVT4-5 for block-row reductions, with and without a perfect split."""
    rng = np.random.default_rng(263205)
    generic = exact = 0
    for d in range(2, 10):
        for _ in range(15):
            V, W = [rng.normal(size=(d, d+4)) for _ in range(2)]
            D, N = V @ V.T, W @ W.T
            E = power(D-N, lambda x: (x > 0).astype(float))
            check(E @ E, E)
            loss = norm2((np.eye(d)-E) @ V) + norm2(E @ W)
            check(2*loss, np.trace(D+N)-trace_norm(D-N))
            check(trace_norm(V.T @ W), trace_norm(root(D) @ root(N)))
            assert loss <= trace_norm(V.T @ W) + TOL
            generic += 1

            U, _ = np.linalg.qr(rng.normal(size=(d, d)))
            m = rng.integers(1, d)
            V, W = U[:, :m] @ V[:m], U[:, m:] @ W[m:]
            E = power(V @ V.T - W @ W.T, lambda v: (v > 0).astype(float))
            check(V.T @ W, 0.)
            check(E @ V, V)
            check(E @ W, 0.)
            exact += 1
    return generic, exact


def test_mirror():
    """Compute the actual open sums in PVT7 before the thermal collapse."""
    rng = np.random.default_rng(263207)
    examples = gaps = 0
    for d in range(2, 8):
        for _ in range(8):
            V, _ = np.linalg.qr(rng.normal(size=(d, d)))
            P = np.einsum('ai,bi->abi', V, V).reshape(d*d, d)
            q = np.zeros(d)
            q[rng.choice(d, rng.integers(1, d), replace=False)] = 1.
            Q, E = np.diag(q), (V*q) @ V.T
            check(P.T @ P, np.eye(d))
            check(np.kron(E, np.eye(d)) @ P, P @ Q)
            check(np.kron(E, E) @ P, P @ Q)
            w = rng.uniform(.3, 2, size=d)
            w = w / np.linalg.norm(w)
            a = rng.uniform(.25, 1.1)

            def heat(t):
                return math.exp(-a*t)*np.eye(d) + (-math.expm1(-a*t))*np.outer(w, w)

            def private(t):
                M = heat(t)
                K = np.einsum('ai,bj,ij->ijab', V, V, np.sqrt(M)).reshape(d*d, d, d)
                pair = np.einsum('kij,klm->iljm', K, K).reshape(d*d, d*d)
                check(pair, P @ M @ P.T)
                return K

            assert norm2(Q @ heat(1.) - heat(1.) @ Q) > 1e-8
            s = rng.uniform(1.5, 2.5)
            cost, last = np.trace(Q @ heat(s)), math.inf
            for j in range(10):
                t = s/2**(j+1)
                A, B = private(t), private(s-t)
                D1 = np.einsum('kab,lba->kl', E @ A, B)
                D2 = np.einsum('kab,lba->kl', E @ A, E @ B)
                mixed = np.trace(Q @ heat(t) @ Q @ heat(s-t))
                check(norm2(D1), cost)
                check(norm2(D2), mixed)
                check(np.vdot(D2, D1), mixed)
                check(norm2(D1-D2), cost-mixed)
                assert 0 <= norm2(D1-D2) <= last+TOL
                last = norm2(D1-D2)
                gaps += 1
            examples += 1
    return examples, gaps


def test_contact():
    """A full projection A and its possibly non-projective compression C."""
    rng = np.random.default_rng(263217)
    cases = positive = sharp = 0
    for d in range(2, 11):
        for j in range(30):
            V, _ = np.linalg.qr(rng.normal(size=(d, d)))
            c = rng.uniform(.1, .9, size=d)
            if j % 3 == 0:
                c = rng.integers(2, size=d)
            C = (V*c) @ V.T
            W = (V*np.sqrt(c*(1-c))) @ V.T
            A = np.block([[C, W], [W, np.eye(d)-C]])
            check(A @ A, A)
            exponents = rng.uniform(-.8, .15, size=d)
            b, r = rng.uniform(.1, 1.4, size=2)

            def S(t):
                return np.diag(np.exp(t*exponents))

            def lifted(t):
                # A vanishing *positive* gap has p as its limit, not the full identity.
                return np.diag(np.r_[np.exp(t*exponents), np.zeros(d)])

            B = A @ lifted(b) @ A
            check(B[:d, :d], C @ S(b) @ C)
            near = np.trace(B @ B @ lifted(r))
            check(near, np.trace(C @ S(b) @ C @ S(b) @ C @ S(r)))
            far = np.trace(B @ lifted(0.) @ B @ lifted(r))
            defect = norm2(W @ S(b) @ C @ S(r/2))
            check(near-far, defect)
            check(near-far, np.trace(C @ S(b) @ (C-C@C) @ S(b) @ C @ S(r)))
            if j % 3 == 0:
                check(near, far)
                sharp += 1
            else:
                assert defect > 1e-7
                positive += 1
            for f in (0., .01, .1, .25, .5):
                z = f*r
                split = np.trace(B @ lifted(z) @ B @ lifted(r-z))
                check(split, np.trace(C @ S(b) @ C @ S(z) @ C @ S(b) @ C @ S(r-z)))
                cases += 1
    return sharp, positive, cases


def test_gap_projection():
    """PVT8 and PVT22-25 on randomly weighted commuting endpoint algebras."""
    rng = np.random.default_rng(263225)
    pairs = triples = 0
    for d in range(2, 10):
        for _ in range(8):
            V, _ = np.linalg.qr(rng.normal(size=(d, d)))
            T = np.diag(rng.uniform(.02, 1.25, size=d))
            bits = rng.integers(0, 2, size=(5, d))
            pts = [(V*row) @ V.T for row in bits]
            for i in range(5):
                X = pts[i]
                for j in range(i+1, 5):
                    Y = pts[j]
                    E = X @ Y
                    check(E, Y @ X)
                    check(E @ E, E)
                    check(np.trace((X-Y) @ (X-Y) @ T), np.trace((X+Y-2*E) @ T))
                    check(np.trace((E - E @ X) @ T), 0.)
                    pairs += 1
                    for k in range(j+1, 5):
                        Z = pts[k]
                        check(E @ (Y @ Z), X @ Y @ Z)
                        triples += 1
    return pairs, triples


def test_axis_fourier():
    """PVT33-36, using two conjugate momentum lists with identical weights."""
    rng = np.random.default_rng(263236)
    samples = moments = 0
    for d in range(2, 12):
        for _ in range(8):
            v, _ = np.linalg.qr(rng.normal(size=(d, d)))
            w = v[:, :rng.integers(1, d)]
            C = np.kron(np.eye(2), w @ w.T)
            alpha = np.tile(rng.uniform(-2., .25, size=d), 2)
            p = rng.integers(-5, 6, size=d)
            p = np.r_[p, -p]
            freq = p[None, :] - p[:, None]
            s, L = rng.uniform(.8, 1.2), rng.uniform(1.4, 3.)
            c = rng.uniform(.2, 2.)
            at_mid = C**2*np.exp(s*(alpha[:, None]+alpha[None, :])/2)
            D = np.sum(at_mid*np.exp(c*np.abs(freq)))
            D1 = D*math.exp((L-s)*max(alpha))
            endpoints = 0.
            for n in range(-10, 11):
                i, j = np.where(freq == n)
                u = C[i, j]**2 * np.exp(L*alpha[i])
                r = L*(alpha[j]-alpha[i])
                check(u.sum(), (u*np.exp(r)).sum())
                endpoints += u.sum()
                mid = np.sum(u*np.exp(.5*r))
                assert mid <= D1*math.exp(-c*abs(n)) + TOL
                for y in (.05, .18, .31, .49):
                    value = np.sum(u*np.exp(y*r))
                    assert value <= u.sum()**(1-2*y) * mid**(2*y) + TOL
                if n:
                    ratio = np.divide(np.expm1(r), r, out=np.ones_like(r), where=(r != 0))
                    mean = np.sum(u*ratio)
                    assert mean <= 2*u.sum()/(c*abs(n))+D1*math.exp(-c*abs(n)/2)+TOL
                samples += 1
            check(endpoints, np.trace(C @ np.diag(np.exp(L*alpha))))
            for a in (1, 2, 4, 8):
                moment = np.sum(at_mid*np.abs(freq)**(2*a)) * c**(2*a)
                assert moment <= D*math.factorial(2*a) + TOL
                moments += 1
    return samples, moments


def test_time_fourier():
    """Compare PVT37-38 to quadrature of the thermal trace, complex F included."""
    rng = np.random.default_rng(263237)
    nodes, weights = np.polynomial.legendre.leggauss(80)
    nodes, weights = (nodes+1)/2, weights/2
    loc = np.arange(25)/25
    samples = off = 0
    for d in range(2, 9):
        for _ in range(5):
            V, _ = np.linalg.qr(rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d)))
            W = V[:, :rng.integers(1, d)]
            F = W @ W.conj().T
            check(F @ F, F)
            l = rng.integers(-10, 3, size=d) / 5.
            s = rng.uniform(.5, 2.)
            m = rng.integers(-5, 6, size=d)
            U = np.exp(2j*np.pi*np.outer(loc, m))
            Fx = U[:, :, None]*F[None, :, :]*U.conj()[:, None, :]
            lhs = np.exp(np.outer(s*nodes, l))
            rhs = np.exp(np.outer(s*(1.-nodes), l))
            values = np.einsum('ij,nj,xji,ni->nx', F, lhs, Fx, rhs, optimize=True)
            dx = s*(l[None, :]-l[:, None])
            ex = np.exp(s*l)
            delta = ex[None, :]-ex[:, None]
            freq = m[None, :]-m[:, None]
            for n in (1, 2, 4, 8):
                means = (weights*np.exp(-2j*np.pi*n*nodes)) @ values
                for index in range(-10, 11):
                    ix = (freq == index)
                    actual = np.mean(means*np.exp(-2j*np.pi*index*loc))
                    terms = abs(F[ix])**2*delta[ix] / (dx[ix]-2j*np.pi*n)
                    check(actual, terms.sum())
                    positive = abs(F[ix])**2*delta[ix]*dx[ix] / (dx[ix]**2+(2*np.pi*n)**2)
                    check(actual.real, sum(positive))
                    assert all(positive >= 0.)
                    lower = abs(F[ix])**2*delta[ix]*dx[ix] / (dx[ix]**2+(2*np.pi)**2)
                    assert np.all(positive*n*n+TOL >= lower)
                    off += np.count_nonzero(lower > TOL)
                    samples += 1
    # A two-level example with a 1/n^2 temporal Fourier tail.
    s = 1.2
    direct = .25 * (1 + math.exp(-s) + np.exp(-s*nodes) + np.exp(-s*(1-nodes)))
    for n in range(1, 13):
        check(np.sum(weights*direct*np.exp(-2j*np.pi*n*nodes)),
              s*(1-math.exp(-s))/(2*(s*s+4*math.pi**2*n*n)))
    return samples, off, 12


def test_mixed_words():
    """PVT48 for two labels on an interval, plus a complex joint word on its complement."""
    rng = np.random.default_rng(263248)
    same = mixed = 0
    for d in range(2, 10):
        for _ in range(8):
            V, _ = np.linalg.qr(rng.normal(size=(d, d)))
            q = np.zeros(d)
            q[rng.choice(d, rng.integers(1, d), replace=False)] = 1.
            E = [(V*(1-q)) @ V.T, (V*q) @ V.T]
            kernels = []
            for _ in range(2):
                M = rng.uniform(.1, 1., size=(d, d))
                M *= q[:, None] == q[None, :]
                K = np.einsum('ai,bj,ij->ijab', V, V, M).reshape(d*d, d, d)
                kernels.append(K)
            A, B = kernels
            joint = rng.uniform(-1, 1, size=(d*d, d*d))
            joint = joint * np.exp(2j*np.pi*rng.random(joint.shape))
            for i, j in product((0, 1), repeat=2):
                double = np.einsum('kab,lba->kl', E[i] @ A, E[j] @ B)
                single = np.einsum('kab,lba->kl', E[i] @ A, B)
                if i == j:
                    check(double, single)
                    same += 1
                else:
                    check(double, 0.)
                    check(np.vdot(double, joint), 0.)
                    mixed += 1
    return same, mixed


def test_conditional():
    """PVT52 on signed, complex conditional kernels with a common finite rank bound."""
    rng = np.random.default_rng(263252)
    tested = nonempty = samples = 0
    for d in range(2, 9):
        for _ in range(10):
            shape = (3, d, d+1)
            p = np.exp(rng.normal(scale=1.7, size=shape))
            p /= p.sum()
            denom = p.sum(axis=2, keepdims=True) * p.sum(axis=1, keepdims=True)
            pW = p.sum(axis=(1, 2), keepdims=True)
            info = np.log((p*pW) / denom)
            for n in (1, 2, 3):
                V = np.sqrt(p) * rng.uniform(.5, 1., size=shape)
                V = V*np.exp(2j*np.pi*rng.uniform(size=shape))
                a, b = rng.normal(size=(3, d, n)), rng.normal(size=(3, n, d+1))
                D = a @ (b + 1j*rng.normal(size=b.shape))
                for M in (.0, .5, 1., 2., 4.):
                    mask = info > M
                    q = math.exp(-.5*M)
                    assert abs(np.vdot(V*mask, D)) <= q*math.sqrt(n*norm2(D))+TOL
                    bnd = np.linalg.svd(V*mask, compute_uv=False)[:, 0]
                    assert np.all(bnd <= q*np.sqrt(pW[:, 0, 0])+TOL)
                    nonempty += int(mask.any())
                    tested += 1
            # For an odd circle, the longer half has a smaller row norm squared.
            V, _ = np.linalg.qr(rng.normal(size=(d, d)))
            heat = rng.uniform(.05, 1., size=d)
            for k in (1, 2, 3):
                S = (V*heat**(k+1)) @ V.T
                expected = (V*heat**(2*k+1)) @ V.T
                assert np.all((S*S).sum(axis=1) <= np.diag(expected)+TOL)
                samples += 1
    return tested, nonempty, samples


def test_cliques():
    """PVT55 for all labelled simple graphs through order 5 and half-integral costs."""
    graphs = accepted = choices = 0
    for d in range(1, 6):
        edges = list(combinations(range(d), 2))
        masks = range(1 << d)
        subsets = [[i for i in range(d) if s & (1 << i)] for s in masks]
        induced = [sum(1 << k for k, (i, j) in enumerate(edges)
                       if s & (1 << i) and s & (1 << j)) for s in masks]
        for graph in range(1 << len(edges)):
            graphs += 1
            cliques = [v for v, req in zip(subsets, induced) if req and not (req & ~graph)]
            alpha = max(len(v) for v, req in zip(subsets, induced) if not (req & graph))
            for costs in product(range(3), repeat=d):
                if any(sum(costs[i] for i in v) > 2 for v in cliques):
                    continue
                accepted += 1
                support = sum(1 << i for i, cost in enumerate(costs) if cost == 2)
                assert not (induced[support] & graph)
                assert len(subsets[support]) <= alpha
                for j, (a, b) in enumerate(edges):
                    if (graph & (1 << j)) and costs[a] == 2:
                        assert costs[b] == 0
                    if (graph & (1 << j)) and costs[b] == 2:
                        assert costs[a] == 0
                choices += 1 << len(subsets[support])
    cycle = {(i, (i+1) % 5) for i in range(5)}
    assert max(sum(bits) for bits in product((0, 1), repeat=5)
               if all(bits[i]+bits[j] <= 1 for i, j in cycle)) == 2
    # The five edge constraints sum to 2 sum_i z_i <= 5. All z_i=1/2 attain it.
    assert sum(Frac(1, 2) for _ in range(5)) == Frac(5, 2) > 2
    assert (graphs, accepted, choices) == (1099, 68510, 138754)
    return graphs, accepted, choices, choices-accepted


def test_rational():
    """Exact PVT17, PVT37-38 denominators and finite dyadic harmonic costs."""
    contact = lower = harmonic = 0
    for m in range(1, 41):
        for i in range(m+1):
            c = Frac(i, m)
            defect = c**3 - c**4
            assert defect == c*c*(c-c*c) >= 0
            assert (defect == 0) == (c == 0 or c == 1)
            contact += 1
    c = Frac(1, 2)
    assert (c**3, c**4, c*c*(c-c*c)) == (Frac(1, 8), Frac(1, 16), Frac(1, 16))
    for a in range(1, 20):
        for b in range(1, 15):
            v = Frac(a, b)
            for n in range(1, 90):
                assert v / (v*v + 40*n*n) >= v / ((v*v+40)*n*n)
                lower += 1
    for k in range(12):
        block = sum(Frac(1, n) for n in range(2**k, 2**(k+1)))
        assert block >= Frac(1, 2)
        harmonic += 1
    return contact, lower, harmonic


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for test in (test_detector, test_mirror, test_contact, test_gap_projection,
                 test_axis_fourier, test_time_fourier, test_rational,
                 test_mixed_words, test_conditional, test_cliques):
        print('PVT', test.__name__, test(), flush=True)
    print('PVT numeric comparisons', COUNT, 'worst scaled error', f'{WORST:.3g}')
    if '--lean' in sys.argv:
        lean()

