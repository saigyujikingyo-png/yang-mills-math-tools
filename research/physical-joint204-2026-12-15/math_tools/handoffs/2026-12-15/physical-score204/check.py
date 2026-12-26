"""NS204. Deterministic finite checks. No production sampling."""
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert libs, 'Read-only Mathlib cache required'
    source = HERE / 'Audit.lean'
    result = subprocess.run(
        ['elan', 'run', release, 'lean', '-j2', '-DwarningAsError=true', str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(result.stdout, end='')
    result.check_returncode()
    names = re.findall(r'^theorem (\w+)', source.read_text(), re.M)
    deps = re.findall(r"'Score204\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps += [(n, '') for n in re.findall(
        r"'Score204\.(\w+)' does not depend on any axioms", result.stdout)]
    assert len(names) == len(set(names)) == len(deps)
    assert sorted(names) == sorted(n for n, _ in deps)
    assert all(not ax or set(ax.split(', ')) <=
               {'propext', 'Classical.choice', 'Quot.sound'} for _, ax in deps)
    assert not re.search(r'\b(sorry|admit|unsafe|axiom)\b', source.read_text())
    print('NS Lean scalar and finite sum checks', len(names))


def close(a, b, tol=3.e-9):
    if not np.allclose(a, b, atol=tol, rtol=tol):
        raise AssertionError((a, b))


def norm2(a):
    return np.sum(np.square(a))


def spectral(a, f):
    w, v = np.linalg.eigh(a)
    return (v*f(w))@v.T


def covariance(p, x, y):
    return ((x-p@x).T*p)@(y-p@y)


def tags():
    s = (HERE/'README.md').read_text()
    ids = [int(i) for i in re.findall(r'\\tag\{NS(\d+)\}', s)]
    assert ids == list(range(1, 1+len(ids))) and len(ids) == 54, ids
    for link in re.findall(r'\]\(([^)]*\.md)\)', s):
        if '://' not in link:
            assert (HERE/link).exists()
    assert len(re.findall(r'^theorem ', (HERE/'Audit.lean').read_text(), re.M)) == 45


def scalar():
    n = 0
    for a, b, c, l in product(range(1, 17), range(1, 13), range(1, 7), range(5)):
        x, t, s, q = Fr(l, a), Fr(1, 83+b), Fr(a, b), Fr(c)
        k = s/t
        assert 3/(k-42*s) <= 6*t/s
        f = k-6*s
        r = 1-(1-36*s/f)/q
        assert 0 <= r < 1 and 3/(f*q)/(1-r) == 3/(k-42*s)
        assert x/(1+x)**2 <= Fr(1, 4)
        assert x/(1+t*x) <= 1/t
        z, y = Fr(l+1, c), Fr(a, 3)
        assert min(1, q*t/s)*(z+s*y/q) <= z+t*y
        n += 1
    return n


def group_ring():
    """Conjugation projection on Q8. Evaluate both temporal keys explicitly."""
    group = np.r_[np.eye(4), -np.eye(4)]
    signs = np.ones((8, 4))
    for i in range(8):
        if i % 4:
            signs[i, 1:] = -1
            signs[i, i % 4] = 1
    aligned = signs[:, None, :]*group[None, :, :]
    vp, vm = np.meshgrid(np.arange(8), np.arange(8), indexing='ij')
    vp, vm = vp.ravel(), vm.ravel()
    count = bad = 0
    for beta, N, m in product([.4, 1.3, 2.5], [4, 6, 10], [0., .17]):
        mag = np.exp(beta*m*group[:, 0]/2)
        electric = np.exp(beta*np.einsum('id,ajd->iaj', group, aligned))
        trans = mag[:, None]*electric.mean(axis=1)*mag
        e, v = np.linalg.eigh(trans)
        S = trans/e[-1]
        roots = np.clip(e/e[-1], 0, 1)
        diag = np.diag(np.linalg.matrix_power(S, N))
        pi = diag/diag.sum()
        F = v*roots**(N/2)/np.sqrt(diag[:, None])
        close((F.T*pi)@F, np.diag(roots**N/diag.sum()))
        arc = np.linalg.matrix_power(S, N-2)
        tab = mag[:, None]*arc*mag
        W = group[vp]+group[vm]
        F1 = F[vp]
        d = 0.
        for i, u in enumerate(group):
            # P(V+ and V- | U) after exact key summation and relabeling.
            obs = np.zeros(64)
            for a, b in product(range(8), repeat=2):
                ii = np.argmax(aligned[a]@group.T, axis=1)
                jj = np.argmax(aligned[b]@group.T, axis=1)
                weights = tab*electric[i, a, :, None]*electric[i, b, None, :]
                np.add.at(obs, 8*ii[vp]+jj[vm], weights.ravel()/64)
            coeff = tab.ravel()
            def law(x):
                raw = coeff*np.exp(beta*W@x)
                return raw/raw.sum()
            p = law(u)
            close(obs/obs.sum(), p)
            B = p@F1
            close(B, (S[i]*np.linalg.matrix_power(S, N-1)[:, i])@F/diag[i])
            d += pi[i]*(p@np.sum((F1-B)**2, axis=1))
            pr = np.eye(4)-np.outer(u, u)
            D = beta*covariance(p, F1, W)@pr
            FD = np.array([((law(u+h)-law(u-h))@F1)/2.e-5 for h in 1.e-5*pr]).T
            close(D, FD)
            bad += np.linalg.norm(D-beta*covariance(p, F1, group[vp])@pr) > 1.e-6
            count += 1
        assert d <= 12*(np.sum(roots**(N-1))/diag.sum()-1)+1.e-9
    assert bad > 0
    return count, int(bad)


def sphere(rng):
    """S^3 exact angular integration with the semicircle weight."""
    n = 512
    a = math.pi*np.arange(1, n+1)/(n+1)
    w, z = np.sin(a)**2, np.cos(a)

    def weights(k):
        p = w*np.exp(k*(z-1))
        return p/p.sum()

    def sphere_mean(field):
        k = np.linalg.norm(field)
        vec = field/k
        return (weights(k)@z)*vec

    n1 = n2 = 0
    for beta, ratio in product([.25, .75, 1., 3., 6.], [84, 96, 127, 174]):
        k = beta*ratio
        p = weights(k)
        close(k*k*(p@(1-z*z))/3, k*(p@z))
        assert 2*(1-p@z) <= 3/k
        for l in [1, 2, 3, 5, 8, 13, 20, 32]:
            # Zonal S^3 harmonics on a uniform prior.
            lam = p@(np.sin((l+1)*a)/np.sin(a))/(l+1)
            m = 1-lam**2
            assert m*m + l*(l+2)*lam**4/k <= m+1.e-10
            for s in [.03, 1., 10.]:
                x = s*l*(l+2)/beta
                assert min(1, beta/(s*k))*x/(1+x) <= m+1.e-10
            n1 += 1
        for _ in range(4):
            u = rng.normal(size=(7, 4))
            u /= np.linalg.norm(u, axis=1)[:, None]
            field = k*u[0]+beta*u[1:].sum(axis=0)
            norm = np.linalg.norm(field)
            p = weights(norm)
            ez = p@z
            vec = field/norm
            proj = np.outer(vec, vec)
            cov = (p@(z-ez)**2)*proj + (p@(1-z*z))/3*(np.eye(4)-proj)
            assert np.linalg.eigvalsh(cov).max() <= 3/(k-42*beta)
            fd = np.array([(sphere_mean(field+beta*h)-sphere_mean(field-beta*h))/2.e-5
                           for h in 1.e-5*np.eye(4)]).T
            close(fd, beta*cov, 3.e-8)
            deriv = np.column_stack([fd@(np.eye(4)-np.outer(v, v)) for v in u[1:3]])
            assert norm2(deriv)/beta <= 12/ratio*np.trace(cov)+1.e-10
            n2 += 1
    return n1, n2


def gaussian_readout(rng):
    """Two-dimensional Gaussian observation and independent time quadrature."""
    zz, ww = np.polynomial.hermite.hermgauss(22)
    G = np.array(list(product(zz, repeat=2)))*np.sqrt(2)
    weights = np.outer(ww, ww).ravel()/np.pi
    tt, wt = np.polynomial.legendre.leggauss(14)
    count = 0
    for case, r in product(range(8), [.01, .09, .35]):
        X = rng.uniform(-.95, .95, size=(5, 2))
        if case % 3 == 0:
            X[:, 1] = .4*X[:, 0]
        Y = rng.uniform(-1, 1, size=(5, 3))
        if case % 2 == 0:
            Y[:, -1] = Y[:, 0]
        p = rng.random(5)
        p /= p.sum()
        XY = np.column_stack([X, Y])
        prior = covariance(p, XY, XY)
        x2 = np.sum(X*X, axis=1)
        base = np.outer(p, weights).ravel()

        def stats(v):
            obs = (v*X[:, None, :]+np.sqrt(v)*G[None, :, :]).reshape(-1, 2)
            post = np.exp(obs@X.T-v*x2/2)*p
            post /= post.sum(axis=1)[:, None]
            means = post@XY
            second = (post@(XY[:, :, None]*XY[:, None, :]).reshape(5, -1)).reshape(-1, 5, 5)
            cov = second-means[:, :, None]*means[:, None, :]
            square = np.einsum('nik,njk,n->ij', cov[:, :, :2], cov[:, :, :2], base)
            return covariance(base, means, means), np.einsum('n,nij->ij', base, cov), square

        explained, rem, _ = stats(r)
        close(explained+rem, prior)
        quad = sum(weight*stats(r*(time+1)/2)[2] for weight, time in zip(wt, tt))*r/2
        close(quad, explained, 1.e-8)
        C = prior[:2, :2]
        D = prior[2:, :2]
        S = prior[2:, 2:]+.001*np.eye(3)
        A = explained[2:, :2]
        J = rng.normal(size=(3, 2))
        q = 4*norm2(J)
        white = spectral(S, lambda x: x**(-.5))
        cap = C@np.linalg.inv(np.eye(2)+r*C)
        assert np.linalg.eigvalsh(cap-rem[:2, :2]).min() > -1.e-8
        assert np.linalg.eigvalsh(rem[:2, :2]-(D-A).T@np.linalg.solve(S, D-A)).min() > -1.e-8
        assert np.linalg.eigvalsh(explained[:2, :2]-A.T@np.linalg.solve(S, A)).min() > -1.e-8
        assert abs(np.linalg.norm(white@D@J.T)-np.linalg.norm(white@A@J.T)) <= np.sqrt(q/(4*r))+1.e-9
        lhs = np.trace(A@J.T)**2
        assert lhs <= np.trace(quad[2:, 2:])*np.trace(J@quad[:2, :2]@J.T)+1.e-8
        count += 1
    return count


def filters(rng):
    """Joint two-arm Gaussian lift. Exact generators on the first chaos."""
    count = 0
    noncommuting = 0
    maxdiff = 0.
    for case in range(12):
        M = np.hstack([np.eye(2), np.eye(2)])
        w = rng.normal(size=(4, 4))
        R = w@w.T+.35*np.eye(4)
        C = M@np.linalg.solve(R, M.T)
        w = rng.normal(size=(2, 2))
        marginal = w@w.T+.4*np.eye(2)
        K = marginal+C
        joint = np.block([[K, -M], [-M.T, R]])
        root = spectral(joint, np.sqrt)
        white = np.linalg.inv(root)
        Y = np.r_[rng.normal(size=2), 0., 0.]
        Y /= np.linalg.norm(white@np.r_[0., 0., Y])
        B = M@np.linalg.solve(R, Y)
        H = white@np.r_[B, -Y]
        d = norm2(H)
        close(d, Y@np.linalg.solve(R, Y))
        A = root[:, :2]@root[:2, :]
        L = root[:, 2:]@root[2:, :]
        for a, b, r, s in product([.4, 3., 8.], [.4, 1.5, 4.], [.3, 2.], [.7, 3.]):
            # Two disjoint scalar updates, N=beta=1.
            J = np.sqrt(s)*B/(1+s*np.diag(marginal))
            eta = np.sqrt(s)*J@B/2
            assert norm2(J) <= .5+1.e-9
            f = white@np.r_[K@J, -M.T@J]
            close(f@H, 2*eta/np.sqrt(s))
            close(f@L@f, 2*norm2(J))
            assert f@L@f <= 1+1.e-9
            P = spectral(A, lambda x: (x > a).astype(float))
            Q = spectral(L, lambda x: (x <= b).astype(float))
            assert norm2(f-P@f) <= a/2+1.e-9
            assert norm2(f-Q@f) <= 1/b+1.e-9
            noncommuting += np.linalg.norm(P@Q-Q@P) > 1.e-6
            proj = np.eye(2)-np.linalg.inv(np.eye(2)+r*C)
            smooth = white@np.r_[-C@proj@J, M.T@proj@J]
            assert np.linalg.norm(f+smooth) <= 2/np.sqrt(s)+np.sqrt(.5/r)+1.e-8
            close(P@H, P@white@np.r_[B, 0., 0., 0., 0.])
            for op in [P@Q, Q@P]:
                err = abs(2*eta/np.sqrt(s)+H@op@smooth)
                bound = np.sqrt(d)*(np.sqrt(a/2)+1/np.sqrt(b)+2/np.sqrt(s)+np.sqrt(.5/r))
                assert err <= bound+1.e-9
                count += 1
            maxdiff = max(maxdiff, abs(H@(P@Q-Q@P)@smooth))
    assert noncommuting > 0 and maxdiff > 1.e-3
    return count, int(noncommuting), float(maxdiff)


def gauge_tables():
    # Product model on Q8 has the same trace-square and centering as Haar.
    cases = 0
    c = Fr(1, 20)
    for n in [1, 2, 3, 5, 8, 13, 21]:
        e = e2 = mass = Fr(0)
        for positive in range(n+1):
            for negative in range(n-positive+1):
                zero = n-positive-negative
                q = Fr(math.comb(n, positive)*math.comb(n-positive, negative)*6**zero,
                       8**n)
                h2 = Fr((positive-negative)**2, n)
                dx2 = Fr(4*zero, n)
                v = c**2*dx2/(1+h2)**2
                mass += q
                e += q*v
                e2 += q*v*v
                cases += 1
        assert mass == 1 and e >= c*c/2
        assert e2/(8*2*c*c/n) >= c*c*n/64
    groups = 0
    for shape in product([3, 4, 5], repeat=3):
        vertices = list(product(*(range(i) for i in shape)))
        for i, on in product(range(3), [0, 1]):
            edges = []
            adj = {v: [] for v in vertices}
            for v, a in product(vertices, range(3)):
                if a == i and (v[(i+1) % 3] == 0) == bool(on):
                    continue
                w = list(v)
                w[a] = (w[a]+1) % shape[a]
                w = tuple(w)
                edges.append((v, w))
                adj[v].append(w)
                adj[w].append(v)
            seen = {vertices[0]}
            stack = [vertices[0]]
            while stack:
                v = stack.pop()
                for w in adj[v]:
                    if w not in seen:
                        stack.append(w)
                        seen.add(w)
            assert len(seen) == len(vertices)
            assert len(edges)-len(vertices)+1 >= 2
            groups += 1
    return cases, groups


def signed_overlap(rng):
    """Recompute NS43-49 on coupled Gaussian variables by full precision inverses."""
    nodes, weights = np.polynomial.legendre.leggauss(80)
    M = np.hstack([np.eye(2), np.eye(2)])
    n = 0
    unequal = 0
    for rep in range(6):
        x = rng.normal(size=(4, 4))
        R = x@x.T+.75*np.eye(4)
        x = rng.normal(size=(2, 2))
        K = x@x.T+.8*np.eye(2)+M@np.linalg.solve(R, M.T)
        joint = np.block([[K, -M], [-M.T, R]])
        Y = np.zeros((2, 6))
        Y[:, 2:4] = rng.normal(size=(2, 2))
        B = np.zeros_like(Y)
        B[:, :2] = Y[:, 2:]@np.linalg.solve(R, M.T)
        d = np.trace((B-Y)@np.linalg.solve(joint, (B-Y).T))
        for lam, pin in product([1/84, .1, 1., 3.], [.125, 84.]):
            signal = np.hstack([np.eye(2)/np.sqrt(lam), np.sqrt(lam)*M])
            base = joint.copy()
            base[:2, :2] += pin*np.eye(2)

            def stats(a):
                cov = np.linalg.inv(base+a*signal.T@signal)
                h = np.trace(B@cov@Y.T)
                db, dy = B@cov@signal.T, Y@cov@signal.T
                product_trace = np.sum(db*dy)
                v1, v2 = np.trace(B@cov@B.T), np.trace(Y@cov@Y.T)
                explained = []
                for sector, other in [(slice(0, 2), slice(2, 6)), (slice(2, 6), slice(0, 2))]:
                    cross = signal@cov[:, sector]
                    direct = cross@np.linalg.solve(cov[sector, sector], cross.T)
                    residual = signal[:, other]@np.linalg.solve(
                        (base+a*signal.T@signal)[other, other], signal[:, other].T)
                    close(direct+residual, signal@cov@signal.T)
                    explained.append(spectral(direct, lambda x: np.sqrt(np.maximum(0., x))))
                k = np.linalg.norm(explained[0]@explained[1], ord=2)
                assert 2*abs(product_trace) <= k*(v1+v2)+1.e-8
                assert v1+v2 <= 2*h+d+1.e-9
                return np.array([h, k, product_trace, 2*product_trace/(2*h+d)])

            m = stats(0)[0]
            close(stats(1)[0], 0.)
            close(m, np.trace(B@np.linalg.solve(base, B.T)))
            total = sum(w*stats((u+1)/2) for u, w in zip(nodes, weights))/2
            close(total[2], m, 1.e-7)
            close(total[3], np.log1p(2*m/d), 1.e-7)
            assert total[1] >= total[3]-1.e-9
            unequal += total[1] > 1.1*total[3]
            n += 1
    return n, int(unequal)


def binary_signal():
    # Direct spherical quadrature. Midpoint direction is e0.
    n = 16384
    a = math.pi*np.arange(1, n+1)/(n+1)
    x = np.cos(a)
    count = 0
    for t, r in product([1/84, 1/112, 1/200], [.1, .5, 1., 3., 6., 9.]):
        # r=beta*t. S^3 disintegration along e1; transverse S^2 angle exact.
        c = np.sqrt(1-t*t)
        k = r/(t*t)
        l = k*t*x
        h = k*c*np.sin(a)
        # log(sinh(h)/h), with common k subtracted
        base = 2*np.log(np.sin(a))+(h-k)+np.log(-np.expm1(-2*h))-np.log(2*h)
        logcosh = np.logaddexp(l, -l)-np.log(2.)
        z = np.sum(np.exp(base+logcosh))
        affinity = np.sum(np.exp(base))/z
        var = np.sum(np.exp(base-logcosh))/z
        assert var+1.e-8 >= affinity**2
        assert affinity+1.e-8 >= np.exp(-r/(1+c))
        assert np.log1p(2*var*np.sinh(r)**2) <= 4*r+1.e-8
        count += 1
    return count


def maxwell():
    count = 0
    for n, omega, t in product([4, 6, 9, 12, 20], [.02, .2, 1., np.sqrt(2)], [1/84, .1, 1.]):
        nu = 2*np.arcsinh(.5*omega)
        p = 2*np.sinh(nu)*np.tanh(n*nu/2)
        shift = np.roll(np.eye(n), 1, axis=1)
        precision = (2+omega**2)*np.eye(n)-shift-shift.T
        close(np.linalg.inv(precision)[0, 0], 1/p)
        D = np.linalg.inv(precision[1:, 1:])[np.ix_([0, n-2], [0, n-2])]
        a, b = np.sinh((n-1)*nu), np.sinh(nu)
        close(D, np.array([[a, b], [b, a]])/np.sinh(n*nu))
        assert D.sum() <= 2+1.e-9
        close(D.sum(), 2+omega**2-p)
        precision[0, 0] += 1/t
        S = np.linalg.inv(precision)[np.ix_([1, n-1], [1, n-1])]
        close(S, D+np.outer(D.sum(axis=1), D.sum(axis=1))/(p+1/t))
        assert np.linalg.eigvalsh(np.kron(np.eye(3), S)).max() <= 1+2*t+1.e-9
        count += 1
    return count


def run():
    tags()
    rng = np.random.default_rng(204093)
    print('NS rational grids', scalar(), 'Q8 and omitted-arm failures', group_ring())
    print('NS sphere, angular and derivative tests', sphere(rng))
    print('NS Gaussian readout covariance quadratures', gaussian_readout(rng))
    print('NS filter tests, noncommuting pairs, max order difference', filters(rng))
    print('NS exact gauge table and connected complements', gauge_tables())
    print('NS coupled observations, nonsharp overlap bounds', signed_overlap(rng))
    print('NS binary probes', binary_signal(), 'Maxwell', maxwell())


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    run()
    if sys.argv[1:]:
        lean()
