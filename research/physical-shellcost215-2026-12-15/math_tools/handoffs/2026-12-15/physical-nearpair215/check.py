"""NP215 deterministic checks. No simulation of a physical limit."""
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import warnings

warnings.simplefilter('error')

# Keep the deterministic small matrix checks from oversubscribing a shared host.
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import i1e, ive, k1e, kve, roots_chebyu


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    version = (core / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Required local Mathlib cache is absent')
    path = here / 'Audit.lean'
    source = path.read_text()
    names = re.findall(r'^theorem (\w+)', source, flags=re.M)
    requested = re.findall(r'^#print axioms (\w+)', source, flags=re.M)
    assert len(set(names)) == len(names) == 134 and requested == names
    assert not re.search(r'\b(sorry|admit|axiom|native_decide|unsafe)\b', source)
    proc = subprocess.run(['elan', 'run', version, 'lean', '-j2', '-DwarningAsError=true',
                           str(path)], env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'NearPair215\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'NearPair215\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(name for name, _ in results) == sorted(names)
    for name, description in results:
        assert not description or set(description.split(', ')) <= {
            'propext', 'Classical.choice', 'Quot.sound'}, (name, description)
    print('Lean names and standard axiom sets checked', len(names))


def close(x, y, tol=2.e-10):
    if not np.allclose(x, y, rtol=tol, atol=tol):
        raise AssertionError((np.max(np.abs(np.array(x)-np.array(y))), x, y))


def psi(s, x):
    return x*(np.log(x)-np.log(1+np.exp(-s)*(x-1))) + np.expm1(-s)*(x-1)


def bounded_kl(s, p, q, axis=None):
    a = np.exp(-s)
    return (p*(np.log(p)-np.log(a*p+(1-a)*q))).sum(axis=axis)


def cost(c, p, q, axis=None):
    return ((p-q)**2/(p+c*q)).sum(axis=axis)


def constant(s, a):
    return (1+a/(s+np.expm1(-s)))*(1+np.exp(-a)*(s+a)/psi(s, np.exp(-a)))


def normalized(x, axis=None):
    return x/x.sum(axis=axis, keepdims=True)


def product_base(p):
    return p.sum(axis=-1, keepdims=True)*p.sum(axis=-2, keepdims=True)


def random_pmf(rng, shape):
    u = np.exp(rng.uniform(-7., 7., size=shape))
    return normalized(u)


def stopping():
    """Compute actual stopped likelihoods and adaptive costs at every visited node."""
    rng = np.random.default_rng(21501)
    tested, stopped, nodes, amplifications = 0, 0, 0, 0
    worst = 0.
    for _ in range(64):
        dims = tuple(int(k) for k in rng.integers(2, 4, size=5))
        p, q = [random_pmf(rng, dims) for _ in range(2)]
        for s in (.5, 1.25, 4., 15.):
            a = 2*math.log1p(s)
            raw = bounded_kl(s, p, q)
            credit = exact = partial = stopped_fee = tail = stop_mass = 0.
            active = np.ones(1, dtype=bool)
            for j, n in enumerate(dims):
                u = p.reshape(len(active), n, -1).sum(axis=2)
                v = q.reshape(len(active), n, -1).sum(axis=2)
                us, vs = u.sum(axis=1), v.sum(axis=1)
                r = us/vs
                ell = np.log1p(math.expm1(s)/r)
                adj = bounded_kl(ell[:, None], u/us[:, None], v/vs[:, None], axis=1)
                fixed = bounded_kl(s, u/us[:, None], v/vs[:, None], axis=1)
                credit += us @ fixed
                exact += us @ adj
                partial += us[active] @ adj[active]
                tail += us[~active] @ adj[~active]
                next_live = (u/v > math.exp(-a)) & (j < len(dims)-1)
                report = active[:, None] & ~next_live
                stopped_fee += (v*psi(s, u/v))[report].sum()
                if j < len(dims)-1:
                    stop_mass += v[report].sum()
                    stopped += report.sum()
                nodes += active.sum()
                active = (active[:, None] & next_live).ravel()
            close(raw, exact)
            close(stopped_fee, partial)
            close(partial+tail, raw)
            assert stop_mass*psi(s, math.exp(-a)) <= partial+1.e-10
            assert tail <= math.exp(-a)*(s+a)*stop_mass+1.e-10
            assert raw <= constant(s, a)*credit+1.e-10
            worst = max(worst, abs(raw-exact))
            amplifications += int(raw > credit+1.e-8)
            tested += 1
    # A depth-two law where replacing the adaptive parameter by the initial one costs too little.
    p = np.array([[.382, .018], [.3, .3]])
    q = np.array([[.02, .58], [.2, .2]])
    s = 1.
    base = bounded_kl(s, p.sum(1), q.sum(1))
    direct = bounded_kl(s, p, q)
    fixed = base + p.sum(1) @ bounded_kl(s, normalized(p, 1), normalized(q, 1), 1)
    assert direct > fixed
    print('NP6–7 stopped trees / live nodes / early stops / error', tested, nodes, stopped,
          f'{worst:.3g}', 'fixed-parameter failures', amplifications+1)


def prefixes():
    rng = np.random.default_rng(21502)
    npairs = shells = thresholds = 0
    worst = 0.
    for _ in range(36):
        # Four-by-three binary positions, flatten in actual reveal order on each side.
        a = random_pmf(rng, (16, 8))
        base = product_base(a)
        total = np.sum(a*np.log(a/base))
        reconstructed = 0.
        for s in (.6, 2., 8.):
            chain = 0.
            for i in range(4):
                for j in range(3):
                    joint = a.reshape(2**i, 2, -1, 2**j, 2, 2**(2-j)).sum(axis=(2, 5))
                    joint = joint.transpose(0, 2, 1, 3).reshape(-1, 2, 2)
                    mass = joint.sum(axis=(1, 2))
                    p = joint/mass[:, None, None]
                    q = product_base(p)
                    step = bounded_kl(s, p, q, (1, 2))
                    chain += mass @ step
                    if s == 2.:
                        reconstructed += mass @ (p*np.log(p/q)).sum(axis=(1, 2))
                    for c in (.25, 1., 3., 25.):
                        tc = cost(c, p, q, (1, 2))
                        h = math.log1p(c)
                        assert np.all(step <= (c*c/(1+c)+max(0., s-h))*tc+1.e-11)
                        assert np.all(tc <= 1+1/c)
                        if c >= 1.:
                            t1 = cost(1., p, q, (1, 2))
                            for cutoff in (1.01, 3., 12.):
                                tail = ((p > cutoff*q)*p).sum(axis=(1, 2))
                                assert np.all(tc <= tail+(1+cutoff)/c*t1+1.e-12)
                                assert np.all(tc >= tail*(1-1/cutoff)**2/(1+c/cutoff)-1.e-12)
                                assert np.all(t1 <= c*tc+1.e-12)
                                thresholds += len(mass)
                    npairs += len(mass)
            assert bounded_kl(s, a, base) <= constant(s, 2*math.log1p(s))**2*chain+1.e-10
        close(total, reconstructed)
        worst = max(worst, abs(total-reconstructed))
        # U,H have an arbitrary law. A common channel gives C,D from H.
        for _ in range(7):
            uh = random_pmf(rng, (3, 5))
            ch = normalized(np.exp(rng.uniform(-9., 9., size=(5, 4, 3))), (1, 2))
            ucd = np.einsum('uh,hcd->cud', uh, ch)
            mu = ucd.sum(axis=(1, 2))
            pair = ucd/mu[:, None, None]
            for s in (.01, .4, 2., 9., 30.):
                left = mu @ bounded_kl(s, pair, product_base(pair), (1, 2))
                right = bounded_kl(s+1, uh, product_base(uh))
                assert left <= right+1.e-10
                shells += 1
    print('NP8–15 shells / conditionals / cutoff tests / KL double-chain error',
          shells, npairs, thresholds, f'{worst:.3g}')


def s3_nodes(d):
    x, w = roots_chebyu(d)
    return x, w*(2/math.pi)


def logz(x):
    r = np.abs(np.asarray(x))
    v = np.where(r > 1.e-6, r, 1.)
    return np.where(r > 1.e-6, v+np.log(2*ive(1, v)/v), r*r/8-r**4/384)


def mean_length(x):
    r = np.abs(np.asarray(x))
    v = np.where(r > 1.e-6, r, 1.)
    return np.sign(x)*np.where(r > 1.e-6, ive(2, v)/ive(1, v), r*(1-r*r/24)/4)


def occupation(r):
    return 2*r*i1e(r)*k1e(r)


def radial():
    worst = 0.
    for r in np.geomspace(1.e-4, 300., 48):
        # Precision integral in log(lambda/r), with the angular partition removed numerically.
        def radial_log(u):
            return .5*r*r*math.exp(float(logz(r))-r*math.cosh(u)-u)
        # Solve the independent flux formula by integrating to r+55.
        def flux(u):
            return 2*r*math.exp(-2*u+2*float(logz(r)-logz(r*math.exp(u))))
        direct = quad(radial_log, -42., 42., epsabs=3.e-13, points=[0.], limit=300)[0]
        solved = quad(flux, 0., math.log1p(55./r), epsabs=3.e-13,
                      epsrel=3.e-12, limit=300)[0]
        bessel = occupation(r)
        close(direct, bessel)
        close(solved, bessel)
        assert 2*r/(2*r+3) < bessel < 1
        worst = max(worst, abs(direct-bessel), abs(solved-bessel))
    for b in [1., 2.5, 5., 40., 300., 1.e5]:
        integral = quad(lambda z: occupation(math.expm1(z))/(1+math.expm1(z)/b),
                        0., math.log(b)+45., epsabs=1.e-11)[0]
        cap = 1. if b == 1. else b*math.log(b)/(b-1)
        assert 0 < integral <= cap and cap-integral < 1.5
    print('NP26 and NP36 radial checks / error', 48, 6, f'{worst:.3g}')



def cross_table(h, k, mass, x):
    def density(a):
        return np.exp(x[:, None]*a-logz(a))
    left, right = density(h), density(k)
    p = (left*mass) @ right.T
    q = np.outer(left @ mass, right @ mass)
    return left, right, p, q


def gram():
    rng = np.random.default_rng(21517)
    n = 0
    err, entropy_error = 0., 0.
    x, w = s3_nodes(64)
    weights = np.outer(w, w)
    for _ in range(12):
        h, k = rng.uniform(-1.25, 1.25, size=(2, 4))
        mass = normalized(rng.uniform(.05, 1., size=4))
        L, R, p, q = cross_table(h, k, mass, x)
        target = np.sum(weights*p*np.log(p/q))
        cs = np.array([.15, 1., 1.8, 8., 33.])
        exact = np.array([cost(c, p*weights, q*weights) for c in cs])
        prev = np.zeros_like(exact)
        for d in [1, 3, 6, 10, 13]:
            z = np.arccos(x[:, None])
            phi = np.sin(z*np.arange(1, d+2))/np.sin(z)
            close((w*phi.T) @ phi, np.eye(d+1))
            def matrices(a):
                return (w*phi.T) @ a, np.einsum('ij,ik,il,i->ljk', phi, phi, a, w)
            m1, g1 = matrices(L)
            m2, g2 = matrices(R)
            v = (m1*mass) @ m2.T-np.outer(m1 @ mass, m2 @ mass)
            close(v, phi.T @ ((p-q)*weights) @ phi)
            v = v.ravel()
            gp = sum(a*np.kron(b, c) for a, b, c in zip(mass, g1, g2))
            gq = np.kron(np.einsum('i,ijk->jk', mass, g1), np.einsum('i,ijk->jk', mass, g2))
            val, vec = eigh(gp, gq)
            assert val.min() > 0
            z2 = (vec.T @ v)**2
            cur = np.array([(z2/(val+c)).sum() for c in cs])
            assert np.all(cur >= prev-1.e-12) and np.all(cur <= exact+1.e-12)
            prev = cur
            for c, y in zip(cs, cur):
                close(y, v @ np.linalg.solve(gp+c*gq, v))
                n += 1
            # Numerically stable logarithmic divided difference at lambda = 1.
            u = val-1
            f = np.zeros_like(u)
            mask = np.abs(u) < 1.e-3
            t = u[mask]
            f[mask] = .5-t/6+t*t/12-t**3/20+t**4/30
            f[~mask] = (val[~mask]*np.log1p(u[~mask])-u[~mask])/u[~mask]**2
            entropy = z2 @ f
            assert -1.e-12 <= entropy <= target+1.e-12
        err = max(err, np.max(np.abs(exact-cur)))
        entropy_error = max(entropy_error, abs(target-entropy))
    assert max(err, entropy_error) < 1.e-8
    print('NP16–20 Gram solves / last-degree T and KL errors', n,
          f'{err:.3g}', f'{entropy_error:.3g}')


def angular_grid(fields, b, nr=56, nx=32):
    """S3 prior with two collinear local fields. The posterior vector has two components."""
    theta, dt = np.polynomial.legendre.leggauss(nr)
    theta, dt = (theta+1)/2, dt/2
    r = b*theta**2/(1-theta**2)
    x, dx = s3_nodes(nx)
    weights = np.outer(2*theta*dt*occupation(r), dx).ravel()
    r, x = [v.reshape(-1, 1) for v in np.meshgrid(r, x, indexing='ij')]
    h = fields[None, :]
    norm = np.sqrt(h*h+r*r+2*h*r*x)
    K = np.exp(logz(norm)-logz(r)-logz(h))
    close(K.reshape(nr, nx, 2).transpose(0, 2, 1) @ dx, 1., 1.e-10)
    first = mean_length(norm)*(h+r*x)/norm
    second = mean_length(norm)*r*np.sqrt(1-x*x)/norm
    diff = ((b+r[:, 0])**2/b)*(np.diff(first, axis=1)[:, 0]**2+
                                 np.diff(second, axis=1)[:, 0]**2)
    return K, weights, diff


def angular():
    worst_kl = worst_t = worst_d = worst_joint = 0.
    points = 0
    pairs = [
        ([-.65, .5], [.8, -.65], [.48, .52], 1.5),
        ([.35, 1.4], [1.6, -.25], [.23, .77], 2.2),
        ([-1.2, .7], [-.4, .88], [.62, .38], 2.8),
    ]
    x, w = s3_nodes(64)
    for h, k, mass, b in pairs:
        h, k, mass = np.array(h), np.array(k), np.array(mass)
        _, R, p, q = cross_table(h, k, mass, x)
        p, q = [v*np.outer(w, w) for v in (p, q)]
        close(p.sum(), 1.)
        target = (p*np.log(p/q)).sum()
        e, de, delta = angular_grid(h, b)
        f, df, gamma = angular_grid(k, b)
        # One-sided NP29 with real opposite edge, and independently the prior covariance NP30.
        right = R @ mass
        left = e @ mass
        joint = (e*mass) @ R.T
        base = np.outer(left, right)
        ratio = joint/base
        post = mass[0]*np.outer(e[:, 0], R[:, 0])/joint
        given = mass[0]*e[:, 0]/left
        prediction = delta[:, None]*(post-given[:, None])**2
        measure = np.outer(de, w)*joint
        recovered = .5*(measure*prediction).sum()
        worst_kl = max(worst_kl, abs(recovered-target))
        cov2 = np.outer(delta*(given*(1-given))**2, (R[:, 0]-R[:, 1])**2)
        for c in [.15, 1., 3., 40.]:
            u = (measure*prediction*(1+c)**2*ratio/(ratio+c)**3).sum()
            v = (np.outer(de*left, w)*cov2*(1+c)**2/(right[None, :]*(ratio+c)**3)).sum()
            close(u, v, 1.e-12)
            worst_t = max(worst_t, abs(u-cost(c, p, q)))
        for s in [.15, 1., 5.]:
            a = np.exp(-s)
            u = .5*(measure*prediction*((1-a)/(1+a*(ratio-1)))**2).sum()
            worst_d = max(worst_d, abs(u-bounded_kl(s, p, q)))
        # NP28, two independent radii. Given the latent class the two posteriors factor.
        recovered = 0.
        for i in range(0, len(de), 96):
            sl = slice(i, i+96)
            joint = (e[sl]*mass) @ f.T
            prob = mass[0]*np.outer(e[sl, 0], f[:, 0])/joint
            recovered += .5*(np.outer((de*delta)[sl], df*gamma)*joint*
                             (prob*(1-prob))**2).sum()
            points += joint.size
        worst_joint = max(worst_joint, abs(recovered-target))
    print('NP28–30 angle pairs / errors KL(1), T, D, KL(2)', points,
          *(f'{v:.3g}' for v in (worst_kl, worst_t, worst_d, worst_joint)))
    assert max(worst_kl, worst_t, worst_d, worst_joint) < 3.e-9



def unit(x):
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def qmul(a, b):
    u, x = a[..., :1], a[..., 1:]
    v, y = b[..., :1], b[..., 1:]
    return np.concatenate((u*v-(x*y).sum(axis=-1, keepdims=True),
                           u*y+v*x+np.cross(x, y)), axis=-1)


def inv(q):
    return q*np.array([1., -1., -1., -1.])


def action(U, beta):
    # Independent full periodic Wilson sum with each oriented positive plaquette once.
    total = 0.
    for i in range(4):
        for j in range(i):
            u, v = U[..., i, :], U[..., j, :]
            a = qmul(u, np.roll(v, -1, i))
            b = qmul(v, np.roll(u, -1, j))
            total += qmul(a, inv(b))[..., 0].sum()
    return beta*total


def staples(U, key):
    x, mu = np.array(key[:4]), key[4]
    axes = np.eye(4, dtype=int)
    def edge(y, nu):
        return U[tuple(y % U.shape[:4])+(nu,)]
    values = []
    for nu in range(4):
        if nu == mu:
            continue
        w = x-axes[nu]
        values.append(qmul(qmul(edge(x, nu), edge(x+axes[nu], mu)),
                           inv(edge(x+axes[mu], nu))))
        values.append(qmul(qmul(inv(edge(w, nu)), edge(w, mu)), edge(w+axes[mu], nu)))
    return np.array(values)


def hopf(torder=14, order=24):
    t, dt = np.polynomial.legendre.leggauss(torder)
    a = (2*math.pi/order)*np.arange(order)
    r, s, u = np.meshgrid((t+1)/2, a, a, indexing='ij')
    points = np.stack([np.sqrt(r)*np.cos(s), np.sqrt(r)*np.sin(s),
                       np.sqrt(1-r)*np.cos(u), np.sqrt(1-r)*np.sin(u)], axis=-1)
    weights = np.repeat(dt/(2*order*order), order*order)
    return points.reshape(-1, 4), weights


def wilson():
    """Four-dimensional Wilson weights with one intervening link left to integrate."""
    rng = np.random.default_rng(21516)
    points, weights = hopf()
    center = (1, 0, 0, 0, 1)
    e, f = (0, 0, 0, 0, 1), (2, 0, 0, 0, 1)
    basis = np.eye(4)
    errors = np.zeros(3)
    bad = 0.
    adjacent = 0.
    count = 0
    for beta in [.22, .5, .9, 1.25]:
        for _ in range(3):
            U = unit(rng.normal(size=(5, 4, 3, 3, 4, 4)))
            def affine(key):
                columns, shifts = [], []
                for v in basis:
                    U[center] = v
                    right = beta*staples(U, key).sum(axis=0)
                    U[center] = -v
                    left = beta*staples(U, key).sum(axis=0)
                    columns.append((right-left)/2)
                    shifts.append((right+left)/2)
                close(shifts, shifts[0])
                return shifts[0], np.array(columns).T
            a, M = affine(e)
            b, N = affine(f)
            close(M.T @ M, beta**2*np.eye(4))
            close(N.T @ N, beta**2*np.eye(4))
            g = beta*staples(U, center).sum(axis=0)-M.T @ U[e]-N.T @ U[f]
            # z = the single unfrozen neighboring link, e and f have no common face.
            he, hf = a+points @ M.T, b+points @ N.T
            le, lf = logz(np.linalg.norm(he, axis=1)), logz(np.linalg.norm(hf, axis=1))
            measure = weights*np.exp(points @ g+le+lf)
            prior = normalized(measure)
            wrong = normalized(weights*np.exp(points @ g))
            norm = measure.sum()
            residual = []
            for _ in range(6):
                u, v, z, du, dv, dz = unit(rng.normal(size=(6, 4)))
                U[e], U[f], U[center] = u, v, z
                close(beta*staples(U, e).sum(axis=0), a+M @ z)
                close(beta*staples(U, f).sum(axis=0), b+N @ z)
                h = g+M.T @ u+N.T @ v
                close(beta*staples(U, center).sum(axis=0), h)
                residual.append(action(U, beta)-u @ a-v @ b-h @ z)
                fu, fv = np.exp(he @ u-le), np.exp(hf @ v-lf)
                from_prior = (fu*fv) @ prior
                exact = math.exp(a @ u+b @ v+float(logz(np.linalg.norm(h))))/norm
                close(from_prior, exact)
                errors[0] = max(errors[0], abs(from_prior-exact))
                bad = max(bad, abs((fu*fv) @ wrong-exact))
                posterior = normalized(prior*fu*fv)
                du, dv, dz = [unit(t-x*(t @ x)) for t, x in ((du, u), (dv, v), (dz, z))]
                x, y = he @ du, hf @ dv
                cross = posterior @ (x*y)-(posterior @ x)*(posterior @ y)
                # Differentiate the independent exact link integral, Z(g+M^T u+N^T v).
                r = np.linalg.norm(h)
                m = mean_length(r)
                derivative = 1-3*m/r-m*m
                H = m/r*np.eye(4)+(derivative-m/r)*np.outer(h, h)/(r*r)
                exact_cross = du @ M @ H @ N.T @ dv
                close(cross, exact_cross)
                errors[1] = max(errors[1], abs(exact_cross-cross))
                # Opposite ends have no direct mixed term. Two adjacent links do.
                adjacent = max(adjacent, abs(du @ M @ dz))
                step = .0008
                def mixed(width):
                    y = 0.
                    for i in (-1., 1.):
                        for j in (-1., 1.):
                            x1 = math.cos(width)*u+i*math.sin(width)*du
                            x2 = math.cos(width)*v+j*math.sin(width)*dv
                            y += i*j*float(logz(np.linalg.norm(g+M.T @ x1+N.T @ x2)))
                    return y/(4*width*width)
                richardson = (4*mixed(step)-mixed(2*step))/3
                errors[2] = max(errors[2], abs(richardson-cross))
                close(cross, richardson, 4.e-9)
                count += 1
            close(residual, residual[0])
    assert bad > .01 and adjacent > .1
    print('Wilson frozen-link pairs / Haar nodes / density, mixed, finite difference errors',
          count, len(points), *(f'{x:.3g}' for x in errors),
          'omitted Z factors and cofacial term', f'{bad:.3g}', f'{adjacent:.3g}')


def order(delayed=False):
    counts = np.zeros(5, dtype=np.int64)
    for ny, nz in [(3, 4), (6, 5), (9, 12)]:
        addresses = [(u, v) for u in range(ny) for v in range(nz)]
        for beta in [0., .34, 1., 2.6, 5.1, 10.4]:
            g = max(2, math.ceil(1+4*beta))
            nx = 2*g+3
            a = len(addresses)
            assert (4*beta/(1+4*beta))**g <= math.exp(-1.)
            known = {(j, p, d) for p in addresses for j in (0, nx) for d in (1, 2)}
            vertices = {(j, p) for j, p, d in known}
            def walk(p, d):
                i, j = p
                return ((i+1) % ny, j) if d == 1 else (i, (j+1) % nz)
            def read(edge, guide=()):
                assert edge not in known and all(k in known for k in guide)
                j, p, d = edge
                vertices.add((j, p))
                vertices.add((j+1, p) if d == 0 else (j, walk(p, d)))
                known.add(edge)
            def advance(first, last, late):
                for j in range(first, last+1):
                    for p in addresses:
                        if late and p == (0, 0):
                            continue
                        assert (j, p) not in vertices
                        read((j-1, p, 0))
                        counts[3] += 1
                    for p in addresses:
                        for d in (1, 2):
                            if delayed and late and (0, 0) in (p, walk(p, d)):
                                continue
                            read((j, p, d), [(j-1, p, 0), (j-1, p, d), (j-1, walk(p, d), 0)])
                            counts[int(late and not delayed)] += 1
            advance(1, nx-g, False)
            if delayed:
                advance(nx-g+1, nx-1, True)
            assert all((j, (0, 0)) not in vertices for j in range(nx-g+1, nx))
            for j in range(nx-g, nx):
                read((j, (0, 0), 0))
                counts[4] += 1
            if delayed:
                nmissing = 0
                for j in range(nx-g+1, nx):
                    for p in addresses:
                        for d in (1, 2):
                            if (0, 0) in (p, walk(p, d)):
                                read((j, p, d), [(j-1, p, 0), (j-1, p, d), (j-1, walk(p, d), 0)])
                                counts[1] += 1
                                nmissing += 1
                assert nmissing == 4*(g-1)
            else:
                advance(nx-g+1, nx-1, True)
            for p in addresses[1:]:
                i, j = p
                d, parent = (1, (i-1, j)) if i else (2, (i, j-1))
                assert walk(parent, d) == p
                read((nx-1, p, 0), [(nx-1, parent, d), (nx-1, parent, 0), (nx, parent, d)])
                counts[2] += 1
            assert len(known) == a*(3*nx+2)
            assert len(vertices) == a*(nx+1)
    print('NP35a' if delayed else 'NP35', 'E0, E1, E2, free forward and seed links', *counts)


def hidden():
    x, w = s3_nodes(120)
    t, dt = np.polynomial.legendre.leggauss(20)
    n, err, min_gap = 0, 0., 1.
    for beta in [1., 1.7, 2., 6., 12., 25., 70.]:
        h = 6*beta-1
        for s in [0., 1.]:
            r = np.sqrt(h*h+s*s+2*h*s*x)
            logprior = logz(r)-logz(h)-logz(s)
            close(np.exp(logprior) @ w, 1.)
            # Check the guide projection of E[W|S] using the full prior.
            projected = (h+s*x)*(1+(1+beta)*mean_length(r)/r)
            signal = (w*np.exp(logprior)) @ projected
            close(signal, h+((1+beta)+mean_length(s))*mean_length(h))
            for u in np.linspace(-1., 1., 17):
                dot = u*x[:, None]+np.sqrt((1-u*u)*(1-x[:, None]**2))*t[None, :]
                relative = np.exp(logprior[:, None]+logz(h)-logz(r[:, None])+s*dot)
                recovered = w @ relative @ (dt/2)
                posterior = w @ (relative*dot) @ (dt/2)
                err = max(err, abs(recovered-1.), abs(posterior-mean_length(s)))
                close(recovered, 1.)
                close(posterior, mean_length(s))
                n += 1
        d = mean_length(h)
        alt = mean_length(1.)**4*(1-d*d)**2/(16*(1+beta)**2)
        min_gap = min(min_gap, alt)
        gap = math.sqrt((5*beta-1)**2+beta)/beta
        assert 3 <= gap <= 5
        a = np.exp(h*x-logz(h))
        close(w @ a, 1., 1.e-9)
    assert min_gap > 0.
    print('NP40–41 hidden integrals / max error / min alternating value',
          n, f'{err:.3g}', f'{min_gap:.3g}')



def guide_remainders():
    rng = np.random.default_rng(21533)
    count, worst, worst_scaled = 0, 0., 0.
    for beta in [0., .25, 1., 2., 6., 50., 400., 2000.]:
        b, B = 1+beta, 6*beta
        for r in [0., .1, 1., 2., b, B, 2*B, 8*b, 50*b]:
            for scale in [.1, 1., 12.]:
                u = unit(rng.normal(size=(36, 4)))
                v = unit(u[:, None, :]+rng.normal(size=(36, 6, 4))*scale/math.sqrt(b))
                h = beta*v.sum(axis=1)
                ref = v[:, 0, :]
                omega = unit(u+rng.normal(size=u.shape)/math.sqrt(1+r))
                def m(z):
                    rad = np.linalg.norm(z, axis=1, keepdims=True)
                    return np.divide(mean_length(rad)*z, rad, out=np.zeros_like(z), where=rad > 0)
                a = (b+r)/math.sqrt(b)*(m(h+r*omega)-m(B*ref+r*omega))
                t = (h-ref*(h*ref).sum(axis=1, keepdims=True))/math.sqrt(b)
                e = math.sqrt(b)*(a-(b+r)/(1+B+r)*t)
                local = math.sqrt(b)*(np.linalg.norm(u-ref, axis=1)+
                                      np.linalg.norm(u[:, None, :]-v, axis=2).sum(axis=1))
                local += math.sqrt(r)*np.linalg.norm(omega-u, axis=1)
                worst = max(worst, (np.linalg.norm(a, axis=1)/(1+local)).max())
                worst_scaled = max(worst_scaled, (np.linalg.norm(e, axis=1)/(1+local)**2).max())
                # Complete NP22 at all three signal strengths, with the same six links.
                for s in [0., .43, 1.]:
                    y = rng.normal(size=u.shape)
                    def residual(x):
                        w = (h+b*x-(B+b)*ref)/math.sqrt(b)
                        tilt = (1-s)*h+s*(B+b)*ref+math.sqrt(b*s)*y
                        return ((h-tilt)*x-.5*(y-math.sqrt(s)*w)**2).sum(axis=1)
                    close(residual(u), residual(-u), 2.e-10)
                    count += len(u)
    assert max(worst, worst_scaled) < 5
    print('NP22 and NP33 local identities / largest sampled normalized bounds',
          count, f'{worst:.3g}', f'{worst_scaled:.3g}')


def row_jump():
    """One continuous S3 root, a positive tree of right histories, no observed left value."""
    rng = np.random.default_rng(21542)
    x, w = s3_nodes(72)
    delta = math.log(2)-.5
    trees = nodes = hits = 0
    err = 0.
    for depth in (3, 5, 8):
        for _ in range(10):
            fields = rng.uniform(-7., 7., size=2**depth)
            m = normalized(np.exp(rng.uniform(-6., 6., size=2**depth)))
            f = np.exp(fields[:, None]*x-logz(fields[:, None]))
            close(f @ w, 1.)
            H = np.exp(np.abs(fields)-logz(fields)).max()
            histories = []
            for j in range(depth+1):
                mu = m.reshape(2**j, -1).sum(axis=1)
                p = (f*m[:, None]).reshape(2**j, -1, len(x)).sum(axis=1)/mu[:, None]
                assert p.max() <= H
                histories.append((mu, p))
            p0 = histories[0][1][0]
            for threshold in (2., 4., 10., 40., 200.):
                h = 2*H/threshold
                def phi(y):
                    return np.where(y <= h, y*np.log(y/h)-y+h, 0.)
                row, budget, weighted, total = [np.zeros_like(x) for _ in range(4)]
                for (_, first), (mu, a) in zip(histories, histories[1:]):
                    d = np.repeat(first, 2, axis=0)
                    slope = np.minimum(np.log(d/h), 0.)
                    gain = phi(a)-phi(d)-slope*(a-d)
                    marked = a >= threshold*d
                    top = a*np.log(a/d)-a+d
                    assert np.all(gain+1.e-12 >= delta*a*marked)
                    assert np.all(top+1.e-12 >= delta*a*marked)
                    row += mu @ (a*marked)
                    budget += mu @ gain
                    weighted += mu @ ((a-d)**2/(a+threshold*d))
                    total += mu @ top
                    nodes += a.size
                    hits += int(marked.sum())
                reference = m @ phi(f)-phi(p0)
                close(budget, reference)
                close(total, m @ (f*np.log(f))-p0*np.log(p0))
                err = max(err, float(np.max(np.abs(budget-reference))))
                assert np.all(delta*row <= np.minimum(h, p0*np.log(H/p0))+1.e-11)
                assert weighted @ w <= 2*total @ w+1.e-11
                trees += 1
    assert hits > 0
    print('NP44–45 tree/threshold pairs / nodes / jumps / error',
          trees, nodes, hits, f'{err:.3g}')


def rare_labels():
    """Sample six rare classes of NP48 and each successive bit of NP49."""
    low = 1.e20
    tests = 0
    for beta in [48., 70., 100.]:
        V = np.array([1., 0., 0., 0.])
        n = np.vstack([np.eye(3), -np.eye(3)]) * np.sqrt(1-.45**2)
        fields = np.vstack([6*V, V+5*np.column_stack((np.full(len(n), .45), n))])*beta
        sizes = np.linalg.norm(fields, axis=1)
        c, eps = math.exp(beta), math.exp(-5*beta)
        prior = np.array([1-len(n)*c**-.5]+[c**-.5]*len(n))
        close(prior.sum(), 1.)
        directions = fields[1:]/sizes[1:, None]
        for j, v in enumerate(directions, 1):
            tangent = V-np.dot(v, V)*v
            tangent /= np.linalg.norm(tangent)
            angles = np.linspace(-1., 1., 7)/np.sqrt(beta)
            spots = np.outer(np.cos(angles), v)+np.outer(np.sin(angles), tangent)
            density = np.exp(spots @ fields.T-logz(sizes))
            assert np.all(density[:, j] > .01*beta**1.5)
            assert np.all(density[:, 1:].sum(axis=1) < 30*beta**1.5)
            for t in range(int(beta/(2*math.log(2)))):
                w = c**-.5*2**-t
                contamination = eps*2.**-(t*len(n)+j-1)
                before = prior.copy()
                before[1:j] = w/2
                before[j:] = w
                before = (1-eps)*before+contamination*prior
                after = contamination*prior/2
                after[j] += (1-eps)*w/2
                r = (density @ normalized(after))/(density @ normalized(before))
                assert after.sum() >= .49*w and r.min()*w > .1
                assert np.all(c*w*(1-1/r)**2/(1+c/r) > .1)
                low = min(low, float(r.min()*w))
                tests += len(r)
            assert 2 <= w*c < 4
    print('NP48–49 tests / minimum scaled prediction ratio', tests, f'{low:.3g}')


def mixed_weights():
    """Check NP52 and integrate NP56 by independent precision and raw-edge formulas."""
    rng = np.random.default_rng(21550)
    z = np.geomspace(.0001, 1.e7, 200)
    err = 0.
    for _ in range(32):
        t = np.exp(rng.uniform(-12., 0., 16))
        nu = normalized(rng.exponential(size=t.shape))
        tz = np.outer(z, t)
        g = 1/(1+tz)
        h, dh, l = g @ nu, -(tz*g**2) @ nu, (tz*g**3) @ nu
        omega = h+dh**2/l
        weights = (tz*g**3)*nu[None, :]
        center = weights @ t/l
        variance = (weights*(t[None, :]-center[:, None])**2).sum(axis=1)*z**2
        err = max(err, float(np.abs(omega+variance-1).max()))
        assert omega.min() > 0 and np.diff(omega).max() < 1.e-13
        u = -z*dh
        close(u**2/(l*z**2), omega-h)
    angles = (np.arange(256)+.5)*np.pi/256
    s = (1+np.cos(angles))/2
    grid = np.geomspace(.01, 500., 80)
    close((1/(1+np.outer(grid, s))).mean(axis=1), 1/np.sqrt(1+grid), 1.e-13)
    t, nu = np.array([.1, .4, .85]), np.array([.3, .4, .3])
    v, dv = np.polynomial.legendre.leggauss(32)
    v, dv = (1+v)/2, dv/2
    x, w = s3_nodes(56)
    first, second = np.array([-.65, .5]), np.array([.8, -.65])
    mass = np.array([.48, .52])
    _, _, p, q = cross_table(first, second, mass, x)
    p, q = [density*np.outer(w, w) for density in (p, q)]
    e, de, delta = angular_grid(first, 1.5, 36, 22)
    f, df, gamma = angular_grid(second, 1.5, 36, 22)
    rho = e @ mass
    sigma = f @ mass
    given_e, given_f = mass[0]*e[:, 0]/rho, mass[0]*f[:, 0]/sigma
    error = 0.
    points = 0
    for a in (1.01, 3., 50.):
        target = 2*sum(nt*nv*bounded_kl(np.log1p(a/(ti*vi)), p, q)
                       for ti, nt in zip(t, nu) for vi, nv in zip(v, dv))
        rhs = loss = 0.
        for start in range(0, len(e), 62):
            sl = slice(start, start+62)
            joint = (e[sl]*mass) @ f.T
            z = joint/(np.outer(rho[sl], sigma)*a)
            post = mass[0]*np.outer(e[sl, 0], f[:, 0])/joint
            cov = post*(1-post)
            prod = (post-given_e[sl, None])*(post-given_f[None, :])
            tz = z[:, :, None]*t
            g = 1/(1+tz)
            h, dh, l = g @ nu, -(tz*g**2) @ nu, (tz*g**3) @ nu
            scale = np.outer((de*delta)[sl], df*gamma)*joint
            rhs += (scale*(h+dh**2/l)*cov**2).sum()
            loss += (scale*l*(prod-dh/l*cov)**2).sum()
            points += joint.size
        assert loss > 0 and target > 0
        error = max(error, abs(rhs-loss-target))
    assert err < 2.e-13 and error < 3.e-9
    print('NP52, NP56 mixed angle pairs / variance and integral errors', points,
          f'{err:.3g}', f'{error:.3g}')


def layer_cost():
    """Independent Bessel moments and quaternion transports in the terminal layer."""
    rng = np.random.default_rng(21561)
    r = np.geomspace(1., 1.e6, 1001)
    first = kve(2, r)/(r*k1e(r))
    second = kve(3, r)/(r*r*k1e(r))
    close(second*r*r, 1+4*first, 1.e-13)
    assert np.all(first <= 5/r) and np.all(second >= first**2)
    q, dq = np.polynomial.legendre.leggauss(40)
    start = quad(occupation, 0., 1., epsabs=1.e-12)[0]
    constants = []
    for b in [1., 1.4, 10., 100., 1.e3, 1.e4, 1.e5, 1.e6]:
        total = start
        for d in range(2, math.ceil(np.cbrt(b))+1):
            a, z = max(1., b/d**3), b/(d-1)**3
            r = a+(z-a)*(q+1)/2
            price = d*d/b + kve(2, r)/(r*k1e(r)*d)
            assert np.all(price <= 9/(r*np.cbrt(b/r)))
            total += .5*(z-a)*(dq @ (occupation(r)*price))
        total += quad(lambda t: occupation(b/t)*b/((t+b)*(t+1)),
                      0., 1., epsabs=1.e-12)[0]
        assert start <= total < 29
        constants.append(total)
    count = 0
    err = 0.
    for d in [2, 3, 5, 12, 31, 80]:
        samples = 144
        left, right, seam = unit(rng.normal(size=(3, d+1, samples, 4)))
        a = np.zeros((samples, 4))
        a[:, 0] = 1.
        z = a.copy()
        current = seam[0]
        mean = np.zeros_like(current)
        steps = np.zeros(samples)
        for j in range(1, d+1):
            a = qmul(a, left[j])
            z = qmul(z, right[j])
            transported = qmul(qmul(a, seam[j]), inv(z))
            trace = qmul(qmul(qmul(left[j], seam[j]), inv(right[j])), inv(seam[j-1]))[:, 0]
            diff = np.linalg.norm(current-transported, axis=1)
            err = max(err, float(np.abs(diff**2-2*(1-trace)).max()))
            current = transported
            mean += transported/d
            steps += diff
            count += samples
        b = (d-.2)**3*2
        lam = np.exp(rng.uniform(-6., 7., samples))
        s = 1/np.sqrt(d**2/b+1/(lam*d))
        assert np.all(s**2/(lam*d) <= 1.)
        assert np.all(s*np.linalg.norm(mean-seam[0], axis=1) <= steps*np.sqrt(b)/d)
    assert err < 1.e-11
    print('NP61–62 terminal transports / residual / range of normalizers', count,
          f'{err:.3g}', f'{min(constants):.4g}', f'{max(constants):.4g}')


def main():
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    stopping()
    prefixes()
    radial()
    gram()
    angular()
    wilson()
    order()
    order(True)
    hidden()
    guide_remainders()
    row_jump()
    rare_labels()
    mixed_weights()
    layer_cost()
    if sys.argv[1:]:
        lean()


if __name__ == '__main__':
    main()

