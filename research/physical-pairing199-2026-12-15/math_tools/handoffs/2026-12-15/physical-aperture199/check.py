"""DAP. Independent finite tests for disjoint Wilson strips and mobility estimates."""
import argparse
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
             'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[name] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent
C0 = 2.**-34


def docs():
    src = (HERE / 'README.md').read_text()
    tags = re.findall(r'\\tag\{DAP(\w+)\}', src)
    assert tags == list(map(str, range(1, 107))), tags
    assert not re.search(r'[\x00-\x09\x0b-\x1f]|(?<!\\)\\$', src, re.M)
    for left, right in [(r'\(', r'\)'), (r'\[', r'\]')]:
        assert src.count(left) == src.count(right)
        for body in re.findall(re.escape(left)+'(.*?)'+re.escape(right), src, re.S):
            assert body.count('{') == body.count('}'), body
            assert body.count(r'\begin{') == body.count(r'\end{'), body
    for env in set(re.findall(r'\\begin\{(\w+)\}', src)):
        assert src.count(r'\begin{'+env+'}') == src.count(r'\end{'+env+'}')
    links = re.findall(r'\]\(([^ #)]+)\)', src)
    assert all(not x.startswith('/') and (HERE / x).is_file() for x in links)
    assert src.count('~~~') % 2 == 0
    print('Text         %d DAP formulas, %d local links' % (len(tags), len(links)))


def lean():
    root = HERE.parents[3] / 'VerifiedCore'
    version = (root / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((root / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert libs
    path = HERE / 'Audit.lean'
    src = path.read_text()
    assert not re.search(r'\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) > 0
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    p = subprocess.run(['elan', 'run', version, 'lean', '-j1', '-DwarningAsError=true',
                        str(path)], cwd=HERE, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    found = re.findall(r"'Aperture199\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    found.extend((n, '') for n in re.findall(
        r"'Aperture199\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(n for n, _ in found) == sorted(names)
    for name, dep in found:
        assert not dep or set(dep.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean         %d theorems, 4.32.0, one thread, standard axioms only' % len(names))


def close(x, y, tol=4e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def below(x, y, tol=4e-10):
    assert np.all(np.asarray(x) <= np.asarray(y)+tol), (x, y)


def prob(x):
    return np.asarray(x, float) / np.sum(x)


def exact_strips():
    count = 0
    for seed, rho in [([1, 2, 4], F(2, 3)), ([2, 3, 5, 4], F(1, 7)),
                      ([2, 1, 2, 1, 2], F(5, 13))]:
        size = len(seed)
        v = np.array(seed, dtype=object)
        # One nonconstant leading eigenvector and size-1 copies of 1-rho.
        s = (1-rho)*np.eye(size, dtype=object) + (rho/(v@v))*np.outer(v, v)
        u = s@s
        a, b, c = u@u, u@u@u, u@u@u@u
        k, r = np.trace(c), np.trace(a)/np.trace(c)
        assert k == 1 + (size-1)*(1-rho)**8
        pi = np.diag(c)/k
        mu = u*b/k
        assert np.array_equal(mu.sum(0), pi) and sum(pi) == 1
        w = k*a*a/np.outer(np.diag(c), np.diag(c))
        assert np.all(w@pi == 1)
        assert sum((mu*u/b).ravel()) == r
        marg = np.full((size, size), F(0), dtype=object)
        total = F(0)
        em = F(0)
        for i, j, l, m in product(range(size), repeat=4):
            p = u[i, j]*u[j, l]*u[l, m]*u[m, i]/k
            q = mu[i, j]*mu[l, m]
            h = k*u[j, l]*u[m, i]/(b[i, j]*b[l, m])
            assert p == h*q
            fact = (u[j, l]**2/(b[j, j]*b[l, l]))*(u[m, i]**2/(b[m, m]*b[i, i]))
            fact *= ((b[i, i]*b[j, j])/(b[i, j]**2))*((b[l, l]*b[m, m])/(b[l, m]**2))
            assert fact*k*k == h*h
            total += p
            em += p * u[j, l]/b[j, l]
            marg[i, l] += p
            count += 1
        assert total == 1 and em == r and np.array_equal(marg, a*a/k)
    print('Exact        %d rational four-end densities and arm factorizations' % count)


def sym_exp(m, t=1.):
    lam, v = np.linalg.eigh((m + m.T)*.5)
    return (v*np.exp(lam*t))@v.T


def rev_heat(mu, c, s):
    # Conductance matrix, generator in flat and stationary coordinates.
    q = c/mu[:, None]
    q = q-np.diag(q.sum(1))
    r = np.sqrt(mu)
    L = r[:, None]*q/r[None, :]
    close(L, L.T)
    p = sym_exp(L, s)*r[None, :]/r[:, None]
    close(p.sum(1), 1., 2e-8)
    close(mu@p, mu, 2e-8)
    below(-2e-8, p)
    return p, q, L


def strips():
    rng = np.random.default_rng(19904)
    cases = 0
    for size, n, eps in product((3, 5, 7), (1, 2, 3), (.01, .19, .73)):
        z = rng.random((size, size))
        S = (1-eps)*np.eye(size)+eps*z@z.T/size
        S /= np.linalg.eigvalsh(S)[-1]
        u = np.linalg.matrix_power(S, n)
        a, b, c = u@u, u@u@u, u@u@u@u
        K, R = np.trace(c), np.trace(a)/np.trace(c)
        pi = np.diag(c)/K
        mu = u*b/K
        joint = np.einsum('ab,bc,cd,da->abcd', u, u, u, u)/K
        truth = joint.reshape(size**2, size**2)
        base = np.outer(mu.ravel(), mu.ravel())
        close(truth.sum(1), mu.ravel())
        h = truth/base
        D = (truth*np.log(h)).sum()
        close(D, math.log(K)+2*(mu*np.log(u/b)).sum())
        below(D, math.log(K)+2*math.log(R))
        d = np.sqrt(np.diag(b))
        A, B = u/np.outer(d, d), np.outer(d, d)/b
        below((mu*A).sum(), R)
        below((mu*B).sum(), R)
        below((truth*h**.25).sum(), K**.25*R)
        H = np.sqrt(K)*a/np.sqrt(np.outer(np.diag(c), np.diag(c)))
        close(joint.sum((1, 3)), np.outer(pi, pi)*H**2)
        below(pi@H@pi, K**-.5)
        lam, v = np.linalg.eigh(S)
        N = n*4
        W = -N*np.log(lam)
        p = lam**N/K
        f = v/np.sqrt(pi[:, None])
        Fv = f*np.sqrt(p)
        close((Fv**2).sum(1), 1)
        close((Fv.T*pi)@Fv, np.diag(p))
        close((f*np.sqrt(p))@f.T, H)
        keep = W <= 2*math.log(R)+math.log(K)/4
        low = (Fv[:, keep]/np.sqrt(p[keep]))@Fv[:, keep].T
        below(keep.sum(), K**1.125*R**2)
        close(pi@((H-low)**2)@pi, p[~keep].sum())
        below(p[~keep].sum(), K**(-1/8))
        below((low**2)@pi, 1)
        for j in range(1, N//2+1):
            t = np.linalg.matrix_power(S, j)
            other = np.linalg.matrix_power(S, N-j)
            mu_j = t*other/K
            delta = np.trace(other)/K-1
            gd = np.sqrt(np.diag(other))
            nu = t*np.outer(gd, gd)/K
            vj = v*lam**((N-j)/2)/gd[:, None]
            close(mu_j, nu*(vj@vj.T))
            below(nu.sum()-1, delta)
            below((mu_j*(2-2*Fv@Fv.T)).sum(), 12*delta)
            below(delta, R**(2*j/N)-1)
        # Thermal noise on the two genuine (two-end) marginals, then only report
        # one orbit per side. The two noise kernels need not be the same.
        ps = []
        for t in (.04, .37):
            a = rng.random(base.shape)
            p1, _, _ = rev_heat(mu.ravel(), base*(a+a.T), t)
            ps.append(p1)
        hot = ps[0].T@truth@ps[1]
        pair = hot.reshape((size,)*4).sum((1, 3))
        close(pair.sum(1), pi)
        close(pair.sum(0), pi)
        pair0 = np.outer(pi, pi)
        h1 = pair/pair0
        I = (pair*np.log(h1)).sum()
        below(I, D)
        below((pair*h1**.25).sum(), (truth*h**.25).sum())
        below(.5*math.exp(-I), np.minimum(pair, pair0).sum())
        two = np.einsum('ij,kl->ijkl', pair, pair)
        swap = two.transpose(0, 3, 2, 1)
        root = np.sqrt(pair)
        aff = np.sqrt(two*swap).sum()
        close(aff, ((root@root.T)**2).sum())
        below(math.exp(-2*I), aff)
        for threshold in (.1, .66, 1.5):
            E = np.abs(low) >= threshold
            below(pair0[E].sum(), threshold**-2)
            below(pair[h1 < 1.2].sum(), pair[~E].sum()+1.2*pair0[E].sum())
            below(pair[E].sum()**5, K*R**4*pair0[E].sum())
        cases += 1
    print('Strips       %d nonuniform circles, full ranks, cutoffs and actual posteriors' % cases)


def weighted_heat():
    # A reversible nearest-neighbour circle approximates the divergence form.
    # For jumps the exact conjugation cost is cosh(delta)-1, not Gamma.
    counts = 0
    errors = []
    for n in (24, 48, 96, 192):
        h = 2*math.pi/n
        x = np.arange(n)*h
        density = np.exp(.4*np.cos(x)-.25*np.sin(2*x))
        mu = prob(density)
        def conduct(y):
            return np.exp(.4*np.cos(y)-.25*np.sin(2*y))*(1+.3*np.sin(y))
        flux = conduct(x+h/2)/(density.sum()*h*h)
        c = np.zeros((n, n))
        rows = np.arange(n)
        c[rows, (rows+1) % n] = flux
        c += c.T
        phi = np.sin(x)+.25*np.cos(2*x)
        grad = np.cos(x)-.5*np.sin(2*x)
        noise = (1+.3*np.sin(x))*grad**2
        f = 1-.14*np.sin(3*x)+.23*np.cos(2*x)
        for theta in (.35, 1.1):
            t = .061
            P, Q, L = rev_heat(mu, c, t)
            u = 2*theta*phi
            delta = u[:, None]-u[None, :]
            V = (Q*(np.cosh(delta)-1)).sum(1)
            if theta == 1.1:
                errors.append(np.max(np.abs(V-(2*theta)**2*noise)))
            # Pointwise algebraic Dirichlet identity for a smooth coefficient.
            df = -.42*np.cos(3*x)-.46*np.sin(2*x)
            du = 2*theta*grad
            close((df+f*du)*(df-f*du)+f*f*du*du, df*df)
            # Discrete form has a nonnegative additional defect.
            g = f*np.sqrt(mu)
            shifted = np.exp(delta)*L-np.diag(V)
            defect = .5*np.sum(c*(f[:, None]-f[None, :])**2*(np.cosh(delta)-1))
            close(-g@(shifted-L)@g, defect, 3e-9)
            reversible = sym_exp(L-np.diag(V), t)
            killed = np.exp(delta)*reversible
            below(np.linalg.svd(killed, compute_uv=False)[0], 1, 1e-8)
            first = np.sqrt(mu)@killed@np.sqrt(mu)
            lhs = np.sum(mu[:, None]*P*np.exp(delta*.5))
            rhs = mu@np.exp(t*V)
            below(lhs**2, first*rhs, 5e-9)
            below(first, 1., 1e-9)
            trotter = []
            for m in (2, 8, 32):
                approx = np.linalg.matrix_power(
                    sym_exp(L, t/m)*np.exp(-t*V/m)[None, :], m)
                trotter.append(np.linalg.norm(approx-reversible))
            below(trotter[-1], trotter[0]/7)
            counts += 1
    for j in range(1, len(errors)):
        below(errors[j], errors[j-1]*.28)
    # For a linear Gaussian observable the martingale power estimate can also
    # be verified without quadrature for arbitrary integer orders.
    for t, k, lam in product((.004, .4, 5.), (1, 2, 8, 32), (.4, 1., 2.)):
        m = math.prod(range(1, 2*k, 2))*(2*(-math.expm1(-lam*t))/lam)**k
        below(m**(1/k), 2*(2*k-1)*t)
    print('Conjugation  %d variable generators, contraction, splitting and 36 moments' % counts)


def bridge():
    # Two normalized endpoint rows are intentionally different. The reference
    # bridge uses nu, the error and energy assertions use the true marginal.
    count = 0
    zs, weights = np.polynomial.hermite.hermgauss(96)
    zs *= math.sqrt(2)
    weights /= math.sqrt(math.pi)
    gu, gw = np.polynomial.legendre.leggauss(22)
    gu = .5 + gu*.25
    gw = gw*.5
    for beta, N in product((.7, 1.3), (4, 8, 12)):
        x = np.array([-.72, -.28, .13, .48, .91])
        b = np.array([.9, 1.25, 1.08, .76, .94])
        step = np.outer(b, b)*np.exp(-beta*(x[:, None]-x[None, :])**2/2)
        step /= np.linalg.eigvalsh(step)[-1]
        eig, basis = np.linalg.eigh(step)
        assert np.all(eig > 0)
        T, H = np.linalg.matrix_power(step, N), np.linalg.matrix_power(step, N-1)
        K, d, d1 = np.trace(T), np.sqrt(np.diag(T)), np.sqrt(np.diag(H))
        f, h = basis*eig**(N/2)/d[:, None], basis*eig**((N-1)/2)/d1[:, None]
        nu = np.outer(d1, d1)*step/K
        mu = H*step/K
        delta = np.trace(H)/K-1
        close((h@h.T)*nu, mu)
        def post(u, z):
            # Forward heat density, including only the inner endpoint.
            log = -beta*(z[..., None]-x)**2/(2*u)+np.log(b*d1)
            row = np.exp(log-log.max(-1, keepdims=True))
            row /= row.sum(-1, keepdims=True)
            value = row@h
            grad = (beta/u)*(row@(x[:, None]*h)-(row@x)[..., None]*value)
            return value, grad
        def oracle(u):
            points = ((1-u)*x[:, None]+u*x[None, :])[..., None]
            std = math.sqrt(u*(1-u)/beta)
            z = points + std*zs
            a, grad = post(u, z)
            avg = np.einsum('ijkd,k->ijd', a, weights)
            j = np.einsum('ijkd,k->ijd', grad, weights)
            q = np.einsum('ijkd,ijkd,ij,k', a, a, nu, weights)
            en = np.einsum('ijkd,ijkd,ij,k', grad, grad, nu, weights)/beta
            err = np.sum(nu[..., None]*(avg-h[:, None, :])**2)
            below(err, 2*delta)
            return q, en, avg, j
        for u in (.31, .43, .56, .68):
            s = 1e-5
            q, e, _, _ = oracle(u)
            der = (oracle(u+s)[0]-oracle(u-s)[0])/(2*s)
            close(e, -der, 2e-7)
            below(nu.sum()-q, 2*delta)
            z = np.array([-.33, .05, .28])
            value, grad = post(u, z)
            close(grad, (post(u, z+s)[0]-post(u, z-s)[0])/(2*s), 1e-8)
            count += 1
        B = np.zeros((len(x), len(x), len(x)))
        derivatives = np.zeros((2,)+B.shape)
        fee = 0.
        for u, w in zip(gu, gw):
            _, energy, avg, grad = oracle(u)
            B += w*avg
            derivatives += w*np.stack(((1-u)*grad, u*grad))
            fee += w*energy/2
        close(fee, oracle(.25)[0]-oracle(.75)[0], 3e-7)
        below(fee, 2*delta)
        below(np.linalg.norm(B, axis=-1), 1)
        below(np.sum(mu[..., None]*(B-f[:, None, :])**2), 6*delta)
        below(np.sum(mu[..., None]*np.sum(derivatives**2, axis=0))/beta, 96*delta)
    print('Bridge       %d derivative identities and 6 normalized one-step averages' % count)


def finite_rank():
    rng = np.random.default_rng(19940)
    cases = 0
    for rank, dim, K, R in product((1, 3, 8), (12, 21), (2, 19), (1., 2.)):
        xi = K**.75*R**2
        norm = K**.625*R
        D = np.diag(np.linspace(.7*norm, norm, rank))
        def sample():
            B = rng.normal(size=rank)
            B /= np.linalg.norm(B)
            # J is the differential scaled by N / sqrt(beta).
            J = (np.eye(rank)-.67*np.outer(B, B))@rng.normal(size=(rank, dim))*.18
            delta = xi*J.T@J
            A = np.linalg.inv(np.eye(dim)+delta)
            below(np.linalg.matrix_rank(np.eye(dim)-A, tol=1e-8), rank)
            close(np.trace(np.linalg.inv(A)-np.eye(dim)), xi*np.sum(J**2), 1e-8)
            below(np.linalg.eigvalsh(J@A@J.T)[-1], 1/xi)
            close((np.eye(rank)+xi*J@J.T)@J@A, J, 1e-8)
            return B, J, A
        x, J, A = sample()
        y, L, B = sample()
        val = x@D@y
        den = max(abs(val), K**.25)
        g, h = J.T@D@y/den, L.T@D@x/den
        below(g@A@g+h@B@h, 2)
        if abs(val) > K**.25:
            direction = rng.normal(size=dim)
            def score(t):
                return math.log(abs((x+t*J@direction)@D@y))
            close((score(1e-6)-score(-1e-6))/2e-6, np.sign(val)*g@direction, 1e-6)
        size = 1/(16*R*K**.375)
        xx, yy = x*(1-size), y*(1-size)
        below(abs(xx@D@yy-val), K**.25/8)
        cases += 1
    print('Mobility     %d inverse matrices, rank, derivative bounds and rounding costs' % cases)


def maxwell():
    count = 0
    for N, beta, omega in product((8, 16, 32), (1., 3.7), (.035, .23, .9)):
        eye = np.eye(N)
        Q = beta*(2*math.cosh(omega)*eye-np.roll(eye, 1, axis=0)-np.roll(eye, -1, axis=0))
        cov = np.linalg.inv(Q)
        C = 1/(2*beta*math.sinh(omega)*math.tanh(N*omega/2))
        rho = 1/math.cosh(N*omega/2)
        k = np.arange(N)
        close(cov[0], C*(np.exp(-k*omega)+np.exp(-(N-k)*omega))/(1+math.exp(-N*omega)))
        close(cov[0, N//2]/C, rho)
        q = 4*N*math.sinh(omega)/math.sinh(N*omega)
        close(N*rho*rho/(beta*C*(1-rho*rho)), q)
        below(q, 4)
        # True conditional score and product score are different random variables.
        for x in (-1., .1, 2.):
            std = math.sqrt(C*(1-rho*rho))
            z = np.linspace(-3, 3, 11)
            y = rho*x+std*z
            def logw(v):
                return -.5*(np.log1p(-rho*rho)+((y-rho*v)/std)**2-y**2/C)
            der = (logw(x+1e-5)-logw(x-1e-5))/2e-5
            close(der*math.sqrt(N/beta), z*math.sqrt(q), 1e-7)
            p = 1/(1+np.exp(-logw(x)))
            mod = lambda v: np.logaddexp(0., logw(v))
            close((mod(x+1e-5)-mod(x-1e-5))/2e-5, p*der, 1e-7)
            aff = (1-rho**2)**.25/(1-.5*rho**2)**.5
            below(aff, math.exp(-rho**4/16))
            count += 1

    modes = 0
    for N, T in product((8, 16), (1, 4, 8, 16, 32)):
        lengths = np.array((T, 8, 32))
        n = N*lengths//4
        ks = [np.arange(-int(v)//2, (int(v)+1)//2) for v in n]
        ky, kz = np.meshgrid(ks[1], ks[2], indexing='ij')
        trig = np.sin(np.pi*ky/n[1])**2 + np.sin(np.pi*kz/n[2])**2
        plane = np.abs(ky)/lengths[1]+np.abs(kz)/lengths[2]
        qsum, rho4, logK, logR, logAff, logMGF = [0.]*6
        for kx in ks[0]:
            w = 2*np.arcsinh(np.sqrt(trig+math.sin(np.pi*kx/n[0])**2))
            below(4*(plane+abs(kx)/T), N*w)
            w = w[w > 0]
            y = N*w
            q = 4*N*np.sinh(w)/np.sinh(y)
            r = 1/np.cosh(y*.5)
            below(q, 112*np.exp(-y/2))
            qsum += q.sum()
            rho4 += np.sum(r**4)
            logK -= np.log(-np.expm1(-y)).sum()
            logR += np.log1p(np.exp(-y/2)).sum()
            logAff += np.sum(.25*np.log1p(-r**2)-.5*np.log1p(-r**2/2))
            logMGF -= .5*np.log1p(-4*C0*q).sum()
            modes += len(q)
        below(qsum, 66528*T)
        below(T/512, rho4)
        below(logAff, -rho4/16)
        below(logMGF, 4*C0*qsum)
        below(6*(logAff+logMGF)-4.5*math.log1p(-16*C0), 0.)
        assert logK > 0 and logR > 0
        below(6*(logK+2*logR), 12*(297*T+296)*math.pi**2/6)
    print('Maxwell      %d conditional scores, %d nonzero momentum cells' % (count, modes))


def compact():
    cases = 0
    for v, period in product((.5, 2., 9.), (1., 2.7, 9.)):
        # Periodic real Gaussians and their score. Weighted endpoint density is H^2.
        z = np.linspace(-period/2, period/2, 4096, endpoint=False)
        d = z[:, None]+np.arange(-80, 81)[None, :]*period
        g = np.exp(-d*d/(2*v))
        k = g.sum(1)
        score = 2*(g*d).sum(1)/(k*v)
        p = prob(k**2)
        below(p@(2*v*score**2), 4.)
        for a in (C0, .001, .02, .08):
            below(p@np.exp(a*2*v*score**2), 1/math.sqrt(1-8*a))
        # Count magnetic states through the same integer sums.
        m = np.arange(-300, 301)
        s = 4*np.pi*v/(period*period)
        theta = np.exp(-np.pi*s*m*m).sum()
        close(theta, np.exp(-np.pi*m*m/s).sum()/math.sqrt(s))
        close(np.mean(k*k)*period**2/(2*np.pi*v), theta, 1e-8)
        cases += 1
    # Dyadic folding in the continuum. Every nonzero fibre has at most
    # 18 original indices. The origin itself was not counted.
    counter = {}
    for x in product(range(-11, 12), repeat=3):
        if x == (0, 0, 0):
            continue
        y = tuple(int(j/2) for j in x)
        counter[y] = counter.get(y, 0)+1
        assert 4*sum(k*k for k in y) <= sum(k*k for k in x)
    assert counter.pop((0, 0, 0)) == 26
    assert max(counter.values()) == 18
    print('Flux         %d wrapped kernels, theta duality and %d nonzero folded fibres'
          % (cases, len(counter)))


def self_channel():
    # True equilibrium band marginal on an oscillator. Covariance is restricted,
    # never the inverse of the precision restricted to the smaller band.
    def corr(d, N, p, s):
        omega = 2*math.asinh(p/(2*N))
        x = np.arange(d+1)
        gap = np.abs(x[:, None]-x[None, :])
        B = (np.exp(-gap*omega)+np.exp(-(N-gap)*omega))/(1+math.exp(-N*omega))
        v, vec = np.linalg.eigh(B)
        assert np.min(v) > 0
        t = 2*s*math.sinh(omega)*math.tanh(N*omega/2)
        return (vec[0]**2)@(v*np.exp(-t/v))
    count = 0
    for d, p in product((1, 4, 16, 25), (.8, 1.71, 4., 9.2)):
        target = math.exp(-2*p*math.tanh(p/2)/(d+1))
        N = 2**28
        close(corr(d, N, p, N), target, 1e-6)
        count += 1
    for p in (.7, 1.3, 2.1):
        xs = [corr(d, d*d, p, d*d) for d in (16, 64, 128, 256)]
        assert all(a < b for a, b in zip(xs, xs[1:]))
        assert xs[-1] > .95
    for T in (4, 8, 16):
        d = T*T
        # A Cartesian subset of the ball q <= d. Count all real phases.
        lengths = (T, 8, 32)
        ns = [math.floor(d*l/(8*math.pi*math.sqrt(3))) for l in lengths]
        cnt = math.prod(2*j+1 for j in ns)-1
        assert cnt > .002*T*d**3
    print('Self return  %d fixed-width limits, 3 growing-width and 3 UV counts' % count)


def pairing():
    rng = np.random.default_rng(19960)
    count = 0
    for n, m, delta in product((2, 4, 6), (3, 5, 7), (.001, .3, 1.2)):
        # Nontrivial common Gram and different comparison/true target marginals.
        G = rng.uniform(.05, 1, size=(m, m+1))
        J = G@G.T
        V = rng.uniform(.05, 1, size=(n, m))
        V += delta*np.arange(1, n+1)[:, None] * (np.arange(n)[:, None] == np.arange(m))
        norms = np.sqrt(np.einsum('ij,jk,ik->i', V, J, V))
        v = V/norms[:, None]
        law = v[:, :, None]*J[None, :, :]*v[:, None, :]
        close(law.sum((1, 2)), 1.)
        marg = law.sum(2)
        prior = prob(rng.uniform(.1, 1, size=n))
        b = prior@v
        t = v/b
        close(prior@t, 1.)
        below(b@J@b, 1.)
        for idx in range(n):
            for mask in product((0, 1), repeat=m):
                f = np.array(mask, float)
                below((f@marg[idx])**2, f@law[idx]@f)
                count += 1
        for row in range(n):
            for row2 in range(n):
                close(np.outer(V[row], V[row2])/np.outer(V[row2], V[row]),
                      np.outer(t[row], t[row2])/np.outer(t[row2], t[row]))
    # Public wall resampling: the conditional product integration is exact.
    for _ in range(25):
        P = prob(rng.random((4, 7)))
        Q = prob(P+.005*rng.random((4, 7)))
        def doubled(p):
            return p[:, :, None]*p[:, None, :]/p.sum(1)[:, None, None]
        below(np.abs(doubled(P)-doubled(Q)).sum(), 5*np.abs(P-Q).sum())
    # Hidden-label sharing breaks the cross moment, even though each pair
    # has the right marginal under the genuine prior.
    for d in (4, 7, 12):
        t = np.full((d, d), .005)
        np.fill_diagonal(t, 1.)
        t /= t.mean(0)
        close(t.mean(), 1.)
        assert np.diag(t).mean() > 3
        e = (t / t.diagonal()[:, None])-np.eye(d)
        a = np.max(np.abs(e).sum(1))
        below(np.linalg.norm(e, 2), a)
        below((1-a)**d, np.linalg.det(np.eye(d)+e))
        below(np.linalg.det(np.eye(d)+e), (1+a)**d)
    print('Pairing      %d Gram subsets, 25 public-wall comparisons and 3 shared-label tests'
          % count)


def approaching():
    # A complete positive factorisation is used only for the finite artificial
    # intermediate mark, never for a fractional power of the original kernel.
    rng = np.random.default_rng(19961)
    count = hits = losses = 0
    for k, b, gain in product((2, 3, 5), (2, 3, 5), (.002, .013, .13)):
        N = 8*b
        M = rng.uniform(.3, 1., (k, k+2))*gain
        M[:k, :k] += np.diag(rng.uniform(.985, 1., k))
        M /= math.sqrt(np.linalg.eigvalsh(M@M.T)[-1])
        S = M@M.T
        T = np.kron(S, S)
        A = np.kron(M, M)
        close(A@A.T, T)
        W = [np.linalg.matrix_power(S, i) for i in range(N+1)]
        K = np.trace(W[N])
        R = np.trace(W[N//2])/K
        d = np.sqrt(np.diag(W[N-b]))
        Rb = d@d/K
        below(Rb, R**(2*b/N))
        D = .75*math.log(K)
        h = [W[b-j]@d for j in range(b+1)]
        H = [np.kron(x, x) for x in h]
        Z = [K*W[N//2-2*j].ravel()/H[j] for j in range(b+1)]
        C = W[N//2].ravel()/H[b]
        rho = np.outer(H[b], H[b])*np.linalg.matrix_power(T, b)/(K*K)
        mu = W[b]*W[N-b]/K
        Q = np.kron(mu, mu)
        below(Q, rho)
        R0 = rho.sum(axis=1)
        below(R0.sum(), Rb**2)
        P = rho*C[:, None]*Z[b][None, :]
        close(P.sum(), 1)
        close(P.sum(axis=1), (W[N//2]**2/K).ravel())
        close(P.sum(axis=0), (W[N//2-2*b]*W[N//2+2*b]/K).ravel())
        close(R0@C, d@W[N//2+2*b]@d/K**2)
        below(R0@C, Rb/K)
        r, c = R0.copy(), R0*C
        kern = np.eye(len(r))
        weighted = np.eye(len(r))
        steps = []
        for j in range(b+1):
            p = c*Z[j]
            close(p, (W[N//2-2*j]*W[N//2+2*j]/K).ravel())
            close(p@(1/Z[j]), R0@C)
            close(r@Z[j], d@W[N//2]@d/K)
            below(r@Z[j], Rb)
            if j == b:
                break
            nxt = H[j+1]
            q = A.T@nxt
            z = (A.T@(nxt*Z[j+1]))/q
            pre = A*q[None, :]/H[j][:, None]
            post = A.T*nxt[None, :]/q[:, None]
            step = pre@post
            close(pre.sum(axis=1), 1)
            close(post.sum(axis=1), 1)
            close(post@Z[j+1], z)
            close(pre@z, Z[j])
            close((c@pre*z).sum(), 1)
            close((c@pre*z)@(1/z), R0@C)
            below(pre@np.sqrt(1+z), np.sqrt(1+Z[j]))
            below(post@np.sqrt(1+Z[j+1]), np.sqrt(1+z))
            for cap in (D, .31, .77, 1.1):
                f0, fm = (np.minimum(np.log1p(v), cap) for v in (Z[j], z))
                quot = pre@np.exp(fm)/np.exp(f0)
                below(quot, 1)
                hits += int(np.min(quot) < .999)
                # Conditional on all original edges, integrate the intermediate
                # mark first. Jensen has the same orientation on every edge.
                g = ((pre*fm[None, :])@post)/step
                modified = step*np.exp(g-f0[:, None])
                below(modified.sum(axis=1), quot)
                losses += int(np.max(quot-modified.sum(axis=1)) > .00001)
                if cap == D:
                    weighted = weighted@modified
                    steps.append((step, g, f0))
            kern = kern@step
            r, c = r@step, c@step
            count += 1
        close(kern*R0[:, None], rho)
        below(weighted.sum(axis=1), 1)
        below(np.sum(Q*weighted/kern), Rb**2)
        close(P.sum(axis=0), c*Z[b])
        # For every partition below, the intermediate step has been averaged
        # over the whole block. Replacing the denominator by the previous
        # step in place of the true block start would fail this construction.
        for gcount in range(1, b+1):
            where = np.arange(gcount+1)*b//gcount
            width = int(np.max(np.diff(where)))
            combined = np.eye(len(r))
            for lo, hi in zip(where[:-1], where[1:]):
                block = np.eye(len(r))
                for step, g, _ in steps[lo:hi]:
                    block = block@(step*np.exp(g/width))
                block *= np.exp(-steps[lo][2]*(hi-lo)/width)[:, None]
                below(block.sum(axis=1), 1)
                combined = combined@block
            below(np.sum(Q*combined/kern), Rb**2)
        dlong = np.sqrt(np.diag(W[N]@W[b]))
        v = dlong**-1*np.diag(W[N])
        below(v@v, K*Rb)
        for j in range(b+1):
            below(dlong, h[j])
        env = np.maximum.reduce(Z).reshape(k, k)
        actual = np.diag(W[N])/K
        all_times = np.maximum.reduce([W[N//2-2*j] for j in range(b+1)])
        below(actual@env@actual, v@all_times@v/K)
    assert hits > 30 and losses > 20
    print('Approach     %d paired marks, %d strict cap and %d strict bridge losses'
          % (count, hits, losses))


def backward():
    # Verify the backward heat defect by differences, then the integrated
    # Duhamel identity independently using Hermite and Legendre quadratures.
    count = 0
    x = np.array([[-.56, -.07], [-.23, .48], [.22, -.38], [.64, .13]])
    w = np.array([.18, .43, .21, .18])
    ws = w*np.array([2.8, 1.1, 8.2, 2.2])
    gh, wh = np.polynomial.hermite.hermgauss(42)
    zz = np.array(list(product(gh, repeat=2)))*math.sqrt(2)
    ww = np.kron(wh, wh)/math.pi
    gl, wl = np.polynomial.legendre.leggauss(22)
    for beta in (.61, 1.25, 2.14):
        def vals(t, z):
            h = 1.-t
            r = z[..., None, :]-x
            g = np.exp(-beta/(2*h)*np.sum(r**2, axis=-1))/h
            a, c = g@w, g@ws
            avg = (g*w)@x/a[..., None]
            star = (g*ws)@x/c[..., None]
            V = beta/(8*h*h)*np.sum((avg-star)**2, axis=-1)
            return np.sqrt(a*c), V
        for u, v, z in product((.26, .37), (.48, .59),
                               (np.array([.11, -.21]), np.array([-.6, .41]))):
            f, a = vals(u, z)
            assert a > 1e-6
            du, dz = 1e-5, 2e-4
            der = (vals(u+du, z)[0]-vals(u-du, z)[0])/(2*du)
            lap = sum((vals(u, z+t)[0]-2*f+vals(u, z-t)[0])/dz**2
                      for t in dz*np.eye(2))
            close(der+lap/(2*beta), -f*a, 3e-7)
            def advance(t):
                return vals(t, z+math.sqrt((t-u)/beta)*zz)
            right = ww@advance(v)[0]
            assert f > right
            for t, weight in zip(u+(v-u)*(1+gl)/2, wl*(v-u)/2):
                ft, at = advance(t)
                right += weight*(ww@(ft*at))
            close(right, f, 1e-8)
            count += 1
    print('Duhamel      %d nonconstant paired Gaussian potentials and integral identities' % count)


def envelope():
    # Verify the integer-node remainder in a nonuniform basis. Derivatives
    # are bounded mode by mode before taking any entrywise absolute values.
    rng = np.random.default_rng(19985)
    count = 0
    for k, b, beta in product((3, 6), (27, 65, 121), (.1, 2., 5.)):
        N = 512*b
        A = rng.uniform(.01, 1., (k, k+2))
        B = A@A.T
        B /= np.linalg.norm(B, 2)
        val, V = np.linalg.eigh(B)
        E = beta*(1.-val)
        E[-1] = 0
        def powers(x):
            # The time argument x is normalized by N.
            return np.einsum('ir,...r,jr->...ij', V, np.exp(-x[..., None]*E), V)
        j = np.arange(b)
        t = .5-2*j/N
        stack = powers(t)
        below(0, stack)
        K = np.exp(-E).sum()
        Rb = np.exp(-(1-b/N)*E).sum()/K
        d = np.sqrt(np.diag(powers(np.array(1+b/N))))
        v = np.diag(powers(np.array(1.)))/d
        below(v@v, Rb*K)
        M = math.ceil(K**.125)
        # Exact coefficient majorant for this finite family.
        sixth = (np.abs(V)*((2*E)**6*np.exp(-t[-1]*E)))@np.abs(V.T)
        error = 0.
        keep = []
        for group in np.array_split(j, M):
            assert len(group) >= 6
            nodes = group[0] + np.arange(6)*(len(group)-1)//5
            keep.extend(nodes)
            assert np.min(np.diff(nodes))*10 >= len(group)-1
            L = np.empty((len(group), 6))
            for h, r in enumerate(nodes):
                rest = np.delete(nodes, h)
                L[:, h] = np.prod((group[:, None]-rest)/(r-rest), axis=1)
            close(L.sum(axis=1), 1.)
            below(np.max(np.abs(L)), 10**5)
            fit = np.einsum('jl,lab->jab', L, stack[nodes])
            err = np.abs(fit-stack[group])
            remainder = np.prod(np.abs((group[:, None]-nodes)/N), axis=1)/720
            below(err, remainder[:, None, None]*sixth, 4e-14)
            error = max(error, np.max(remainder))
            count += 1
        cost = v@stack.max(axis=0)@v/K
        bound = (10**5)*np.sum(v@stack[keep]@v)/K + error*(v@sixth@v)/K
        below(cost, bound)
        below(np.max(v@stack[keep]@v)/K, Rb)
    # The same check for degree exactly six makes a nonzero remainder visible.
    for n in (7, 13, 41, 137):
        nodes = [i*(n-1)//5 for i in range(6)]
        for t in range(n):
            pred = sum(F(r)**6*math.prod(F(t-u, r-u) for u in nodes if u != r)
                       for r in nodes)
            assert t**6-pred == math.prod(t-r for r in nodes)
    print('Envelope     %d six-node blocks, 198 exact degree-six remainder identities' % count)


def two_directions():
    # The two open arms meet at i=(x0,y0). a=(x_b,y_-b) and c=(x_-b,y_b).
    # P,Q and rho are computed on all six marks, never on independent replicas
    # of the physical circle conditioned on a hidden common sector.
    rng = np.random.default_rng(19988)
    count = paths = strict = 0
    for k, b, scale in product((2, 3, 4), (1, 2, 4), (.002, .018, .11)):
        N = 16*b
        g = N//2-2*b
        A = rng.uniform(.3, 1., (k, k+2))*scale
        A[:k, :k] += np.diag(rng.uniform(.971, 1., k))
        A /= math.sqrt(np.linalg.eigvalsh(A@A.T)[-1])
        S = A@A.T
        W = [np.linalg.matrix_power(S, j) for j in range(N+1)]
        K, R = np.trace(W[N]), np.trace(W[N//2])/np.trace(W[N])
        d = np.sqrt(np.diag(W[2*g]))
        pi = np.diag(W[N])/K
        r = d@d/K
        below(r, R**(8*b/N))
        D = np.kron(d, d)
        T = np.kron(W[b], W[b])
        F = T*D[None, :]
        hh = F.sum(axis=1)
        H = W[b]@d
        close(hh, np.kron(H, H))
        below(np.sqrt(np.diag(W[N-2*b])), H)
        z = K*W[g].ravel()/D
        z0 = K*W[N//2].ravel()/hh
        V = K*W[N//2]/np.sqrt(np.outer(np.diag(W[N]), np.diag(W[N])))
        below(z0, V.ravel())
        below(pi@V@pi, 1.)
        close(F@z, z0*hh)
        rho = F[:, :, None]*F[:, None, :]/K**2
        a = np.outer(d, d)/W[N-2*b]
        bx, by = np.kron(a, np.ones_like(a)), np.kron(np.ones_like(a), a)
        Q = rho/((bx*by)[None, :, :])
        P = rho*(np.outer(z, z)/K)[None, :, :]
        h = np.outer(z, z)*bx*by/K
        close(P, Q*h[None, :, :])
        below(Q, rho)
        close(Q.sum(axis=(1, 2)), np.kron(pi, pi))
        close(P.sum(axis=(1, 2)), (W[N//2]**2/K).ravel())
        close(P.sum(), 1)
        below(rho.sum(), r*r)
        close(np.sum(rho*z0[:, None, None]**2), K)
        close(np.sum(P*bx[None, :, :]), d@W[2*b]@d/K)
        close(np.sum(P*by[None, :, :]), d@W[2*b]@d/K)
        u = (W[2*b]@d)/d
        test = u@(W[g]**2)@u/K
        close(test, np.sum(P*z[None, :, None]/z0[:, None, None]))
        close(test, np.sum(P*z[None, None, :]/z0[:, None, None]))
        close(test, np.sum(rho*z[None, :, None]**2)/K)
        below(test, np.sum((W[2*b]@d)**2)/K)
        below(test, r)
        strict += int(test < r-1e-6)
        phi = np.zeros_like(F)
        for j in range(b):
            # Paired bridge mark between j and j+1. Its conditional distribution
            # given both endpoints includes the remaining physical steps.
            past = W[j]@A
            future = A.T@W[b-j-1]
            pre = np.kron(past, past)
            post = np.kron(future, future)
            close(pre@post, T)
            q = post@D
            mid = post@(D*z)/q
            close(pre@(q*mid), hh*z0)
            phi += ((pre*np.log1p(mid)[None, :])@post)/T/b
            w = pre*q[None, :]*hh[:, None]/K**2
            below(w.sum(), r*r)
            below(np.sum(w*mid[None, :]), r)
            below(np.sum(w*z0[:, None]**2*mid[None, :]/(1+mid[None, :]))/K, 1.)
            count += 1
        phip, phim = phi[:, :, None], phi[:, None, :]
        below(np.sum(P*z0[:, None, None]*np.exp(-phip)), 1)
        below(np.sum(P*z0[:, None, None]*np.exp(-phim)), 1)
        below(np.sum(rho*np.exp(phip+phim), axis=(1, 2)),
              (1+z0)**2*rho.sum(axis=(1, 2)))
        if k > 3:
            continue
        # A finite product refresh channel tests the pathwise change of law.
        # No diffusion inequality is assumed for this artificial channel.
        labels = np.arange(k**6).reshape((k,)*6)
        order = labels.transpose(0, 2, 4, 1, 5, 3).ravel()
        size = k**3
        pairq = Q.ravel()[order].reshape(size, size)
        mu = pairq.sum(axis=1)
        close(pairq, np.outer(mu, mu))
        kernel = .78*np.eye(size)+.22*np.broadcast_to(mu, (size, size))
        prod = np.kron(kernel, kernel)
        px = P.ravel()[order]
        qx = pairq.ravel()
        close(qx@prod, qx)
        h0 = px/qx
        center = np.broadcast_to(z0[:, None, None], P.shape).ravel()[order]
        score = np.broadcast_to(phip, P.shape).ravel()[order]
        other = np.broadcast_to(phim, P.shape).ravel()[order]
        L = math.log(K)
        good = ((h0 <= K**(-.75)*center**2) &
                (np.minimum(score, other) >= np.log(center)-L/16))[:, None] & (
                score[:, None]-score <= L/16) & (other[:, None]-other <= L/16)
        major = np.exp(score+other)/math.sqrt(K)
        below(np.max(np.where(good, h0[:, None]-major[None, :], 0)), 0)
        low = center < K**.125
        left = np.sum(px[:, None]*prod*good*low[None, :])
        right = qx@(major*low)
        below(left, right)
        below(right, (1+K**.125)**2*r*r/math.sqrt(K))
        paths += int(good.sum())
    assert paths > 0 and strict > 6
    print('Midpoint     %d two-arm bridge identities, %d strict costs, %d good paths'
          % (count, strict, paths))


def completions():
    # Add a private exterior with overlapping conditional support. Compare
    # refresh on the real interior fibres and a genuine full-state channel.
    rng = np.random.default_rng(199103)
    for n, m in ((4, 2), (8, 3), (10, 5)):
        base = rng.uniform(.1, .9, (n, n))
        initial = prob(base+base.T)
        mu = initial.sum(axis=1)
        Q = np.outer(mu, mu)
        ratio = initial/Q
        A = rng.uniform(.03, 1., (n, m))
        A /= A.sum(axis=1, keepdims=True)
        ext = np.zeros((n, n, m))
        ext[np.arange(n), np.arange(n)] = A
        ext = ext.reshape(n, -1)
        marginal = mu@ext
        short = np.eye(n).repeat(m, axis=0)
        close(ext@short, np.eye(n))
        fullP, fullQ = ext.T@initial@ext, ext.T@Q@ext
        close(fullQ, np.outer(marginal, marginal))
        close(fullP/fullQ, short@ratio@short.T)
        B = rng.uniform(.1, 1., (n*m, n*m))
        B = B+B.T
        D = np.diag(B.sum(axis=1))-B
        full, generator, _ = rev_heat(marginal, B, .0008)
        close(marginal@full, marginal)
        close(short.T@full.T@fullQ@full@short, Q)
        # Condition on a frozen end label first, then average the fibres.
        label = np.arange(n)//2
        fibre = mu[None, :]*(label[:, None] == label)
        fibre /= fibre.sum(axis=1, keepdims=True)
        T = .41*np.eye(n)+.59*fibre
        close(T.T@Q@T, Q)
        values = rng.normal(size=(n, 3))
        lift = short@values
        close(-marginal[:, None]*generator, D)
        coarse = short.T@B@short
        close(np.sum(lift*(D@lift)),
              .5*np.sum(coarse*np.sum((values[:, None]-values[None, :])**2, axis=-1)))
        for op in (T, ext@full@short):
            out = op.T@initial@op
            close(out.sum(axis=1), mu)
            info = np.sum(out*np.log(out/Q))
            below(info, np.sum(initial*np.log(ratio)))
            W = np.eye(n)+.02*(base+base.T)
            W0 = W/np.sqrt(Q)
            ab = W[:, :, None, None]*W[None, None, :, :]
            cross = ab.transpose(0, 3, 2, 1)
            vprod = W0[:, :, None, None]*W0[None, None, :, :]
            close(ab/cross, vprod/vprod.transpose(0, 3, 2, 1))
            true = out[:, :, None, None]*out[None, None, :, :]
            swapped = true.transpose(0, 3, 2, 1)
            eps = true[ab <= cross].sum()
            tie = true[ab == cross].sum()
            assert tie > 0
            optimal = np.minimum(true, swapped).sum()
            below(math.exp(-4*info)/2, optimal)
            below(optimal, 2*eps-tie)
            below(math.exp(-4*info)/4, eps)
    print('Completion   3 private exterior laws and frozen-end channels')


def constants():
    assert F(4)*1024**2/F(2)**59 == F(1, 2**34*4*2)
    assert F(7*1024, 64) == 112
    assert (7+F(17, 128))/F(47, 64) == F(913, 94) < 10
    assert F(7, 16)-F(1, 3) == F(5, 48)
    assert F(1, 3)-F(1, 16)-F(1, 4) == F(1, 48)
    assert -111+4*18 < 0
    assert 4*F(1, 2**34)*(6*66528+36) < F(6, 8192)
    for L in (12., 96., 200., 20000.):
        theta = L/128
        close(4*theta**2-theta*L/16, -L**2/4096)
    for ell in (4, 8, 12, 16):
        for q in range(1, ell+1):
            assert F(math.comb(ell//2, q), math.comb(ell, q)) <= F(1, 2**q)
    a, b = 1/math.tanh(math.pi/32), 1/math.tanh(3*math.pi/32)
    for r in (1, 3):
        assert (4*a*b/(a+b)**2)**r < 1
    assert F(1, 3)**3/F(1, 2)**6 == F(64, 27)
    for u, v in product((F(2, 7), F(3, 11), F(5, 8)), repeat=2):
        assert (3*u+7*v)*(3*u**3+7*v**3)-(3*u*u+7*v*v)**2 == 21*u*v*(u-v)**2
    for n in (32, 128, 1024):
        y = np.arange(n)*np.pi/2
        close(np.sin(y)**2+np.cos(y)**2, 1)
        close(8*math.sin(math.pi/4)**2, 4)
        assert 4*math.sin(math.pi/n)**2 < 1/math.log(n)
        assert 2*n*math.asinh(math.sin(math.pi/n)) < 2*math.pi
        assert 4*math.pi < 32
    assert F(18*8, 8192) < F(1, 32)
    assert F(4*2048**2, 2**64) < F(1, 768*16384**2)
    assert F(2048, 16) == 128
    assert (-127+4*18+F(1, 32))/5 < -10
    assert -1+4*F(1, 16)+2*F(1, 8) == -F(1, 2)
    assert -F(1, 2)+2*F(1, 8)+2*F(1, 32) == -F(3, 16)
    for b in list(range(4096, 6150))+[70001, 10**7+33]:
        j = np.arange(1025)*b//1024
        m = np.diff(j)
        assert np.sum(m) == b and m.max()-m.min() <= 1
        assert F(b, int(m.max())) >= F(4*1024, 5)
    assert (1+4*18+F(1, 4)-F(3, 32)*F(4*1024, 5))/5 == -F(71, 100)
    assert F(4, 512)+F(1, 256) <= F(1, 64)
    assert F(1, 2)+F(18, 64) == F(25, 32)
    assert F(1, 8)+F(25, 32)-F(6, 8) < F(1, 4)
    assert F(2*18, 512) < F(1, 8)
    assert 2*24*2*8 == 768
    assert F(4*1024**2, 2**52) < F(1, 768*1024**2)
    assert 1024*F(3, 32) == 96
    assert (-95+4*18+F(1, 8))/5 == -F(183, 40)
    assert (F(5, 8)-F(1, 2))*2 == F(1, 4)
    assert F(3, 8)-F(1, 8) == F(1, 4)
    for ell in (4, 8, 32, 100):
        for q in range(1, ell+1):
            assert F(math.comb(3*ell//4, q), math.comb(ell, q)) <= F(3, 4)**q
    print('Constants    cooling scales, sparse sampling, U(1), transverse shapes and UV pairs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    docs()
    exact_strips()
    strips()
    weighted_heat()
    bridge()
    finite_rank()
    maxwell()
    compact()
    self_channel()
    pairing()
    approaching()
    backward()
    envelope()
    two_directions()
    completions()
    constants()
    if args.lean:
        lean()
