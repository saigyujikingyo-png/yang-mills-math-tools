"""DDR. Offline finite tests for the shell, entropy and weighted transfer formulas."""
import argparse
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess

for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
            'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent


def docs():
    s = (HERE / 'README.md').read_text()
    assert re.findall(r'\\tag\{DDR(\w+)\}', s) == list(map(str, range(1, 75)))
    assert not re.search(r'[\x00-\x09\x0b-\x1f]|(?<!\\)\\$', s, re.M)
    for op, cl in [(r'\(', r'\)'), (r'\[', r'\]')]:
        assert s.count(op) == s.count(cl)
        for body in re.findall(re.escape(op) + '(.*?)' + re.escape(cl), s, re.S):
            assert body.count('{') == body.count('}'), body
            assert body.count(r'\begin{') == body.count(r'\end{'), body
    for env in set(re.findall(r'\\begin\{(\w+)\}', s)):
        assert s.count(r'\begin{'+env+'}') == s.count(r'\end{'+env+'}')
    links = re.findall(r'\]\(([^ #)]+)\)', s)
    assert all(not link.startswith('/') and (HERE / link).is_file() for link in links)
    assert s.count('~~~') % 2 == 0
    print('Text      74 DDR formulas, %d local links' % len(links))


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    version = (core / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert libs
    path = HERE / 'Audit.lean'
    src = path.read_text()
    assert not re.search(r'\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) == 122
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    p = subprocess.run(['elan', 'run', version, 'lean', '-j1', '-DwarningAsError=true',
                        str(path)], cwd=HERE, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    found = re.findall(r"'Drift198\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    found.extend((n, '') for n in re.findall(
        r"'Drift198\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(n for n, _ in found) == sorted(names)
    for name, dep in found:
        assert not dep or set(dep.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean      %d theorems, 4.32.0, one thread, standard axioms only' % len(names))


def close(x, y, tol=3e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def below(x, y, tol=3e-10):
    assert np.all(np.asarray(x) <= np.asarray(y) + tol), (x, y)


def prob(a):
    return np.asarray(a, float) / np.sum(a)


def collar():
    # Exact fourfold intersection and reverse conditional ratios.
    cases = 0
    grid = [F(i, 6) for i in range(7)]
    a = (F(2, 9), F(1, 3), F(4, 9))
    for e in product(grid, repeat=3):
        p = sum(x*y for x, y in zip(a, e))
        q = sum(x*y**4 for x, y in zip(a, e))
        assert p**4 <= q <= p
        cases += 1
    # C and H already fixed. G -> V and a ring B determine the remaining table.
    # V is generated from G. The ring must screen G from V, which is ensured
    # here by the chain G -> B -> V, so k_D below is the marginal V given G.
    g = list(product(range(2), repeat=4))
    b = g
    v = [0, 1, 2]
    def channel(i, j, t):
        q = F(1+((t+2*i+3)%7), 9)
        return q if j else 1-q
    def weight(y, z):
        return 1+(sum((l+1)*a for l, a in enumerate(y))+z*z+2*z)%9
    def law(y, z):
        return F(weight(y, z), sum(weight(y, t) for t in v))
    pb = {y: math.prod(channel(1, j, t) for t, j in enumerate(y)) for y in b}
    pg_y = {(x, y): math.prod(channel(j, k, t) for t, (j, k) in enumerate(zip(y, x)))
            for x in g for y in b}
    pgv = {(x, z): sum(pb[y]*pg_y[x, y]*law(y, z) for y in b) for x in g for z in v}
    pg = {x: sum(pgv[x, z] for z in v) for x in g}
    pv = {z: sum(pgv[x, z] for x in g) for z in v}
    mass = F(0)
    for (x, y, z) in product(g, b, v):
        k = pg_y[x, y]
        q = F(1, 16)
        a1, a2 = pgv[x, z]/pg[x], pgv[x, z]/pv[z]
        assert a1/pv[z] == a2/pg[x]
        assert k/q == (a1/pv[z])*(k/a2)*(pg[x]/q)
        mass += pb[y]*k*law(y, z)
    assert mass == sum(pg.values()) == sum(pv.values()) == 1
    # DEC61: locate all varying cutoffs and check the two products.
    checks = 0
    for w in (4, 9, 20, 37):
        r = np.arange(w+1)
        chi = np.minimum(1., 2*(1-r/w))
        for h in (.015, .19, .7, 1.):
            Z = np.exp(-h*r)
            u, v = Z[:-1], Z[1:]
            below((u-v)**2/(2*u*v), math.cosh(h)-1)
            a, b = chi[:-1], chi[1:]
            below((a*u-b*v)**2, 2*a*a*(u-v)**2+2*v*v*(a-b)**2)
            below(v*v*(a-b)**2, 4/w**2*math.exp(-h*w))
            checks += len(a)
    print('Collar    %d fourth powers, %d exact posterior ratios, %d cutoff pairs'
          % (cases, len(pg_y)*len(pv), checks))


def faces():
    # Every t,x,y,z plaquette in a rectangular shell; y,z are periodic.
    def plus(p, i):
        a = list(p)
        a[i] += 1
        if i >= 2:
            a[i] %= 3
        return tuple(a)
    def qm(a, b):
        return np.r_[a[0]*b[0]-a[1:]@b[1:],
                     a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]
    inv = np.array([1, -1, -1, -1])
    rng = np.random.default_rng(198)
    all_faces = corners = 0
    for length, radius in ((2, 2), (4, 3), (3, 6)):
        def d(p):
            return max(abs(p[0]), abs(p[1])-length)
        def bond(a, b):
            axis, = (i for i in range(4) if a[i] != b[i])
            return (a if plus(a, axis) == b else b), axis
        def pinned(e):
            a, i = e
            return a[0] == 0 and i != 0 and min(abs(a[1]), abs(plus(a, i)[1])) > length
        m = [range(-radius, radius+1), range(-radius-length, radius+length+1), range(3), range(3)]
        uses0, uses1, paths = {}, {}, []
        for p in product(*m):
            for a in range(4):
                for b in range(a+1, 4):
                    u, v = plus(p, a), plus(p, b)
                    pts = [p, u, plus(u, b), v]
                    lev = [d(z) for z in pts]
                    assert max(lev)-min(lev) <= 1
                    if min(lev) != radius-1 or max(lev) != radius:
                        continue
                    inner = [x < radius for x in lev]
                    if sum(inner) == 1:
                        corners += 1
                        assert (a, b) == (0, 1)
                        assert not any(inner[i] and inner[(i+1)%4] for i in range(4))
                        continue
                    assert sum(inner) == 2
                    i, = (i for i in range(4) if inner[i] and inner[(i+1)%4])
                    pts = pts[i:]+pts[:i]
                    bonds = [bond(pts[k], pts[(k+1)%4]) for k in range(4)]
                    for j, z in enumerate(bonds):
                        if pinned(z):
                            continue
                        use = uses0 if j == 0 else uses1
                        use[z] = use.get(z, 0)+1
                    paths.append(bonds)
        assert max(uses0.values()) <= 2 and max(uses1.values()) <= 6
        assert not (uses0.keys() & uses1.keys())
        speeds = {k: rng.normal() for k in sorted(uses0.keys() | uses1.keys())}
        for u in np.linspace(0, 1, 21):
            op = 2*(1-u)**2+18*u*u
            lhs = sum(((1-u)*abs(speeds.get(z[0], 0))+
                       u*sum(abs(speeds.get(e, 0)) for e in z[1:]))**2 for z in paths)
            below(lhs, op*sum(x*x for x in speeds.values()))
        all_faces += len(paths)
    for _ in range(96):
        q = rng.standard_normal((4, 4))
        a, b, c, d = q/np.linalg.norm(q, axis=1)[:, None]
        path = qm(qm(d*inv, c*inv), b*inv)
        p = qm(qm(qm(a, b), c), d)
        close(a@path, p[0])
        close(.5*np.sum((a-path)**2), 1-p[0])
    # Infinitesimal point gauge action on each of the three oriented spatial
    # bonds at every vertex of the 2^3 torus. Opposite parallel bonds are kept.
    def gauge_jacobian():
        J = np.zeros((96, 24))
        for i, a in product(range(8), range(3)):
            j = i ^ (1 << a)
            q = rng.normal(size=4)
            q /= np.linalg.norm(q)
            row = slice(4*(3*i+a), 4*(3*i+a+1))
            for k, r in enumerate(np.eye(4)[1:]):
                J[row, 3*i+k] = qm(r, q)
                J[row, 3*j+k] = -qm(q, r)
        below(np.linalg.norm(J, ord=2)**2, 12.)
        return J
    for _ in range(6):
        A, B = gauge_jacobian(), gauge_jacobian()
        for u in (.02, .16, .5, .78, .98):
            Y = (1-u)*A+u*B
            D = rng.normal(size=(5, 96))@(np.eye(96)-Y@np.linalg.pinv(Y))
            close(u*D@B, -(1-u)*D@A)
            below(np.linalg.norm(u*D@B)**2, 12*min(u, 1-u)**2*np.linalg.norm(D)**2)
    t, w = np.polynomial.legendre.leggauss(35)
    t, w = (1+t)/2, w/2
    a = 2/(1+t)**2
    close([w@a, w@(a/(1+t)), w@(t*a/(1+t))], [1, .75, .25])
    for _ in range(50):
        H = rng.normal(size=len(t))
        below((w@(a*H))**2+3*(w@(t*a*H))**2, 1.5*w@(H*H))
    # Equality in the two weighted Cauchy bounds at H=1/(1+t).
    H = 1/(1+t)
    close((w@(a*H))**2+3*(w@(t*a*H))**2, 1.5*w@(H*H))
    print('Faces     %d split, %d corner, 96 ordered quaternion loops' % (all_faces, corners))


def heat(mu, j=1):
    i, k = np.indices((len(mu), len(mu)))
    c = np.sqrt(np.outer(mu, mu))*(1+.35*np.cos(i+k+j))*np.exp(-abs(i-k))
    h = np.sqrt(mu)
    gen = (np.diag(c.sum(1))-c)/mu[:, None]
    a = h[:, None]*gen/h
    close(a, a.T)
    def semigroup(s):
        p = symexp(-s*a)
        below(0, p)
        close(p@h, h)
        return p
    return a, semigroup


def symexp(a):
    w, u = np.linalg.eigh(a)
    return (u*np.exp(w))@u.T


def entropy():
    # Work in the Euclidean representative sqrt(mu) f. The output forgets
    # several coordinates. Matrix entries need not commute.
    rng = np.random.default_rng(113)
    tests = 0
    worst = 0.
    for n in (5, 8, 11):
        mu = prob(1+(np.arange(n)*3+5)**1.1)
        h = np.sqrt(mu)
        A, P = heat(mu)
        y = np.arange(n)%((n+1)//2)
        py = np.bincount(y, mu)
        lift = h[:, None]*np.eye(len(py))[y]/np.sqrt(py)
        close(lift.T@lift, np.eye(len(py)))
        for m in (2, 3):
            b = prob(1+np.arange(m)**2)
            s0 = -b@np.log(b)
            q, _ = np.linalg.qr(rng.normal(size=(len(py), m)))
            U = lift@q
            psi = (U/h[:, None])*np.sqrt(b)
            density = np.sum(psi**2, axis=1)
            close(psi.T@(mu[:, None]*psi), np.diag(b))
            for s in (.01, .23, 1., 5.):
                T = P(s)
                R = np.sum((T@lift)*lift, axis=1)/mu
                close(mu@R, np.trace(lift.T@T@lift))
                below(mu@(1/R), 1.)
                payoff = s*(b@np.diag(U.T@A@U))+mu@(density*np.log(R))
                below(s0+mu@(density*np.log(density)), payoff)
                for eps in (.002, .6):
                    D = np.zeros((m*n, m*n))
                    for i in range(n):
                        sl = slice(i*m, i*m+m)
                        local = np.outer(psi[i], psi[i])+eps*np.eye(m)
                        D[sl, sl] = R[i]*np.linalg.inv(local)
                    T0 = np.kron(T, np.diag(1/(b+eps)))
                    below(0., np.linalg.eigvalsh(D-T0), 2e-9)
                    worst = max(worst, np.linalg.norm(D@T0-T0@D))
                    for t in (.001, .3, 1.):
                        e = np.eye(m*n)*t
                        below(0., np.linalg.eigvalsh(np.linalg.inv(T0+e)-np.linalg.inv(D+e)), 5e-8)
                    tests += 1
                # DDR19-20 on a finite set of noise eigenvectors. The lift
                # forgets x outside Y. Parseval removes the Hermite index.
                eig = np.arange(4)*.77
                r = np.exp(-eig)
                Z = r.sum()
                G = np.kron(s*A, np.eye(4))+np.kron(np.eye(n), np.diag(eig))
                W, _ = np.linalg.qr(rng.normal(size=(len(py)*4, m)))
                W = np.kron(lift, np.eye(4))@W
                num = np.sum(W**2*b, axis=1).reshape(n, 4)
                below(s0, b@np.diag(W.T@G@W)+num.sum(1)@np.log(R)+math.log(Z))
                close(np.repeat(R*Z, 4), np.kron(R, r)/(np.tile(r/Z, n)))
    assert worst > .05
    print('Entropy   %d noncommuting matrix inequalities, lifts and shifted inverses' % tests)


def bridge():
    # Scalar Gaussian bridge between three input and output spins. A linear
    # signed potential a+bz has an exact conditional exponential moment.
    z = np.linspace(-12, 12, 16385)
    dz = z[1]-z[0]
    x = np.array([-.94, .21, 1.1])
    left, right = prob([1, 6, 3]), prob([5, 7, 2])
    F0 = np.array([[1., .3, .2], [.4, -.4, .7], [.1, .3, -.5]])
    cases = 0
    for beta in (.55, 1.55, 2.7):
        endpoint = prob(np.outer(left, right)*np.exp(-.5*beta*(x[:, None]-x)**2))
        for a, b in ((.23, -.26), (-.2, .42), (0., 0.)):
            def residuals(u):
                m = (1-u)*x[:, None]+u*x
                v = u*(1-u)/beta
                d = z[None, :]-x[:, None]
                density = np.exp(-.5*(z-m[:, :, None])**2/v)/math.sqrt(2*math.pi*v)
                meas = np.einsum('ij,ijz->z', endpoint, density)*dz
                close(meas.sum(), 1.)
                l = np.log(left[:, None])-.5*beta*d*d/u
                w = np.exp(l-l.max(axis=0))
                w /= w.sum(axis=0)
                tilting = np.exp(-u*(a+b*(x[:, None]+z)/2)+b*b*u**3/(24*beta))
                w1 = w*tilting
                der = beta*(x[:, None]-x@w)/u-b*u/2
                g, gx = w1.T@F0, (w1*der).T@F0
                M = g.T@(meas[:, None]*g)
                R = np.linalg.cholesky(M).T
                U, Ux = g@np.linalg.inv(R), gx@np.linalg.inv(R)
                close(U.T@(meas[:, None]*U), np.eye(3), 3e-9)
                E = meas@(Ux**2)/beta+2*(meas*(a+b*z))@(U**2)
                close(2*np.log(np.diag(R)).sum(), np.linalg.slogdet(M)[1])
                return 2*np.log(np.diag(R)), E
            for u in (.21, .39, .57, .8):
                eps = 2e-5
                numerical = (residuals(u-eps)[0]-residuals(u+eps)[0])/(2*eps)
                close(numerical, residuals(u)[1], 2e-6)
                cases += len(x)
    print('Bridge    %d signed-potential log derivatives after Gram-Schmidt' % cases)


def killed_chain():
    # A separate exact finite analogue: piecewise constant reversible
    # generator A_j, unit propagation per interval. In this convention
    # -d||g||²/dt=2 E(g), so a_j s_j=2. The lifted observation is the full cut.
    cases = 0
    for d in (3, 4, 5):
        mu = prob(1+((np.arange(d)+3)**2+7)%11)
        h = np.sqrt(mu)
        for steps in (2, 3, 4):
            for speed in (.02, .15, .37):
                wt = prob(1+np.arange(steps)**2)
                K, T = np.eye(d), np.eye(d)
                columns = []
                avg = 0.
                for j in range(steps):
                    H, _ = heat(mu, j)
                    H *= speed
                    P = symexp(-H)
                    R = np.diag(symexp((-2/wt[j])*H))/mu
                    f = np.log(R)
                    avg += wt[j]*(mu@f)
                    V = np.diag(.5*wt[j]*f)
                    Vstep = symexp(-H-V)
                    # Conditional average integral of the potential via the
                    # divided differences of the matrix exponential.
                    lam, U = np.linalg.eigh(H)
                    x = lam[:, None]-lam
                    a = .5*(lam[:, None]+lam)
                    q = np.ones_like(x)
                    sel = abs(x)>1e-12
                    q[sel] = np.sinh(.5*x[sel])/(.5*x[sel])
                    integral = U@((U.T@V@U)*np.exp(-a)*q)@U.T
                    below(P*np.exp(-integral/P), Vstep, 2e-9)
                    columns.append((P, 2*integral/P))
                    K = K@P
                    T = T@Vstep
                below(np.sum(T*T), 1.)
                m = np.outer(h, h)
                W = K/m
                pos = m*K
                close(pos.sum(), 1.)
                info = np.sum(pos*np.log(W))
                below(info, avg)
                total = 0.
                value = 0.
                for path in product(range(d), repeat=steps+1):
                    wgt = h[path[0]]*h[path[-1]]
                    A = 0.
                    for j, (P, V) in enumerate(columns):
                        pair = (path[j], path[j+1])
                        wgt *= P[pair]
                        A += V[pair]
                    total += wgt*math.sqrt(W[path[0], path[-1]])*math.exp(-A/2)
                    value += wgt*A
                close(value, avg)
                below(total, np.sum(T*np.sqrt(pos)))
                below(np.sum(T*np.sqrt(pos)), 1.)
                S = np.sqrt(pos)
                aff = np.sum((S.T@S)**2)
                P2 = np.einsum('ij,kl->ijkl', pos, pos)
                Q2 = P2.transpose(0, 3, 2, 1)
                R0 = np.minimum(P2, Q2).sum()
                close(aff, np.sum(np.sqrt(P2*Q2)))
                below(math.exp(-2*info), aff)
                below(.5*aff**2, R0)
                below(R0, aff)
                for z in (.08, .3, 1.):
                    bad = pos[W < math.exp(z)].sum()
                    below(aff, (math.exp(-z/2)+math.sqrt(bad))**2)
                cases += 1
    print('Transfer  %d weighted chains, conditional path costs, swap and entropy' % cases)


def soft_gaussian():
    # A scalar orthogonal orbit {+1,-1}. Both endpoint laws and diffusion
    # commute with the group. Condition on x and integrate over the true z.
    mu = prob([2, 3, 4, 3, 2])
    h = np.sqrt(mu)
    m = np.array([-1., -.4, 0., .4, 1.])
    x, y = np.indices((5, 5))
    c = np.outer(h, h)*np.exp(-abs(x-y))*(1+.11*np.cos((x+y-4)*1.7))
    A = (np.diag(c.sum(1))-c)/np.outer(h, h)
    trials = 0
    for s in (.08, .6, 2.):
        heat = symexp(-s*A)*h/h[:, None]
        close(heat.sum(1), 1.)
        close(heat, heat[::-1, ::-1])
        for u in (.15, .37, .65):
            sd = math.sqrt(u*(1-u)/1.6)
            z = np.linspace(-6, 6, 2049)
            w = (z[None, None, :]*np.array([-1, 1])[:, None, None]-m[None, :, None])/sd
            Q = np.exp(-.5*w*w).mean(0)/(sd*math.sqrt(2*math.pi))
            p = mu@Q
            dz = z[1]-z[0]
            close(dz*Q.sum(1), 1.)
            close(Q, Q[::-1])
            ratio = (heat@Q)/p
            pos = mu[:, None]*Q*dz
            below(np.sum(pos/ratio), 1.)
            a = np.sum(pos*np.log(ratio))
            b = np.sum(pos*ratio)
            below(0., a)
            below(a, math.log(b))
            J = h[:, None]*Q*np.sqrt(dz/p)
            close(np.trace(symexp(-s*A)@(J@J.T)), b)
            for tau in (1., 1.5, 2.):
                rho = math.exp(-tau/(u*(1-u)))
                below(rho/(u*(1-u)), 4*math.exp(-4*tau))
                for i in range(len(mu)):
                    N = (z-m[i])/sd
                    w0 = (w-rho*N)/math.sqrt(1-rho*rho)
                    aug = heat[i]@np.exp(-.5*w0*w0).mean(0)/(sd*math.sqrt(2*math.pi*(1-rho*rho))*p)
                    err = np.abs(np.log(aug)-np.log(ratio[i]))
                    below(err, 12*rho*(1+N*N+1/(sd*sd)))
                    trials += 1
    print('Orbit     %d Gaussian orbit correspondences and OU error bounds' % trials)


def positions():
    g, w = np.polynomial.legendre.leggauss(80)
    z = (g+1)/2
    c = 2*(1-z)**2+18*z*z
    below(9/5, c)
    close((w/c).sum()/2, math.pi/12)
    tests = 0
    for L in (128, 1024, 10**6, 10**9):
        tau = math.log(2*L)
        for s in (1, 3*tau, 20*tau, L/8):
            lam = (w/(s*c+tau)).sum()/2
            below(1/lam, 12/math.pi*(s+5*tau/9))
            if s >= 20*tau:
                below(1/lam, 4*s)
            M = math.ceil(1/lam)
            r = 1/((s*c+tau)*lam*M)
            below(r*(s*c+tau), 1.)
            close(M*(r@w)/2, 1.)
            tests += 1
    print('Counts    %d selection constants, exact integral pi/12' % tests)


def gaussian_chains():
    tests = 0
    # Stable logarithmic calculations are needed for the early, weakly
    # detectable positions. The asymptotics in the text are separate.
    for n in (40, 100, 399, 32768, 10**6):
        N = n*n
        rho = math.exp(-math.log(n)/(2*n))
        close(N*rho**(2*n), n, 1e-8)
        gap = (1-rho)**2
        below(math.log(n)**2/(16*n*n), gap)
        s = 64*n*n/math.log(n)
        below(-s*gap, -4*math.log(n))
        below(-N*(n-1)*math.log1p(-math.exp(-s*gap)), 1.)
        a = 4*math.log(math.log(n))
        b = 2*math.log(n)
        g = math.log(b/a)
        t = np.arange(n+1) if n <= 399 else np.array([0, 1, 2, n//3, n//2, n-3, n-2, n-1, n])
        A = a*np.exp(t*g/n)
        close([A[0], A[-1]], [a, b])
        step = A*(-math.expm1(-g/n))
        v = 1/(-np.expm1(-step))
        j = np.flatnonzero((t>=1) & (t<n))
        prev = np.where(t[j] == 1, v[j], 1/(-np.expm1(-step[j]*math.exp(-g/n))))
        corr = np.exp(-step[j]/2)
        G = corr*np.sqrt(v[j]/prev)
        below(G, 1.)
        nu = A[j]*g/(16*n)
        below(nu, 1/(v[j]+prev))
        below(A[j]-32*(n/g)*nu, -A[j])
        if n <= 399:
            # Inverse of the actual two-site precision at every position.
            for k, r, u, lower in zip(G, v[j], prev, nu):
                H = np.array([[1/u+k*k, -k], [-k, 1.]])
                below(lower, np.linalg.eigvalsh(H)[0])
                close(np.diag(np.linalg.inv(H)), [u, r])
                tests += 1
            r2 = np.exp(np.r_[np.cumsum(-step[1:][::-1])[::-1], 0.])
            close(np.log(N*r2), A)
            m = 16
            J = np.diag(np.r_[1., np.repeat(1+rho**2, m-2), 1.])
            J += np.diag(np.repeat(-rho, m-1), 1)+np.diag(np.repeat(-rho, m-1), -1)
            below(gap, np.linalg.eigvalsh(J)[0])
        close(math.exp(a), math.log(n)**4)
    for r in np.linspace(.001, .999, 80):
        below(-.5*math.log(1-r*r/16), r*r/30)
    assert F(1, 16)-F(1, 30) == F(7, 240)
    # Numerical check of the Hermite maximal correlation and the return HS
    # identity for a single channel, using a normal Gauss-Hermite rule.
    x, w = np.polynomial.hermite_e.hermegauss(50)
    w /= math.sqrt(2*math.pi)
    p = np.outer(w, w)
    for r in (.15, .35, .56):
        R = np.exp((r*np.outer(x, x)-.5*r*r*(x[:, None]**2+x**2))/(1-r*r))/math.sqrt(1-r*r)
        close(np.sum(p*R*R), 1/(1-r*r), 2e-8)
        sv = np.linalg.svd(np.sqrt(p)*R, compute_uv=False)
        close(sv[:6], r**np.arange(6))
        close(np.sum(p*R*np.log(R)), -.5*math.log(1-r*r))
    print('Models    %d true two-site precisions, band bounds, Gaussian returns' % tests)


def ordinary():
    # Positive Gaussian kernels with a non-constant Perron vector.  All numerical
    # normalisations below use counting measure, including both end factors.
    cases = returns = 0
    xi, w = np.polynomial.hermite_e.hermegauss(64)
    w /= math.sqrt(2*math.pi)
    for d, beta, N in product((3, 5, 6), (.8, 2.7, 4.), (8, 18)):
        x = np.linspace(-1., 1., d)
        h = np.exp(.15*np.cos(4*x)+.25*x)
        A = np.outer(h, h)*np.exp(-.5*beta*(x[:, None]-x)**2)
        top = np.linalg.eigvalsh(A)[-1]
        h /= math.sqrt(top)
        A /= top
        z, v = np.linalg.eigh(A)
        assert min(z) > 0
        K = lambda p: np.sum(z**p)
        T = lambda p: np.linalg.matrix_power(A, p)
        D = lambda p: np.sqrt(np.diag(T(p)))
        U = lambda p: (v*z**(.5*p))/D(p)[:, None]
        F0 = U(N)
        pi = D(N)**2/K(N)
        close(pi.sum(), 1.)
        close(np.sum(F0*F0, 1), 1.)
        close((F0.T*pi)@F0, np.diag(z**N)/K(N))
        for j in range(1, N//2+1):
            Uj = U(N-j)
            mu = T(j)*T(N-j)/K(N)
            nu = T(j)*np.outer(D(N-j), D(N-j))/K(N)
            delta = K(N-j)/K(N)-1
            close(mu.sum(0), pi)
            close(mu, nu*(Uj@Uj.T))
            below(mu, nu)
            below(nu.sum(), 1+delta)
            below(pi@np.sum((F0-Uj)**2, 1), delta)
            below(np.sum(mu*(2-2*F0@F0.T)), 12*delta)
            below(math.log1p(delta), 2*j/N*math.log(K(N//2)/K(N)))
            cases += 1
            if j != 1:
                continue
            # Test the interpolating column and its exact posterior derivative.
            left = D(N-1)*h
            B = np.zeros((d, d, d))
            for u in (.2, .5, .8):
                y = ((1-u)*x[:, None, None] + u*x[None, :, None] +
                     math.sqrt(u*(1-u)/beta)*xi)
                probz = left*np.exp(-beta/(2*u)*(y[..., None]-x)**2)
                probz /= probz.sum(-1, keepdims=True)
                b = probz@Uj
                der = beta/u*((probz*x)@Uj-(probz@x)[..., None]*b)
                below(np.sum(nu*(np.sum((b-Uj[:, None, None, :])**2, -1)@w)), 2*delta)
                B += np.einsum('ijka,k->ija', b, w)/3
                assert np.isfinite(der).all()
                dy = 1e-5
                get = lambda y: left*np.exp(-beta/(2*u)*(y[..., None]-x)**2)
                post = lambda y: (get(y)@Uj)/get(y).sum(-1, keepdims=True)
                close((post(y+dy)-post(y-dy))/(2*dy), der, 1e-7)
            below(np.max(np.sum(B**2, -1)), 1)
            below(np.sum(mu*np.sum((B-F0[:, None, :])**2, -1)), 6*delta)
            # Full heat on the pair. Check the singular-fibre Schur bound,
            # including subsets of a fibre, then the projected and actual tests.
            m = mu.ravel()
            root = np.sqrt(m)
            i = np.repeat(np.arange(d), d)
            H = root[:, None]*np.eye(d)[i]/np.sqrt(pi)
            close(H.T@H, np.eye(d))
            F = root[:, None]*F0[i]
            a, P = heat(m)
            eig, e = np.linalg.eigh(a)
            for t in (.03, .7, 1.8):
                p = P(t)
                R = np.sum((p@H)*H, axis=1)/m
                joint = np.outer(np.sqrt(pi), np.sqrt(pi))*(H.T@p@H)
                close(joint.sum(0), pi)
                # DDR67-69 with an arbitrary bounded column on the full pair.
                # The finite chain uses its own energy here, not the Wilson one.
                W = -N*np.log(z)
                weights = z**N/K(N)
                S = -weights@np.log(weights)
                close(S, math.log(K(N))+weights@W)
                gap = N*delta-weights@W
                below(0., gap)
                below(gap, weights@(W**2*np.exp(W/N))/(2*N))
                raw = B.reshape(d*d, d)
                col = root[:, None]*raw
                energy = np.sum(col*(a@col))
                err = np.sum((col-F)**2)
                perp = np.sum(col**2)-m@np.sum(raw*F0[i], 1)**2
                below(perp, err)
                below(m@(1/R), 1)
                below(m@(np.log(R)**2*(R<1)), 2)
                for b in (1., 4., 9.):
                    L = math.log(K(N))+b
                    Dv = -np.log(weights+math.exp(-L))
                    LHS = np.sum(col**2*Dv)
                    below(LHS, t*energy+np.sum(col**2*np.log(R)[:, None])+L*perp)
                    cost = 2*math.exp(-b/2)*K(N//2)/K(N)
                    below(S-cost, weights@Dv)
                    below(S-t*energy-cost-L*(2*math.sqrt(err)+err)-
                          2*math.sqrt(2*err), m@np.log(R))
                variation = 2*np.sum(F*(F-p@F))
                close(variation, np.sum(joint*(2-2*F0@F0.T)))
                true = joint[:, :, None, None]*joint[None, None, :, :]
                swapped = np.transpose(true, (0, 3, 2, 1))
                overlap = np.minimum(true, swapped).sum()
                for cut in (.02, .3, .7):
                    event = F0@F0.T >= 1-cut
                    stat = joint[~event].sum()+np.outer(pi, pi)[event].sum()
                    below(overlap, stat)
                    below(stat, variation/(2*cut)+1/(K(N)*(1-cut)**2))
                for cost in (.1, 1.2, 3.):
                    bad = joint < K(N)*math.exp(-cost)*np.outer(pi, pi)
                    below(joint[bad].sum(), variation+4*math.exp(-cost))
                for lam in (.1, .6, 1.3):
                    q = e[:, eig <= lam]
                    err = np.sum((F-q@(q.T@F))**2)
                    below(K(N)*(1-err), q.shape[1])
                    ev = np.linalg.eigvalsh((H.T@q)@(q.T@H))
                    cool = np.linalg.eigvalsh(H.T@p@H)
                    below(math.exp(-t*lam)*ev, cool)
                    for eta in (.05, .3, .7):
                        below(K(N)*(1-err/eta), np.sum(ev >= 1-eta))
                    for M in np.quantile(R, [.15, .4, .8]):
                        for r in range(d):
                            sub = q[(R <= M) & (i == r)]
                            below(np.linalg.eigvalsh(sub.T@sub)[-1], M*math.exp(t*lam)*pi[r])
                        below(m[R <= M].sum(), 4*err+4*M*math.exp(t*lam)/K(N))
                        returns += 1
    print('Ordinary  %d true lag laws, %d fibre tests, spectral entropy and gauge charge' % (cases, returns))


def red_team():
    c1, c3 = (1/math.tanh(j*math.pi/32) for j in (1, 3))
    r = 4*c1*c3/(c1+c3)**2
    assert 0 < r**3 < r < 1
    assert F(1, 2)**(-6)*F(1, 3)**3 == F(64, 27)
    for L in (64, 128, 1024, 4096):
        t = 2*math.asinh(math.sin(math.pi/L))
        below(abs(L*t-2*math.pi), 30/L**2)
        below(4*math.sin(math.pi/L)**2, 1/math.log(L))
        assert L*t < 2*math.pi < 32/2
    close(8*math.sin(math.pi/4)**2, 4)
    for a, b, x, y in product((1, 3), (1, 4), (F(1, 9), F(2, 3)), (F(3, 8), 1)):
        K = lambda j: a*x**j+b*y**j
        assert K(1)*K(3)-K(2)**2 == a*b*x*y*(x-y)**2
    assert 2-40*F(1, 20) == 0
    print('Controls  magnetic factor, Maxwell shapes, two-root convexity and UV')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--lean', action='store_true')
    args = ap.parse_args()
    for test in (docs, collar, faces, entropy, bridge, killed_chain, soft_gaussian,
                 positions, gaussian_chains, ordinary, red_team):
        test()
    if args.lean:
        lean()
