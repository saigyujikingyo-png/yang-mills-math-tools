"""DGS. Finite linear algebra and table checks, no production samples or file writes."""
from collections import Counter, defaultdict
from fractions import Fraction as F
import itertools
import math
import os
from pathlib import Path
import re
import subprocess
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = Path(os.environ.get('VERIFIED_CORE', here.parents[3] / 'VerifiedCore')).resolve()
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    results = re.findall(r"'Gauss234\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Gauss234\.(\w+)' does not depend on any axioms", proc.stdout))
    names = sorted(re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert len(names) == 46
    assert sorted(name for name, _ in results) == names
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('Lean 4.32.0', len(results), 'standard axiom checks')


errors = defaultdict(float)
counts = Counter()


def check(name, a, b=0):
    e = np.max(np.abs(np.asarray(a)-np.asarray(b)), initial=0.)
    assert e < 2e-9, (name, e)
    errors[name] = max(errors[name], float(e))
    counts[name] += 1


def upper(name, a, b):
    check(name, np.maximum(np.asarray(a)-np.asarray(b), 0.))


def ld(a):
    sign, d = np.linalg.slogdet(a)
    assert sign == 1
    return d


def table(p):
    i, j = p.shape
    p = p / p.sum()
    rows = np.array(list(itertools.product(range(i), range(j), range(i), range(j))))
    a, b, c, d = rows.T
    w = p[a, b]*p[c, d]
    one = np.sqrt(w)
    s = ((a*j+d)*i+c)*j+b
    r = w[s]/w
    eye = np.eye(len(w))
    U = (eye-np.sqrt(r[:, None])*eye[s])/(1+r[:, None])
    h = one-U@one
    D = one@h
    T = w@np.sqrt(r)
    check('DGS3 projection', U@U, U)
    check('DGS5 defect', w@(2*r/(1+r)), h@h)
    K = np.sqrt(p)
    check('DGS5 trace', T, np.sum((K.T@K)**2))
    info = np.sum(p*np.log(p/np.outer(p.sum(1), p.sum(0))))
    upper('DGS5 lower', [T*T, np.exp(-2*info), D], [D, T, T])
    bath = []
    for q in range(4):
        _, group = np.unique(np.delete(rows, q, axis=1), axis=0, return_inverse=True)
        z = np.eye(group.max()+1)[group.ravel()]
        V = one[:, None]*z / np.sqrt(w@z)[None, :]
        bath.append(V@V.T)
    P = sum(bath)/4
    g = 4*(1-np.linalg.eigvalsh(P)[-2])
    L = (4*P+U)/5
    vals, vec = np.linalg.eigh(L)
    upper('DGS3 bound', g*D/(5*(1+g)), 1-vals[-1])
    for cycle in (bath+[U], [U]+bath[::-1]):
        prod = np.linalg.multi_dot(cycle)
        upper('DGS24 sweep', np.linalg.norm(prod, ord=2)**2, 1-(1-vals[-1])/3)
    G = 4*(eye-P)
    for gamma in (.001, .1, 1., 40.):
        lam = np.linalg.eigvalsh(G+gamma*(eye-U))[0]
        upper('DGS25 generator', g*gamma*D/(g+gamma), lam)
        upper('DGS25 clock', lam, gamma*D)
    z = h/D
    src = one-z
    inv = np.linalg.solve(G+np.outer(one, one), src)
    # Stacked discrete gradients in the finite-table analogue.
    W = np.vstack([(eye-b)@inv for b in bath])
    check('DGS27 adjoint', sum((eye-b)@v for b, v in zip(bath, W))+z, one)
    check('DGS27 null', U@z)
    check('DGS27 norm', np.sum(W*W), src@inv)
    upper('DGS27 cap', g*np.sum(W*W), 1/D-1)
    for ell in (0, 1, 8, 31):
        v = np.linalg.matrix_power(P, ell)@h
        for u in (0.001, 0.01, 0.14, 0.4, 0.7):
            nu = np.sum((vec[:, vals > 1-u].T@one)**2)
            upper('DGS4 local', D*np.sqrt(nu),
                  np.sqrt(5*D*u*(1+ell/4))+np.linalg.norm(v-D*one))


def rational():
    for i in range(1, 56):
        for j in range(1, 45):
            k, n = 2*i+j, 2*i
            p = F(2*k-n, 4*k)
            rho = p/(1-p)
            assert (1-rho*rho) == F(8*k*n, (2*k+n)**2) >= F(n, 2*k)
            a, b = F(i, i+1), F(j, j+1)
            assert 2*a*a*b/(a*a+b*b) <= a
            g = F(1, 512*k*k)
            assert g/(5*(1+g)) >= F(1, 2565*k*k)
            counts['DGS16,17 rational'] += 1


def diff(shape, axis):
    size = np.prod(shape)
    ids = np.arange(size).reshape(shape)
    return np.eye(size)[np.roll(ids, -1, axis=axis).ravel()]-np.eye(size)


def indices(k, m):
    N = 4*k
    x, t = np.indices((N, N)).reshape(2, -1)
    walls = ((t == 0) | (t == 2*k))
    pin = (x <= 2*k) & walls
    pin_e = np.r_[(x < 2*k) & walls, np.zeros_like(walls)]
    L = (x < k) | (x >= 3*k)
    R = ~L
    if m:
        L = (x <= k-m) | (x >= 3*k+m)
        R = (x >= k+m) & (x <= 3*k-m)
    forward = lambda a: np.roll(a, -N)
    lx = L & forward(L)
    rx = R & forward(R)
    u = ~pin_e
    return (~pin, (L[~pin], R[~pin]), u, (np.r_[lx, L][u], np.r_[rx, R][u]),
            (np.r_[L, L][u], np.r_[R, R][u]), (lx, rx))


def correlations(C, l, r):
    a = np.linalg.cholesky(C[l][:, l])
    b = np.linalg.cholesky(C[r][:, r])
    X = np.linalg.solve(a, C[l][:, r])
    X = np.linalg.solve(b, X.T)
    s = np.linalg.svd(X, compute_uv=False)
    assert s.max() < 1
    return s, -0.5*np.sum(np.log1p(-s*s))


def chains(k, n, Q, dual):
    j = np.arange(0 if dual else 1, 2*k)
    j = np.r_[np.arange(4*k), j, j]
    mass = Q+4*np.sin(np.pi*j/(4*k))**2
    h = 2*np.arcsinh(np.sqrt(mass)/2)
    b = n if dual else n+1
    if b == 1:
        z = 1/(1+mass)
    else:
        z = np.cosh(h/2)/np.cosh((b-0.5)*h)
    upper('DGS13 chains', z, 1/np.cosh(max(1, b-1)*h))
    return np.sort(z)[::-1]


def scalar(k, n, G, E, Q):
    l, r = E
    z, info = correlations(G, l, r)
    t = chains(k, n, Q, False)
    cap = np.zeros_like(z)
    cap[:min(len(z), len(t))] = t[:len(z)]
    upper('DGS12 pin', z, cap)
    upper('DGS14 anchor', z[0], 1-1/(1+64*k/n))
    # Hellinger affinity between the unwhitened exterior and its reflection.
    J = np.r_[np.flatnonzero(l), np.flatnonzero(r)]
    H = G[np.ix_(J, J)]
    s = np.where(l[J], -1., 1.)
    check('DGS8 affinity', info, .5*(ld((H+s[:, None]*H*s[None, :])/2)-ld(H)))


def vector(k, n, R, E, Q, G):
    l, r = E
    e = np.eye(R.shape[0])
    gl = R[:, l]
    gr = R[:, r]
    gap = R[:, ~(l | r)]
    M = Q*e+gap@gap.T
    a = gl@gl.T
    b = gr@gr.T
    _, info = correlations(G, l, r)
    check('DGS15 determinants', 2*info, ld(M+a)+ld(M+b)-ld(M)-ld(M+a+b))
    obs = np.hstack((gl, gr))
    O = np.eye(obs.shape[1])+obs.T@np.linalg.solve(M, obs)
    X = np.arange(len(O)) < gl.shape[1]
    check('DGS15 observations', correlations(O, X, ~X)[1], info)
    z = chains(k, n, Q, True)
    upper('DGS15 path', info, -.5*np.sum(np.log1p(-z*z)))


def rank(M):
    return np.linalg.matrix_rank(M, tol=1e-8)


def quotient(k, m, R, E, raw, F, Z):
    # Restrict all private zero directions, then allow independent restrictions.
    n = max(1, 2*m)
    N = 4*k
    left, right = raw if m == 0 else E
    L = Z[left, :]
    H = Z[right, :]
    joint = np.vstack((L, H))
    flipped = np.vstack((L, -H))
    q1, q2 = rank(L), rank(H)
    assert rank(np.hstack((joint, flipped))) == q1+q2
    assert q1+q2-rank(joint) == (2 if m else 2*N-1)
    for mask, sub, row in ((left, L, F[0]), (right, H, F[1])):
        assert mask.sum()-rank(sub) == row.sum()
        check('DGS6 local kernel', R[row][:, mask]@sub)
        check('DGS6 face support', R[row][:, ~mask])
    # A t-directed harmonic shift disappears on the full quotient but
    # swapping just the right strip changes a pinned rectangle integral.
    v = np.ones(len(right))
    v[:len(right)-N*N] = 0
    check('DGS6 constant', R@v)
    half = v[-N*N:].reshape(N, N)
    rect = half[2*k, :2*k].sum()-half[0, :2*k].sum()
    assert rect == 0
    cut = (v*right)[-N*N:].reshape(N, N)
    assert cut[2*k, :2*k].sum()-cut[0, :2*k].sum() == 2*k
    C = np.eye(N*N)-np.ones((N*N, N*N))/(N*N)
    val, _ = correlations(C, *F)
    check('DGS16 flux', val, np.r_[(2*k-n)/(2*k+n), np.zeros(len(val)-1)])


def walls():
    for k in range(1, 5):
        N = 4*k
        dx, dt = [diff((N, N), ax) for ax in range(2)]
        sel, _, keep, _, _, _ = indices(k, 0)
        A = (dx.T@dx+dt.T@dt)[sel][:, sel]
        G = np.linalg.inv(A)
        upper('DGS9 scalar', np.linalg.eigvalsh(G)[-1], 64*k*k)
        x = np.indices((N, N))[0].ravel()[sel]
        for j in range(N):
            upper('DGS9 trace', np.linalg.eigvalsh(G[x == j][:, x == j])[-1], 16*k)
        C = np.hstack((-dt, dx))[:, keep]
        s = np.linalg.eigvalsh(C@C.T)
        check('DGS11 dual', s[0])
        upper('DGS11 dual', 1/(64*k*k), s[1])
        _, _, v = np.linalg.svd(C, full_matrices=True)
        Z = v[N*N-1:].T
        for m in range(k):
            _, S, _, E, raw, F = indices(k, m)
            quotient(k, m, C, E, raw, F, Z)
            scalar(k, max(1, 2*m), G, S, 0)
        for Q in (4*math.sin(math.pi/(32*k))**2, .19, 1.2, 7.8):
            g0 = np.linalg.inv(A+Q*np.eye(len(A)))
            g1 = np.linalg.inv(C.T@C+Q*np.eye(C.shape[1]))
            for m in range(k):
                _, S, _, E, _, _ = indices(k, m)
                n = max(1, 2*m)
                scalar(k, n, g0, S, Q)
                vector(k, n, C, E, Q, g1)


def full_maxwell():
    # Independent 4D test on even t,x,y,z. The short y,z here only test algebra.
    for shape in ((4, 4, 2, 2), (8, 8, 2, 2)):
        k = shape[0]//4
        N = math.prod(shape)
        grad = [diff(shape, i) for i in range(4)]
        C = []
        z = np.zeros((N, N))
        for i, j in itertools.combinations(range(4), 2):
            row = [z]*4
            row[j] = grad[i]
            row[i] = -grad[j]
            C.append(np.hstack(row))
        C = np.vstack(C)
        check('DGS10 gradients', C@np.vstack(grad))
        t, x, y, zz = pos = np.indices(shape).reshape(4, -1)
        wall = (t == 0) | (t == 2*k)
        pin = np.r_[np.zeros(N, bool), wall & (x < 2*k),
                    wall & (x <= 2*k), wall & (x <= 2*k)]
        C = C[:, ~pin]
        # Field elements encoded (a,b) --> 2*a+b, M(a,b)=(b,a+b).
        colors = []
        for i in range(4):
            u = np.full(N, (0, 3, 1, 2)[i], dtype=int)
            for j in range(4):
                u ^= (pos[j] % 2)*(i ^ j)
            colors.append(u)
        colors = np.concatenate(colors)[~pin]
        for j in range(4):
            T = C[:, colors == j]
            check('DGS11 colour', T.T@T, 6*np.eye(T.shape[1]))
        roots = np.linalg.eigvalsh(C.T@C)
        upper('DGS11 full', 1/(384*k*k), min(roots[roots > 1e-8])/6)
        # Equal-time scalar sine at a nonzero transverse mode, A_z with p_z=0.
        u = np.sin(2*np.pi*t/shape[0])*np.cos(2*np.pi*y/shape[2])
        W = np.vstack([u*(x == j) for j in range(4*k)]).T
        W /= np.linalg.norm(W, axis=0)
        A = np.vstack((np.zeros((3*N, 4*k)), W))[~pin]
        D = diff((4*k,), 0)
        mass = 4*np.sin(np.pi/shape[0])**2+4*np.sin(np.pi/shape[2])**2
        check('DGS18 protected line', C.T@(C@A), A@(D.T@D+mass*np.eye(4*k)))


def path():
    for b in range(2, 20):
        D = np.diff(np.eye(b), axis=0)
        for q in (.0005, .05, .5, 1.1, 4.7, 8.2, 11.9):
            C = np.linalg.inv(D.T@D+q*np.eye(b))
            S = np.linalg.inv(C[[0, -1]][:, [0, -1]])
            t = 2*math.asinh(math.sqrt(q)/2)
            check('DGS12 spring', -S[0, 1], math.sinh(t)/math.sinh((b-1)*t))
            check('DGS12 endpoint', C[0, -1]/C[0, 0],
                  math.cosh(t/2)/math.cosh((b-.5)*t))
            upper('DGS12 bound', -S[0, 1], 1/(b-1))
    for k in range(2, 15):
        N = 4*k
        D = diff((N,), 0)
        x = np.arange(N)
        for M in (0., .4, 1.):
            S = np.sqrt(M*M+4)
            s = 1/np.cosh(2*S)
            q = sum(4*math.sin(math.pi/(p*k))**2 for p in (4, 8, 32))+(M/k)**2
            g = 2*math.asinh(math.sqrt(q)/2)
            C = np.linalg.inv(D.T@D+q*np.eye(N))
            check('DGS18 line', C[0], np.cosh((2*k-x)*g)/(2*np.sinh(g)*np.sinh(2*k*g)))
            dd = np.minimum(x, N-x)
            upper('DGS18 image', np.maximum(s, np.exp(-dd*g)), C[0]/C[0, 0])
            for m in range(k):
                L = ((x <= k-m) | (x >= 3*k+m)) if m else ((x < k) | (x >= 3*k))
                R = ((k+m <= x) & (x <= 3*k-m)) if m else ~L
                p = L.sum()
                a, b = L/p, R/p
                V = a@C@a
                rho = a@C@b/V
                check('DGS19 means', V, b@C@b)
                upper('DGS19 covariance', s, rho)
                E = 2/(5*6*p*V)
                upper('DGS20 constant', k*k*E, S*np.sqrt(1+S*S/4)/(15*(1-m/k)*s))
                ids = np.flatnonzero(L | R)
                H = np.linalg.inv(C[np.ix_(ids, ids)])
                flip = np.where(L[ids], 1., -1.)
                diffH = H-H*flip[:, None]*flip[None, :]
                if m:
                    middle = ~np.isin(ids, [k-m, k+m, 3*k-m, 3*k+m])
                    check('DGS22 four walls', diffH[middle])
                    a = np.cos(1.7*ids+.13)
                    t = -.25*a@diffH@a
                    spring = math.sinh(g)/math.sinh(2*m*g)
                    expected = 0*a
                    for x0 in (k, 3*k):
                        ij = np.searchsorted(ids, [x0-m, x0+m])
                        expected[ij] = a[ij[::-1]]*spring
                    check('DGS26 derivative', -.5*diffH@a, expected)
                    check('DGS26 score', np.tanh(t), (1-np.exp(-2*t))/(1+np.exp(-2*t)))
                    hybrid = np.linalg.inv(H-diffH/2)
                    upper('DGS26 hybrid', np.diag(hybrid), np.diag(C)[ids])
                r = max(1, m)
                if 2*r < k:
                    upper('DGS21 correlation', np.exp(-4*S), C[0, 4*r]/C[0, 0])


def nested(k, r):
    # Exact table on the sign configurations of a nearest-neighbour ring.
    # A difference-field analogue tests nesting, the four-wall support and
    # same-colour tensorisation independently of Gaussian approximations.
    N = 4*k
    I = np.arange(1 << N)
    sites = np.arange(N)
    X = (((I[:, None] >> sites) & 1)*2-1).astype(np.int8)
    w = np.exp(.93*np.sum(X*np.roll(X, 1, axis=1), axis=1))
    w /= w.sum()
    swap = I ^ ((1 << (2*k))-1) << k
    def projection(j, f):
        right = (sites >= k+j) & (sites <= 3*k-j)
        left = (sites <= k-j) | (sites >= 3*k+j)
        mask = (1 << sites[left | right]).sum()
        ow = np.bincount(I & mask, weights=w)[I & mask]
        owf = np.bincount(I & mask, weights=w*f)[I & mask]
        return (owf-owf[swap])/(ow+ow[swap])
    one = np.ones(len(I))
    q = [projection(j, one) for j in range(r, 2*r+1)]
    for i, Q in enumerate(q):
        j = r+i
        check('DGS22 nesting', projection(r, Q), Q)
        check('DGS22 odd', Q[swap], -Q)
        mask = sum(1 << l for l in (k-j, k+j, 3*k-j, 3*k+j))
        check('DGS22 support', Q, Q[I & mask])
    eps = w@((one-q[-1])**2)
    check('DGS22 telescope', sum(w@((z-y)**2) for z, y in zip(q, q[1:])),
          eps-w@((one-q[0])**2))
    Q = sum(q[:-1])/r
    def step(c, f):
        for x in range(c, N, 4):
            y = I ^ (1 << x)
            f = (w*f+w[y]*f[y])/(w+w[y])
        return f
    budget = sum(w@((step(c, Q)-Q)**2) for c in range(4))/5
    upper('DGS22 energy', budget, 16*eps/(5*r*r))
    if N <= 12:
        # Assemble just the iterations, never the dense operator.
        f = one.copy()
        for n in range(1, 25):
            f = (projection(r, f)+sum(step(c, f) for c in range(4)))/5
            upper('DGS23 sign', 1-w@f, (np.sqrt(eps)+np.sqrt(n*budget))**2)


def physical_shapes():
    """Full multiplicities on the actual (4,4,8,32)k geometry, lattice mass zero."""
    ref = {(2, 0): (185.298860, 1346.101384), (2, 1): (11.363583, 128.126952),
           (4, 0): (1672.108661, 10886.071534), (4, 2): (8.086751, 103.966196),
           (6, 0): (5833.073011, 36887.294065), (6, 3): (7.738449, 101.265326),
           (8, 0): (14046.914980, 87620.101045), (8, 4): (7.645763, 100.517689)}
    for k in (2, 4, 6, 8):
        N = 4*k
        dx, dt = [diff((N, N), a) for a in (0, 1)]
        def freq(n):
            return 4*np.sin(np.pi*np.arange(n//2+1)/n)**2
        def weight(n):
            return np.r_[1, np.full(n//2-1, 2), 1]
        Q = (freq(8*k)[:, None]+freq(32*k)).ravel()
        mult = np.outer(weight(8*k), weight(32*k)).ravel()
        assert mult.sum() == 8*32*k*k and mult[0] == 1
        for m in (0, k//2):
            sel, sites, cols, edges, _, _ = indices(k, m)
            A = (dx.T@dx+dt.T@dt)[sel][:, sel]
            C = np.hstack((-dt, dx))[:, cols]
            def logdet(X, q):
                values = np.linalg.eigvalsh(X)
                return np.log(q[:, None]+values).sum(axis=1, dtype=np.longdouble)
            def info(parts, dual):
                left, right = parts
                work = np.zeros(len(Q), dtype=np.longdouble)
                for mask, sign in ((~left, 1), (~right, 1), (~(left | right), -1),
                                   (np.ones_like(left), -1)):
                    if dual:
                        T = C[:, mask]
                        work[1:] += sign*logdet(T@T.T, Q[1:])
                    else:
                        work += sign*logdet(A[mask][:, mask], Q)
                upper('DGS28 mode positivity', 0., min(work))
                return float(mult@work*.5), float(work[0]*.5)
            scalar_all, scalar_zero = info(sites, False)
            vector_nonzero, _ = info(edges, True)
            n = max(1, 2*m)
            rho = (2*k-n)/(2*k+n)
            maxwell = 3*(scalar_all+scalar_zero+vector_nonzero-.5*np.log1p(-rho*rho))
            print(f'DGS28 k={k} m={m}  scalar={scalar_all:.6f} Maxwell={maxwell:.6f}')
            assert np.max(np.abs(np.array([scalar_all, maxwell])-ref[k, m])) < 2e-6


if __name__ == '__main__':
    rational()
    rng = np.random.default_rng(234)
    for shape in ((2, 2), (2, 3), (3, 3)):
        for _ in range(16):
            table(np.exp(rng.uniform(-4, 4, shape)))
    walls()
    full_maxwell()
    path()
    nested(3, 1)
    nested(4, 1)
    nested(5, 2)
    physical_shapes()
    for key in sorted(counts):
        print(f'{key:<24} {counts[key]:>5}  {errors[key]:.3g}')
    print('max residual or positive excess', max(errors.values()))
    if sys.argv[1:] == ['--lean']:
        lean()
    elif sys.argv[1:]:
        raise SystemExit('usage: check.py [--lean]')
