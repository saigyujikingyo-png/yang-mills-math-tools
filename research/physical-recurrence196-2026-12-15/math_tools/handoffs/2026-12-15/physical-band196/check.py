"""DBD. Deterministic, offline finite checks. No external state or samples."""
from fractions import Fraction as F
from itertools import combinations, product
from math import asinh, cos, exp, log, pi, sin, sqrt, tanh
from pathlib import Path
import argparse
import os
import re
import subprocess

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def docs():
    s = (HERE / 'README.md').read_text()
    assert re.findall(r'\\tag\{DBD(\w+)\}', s) == [str(k) for k in range(1, 62)]
    assert not re.search(r'[\x00-\x09\x0b-\x1f]|(?<!\\)\\$', s, re.M)
    for op, cl in [(r'\(', r'\)'), (r'\[', r'\]')]:
        assert s.count(op) == s.count(cl)
        for b in re.findall(re.escape(op)+'(.*?)'+re.escape(cl), s, re.S):
            assert b.count('{') == b.count('}'), b
            assert b.count(r'\begin{') == b.count(r'\end{'), b
    for env in set(re.findall(r'\\begin\{(\w+)\}', s)):
        assert s.count(r'\begin{'+env+'}') == s.count(r'\end{'+env+'}')
    links = re.findall(r'\]\(([^ #)]+)\)', s)
    for link in links:
        assert not link.startswith('/') and (HERE/link).is_file(), link
    assert s.count('~~~') % 2 == 0
    print('Text        61 DBD formulas, %d relative links' % len(links))


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    ver = (core / 'lean-toolchain').read_text().strip()
    assert ver == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert libs
    path = HERE / 'Audit.lean'
    src = path.read_text()
    assert not re.search(r'\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) == 105
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    p = subprocess.run(['elan', 'run', ver, 'lean', '-j1', '-DwarningAsError=true',
                        str(path)], cwd=HERE, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    ans = re.findall(r"'Band196\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    ans.extend((n, '') for n in re.findall(
        r"'Band196\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(n for n, _ in ans) == sorted(names)
    for n, used in ans:
        assert not used or set(used.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, n
    print('Lean        %d theorems, Lean 4.32.0, one thread, standard axioms only' % len(names))



def close(x, y, tol=2e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def below(x, y, tol=2e-10):
    assert np.all(np.asarray(x) <= np.asarray(y) + tol), (x, y)


def unit(v):
    u = np.asarray(v, float)
    return u / np.linalg.norm(u)


def quat(n):
    return unit([1+0.11*n, sin(1.3*n), cos(0.87*n), sin(n+0.47)])


def conj(q):
    return q * [1, -1, -1, -1]


def mul(p, q):
    return np.r_[p[0]*q[0] - p[1:]@q[1:],
                 p[0]*q[1:] + q[0]*p[1:] + np.cross(p[1:], q[1:])]


def rot(q):
    return np.stack([mul(mul(q, v), conj(q))[1:] for v in np.eye(4)[1:]], axis=1)


def frame(p, q):
    a, b = p[0]*p[1:], q[0]*q[1:]
    first, third = unit(a), unit(np.cross(a, b))
    return np.column_stack([first, np.cross(third, first), third])


def lift_projector(O):
    u = np.zeros((4, 4))
    u[0, 0] = (1 + np.trace(O))/4
    cross = (O-O.T)/4
    u[0, 1:] = u[1:, 0] = [cross[2, 1], cross[0, 2], cross[1, 0]]
    u[1:, 1:] = (O + O.T)/4 - (u[0, 0]-0.5)*np.eye(3)
    return u


def reconstruct(P, Q, g, A, B, signs):
    # Only the signed four loop lifts enter this table. No vector components are read.
    loops = [P, Q, mul(mul(g, A), conj(g)), mul(mul(g, B), conj(g))]
    lookup = {}
    for k, q in enumerate(loops, 1):
        lookup[k] = signs[k-1]*q
        lookup[-k] = conj(lookup[k])
    cache = {}

    def adj_trace(word):
        if word not in cache:
            assert 1 <= len(word) <= 4
            q = np.array([1., 0., 0., 0.])
            for letter in word:
                q = mul(q, lookup[letter])
            cache[word] = 4*q[0]**2-1
        return cache[word]

    def vectors(i, j):
        a = [((i,), 0.25), ((-i,), -0.25)]
        b = [((j,), 0.25), ((-j,), -0.25)]
        c = [(u+v, x*y) for u, x in a for v, y in b]
        c += [(v+u, -x*y) for u, x in a for v, y in b]
        return [a, b, c]

    def gram(u, v):
        return np.array([[-sum(x*y*adj_trace(s+t) for s, x in a
                              for t, y in b)/2 for b in v] for a in u])

    def normalized(u):
        G = gram(u, u)
        d, c = sqrt(G[0, 0]), sqrt(G[2, 2])
        return np.array([[1/d, -G[0, 1]/(d*c), 0.],
                         [0., d/c, 0.], [0., 0., 1/c]])

    u, v = vectors(1, 2), vectors(3, 4)
    O = normalized(u).T @ gram(u, v) @ normalized(v)
    return O, len(cache)


def frames():
    count = 0
    for k in range(1, 5):
        p, q, g, a, b, h, z = [quat(k+i) for i in range(7)]
        O = frame(p, q).T @ rot(g) @ frame(a, b)
        transform = lambda u, t: mul(mul(t, u), conj(t))
        O2 = (frame(transform(p, h), transform(q, h)).T @
              rot(mul(mul(h, g), conj(z))) @
              frame(transform(a, z), transform(b, z)))
        close(O2, O)
        close(lift_projector(rot(g)), np.outer(g, g))
        project = lift_projector(O)
        l = np.argmax(np.diag(project))
        u = project[:, l] / sqrt(project[l, l])
        close(rot(u), O)
        for signs in product([-1, 1], repeat=4):
            W, words = reconstruct(p, q, g, a, b, signs)
            close(W, O, 1e-9)
            close(lift_projector(W), project, 1e-9)
            count += words
    # Individual conjugacy classes do not determine mixed inner products.
    p = unit([2, 1, 0, 0])
    q, r = unit([3, 0, 1, 0]), unit([3, 1, 0, 0])
    close(q[0], r[0])
    assert abs(np.trace(rot(mul(p, q))) - np.trace(rot(mul(p, r)))) > .1
    print('Loops       %d adjoint traces, signed lifts, two gauge endpoints' % count)


def plaquettes():
    # Normalized SU(2) Haar integral on a single face, projected to Re p.
    for n in (32, 65, 129):
        theta = np.arange(1, n+1)*pi/(n+1)
        x, w = np.cos(theta), 2*np.sin(theta)**2/(n+1)
        close(w.sum(), 1.)
        close(w @ (x*x), .25)
        for beta in (0., 0.45, 1.5, 7., 18.):
            z = w*np.exp(beta*(x-1))
            z /= z.sum()
            # Integration by parts of (1-x^2)^(3/2) exp(beta*x).
            close(3*(z@x), beta*(z@(1-x*x)))
            close(z@(4*x**2-1), z@(1+2*np.cos(2*theta)))
    # Product order, including reversals, and the affine path differential.
    for k in range(1, 9):
        p, q, r, s = [quat(k+j) for j in range(4)]
        y = mul(mul(q, r), conj(s))
        close(1 - mul(p, conj(y))[0], 0.5*((p-y)@(p-y)))
        for t in (.13, .5, .81):
            z = quat(k+11)
            close((1-t)*np.sum((z-p)**2) + t*np.sum((z-y)**2),
                  np.sum((z-(1-t)*p-t*y)**2) + t*(1-t)*np.sum((p-y)**2))
            v = [np.r_[0., unit(quat(k+j+4)[1:])] for j in range(4)]
            dp, dq, dr, ds = [mul(a, b) for a, b in zip(v, [p, q, r, s])]
            dy = (mul(mul(dq, r), conj(s)) + mul(mul(q, dr), conj(s))
                  + mul(mul(q, r), conj(ds)))
            d = (1-t)*dp+t*dy
            below(d@d, 4*sum(a@a for a in (dp, dq, dr, ds)))
    print('Faces       normalized Haar quadrature and oriented four-edge paths')


def bridge():
    # An exactly separable tilted Gaussian bridge in one ambient coordinate.
    # Coordinates ±1 are the two central unit quaternions. Extra Gaussian
    # coordinates are independent and integrate to one for this finite check.
    x = y = np.array([-1., 1.])
    source = np.array([[.93, .07], [.13, .87]])
    output = np.array([[.2, .8, .0], [.1, .1, .8]])
    base, tail = np.array([.47, .53]), np.array([.63, .37])
    h, w = np.polynomial.hermite.hermgauss(120)
    h *= sqrt(2)
    w /= sqrt(pi)
    err = 0.
    for beta in (.09, .21, .37):
        mu = np.outer(base, tail)*np.exp(-beta*(x[:, None]-y[None, :])**2/2)
        mu /= mu.sum()
        pa = mu.sum(1)@source
        joint = source.T @ mu @ output
        rb = (joint/pa[:, None])/joint.sum(0)[None, :]

        def values(u, verify=False):
            z = ((1-u)*x[:, None, None]+u*y[None, :, None] +
                 sqrt(u*(1-u)/beta)*h[None, None, :])
            delta = x[None, None, None, :] - z[..., None]
            post = base*np.exp(-beta*delta**2/(2*u))
            post /= post.sum(-1, keepdims=True)
            dr = (post*(x - (post@x)[..., None])) @ source * (beta/u)/pa
            r = post@source/pa
            wt = mu[:, :, None, None]*w[None, None, :, None]*pa
            if verify:
                close(r@pa, 1.)
                f2 = np.einsum('ijkb,k->ijb', r, w)
                close(np.einsum('ij,ija,jb,a->ab', mu, f2, output, pa), joint, 5e-9)
                assert np.max(abs(f2*pa-source[:, None, :])) > .01
                close(np.einsum('ij,ija->a', mu, f2), 1., 5e-9)
                # E[r_output(H')/r(Z,H') | Z,output]=1.
                close(np.einsum('ab,a->b', rb, pa), 1.)
            info = np.array([np.sum(wt*r*np.log(r)), np.sum(wt*r**2)])
            cost = np.array([np.sum(wt*dr**2/r), 2*np.sum(wt*dr**2)])/(2*beta)
            return info, cost

        for u in (.28, .5, .69, .82):
            delta = 1e-5
            _, d = values(u, True)
            deriv = (values(u-delta)[0]-values(u+delta)[0])/(2*delta)
            err = max(err, float(np.max(abs(d-deriv))))
            close(d, deriv, 6e-8)
    print('Bridge      24 differentiated entropy checks, max error %.2g' % err)



def normalize(v):
    p = np.asarray(v, float)
    return p/p.sum(axis=-1, keepdims=True)


def channel(n, m, a, positive=False):
    x, y = np.indices((n, m))
    w = (2*x*y+3*x+7*y+a)**2 % 19 + 1
    if not positive:
        w[(x+2*y+a) % 3 == 0] = 0
    return normalize(w)


def psd(M):
    close(M, M.T)
    below(0, np.linalg.eigvalsh(M).min())


def KL(p, q):
    p, q = np.broadcast_arrays(p, q)
    support = p > 0
    assert (q[support] > 0).all()
    return float(p[support] @ np.log(p[support]/q[support]))


def heat():
    comparisons = 0
    for n in (5, 8, 11):
        mu = normalize(1+np.arange(n)**1.5)
        root = np.sqrt(mu)
        x, y = np.indices((n, n))
        c = (1+(x+y+2*x*y) % 5) * np.exp(-abs(x-y))/(10*n)
        H = (np.diag(c.sum(1))-c) / np.outer(root, root)
        lam, basis = np.linalg.eigh(H)
        close(lam[0], 0.)
        assert lam[1] > 0
        close(H@root, 0.)
        Q = channel(n, 5, 1)
        U = channel(n, 4, 3, True)
        pb = mu@Q
        pa = mu@U
        A = U/pa
        Aroot = np.sqrt(A)*root[:, None]
        avgE = pa @ np.diag(Aroot.T@H@Aroot)
        ab = U.T@(mu[:, None]*Q)
        posterior = ab/pa[:, None]
        J = KL(ab, np.outer(pa, pb))
        W = Q/pb
        for s in (.01, .41, 2., 13., 66.):
            atom = np.exp(-s*lam)
            P = (basis*atom)@basis.T
            M = P * root[None, :]/root[:, None]
            close(M.sum(1), 1.)
            below(0., M.min())
            close(mu@M, mu)
            G = M@W
            D = np.sum(mu[:, None]*W*G, axis=0)
            L = np.sum(mu[:, None]*Q*np.log(G))
            below(0., L)
            below(J-s*avgE, L)
            below(L, pb@np.log(D))
            below(1., D)
            below(pb@np.log(D), log(pb@D))
            C = root[:, None]*Q/np.sqrt(pb)[None, :]
            close(pb@D, np.trace(C.T@P@C))
            close(pb@D, atom@np.sum((basis.T@C)**2, axis=1))
            # DBD26. Projection in L2(mu), here represented in Euclidean coordinates.
            for b in range(Q.shape[1]):
                for z in (.55, 1.15, 1.8):
                    w = W[:, b]*(G[:, b] <= z)
                    V = basis[:, s*lam <= .63]
                    psd(z*exp(.63)*np.eye(V.shape[1]) - V.T@(w[:, None]*V))
                    psd(z*np.eye(n) - np.sqrt(np.outer(w, w))*P)
            # Lift to the nonzero letter support and test full matrix inequalities.
            xx, bb = np.nonzero(Q)
            lift = np.eye(n)[xx]*np.sqrt(Q[xx, bb])[:, None]
            close(lift.T@lift, np.eye(n))
            T = lift@P@lift.T
            for q in [pb, normalize([.1, .5, 8, 1, .01]), *posterior]:
                d = (M@Q)[xx, bb]/q[bb]
                psd(np.diag(d)-T)
                for r in (.08, 1., 4.):
                    right = (basis/(r+atom))@basis.T
                    left = lift.T@(lift/(r+d)[:, None])
                    psd(right-left)
                # Multiplication form of DBD33 for every f, including signed f.
                psd(s*H - lift.T@((-np.log(d))[:, None]*lift))
                for v in (0., 1.5, 4., 9.):
                    clipped = np.maximum(0, -np.log(d)-v)
                    psd(s*H+exp(-v)*np.eye(n)-lift.T@(clipped[:, None]*lift))
                comparisons += 1
    print('Semigroup   %d lifted comparisons on nonuniform spaces with missing letters' %
          comparisons)


def fraction_table(n, m, r):
    rows = [[(1+i*j+3*i+j*r) % 11 + (i+j+r) % 5 for j in range(m)]
            for i in range(n)]
    return [[F(x, sum(row)) for x in row] for row in rows]


def exact_hinge():
    # r(z,a) -> E[r(z,a)|Y] with the threshold e^(ell/4) represented by d.
    count = 0
    for k in range(1, 6):
        z, a, y = 9, 5, 4
        p = [F(1, 500)] + [F(499, 4000)]*8
        u = fraction_table(z, a, k)
        v = fraction_table(z, y, k+3)
        for i in range(z):
            row = [1 if i == 0 else 0]+u[i][1:]
            u[i] = [t/sum(row) for t in row]
        pa = [sum(p[i]*u[i][b] for i in range(z)) for b in range(a)]
        py = [sum(p[i]*v[i][j] for i in range(z)) for j in range(y)]
        for d in (F(5, 4), F(2), F(3), F(4)):
            loss, hit = F(0), F(0)
            for b in range(a):
                r = [u[i][b]/pa[b] for i in range(z)]
                for j in range(y):
                    w = [p[i]*v[i][j]/py[j] for i in range(z)]
                    mean = sum(t*zeta for t, zeta in zip(w, r))
                    gap = (sum(t*max(zeta-d**3, 0) for t, zeta in zip(w, r))
                           - max(mean-d**3, 0))
                    low = sum(t*zeta for t, zeta in zip(w, r)
                              if mean <= d**2 and zeta >= d**4)
                    assert gap >= (1-1/d)*low
                    loss += pa[b]*py[j]*gap
                    hit += pa[b]*py[j]*low
                    count += 1
            assert loss <= 1 and (1-1/d)*hit <= loss and hit > 0
    # A virtual label drawn from a constant Z preserves (H,Z,B), not (H,x).
    assert sum(F(1, 8) for h, b, u in product([0, 1], repeat=3) if u == h) == F(1, 2)
    print('Threshold   %d exact posterior hinge comparisons and a virtual-label check' % count)


def ledger():
    total = 0
    for p in (3, 5, 9, 15):
        n, start = 1703, 32*(p+1)
        a = [j**p for j in range(n+1)]
        prefix = [0]
        for j in range(1, n+1):
            prefix.append(prefix[-1]+a[j])
            assert prefix[j]*(p+1) >= j**(p+1)
        d = [(r**2+4*r+3) % 17 for r in range(2*n+1)]
        I = [0]*(2*n+1)
        I[2*n] = 73
        for r in reversed(range(1, 2*n+1)):
            I[r-1] = I[r]+d[r]
        assert sum(prefix[min(r, n)]*d[r] for r in range(1, 2*n+1)) == sum(
            a[j]*(I[j-1]-I[2*n]) for j in range(1, n+1))
        for mode in range(3):
            c = [F(0)]*(2*n+1)
            L = F(0)
            for j in range(start, n+1):
                bound = j//(8*(p+1))-1
                m = [bound, 2, 2+(3*j+5) % (bound-1)][mode]
                assert 2 <= m <= bound and j+m <= 2*n
                s = F(j, 96*(p+1))
                for r in range(j, j+m+1):
                    c[r] += a[j]
                c[j] += a[j]*12*s
                L += a[j]*(I[j+m]-12*s*d[j]-1)
            for r in range(1, 2*n+1):
                assert 4*c[r] <= prefix[min(n, r)]
                total += 1
            assert L >= prefix[n]*(I[2*n]-1) - prefix[start-1]*I[0]
        for k in range(12):
            ell, s = 8*2**k, F(n, (k+1)**2)
            assert F(32, ell)*s*192*ell == 6144*s
            assert F(8, ell)*s*192*ell == 1536*s
    print('Ledger      %d exact coefficients, terminal weight retained' % total)



def reverse(M, mu, nu):
    out = (mu[:, None]*M).T/nu[:, None]
    close(out.sum(1), 1.)
    return out


def path_check(mu, nu, M, T, Q, q):
    target, tilted = mu@M, nu@T
    back, controlled = reverse(M, mu, target), reverse(T, nu, tilted)
    c1 = KL(nu[:, None]*T, nu[:, None]*M)
    c2 = KL(tilted[:, None]*controlled, tilted[:, None]*back)
    close(c2, c1+KL(nu, mu)-KL(tilted, target))
    g, top = back@Q, controlled@Q
    observed = nu[:, None]*Q
    score = np.log(q/(M@g))
    residue = sum(u*KL(w, q) for u, w in zip(tilted, top))
    below(np.sum(observed*score)+residue, c1+c2)
    for v in (0., .25, 1.5, 3.5, 11.):
        clipped = np.maximum(score-v, 0)
        below(np.sum(observed*clipped), c1+c2+exp(-v))
        for x, y in zip(top, g):
            below(x@np.maximum(np.log(q/y)-v, 0), KL(x, y)+exp(-v))
    return c1+c2


def paths():
    for i in range(1, 7):
        # Different spaces at the two ends and different tilted marginals.
        mu, nu = normalize([1, 8, i, 4, 3]), normalize([i, 1, 2, 3, 1])
        M, T = channel(5, 4, i, True), channel(5, 4, i+4, True)
        Q = channel(5, 3, i)
        for q in (mu@Q, nu@Q, normalize([1, 5, .1])):
            path_check(mu, nu, M, T, Q, q)
    # Noncommuting conditional updates on a tilted array, with one zero-cost color.
    shape = (2, 3, 4)
    cells = np.array(list(product(*(range(n) for n in shape))))
    mu = normalize(2+np.cos(cells[:, 1]*cells[:, 2]+.44*cells[:, 0]))
    f = np.exp(.4*np.sin(1+cells[:, 0]+3*cells[:, 1]))
    nu = normalize(mu*f*f)
    Q = channel(len(mu), 5, 2)
    kernels = []
    for j in range(3):
        equal = np.delete(cells[:, None, :] == cells[None, :, :], j, axis=2).all(2)
        R, T = normalize(equal*mu), normalize(equal*nu)
        close(mu@R, mu)
        close(nu@T, nu)
        cost = KL(nu[:, None]*T, nu[:, None]*R)
        w = f*f
        close(cost, np.sum(nu*np.log(w/(R@w))))
        if j == 2:
            close(cost, 0.)
        kernels.append((R, T, cost))
    comm = kernels[0][0]@kernels[1][0] - kernels[1][0]@kernels[0][0]
    assert np.linalg.norm(comm) > .001
    for order in ((2, 0, 1), (0, 2, 1, 2), (0, 1, 2)*3, (2, 1, 0, 2)*5):
        M = T = np.eye(len(mu))
        cost = 0.
        for j in order:
            R, S, c = kernels[j]
            M, T = M@R, T@S
            cost += c
        reverse_product = np.eye(len(mu))
        for j in reversed(order):
            reverse_product = reverse_product@kernels[j][0]
        close(reverse_product, reverse(M, mu, mu))
        P = M@reverse_product
        psd(mu[:, None]*P)
        for q in (mu@Q, nu@Q, normalize([1, 4, .3, 2, .1])):
            c = path_check(mu, nu, M, T, Q, q)
            below(c, 2*cost)
    print('Paths       forward/reverse entropy, distinct marginals and noncommuting sweeps')


def local_caps():
    # Integrate the actual three-dimensional Haar chart with a linear staple.
    u, w = np.polynomial.legendre.leggauss(14)
    grid = np.stack(np.meshgrid(u, u, u), axis=-1).reshape(-1, 3)
    weight = np.einsum('i,j,k->ijk', w, w, w).ravel()
    count, max_ratio = 0, 0.
    for beta in (1., 2.5, 17., 400.):
        b = 1/(16*sqrt(beta))
        z = b*grid
        r2 = np.sum(z*z, axis=1)
        top = np.sqrt(1-r2)
        close(np.max(abs(top*top+r2-1)), 0.)
        assert 1.5+18*beta*b*b-log(1-3*b*b)/2 < 1.6
        assert 4*b*b*exp(1.6) < 1/(8*beta)
        # The first coordinate is in the direction of the cap center.
        q = np.column_stack((top, z))
        for a in [6*np.eye(4)[0], -6*np.eye(4)[0], 6*np.eye(4)[1],
                  np.zeros(4), 6*quat(3)]:
            logw = beta*(q@a - a[0])-np.log(top)
            ref = beta*(z@a[1:])-r2/(2*b*b)
            assert np.ptp(logw-ref) < 1.6
            sig = normalize(weight*np.exp(logw-logw.max()))
            for ell in (1, 4, 7):
                v = quat(ell)
                phase = q@v/b
                f = 1.1+.37*np.sin(phase)
                f2 = f*f
                ent = sig@(f2*np.log(f2/(sig@f2)))
                grad = (.37*np.cos(phase)/b)**2*(1-(q@v)**2)
                rhs = sig@grad/(8*beta)
                below(ent, rhs)
                max_ratio = max(max_ratio, ent/rhs)
                count += 1
        # DBD41 at both orientations and with aligned and nonaligned staples.
        for i in range(1, 8):
            staple = sum(quat(i+j) for j in range(6))
            p = quat(i)
            v = unit(quat(i+9)[1:])
            for sign in (-1, 1):
                def point(t):
                    return mul(np.r_[cos(16*b*t), sign*sin(16*b*t)*v], p)
                def dens(t):
                    return beta*staple@point(t)
                for t in np.linspace(0, 1, 13):
                    below(min(dens(0), dens(1)), dens(t)+3*t*(1-t))
                    below(abs(dens(t))*(16*b)**2, 6.)
                close(mul(np.r_[cos(16*b), -sign*sin(16*b)*v], point(1)), p)
    print('Caps        %d tilted SU(2) cube integrals, largest entropy/bound %.4f' %
          (count, max_ratio))


def colors():
    def color(x, i):
        a, b = divmod(i, 2)
        val = 2*b+(a ^ b)
        for j, m in enumerate(x):
            if m % 2:
                val ^= i ^ j
        return val

    def step(x, i):
        return tuple((v+(k == i)) % 4 for k, v in enumerate(x))

    n = 0
    for x in product(range(4), repeat=4):
        for i, j in combinations(range(4), 2):
            assert len({color(x, i), color(x, j), color(step(x, i), j),
                        color(step(x, j), i)}) == 4
            n += 1
    for v in product((-1., -.5, 0., .1, .8, 1.), repeat=4):
        below(1-np.prod(v), sum(1-z for z in v))
    print('Colors      %d Wilson faces and signed contraction products' % n)


def stress():
    # A reversible one-step swap violates the comparison, even with positive entries.
    Q = np.eye(2)
    for eta in (.01, .1, .9):
        step = (1-eta)*Q[::-1]+eta/2
        close(-np.mean(np.log(2*np.diag(step))), log(1/eta))
        assert np.linalg.eigvalsh(step).min() < 0
    for s in (.00001, .01, .4):
        loss = log(2/(1+exp(-s)))
        below(loss, s/2)
        below(s/2-loss, s*s/8)
    means, traces = [], []
    for r in (10**4, 10**8, 10**12):
        gamma = 1/sqrt(r)
        means.append(gamma*log(1+(r-1)*exp(-1)))
        traces.append(log(1+gamma*(r-1)*exp(-1)))
    assert means[0] > means[1] > means[2] and traces[0] < traces[1] < traces[2]
    print('Limits      reversible swap, sharp first derivative, rare-letter trace')


def physical():
    x, y = 1/tanh(pi/32), 1/tanh(3*pi/32)
    ratio = 4*x*y/(x+y)**2
    assert 0 < ratio**3 < ratio < 1
    for L in (64, 1024, 65536):
        E = 2*asinh(sin(pi/L))
        below(L*E, 2*pi)
        assert 2*L*E < 32 and E > 0
        assert 4*sin(pi/L)**2*log(L) < .05
    close(65536*E, 2*pi, 1e-8)
    assert E < .001
    assert F(2**6, 3**3) == F(64, 27)
    a, b, u, v = F(2), F(7), F(1, 2), F(2, 5)
    S = lambda r: a*u**r+b*v**r
    assert S(1)*S(3)-S(2)**2 == a*b*u*v*(u-v)**2 > 0
    assert 2-40*F(1, 20) == 0
    zc = F(1, 3)
    assert zc/2**20 < zc/2**10 < zc and 8*F(1, 2**20) < zc
    close(8*sin(pi/4)**2, 4.)
    print('Controls    U(1), Maxwell, conformal algebra, Ising scaling, UV')


def skein():
    # Exact unit quaternions from rational stereographic coordinates.
    def rational(i):
        x, y, z = i, i+2, i*i-2
        s = x*x+y*y+z*z
        return tuple(F(a, 1+s) for a in (1-s, 2*x, 2*y, 2*z))

    def qmul(q, p):
        a, b, c, d = q
        e, f, g, h = p
        return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)

    def inv(q):
        return (q[0], -q[1], -q[2], -q[3])

    units = [rational(i) for i in range(1, 5)]
    assert all(qmul(u, inv(u)) == (1, 0, 0, 0) for u in units)

    def value(word):
        t = (1, 0, 0, 0)
        for i in word:
            q = units[abs(i)-1]
            t = qmul(t, q if i > 0 else inv(q))
        return t

    words = [(1, -2, 3, 4), (2, 1, -4, 3), (-2, -3, 4, 1),
             (-4, 2, -3, 1), (3, 1, 2, 4), (4, 3, -2, -1)]
    # One constant plus a list of fundamental traces, counted with multiplicity.
    terms, expected = [], F(1)
    for w in words:
        q = value(w)
        expected *= 4*q[0]**2-1
        square = w+w
        p = qmul(q, q)
        reverse_word = tuple(-i for i in reversed(square))
        items = [(square, p)]
        for word, t in terms:
            items += [(word+square, qmul(t, p)), (word+reverse_word, qmul(t, inv(p)))]
        terms.extend(items)
        assert expected == 1+sum(2*t[0] for _, t in terms)
    assert max(len(w) for w, _ in terms) == 48 and len(terms) == 364
    for w, t in terms:
        assert all(sum(abs(j) == i for j in w) % 2 == 0 for i in range(1, 5))
    for w, t in terms[::29]:
        assert value(w) == t
    # DBD54-55. Recover entry comparisons without normalizing the two vectors.
    def basis(p, q):
        a, b = p[0]*p[1:], q[0]*q[1:]
        c = np.cross(a, b)
        A, B, C = a@a, a@b, c@c
        return np.column_stack([a, A*b-B*a, c]), np.array([A, A*C, C])

    count = 0
    for i in range(1, 7):
        p, q, g, r, s = [quat(j+i) for j in range(5)]
        U, d = basis(p, q)
        V, e = basis(r, s)
        O = frame(p, q).T@rot(g)@frame(r, s)
        N = U.T@rot(g)@V
        denom = np.outer(d, e)
        close(O, N/np.sqrt(denom))
        for z in np.arange(-16, 17)/16:
            sign = N**2-z*z*denom
            decided = np.where(N >= 0, (z < 0) | (sign >= 0), (z < 0) & (sign <= 0))
            assert np.array_equal(decided, O >= z)
            count += decided.size
    print('Trace signs %d exact expansion terms, %d two-sign comparisons' %
          (len(terms), count))


def relative_test():
    n = 1207
    count = 0
    for shape in (1, 3, 7):
        # Monotone endpoint profiles with different rates of decay.
        step = np.arange(2*n + 1)
        I = 17+(1+np.cos(.1*shape*step))*.03+1e4*np.exp(-shape*step/n)
        I = np.maximum.accumulate(I[::-1])[::-1]
        d = I[:-1]-I[1:]
        below(np.sum(d/I[:-1]), log(I[0]/I[-1]))
        for m, s in ((2, .2), (11, 4.), (27, 10.)):
            j = np.arange(1, n+1)
            # Largest allowed windows and times give the least permitted L.
            score = np.maximum(I[j+m]-12*s*d[j-1]-.7, 0)
            deficit = np.maximum(0, 1-(score+.7)/I[j-1])
            rhs = (1+m+12*s)*log(I[0]/I[-1])
            below(deficit.sum(), rhs)
            for eta in (.01, .1, .4):
                below(eta*np.sum(deficit > eta), rhs)
                count += 1
    print('Positions   %d relative loss and cardinality bounds' % count)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    docs()
    frames()
    skein()
    plaquettes()
    bridge()
    exact_hinge()
    heat()
    ledger()
    relative_test()
    paths()
    local_caps()
    colors()
    stress()
    physical()
    if args.lean:
        lean()
    print('DBD         offline finite audit passed')


if __name__ == '__main__':
    main()

