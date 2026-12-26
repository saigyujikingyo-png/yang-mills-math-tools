"""EC finite checks. No generated files, no original-chain samples."""
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Missing read-only Mathlib cache')
    path = HERE / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.M)
    checks = re.findall(r"'Gap208\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    checks.extend((n, '') for n in re.findall(
        r"'Gap208\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(set(names)) == len(checks) == 51
    assert sorted(names) == sorted(n for n, _ in checks)
    assert all(not ax or set(ax.split(', ')) <=
               {'propext', 'Classical.choice', 'Quot.sound'} for n, ax in checks)
    print('EC Lean declarations', len(names))



def close(a, b, tol=1.e-10):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def le(a, b, tol=3.e-9):
    assert np.all(a <= b+tol*(1+np.abs(b))), (np.max(np.asarray(a)-np.asarray(b)), a, b)


def KL(p, q):
    return (p*np.log(p/q)).sum(-1)


def odd(T, m):
    return T @ np.linalg.matrix_power(T.swapaxes(-2, -1) @ T, m-1)


def rational_rows():
    rows = strict = 0
    for seed in range(12):
        a, b = 2+seed % 3, 2+seed//4
        t = np.array([[Q(1+((i+2)*(j+5)+seed*i*i+3*seed*j) % 17)
                       for j in range(b)] for i in range(a)], dtype=object)
        p = t/t.sum()
        for J in [p, p.T]:
            u, v = J.sum(1), J.sum(0)
            K = J / np.outer(u, v)
            P = K.T @ np.diag(u) @ K @ np.diag(v)
            L = np.eye(len(v), dtype=object)
            for m in range(1, 5):
                balance = np.diag(v) @ L
                assert np.array_equal(balance, balance.T)
                for f in K:
                    r = L @ f
                    w = f/r
                    h = v @ w
                    q = w @ balance @ w
                    assert h*h <= q <= h <= 1
                    assert np.array_equal((balance @ f)*w, v*f)
                    assert (w-h) @ balance @ (w-h) == q-h*h
                    assert (w*w/f) @ balance @ f == h
                    strict += h < 1
                    rows += 1
                L = L @ P
    assert strict
    print("EC2–3 exact rows, strict", rows, strict)


def heat(rng):
    caps = groups = moments = marks = 0
    # A finite symmetric transfer with nonconstant diagonal and all weights retained.
    states = list(product(range(4), repeat=4))
    coord = np.array(states).T
    zbin = (coord % 2).T @ (2**np.arange(4))
    for r in range(20):
        W = rng.uniform(.02, 1.2, (4, 4))**2
        B = W.T @ W
        B /= np.linalg.eigvalsh(B)[-1]
        gs = (1, 2, 1+r % 2, 1+r % 3)
        paths = np.ones(len(states))
        diag = np.ones(len(states))
        Qs = np.ones((4, 4))
        cost = 1.
        for j, d in enumerate(gs):
            X = np.linalg.matrix_power(B, d)
            u = np.sqrt(np.diag(X))
            le(X, np.outer(u, u))
            paths *= X[coord[j], coord[(j+1) % 4]]
            diag *= (u[coord[j]]*u[coord[(j+1) % 4]])
            Qs[j] *= u
            Qs[(j+1) % 4] *= u
            cost *= np.trace(X)
        close(diag, np.prod([Qs[j, coord[j]] for j in range(4)], axis=0))
        trace = np.trace(np.linalg.matrix_power(B, sum(gs)))
        close(paths.sum(), trace)
        p = paths/trace
        prod = diag/diag.sum()
        C = cost/trace
        le(p, C*prod)
        caps += p.size
        # Z retains each parity. Other coordinates belong to one of s groups.
        for layout in [((0,), (1, 2, 3)), ((0, 3), (1,), (2,)), ((0,), (1,), (2,), (3,))]:
            s = len(layout)
            val = np.zeros(3)
            for z in range(16):
                mask = zbin == z
                mass = p[mask].sum()
                f = p[mask]/mass
                seg = coord[:, mask]//2
                marg = []
                for block in layout:
                    key = 2**np.arange(len(block)) @ seg[list(block)]
                    marg.append(np.bincount(key, weights=f)[key])
                den = np.prod(marg, axis=0)
                u = rng.uniform(.01, 2., len(f))**4
                v = u/u.sum()
                key0 = 2**np.arange(len(layout[0])) @ seg[list(layout[0])]
                R = v*marg[0]/np.bincount(key0, weights=v)[key0]
                val += mass*np.array([KL(f, den), f@((R/den)**(1/s)),
                                       f@((v/den)**(1/(s+1)))])
                groups += 1
            le(val, np.array([math.log(C), C**(1/s), C**(1/(s+1))]))
            moments += 3
        # EA4–8: exact marker trace, all eigenvectors and support tails.
        e, V = np.linalg.eigh(B)
        q = V[:, -1]**2
        rho = np.diag(B)/np.trace(B)
        for eps in [.01, .1, .7, 1., 2.]:
            h = (q >= eps*rho).astype(float)
            H = np.diag(h)
            A = V.T @ H @ V
            t0 = np.trace(H@B@H@np.linalg.matrix_power(B, 3))
            close(t0, e@(A*A)@(e**3))
            le((q@h)**2, t0)
            le(q@(1-h), eps)
            for l in range(4):
                le((h*V[:, l])**2 * eps*e[l], q*np.trace(B))
            marks += 1
    print("EC4–6,25 caps, conditional groups, moments, marker traces",
          caps, groups, moments, marks)


def gauge():
    # Two-dimensional Z2 only. No assertion about the dynamics of four-dimensional SU(2).
    cells = traces = 0
    def block(h, t):
        X = np.array(list(product((-1., 1.), repeat=h)))
        vertical = X[:, None, :]*X[None, :, :]
        K = sum(np.prod(1+t*vertical*a*np.roll(a, -1), axis=2)
                for a in X)/4**h
        close(K, (1+t**h*np.outer(X.prod(1), X.prod(1)))/2**h)
        return K
    for h in [2, 3, 4]:
        for t in [.23, .62, .93]:
            B = block(h, t)
            for x in [2, 3, 4, 5]:
                F = np.linalg.matrix_power(B, x)
                D = np.diag(F)
                le(F*F, np.outer(D, D))
                close(np.trace(F), np.trace(np.linalg.matrix_power(block(x, t), h)))
                close(np.trace(F), 1+t**(h*x))
                cells += F.size
                traces += 1
    print("EC4 two-axis Z2 checks, trace pairs", cells, traces)


def single(rng):
    checks = masks = order = 0
    for n in range(32):
        l, a, b = 3, 2+n % 3, 2+n % 4
        tab = rng.uniform(.03, 1.1, (l, a, b))**3
        tab /= tab.sum()
        pg, true = tab.sum(axis=(1, 2)), tab.sum(0)
        mu, nu = true.sum(1), true.sum(0)
        base = np.outer(mu, nu)
        cap = true.max()*a*b
        p = tab/pg[:, None, None]
        u, v = p.sum(2), p.sum(1)
        h = np.sqrt(u[:, :, None]*v[:, None, :])
        pa = tab.sum(2)/mu
        pb = tab.sum(1)/nu
        s = rng.uniform(.05, 1., pa.shape)
        s /= s.sum(0)
        B = p/h
        for m in [1, 2, 3, 6]:
            Rg = odd(B, m)/h
            V = (pa[:, :, None]*pb[:, None, :]/pg[:, None, None])*Rg
            rhat = V.sum(0)
            q = V/rhat
            close(q.sum(0), 1.)
            close(mu@rhat, 1.)
            close(rhat@nu, 1.)
            if m == 1:
                close(q, tab/true)
            x = Rg*s[:, :, None]/q
            close(x, rhat*(s/pa)[:, :, None]*(pg[:, None]/pb)[:, None, :])
            le(np.sum(tab*x**.25), cap**.25)
            le(np.sum(true*np.sqrt(rhat)), math.sqrt(cap))
            first = odd(true/np.sqrt(base), m)/np.sqrt(base)
            le(np.sum(true/first), 1.)
            order += np.max(np.abs(first-rhat)) > 1.e-7
            for i in range(l):
                bmask = rng.uniform(.01, 1., Rg[i].shape)
                power = np.sum(np.linalg.svd(B[i]*bmask, compute_uv=False)**(2*m))
                le(power, np.sum(p[i]*Rg[i]*bmask**(2*m)))
                masks += 1
            checks += V.size
    assert order
    print("EC7, EI44–46, RT7 cells, masks, noncommuting pairs", checks, masks, order)


def circle_basis(m):
    # Partition, gradient and Hessian from the actual 2m-edge circle.
    z = np.array(list(product(range(2), repeat=2*m)), dtype=int)
    x, y = z[:, ::2], z[:, 1::2]
    ij = np.hstack((2*x+y, 2*np.roll(x, -1, axis=1)+y))
    counts = (ij[:, :, None] == np.arange(4)).sum(1)
    a, mult = np.unique(counts, axis=0, return_counts=True)
    return a.astype(float), mult.astype(float)


BASES = {m: circle_basis(m) for m in range(1, 6)}


def dual_batch(P, m):
    # P is a batch of two-by-two positive probability tables, with counting measure.
    P = P.reshape(-1, 2, 2)
    base = P.sum(2)[:, :, None]*P.sum(1)[:, None, :]
    h = np.sqrt(base)
    target = 2*m*P.reshape(-1, 4)
    counts, multiplicity = BASES[m]
    phi = np.log(h).reshape(-1, 4)
    for _ in range(80):
        w = np.exp(phi@counts.T)*multiplicity
        grad = w@counts-target
        if np.max(np.abs(grad)) < 1.e-12:
            break
        cov = (counts.T[None]*w[:, None, :]) @ counts
        step = np.linalg.solve(cov, grad[..., None])[..., 0]
        phi -= step/np.maximum(1, np.max(np.abs(step@counts.T), axis=1, keepdims=True)/1.6)
    else:
        raise AssertionError("circle optimization failed")
    T = np.exp(phi).reshape(P.shape)
    S = odd(T, m)
    close(T*S, P)
    close(w.sum(1), 1.)
    root = T/h
    arc = S/h
    U = arc**(2*m)
    le(np.einsum('bij,bj->bi', U, P.sum(1)), 1.)
    le(np.einsum('bij,bi->bj', U, P.sum(2)), 1.)
    cost = np.sum(P*np.log(U), axis=(1, 2))
    I = np.sum(P*np.log(P/base), axis=(1, 2))
    # Include every edge of every cycle, using identical masks under rotation.
    base_phi = np.log(h).reshape(-1, 4)
    entropy = np.sum(w*((phi-base_phi)@counts.T), axis=1)
    close(cost, 2*m*I-entropy)
    le(0., cost)
    le(cost, I)
    le(cost, np.sum(P*np.log(odd(P/h, m)/h), axis=(1, 2)))
    le(cost, np.log(np.sum(np.linalg.svd(P/h, compute_uv=False)**(2*m), axis=1)))
    close(P/base/U**(1/(2*m)), root)
    return U, cost, root, arc


def dual_controls(rng):
    cases = vectors = 0
    for m in range(1, 6):
        p = rng.uniform(.04, 1., (22, 2, 2))**2
        p /= p.sum(axis=(1, 2), keepdims=True)
        U, cost, root, arc = dual_batch(p, m)
        for i in range(len(p)):
            mu, nu = p[i].sum(1), p[i].sum(0)
            base = np.outer(mu, nu)
            T = root[i]*np.sqrt(base)
            l, s, rt = np.linalg.svd(T)
            l /= np.sqrt(mu)[:, None]
            r = rt.T/np.sqrt(nu)[:, None]
            close((l*l)@(s**(2*m)), 1.)
            close((r*r)@(s**(2*m)), 1.)
            close((l*s**(2*m-1))@r.T, arc[i])
            for angle in np.arange(24)*math.pi/12:
                c = np.array([np.cos(angle), np.sin(angle)])
                le(nu@((r@(c*s**(m-1)))**(2*m)), 1.)
                vectors += 1
            if m > 1:
                k = p[i]/base
                a = (k.min()/2)**(2*m-1)*(1-(2*m-1)/2**(2*m))
                le(a, arc[i])
                le(root[i], k.max()/a)
                le(k.min()*(a/k.max())**(2*m-1), root[i])
            # Compare with a one-cell partition on the same probability base.
            C, multiplicity = BASES[m]
            logT = np.log(root[i]).ravel()
            diff = C@logT
            weight = multiplicity*np.exp(C@np.log(np.sqrt(base)).ravel())
            x = 2*m*np.sum((p[i]-base)*np.log(root[i]))
            close(x, weight@(np.expm1(diff)*diff))
            le(2*m*base.ravel()@(logT**2), weight@(diff**2))
            le(math.exp(-2*m*max(abs(logT)))*(weight@(diff**2)), x)
            cases += 1
    print("EC8–14 optimal circles and interpolation vectors", cases, vectors)


def finite_paths(rng):
    cases = testsets = pathmass = checks = report = not_norm = 0
    for n in range(1, 6):
        for run in range(3):
            g = np.array(list(product(range(2), repeat=n))).T
            y = np.array(list(product(range(2), repeat=n+1))).T
            G, N = g.shape[1], y.shape[1]
            vertices = tuple(range(n+1))
            links = tuple(range(n))
            mask = {}
            keys = {}

            def key(i):
                if i not in keys:
                    keys[i] = 2**np.arange(len(i)) @ y[list(i)]
                return keys[i]

            def marginal(t, i):
                i = tuple(i)
                if i not in mask:
                    k0 = key(i)
                    mask[i] = (k0[None, :] == k0[:, None]).astype(float)
                return t@mask[i]

            def edgevalue(batch, j):
                return batch[:, 2*y[j]+y[j+1]]

            M = rng.uniform(.18, 1.7, (n, 2, 2, 2))**1.25
            left, right = rng.uniform(.15, 1.6, (2, 2))
            d = np.array([M[j][g[j, :, None], y[j], y[j+1]] for j in links])
            truth = left[y[0]]*d.prod(0)*right[y[-1]]
            truth /= truth.sum()
            pi, p0 = truth.sum(1, keepdims=True), truth.sum(0)
            pg = truth/pi
            post = truth/p0
            z0int = left[y[0]]*right[y[-1]]*np.prod(
                [M[j].sum(0)[y[j], y[j+1]] for j in links], axis=0)
            close(z0int/z0int.sum(), p0)
            close(post, np.prod([d[j]/M[j].sum(0)[y[j], y[j+1]] for j in links], axis=0))
            mu = np.array([marginal(pg, [i]) for i in vertices])
            m0 = np.array([marginal(p0, [i]) for i in vertices])

            def kskip(i, j):
                return marginal(pg, [i, j])/mu[i]/mu[j]

            K = np.array([kskip(j, j+1) for j in links])
            K0 = np.array([marginal(p0, [j, j+1])/m0[j]/m0[j+1] for j in links])
            close(np.prod(K, axis=0)*np.prod(mu, axis=0), pg)
            close(np.prod(K0, axis=0)*np.prod(m0, axis=0), p0)
            Lam = kskip(0, n)
            L = np.log(Lam)
            I = np.sum(truth*L)
            cap = N*p0.max()
            pathmass += truth.size
            U, R, C, R0 = {}, {}, {}, {}
            for m in range(1, n+1):
                V, Qm, em, Q0 = [], [], [], []
                for j in links:
                    ids = np.eye(4)[2*y[j]+y[j+1]]
                    P = (pg@ids).reshape(G, 2, 2)
                    P0 = (p0@ids).reshape(1, 2, 2)
                    opt, cost, root, arc = dual_batch(P, m)
                    V.append(edgevalue(opt.reshape(G, 4), j))
                    em.append(pi[:, 0]@cost)
                    for p, group in [(P, Qm), (P0, Q0)]:
                        H = np.sqrt(p.sum(1)[:, None, :]*p.sum(2)[:, :, None])
                        Rj = odd(p/H, m)/H
                        group.append(edgevalue(Rj.reshape(-1, 4), j))
                        if m > 1:
                            # Closed binary expression independently of the matrix power.
                            s2 = np.sum((p/H)**2, axis=(1, 2))-1
                            close(Rj, 1+s2[:, None, None]**(m-1)*(p/H**2-1))
                U[m], R[m], C[m] = np.array(V), np.array(Qm), np.array(em)
                R0[m] = np.array(Q0)[:, 0]
                reverse = np.prod(R0[m], axis=0)
                for end in (0, n):
                    le(marginal(p0/reverse, [end]), m0[end])
                le(np.sum(p0*reverse**(1/(n+1))), cap**(1/(n+1)))
                for trial in [U[m], R[m]]:
                    for indices in combinations(links, m):
                        logratio = L-np.mean(np.log(trial[list(indices)]), axis=0)
                        le(np.sum(pg*np.exp(logratio/2), axis=1), 1.)
                        testsets += 1
            if n > 1:
                # EI45 with a different conditioned complement on each edge.
                approx = np.ones_like(post)
                for j in links:
                    gflip = np.arange(G) ^ (1 << (n-j-1))
                    V = pi*mu[j]*mu[j+1]*R[2][j]
                    local = V/(V+V[gflip])
                    close(local+local[gflip], 1.)
                    approx *= local
                not_norm += np.count_nonzero(abs(approx.sum(0)-1) > 1.e-8)
            P_wg = rng.uniform(.05, 1., (2, G, 1))
            P_wg /= P_wg.sum(0)
            P_wgy = rng.uniform(.01, 1., (2, G, N))
            P_wgy /= P_wgy.sum(0)
            for a in range(1, n+1):
                for A in combinations(vertices, a):
                    hidden = [i for i in vertices if i not in A]
                    k = len(hidden)
                    pairs = list(zip(A, A[1:]))
                    bcount = sum(v > u+1 for u, v in pairs)
                    assert bcount <= k
                    assert k+bcount == sum(j not in A or j+1 not in A for j in links)
                    pA0 = marginal(p0, A)
                    base = pA0*np.prod(m0[hidden], axis=0)
                    pG_A = marginal(truth, A)/pA0
                    iG = np.log(post/pG_A)
                    info = np.sum(truth*iG)
                    D0 = KL(p0, base)
                    le(D0, math.log(cap))
                    factors = [kskip(u, v) for u, v in pairs]
                    dsum = np.sum(np.log(mu[hidden]/m0[hidden, None]), axis=0)
                    # Check arbitrary reports for prediction and G-only reports for wall association.
                    for t, W in enumerate([P_wgy, P_wg]):
                        wt = truth[None, :, :]*W
                        wA = marginal(wt.sum(1), A)
                        p_GWA = marginal(wt, A)/wA[:, None, :]
                        iota = np.log(p_GWA/pG_A)
                        B = np.sum(wt*iota)
                        le(np.sum(wt*np.exp(iota)), 2.)
                        le(np.sum(wt*np.maximum(0., -iota)), 1/math.e)
                        if not t:
                            general = iota, wt, p_GWA
                        else:
                            yw = wt.sum(1)
                            pw = yw.sum(1, keepdims=True)
                            baseW = marginal(yw/pw, A)
                            iwalls = []
                            for i in hidden:
                                ywi = marginal(yw/pw, [i])
                                baseW *= ywi
                                iwalls.append(np.sum(yw*np.log(ywi/m0[i])))
                            gross = np.sum(yw*np.log(yw/pw/baseW))
                            Iy = np.sum(yw*np.log(yw/pw/p0))
                            Ia = np.sum(yw*np.log(wA/pw/pA0))
                            close(gross, D0+Iy-Ia-sum(iwalls))
                            le(gross, D0+B)
                            point = np.log(yw/pw/baseW)
                            residual = np.log(W*p0/yw[:, None, :])
                            singleton = sum(np.log(marginal(yw/pw, [i])/m0[i])
                                            for i in hidden)
                            close(point[:, None, :]-iota, np.log(p0/base)-residual
                                  -singleton[:, None, :])
                            le(np.sum(wt*np.exp((point[:, None, :]-iota
                                                 -math.log(cap))/(2*(k+1)))), 1.)
                        report += 1
                    iota, wt, p_GWA = general
                    s = .7*p_GWA+.3/G
                    for F in product(*[range(u, v) for u, v in pairs]):
                        H = [j for j in links if j not in F]
                        assert len(H) == k
                        derr = sum((np.log(K[j]/r) for j, r in zip(F, factors)),
                                   start=np.zeros_like(L))
                        if bcount:
                            le(np.sum(pg*np.exp(-derr/(2*bcount)), axis=1), 1.)
                        else:
                            close(derr, 0.)
                        for m in range(1, k+1):
                            best = C[m][H].sum()
                            le(k*I, best)
                            le(best-D0, info)
                            for t, trial in enumerate([R[m], U[m]]):
                                chosen = K.copy()
                                chosen[H] = trial[H]
                                returned = pg*np.prod(chosen/K, axis=0)
                                mixed = (pi*returned).sum(0)
                                q = pi*returned/mixed
                                close(q.sum(0), 1.)
                                if m == 1:
                                    close(q, post)
                                for i in vertices:
                                    le(marginal(returned, [i]), mu[i])
                                    le(marginal(mixed, [i]), m0[i])
                                Hmix = mixed/base
                                le(p0@(Hmix**(1/(k+1))), cap**(1/(k+1)))
                                total = np.sum(np.log(chosen[H]), axis=0)
                                close(np.log(q/pG_A), total+derr+dsum-np.log(Hmix))
                                le(np.sum(pg*np.exp((L-total/k)/2), axis=1), 1.)
                                # EC19 with arbitrary W and arbitrary likelihood s.
                                coeff = 4*k+2*bcount+2
                                expected = np.sum(wt*np.exp((k*L-np.log(q/s)
                                                  -iota-math.log(cap))/coeff))
                                le(expected, 1.)
                                posterior_w = wt/wt.sum(1, keepdims=True)
                                true_after_w = np.log(posterior_w/p_GWA)
                                le(np.sum(wt*np.exp((k*L-true_after_w-iota
                                    -math.log(cap))/(coeff+1))), 1.)
                                fibre = marginal((wt*true_after_w).sum(1), A)
                                le(0., fibre)
                                gain = np.sum(truth*np.log(q/pG_A))
                                le(gain, info)
                                paid = np.sum(truth*total)
                                le(best, paid)
                                if t:
                                    close(best, paid)
                                le(paid-D0, gain)
                                regret = np.sum(truth*np.log(post/q))
                                le(0., regret)
                                loss = np.sum(truth*np.log(pg/returned))
                                close(loss, KL(p0, mixed)+regret)
                                close(loss, np.sum(truth*np.log(np.prod(K[H], axis=0)))-paid)
                                e = .28
                                regularized = (1-e)*mixed+e*base
                                regq = ((1-e)*pi*returned+e*pi*base)/regularized
                                le(e, regularized/base)
                                le((1-e)*q*mixed, regq*regularized)
                                close(regq.sum(0), 1.)
                                checks += 1
                                cases += q.size
    assert not_norm
    print("EC1,15–24,28 path cells, selected tests, reports, joint tests, "
          "posterior entries, failed naive normalizers",
          pathmass, testsets, report, checks, cases, not_norm)


def single_corridor(rng):
    # The complement joins the two ends through B. Summing B makes a non-Markov law.
    tests = changed = mirrored = low_tests = single = 0
    for n in range(1, 5):
        y = np.array(list(product((0, 1), repeat=n+1))).T
        g = np.array(list(product((0, 1), repeat=n))).T
        N = y.shape[1]
        G = g.shape[1]
        masks = {}
        def codes(i):
            return 2**np.arange(len(i)) @ y[list(i)]

        def proj(p, i):
            i = tuple(i)
            if i not in masks:
                c = codes(i)
                masks[i] = (c[:, None] == c[None, :]).astype(float)
            return p@masks[i]

        def pair(p, i, j):
            return proj(p, [i, j])/proj(p, [i])/proj(p, [j])

        for run in range(6):
            M = rng.uniform(.13, 1.5, size=(n, 2, 2, 2))**1.5
            L, R = rng.uniform(.15, 1.9, size=(2, 2, 2))**1.6
            D = np.prod([M[j][g[j, :, None], y[j], y[j+1]] for j in range(n)], axis=0)
            w = D[None, :, :]*(L[:, y[0]]*R[:, y[-1]])[:, None, :]
            w /= w.sum()
            true = w.sum(0)
            pb = w.sum(axis=(1, 2))
            pg = true.sum(1)
            ph = true/pg[:, None]
            bh = w/w.sum(axis=2, keepdims=True)
            Iall = np.sum(w*np.log(w/true/pb[:, None, None]))
            Le = np.log(pair(ph, 0, n))
            unpinned = np.prod([proj(ph, [i]) for i in range(n+1)], axis=0)
            held = np.prod([proj(bh, [i]) for i in range(n+1)], axis=0)
            for j in range(n):
                unpinned *= pair(ph, j, j+1)
                held *= pair(bh, j, j+1)
            close(held, bh)
            changed += np.max(abs(unpinned-ph)) > 1.e-8
            # Two mirror copies conditioned on the same reflector data.
            if n <= 3:
                flat = w.reshape(2, -1)
                x = true.ravel()
                full = flat.T @ (flat/pb[:, None])
                pieces = []
                for i in [[0, n], [], [0], [n]]:
                    k = np.tile(codes(i), G)+np.repeat(np.arange(G), N)*2**len(i)
                    H = np.eye(k.max()+1)[k].T
                    small = H@full@H.T
                    single_side = H@x
                    joint_l = np.log(small[k[:, None], k[None, :]])
                    ref = np.log(single_side[k])
                    dc = joint_l - ref[:, None]-ref[None, :]
                    pieces.append((joint_l, dc))
                    mirrored += full.size
                both, diff = [sum(sgn*t[l] for t, sgn in zip(pieces, [1, 1, -1, -1]))
                              for l in (0, 1)]
                close(both, Le.ravel()[:, None]+Le.ravel()[None, :]+diff)
                for d in np.quantile(Le, [.1, .25, .55, .9]):
                    mask = (Le.ravel() < d).astype(float)
                    le((x@mask)**2, mask@full@mask)
                    close(mask@full@mask, np.sum((flat@mask)**2/pb))
                    low_tests += 1
                # Four projection ratios under a different outer law.
                alt = .7*true+.3*bh[0]/G
                alt_phi = alt/alt.sum(1, keepdims=True)
                projlogs = []
                for i in [[0, n], [], [0], [n]]:
                    f, q = proj(true, i), proj(alt, i)
                    logf = np.log(f/q)
                    projlogs.append(logf)
                    for v in [.05, .3, .9]:
                        tv = np.abs(true-alt).sum()/2
                        le(np.sum(true*(np.abs(logf)>v)), tv/math.tanh(v/2))
                close(Le-np.log(pair(alt_phi, 0, n)),
                      projlogs[0]+projlogs[1]-projlogs[2]-projlogs[3])
            # Each orientation of the single gap, with both orders of revelation.
            if n == 1:
                for i, j in [(0, 1), (1, 0)]:
                    outside = true.sum(0)
                    cond = np.log(ph/proj(ph, [i]))-np.log(outside/proj(outside, [i]))
                    left = np.log(proj(ph, [j])/proj(outside, [j]))
                    close(Le-np.log(pair(outside, i, j)), cond-left)
                    single += Le.size

            def dB(indices):
                return np.log(proj(bh, indices)/proj(ph, indices))

            du = [dB([i]) for i in range(n+1)]
            K = [pair(ph, j, j+1) for j in range(n)]
            KB = [pair(bh, j, j+1) for j in range(n)]
            for i in range(n+1):
                le(np.sum(w*du[i]), Iall)
                for j in range(i+1, n+1):
                    close(np.log(pair(bh, i, j)/pair(ph, i, j)), dB([i, j])-du[i]-du[j])
                    le(np.sum(w*dB([i, j])), Iall)
            for m in range(1, n+1):
                costs, tilt, powers = [], [], []
                for j in range(n):
                    idx = 2*y[j]+y[j+1]
                    H = np.eye(4)[idx]
                    P = (ph@H).reshape(G, 2, 2)
                    U, cost, T, arc = dual_batch(P, m)
                    costs.append(pg@cost)
                    powers.append(U.reshape(G, 4)[:, idx])
                    trial = T.reshape(G, 4)[:, idx]
                    trialB = trial*np.exp(-(du[j]+du[j+1])/2)
                    resid = dB([j, j+1])-(du[j]+du[j+1])/2
                    close(np.log(KB[j]/trialB), np.log(K[j]/trial)+resid)
                    # Exact isometric change for each fixed B and candidate G.
                    close(trialB*np.sqrt(proj(bh, [j])*proj(bh, [j+1])),
                          np.broadcast_to(trial*np.sqrt(proj(ph, [j])*proj(ph, [j+1])),
                                          trialB.shape))
                    tilt.append(np.log(KB[j]/trialB))
                for a in range(1, n+1):
                    k = n+1-a
                    if k < m:
                        continue
                    for A in combinations(range(n+1), a):
                        pairs = list(zip(A, A[1:]))
                        for F in product(*[range(u, v) for u, v in pairs]):
                            active = [j for j in range(n) if j not in F]
                            lhs = (sum(np.log(K[j]) for j in F)
                                   -np.log(proj(ph, A)/np.prod([proj(ph, [i]) for i in A], axis=0)))
                            rhs = (sum(np.log(KB[j]/pair(bh, u, v)) for j, (u, v) in zip(F, pairs))
                                   +sum(np.log(K[j]/KB[j]) for j in F)+dB(A)-sum(du[i] for i in A))
                            close(np.broadcast_to(lhs, rhs.shape), rhs)
                            le(k*np.sum(true*Le)-k*(2*m+1)*Iall, sum(costs[j] for j in active))
                            expense = (2*m/k)*sum(tilt[j] for j in active)
                            le((bh*np.exp((np.log(pair(bh, 0, n))-expense)/2)).sum(2), 1.)
                            # Unpinned predictions use no B. Test the full EC40 exponent.
                            V = np.prod([proj(ph, [i]) for i in range(n+1)], axis=0)
                            for j in range(n):
                                V *= K[j] if j in F else powers[j]
                            normalized = true.sum(1, keepdims=True)*V
                            normalized /= normalized.sum(0)
                            short = proj(true, A)/proj(true.sum(0), A)
                            cap = math.log(N*true.sum(0).max())
                            capB = math.log(np.max(w/true/pb[:, None, None]))
                            b = sum(v > u+1 for u, v in pairs)
                            c1 = (2*m+1)*k+2*a-1
                            c2 = 8*(m+1)*k+2*b+8*a-2
                            assert c1 == k+2*m*k+len(F)+a
                            assert c2 == 4*k+2*b+2+4*k+8*m*k+5*len(F)+1+3*a
                            le(np.sum(true*np.exp((k*Le-np.log(normalized/short)
                                                   -cap-c1*capB)/c2)), 1.)
                            tests += 1
    assert changed >= 15
    print("EC25–27,31–38,40 mirror cells, low events, one-gap entries, "
          "non-Markov returns and anchor tests", mirrored, low_tests, single, changed, tests)


def shoulder(rng):
    count = 0
    for _ in range(96):
        P, Qm, R = rng.uniform(.05, 1., size=(3, 2, 2))**3
        law = P[:, :, None, None]*Qm[None, :, :, None]*R[None, None, :, :]
        law /= law.sum()
        def prob(indices):
            return law.sum(axis=tuple(i for i in range(4) if i not in indices), keepdims=True)
        def info(i, j, c):
            return np.log(prob([i,j]+c)*prob(c)/prob([i]+c)/prob([j]+c))
        close(info(1,2,[])-info(1,2,[0,3]), info(0,2,[])+info(3,1,[0]))
        count += law.size
    print("EC39 chain entries", count)


def negative_controls():
    n = n2 = 0
    for m in (2, 3, 4, 7):
        for coef in [Q(1, 2), Q(3, 4), Q(9, 10)]:
            pair = (coef, -coef/2)
            prob = Q(1, 3), Q(2, 3)
            assert sum(r*w for r, w in zip(pair, prob)) == 0
            e = sum(r**(2*m-1)*w for r, w in zip(pair, prob))
            assert e == coef**(2*m-1)*(1-Q(1, 2)**(2*m-2))/3 > 0
            for r in pair:
                rw = float(r**(2*m-1))
                avg = sum(float((1+z*r)/2)*math.log1p(z*rw) for z in [1, -1])
                assert avg > 0
            for d in [1, 2, 3, 5, 7]:
                vals = [math.prod(1+z*e for z in y)
                        for y in product((-1, 1), repeat=d)]
                assert sum(vals) == len(vals)
                close(np.mean([math.log(float(x)) for x in vals]),
                      d*math.log1p(-float(e)**2)/2)
                n += 1
    for size in [3, 7, 16, 128, 65536]:
        for length in range(1, 10):
            e = size**-2
            def entropy(s):
                r = (1-e)**s
                a, b = r+(1-r)/size, (1-r)/size
                return -a*math.log(a)-(size-1)*b*math.log(b)
            pen = length*(-e*math.log(e)-(1-e)*math.log1p(-e)+e*math.log(size))
            for count in range(1, length+1):
                k = length+1-count
                for A in combinations(range(length+1), count):
                    cond = length*entropy(1)-sum(entropy(v-u) for u, v in zip(A, A[1:]))
                    le(0., cond)
                    le(cond, pen)
                    le(k*(math.log(size)-entropy(length)), k*math.log(size)-cond)
                    n2 += 1
    print("EC29 responses, EC30 positive cyclic examples", n, n2)


def physical():
    rotor = []
    for j in range(3, 10):
        M = 2**j
        w = np.exp(-(np.arange(-4*M, 4*M+1)/M)**2)
        rotor.append(w.sum()**2/np.sum(w*w))
    assert all(y > x for x, y in zip(rotor, rotor[1:]))
    Y = 8.
    for a in [1/16, 1/64, 1/256]:
        E = lambda x: 2*math.asinh(math.sin(math.pi*a/x))/a
        assert abs(Y*E(Y)-2*math.pi) < 2.e-3
        vals = np.array([Y*E(Y*2**j) for j in range(10)])
        assert np.all(np.diff(vals) < 0) and vals[-1] < .013
        close(3*2*vals[0], np.tile(vals[0], 6).sum())
    for j in range(12):
        assert 1/(Y*2**(j+1)) < 1/(Y*2**j)
    print("shape controls", len(rotor), 30, 12)


def main():
    assert not (set(sys.argv[1:])-{'--lean'})
    paper = (HERE/'README.md').read_text()
    tags = re.findall(r'\\tag\{EC(\d+[a-z]?)\}', paper)
    assert tags == [str(i) for i in range(1, 24)]+['23a']+[str(i) for i in range(24, 41)], tags
    links = re.findall(r'\]\(([^)]+)\)', paper)
    assert all((HERE/f).is_file() for f in links)
    assert '../physical-price208/INPUT.md' in links
    assert '../physical-gap208/README.md' in (HERE.parent/'physical-price208'/'INPUT.md').read_text()
    assert all(x not in (HERE/'Audit.lean').read_text() for x in ['sorry', 'admit', 'axiom '])
    print("EC equations and links", len(tags), len(links))
    rng = np.random.default_rng(208080)
    rational_rows()
    heat(rng)
    gauge()
    single(rng)
    dual_controls(rng)
    finite_paths(rng)
    single_corridor(rng)
    shoulder(rng)
    negative_controls()
    physical()
    if '--lean' in sys.argv:
        lean()


if __name__ == '__main__':
    main()
