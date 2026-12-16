"""GM finite checks. No external data, random sampling or writes."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import itertools
import math
from collections import Counter
import numpy as np
from scipy.linalg import expm
from scipy.special import xlogy

stats = Counter()
tol = 5e-10


def equal(x, y):
    assert np.max(np.abs(np.asarray(x)-np.asarray(y))) < tol, (x, y)


def le(x, y):
    assert np.max(np.asarray(x)-np.asarray(y)) < tol, (x, y)


def kl(x, y):
    i = x > 0
    assert np.all(y[i] > 0)
    return np.sum(x[i]*np.log(x[i]/y[i]))


def binary(t):
    return -xlogy(t, t)-xlogy(1-t, 1-t)


def vec(x):
    return x/x.sum()


def poly():
    # Direct Taylor recursion, including the vanishing argument.
    for a, v, X in itertools.product((.01, 1., 8., 25.), (1, 11, 113), (9, 733)):
        d = math.ceil((2*a+math.log(2*X*v))/math.log(2))
        y = np.linspace(0., 2*a, v*7).reshape(7, v)
        y[0] = 2*a
        L = np.ones_like(y)
        for k in range(d, 0, -1):
            L = 1+L*y/k
        rel = np.prod(L*np.exp(-y), axis=1)
        le(1-1/(2*X), rel)
        le(rel, 1)
        stats["GM4 Taylor"] += 1


def heat(q, ids, mask):
    outside = (ids[:, None] ^ ids[None, :]) & ~mask
    joint = q[None, :]*(outside == 0)
    return joint/joint.sum(axis=1, keepdims=True)


def energy(q, K, f):
    return np.dot(q*f, f-K@f)


def psd(q, K):
    A = q[:, None]*K
    equal(A, A.T)
    le(0, np.linalg.eigvalsh(A)[0])


def wire(q, mask, labels, mus, nus, bits):
    K = heat(q, bits, mask)
    ej = np.array([energy(q, K, np.sqrt(m/q)) for m in mus])
    for j, m in enumerate(mus):
        aff2 = 0.
        for z in np.unique(bits & ~mask):
            here = bits & ~mask == z
            if m[here].sum() > 0:
                aff2 += np.sqrt(m[here]*vec(q[here])).sum()**2
        equal(ej[j], 1-aff2)
        le(m@K@(labels != j), ej[j])
    for group in (mus, nus):
        cap = max(np.max(g[g > 0]/m[g > 0]) for g, m in zip(group, mus))
        cond_entropy = 0.
        for z in np.unique(bits & ~mask):
            post = group[:, bits & ~mask == z].sum(axis=1)
            if post.sum() > 0:
                cond_entropy -= np.dot(post, np.log(np.maximum(vec(post), 1.e-200)))/len(group)
        fail = np.mean([g@K@(labels != j) for j, g in enumerate(group)])
        le(fail, cap*ej.mean())
        u = min(1-1/len(group), cap*ej.mean())
        le(cond_entropy, binary(u)+u*np.log(len(group)-1))
    stats["GM9-10 conditionals"] += 1
    return ej


def chain(q, f, rates):
    # All clocks use actual state changes. Dummy proposals drop out.
    J = rates.copy()
    np.fill_diagonal(J, 0)
    B = f > 0
    A = np.zeros_like(J)
    A[B] = np.minimum(1, (f[None, :]/f[B, None])**2)
    R = A*J
    gen = J-np.diag(J.sum(axis=1))
    ctl = R-np.diag(R.sum(axis=1))
    mu = q*f*f
    equal(mu@ctl, 0)
    equal(mu[:, None]*R, R.T*mu)
    E = -np.dot(q*f, gen@f)
    d = ((1-A+xlogy(A, A))*J).sum(axis=1)
    le(mu@d, 2*E)
    # Direct rate KL expanded by destinations.
    direct = J.sum(axis=1)-R.sum(axis=1)
    for x in np.nonzero(B)[0]:
        ix = R[x] > 0
        direct[x] += (R[x, ix]*np.log(R[x, ix]/J[x, ix])).sum()
    equal(d, direct)
    stats["GM12 rates"] += 1
    return gen, ctl, d, E


def reverse_check(mu, T, G):
    # For multiple cutoffs calculate the law of the first bad posterior
    # by dynamic programming over paths. Compare to the bound GM13.
    m = G.astype(float)
    ys = [m]
    for i in range(12):
        m = T@m
        ys.append(m)
    a = mu@G
    for gamma in (a/8, a/2, .25, .66):
        alive = mu*G
        bad = 0.
        for j in range(1, len(ys)):
            alive = alive@T
            hit = ys[j] < gamma
            bad += alive[hit].sum()
            alive[hit] = 0
        le(bad, gamma)
        le(mu[G & (np.min(ys[::2], axis=0) < gamma/2)].sum(), 2*gamma)
        stats["GM13 reverse"] += 1


def symmetric_scaling(q, K, nu):
    # Solve the two-marginal problem by Newton on log diagonal weights.
    G = nu > 0
    joint = q[G, None]*K[np.ix_(G, G)]
    target = nu[G]
    assert np.min(np.diag(joint)) > 0
    logv = np.log(target/joint.sum(axis=1))/2
    for _ in range(80):
        v = np.exp(logv)
        gamma = v[:, None]*joint*v
        rows = gamma.sum(axis=1)
        if np.max(np.abs(rows-target)) < 1.e-13:
            break
        step = np.linalg.solve(gamma+np.diag(rows), rows-target)
        logv -= step/max(1., np.max(abs(step)))
    equal(gamma.sum(axis=0), target)
    equal(gamma.sum(axis=1), target)
    D = kl(gamma, target[:, None]*K[np.ix_(G, G)])
    opt = np.dot(target, np.log(v/(K[np.ix_(G, G)]@v)))
    equal(D, opt)
    stats["GM23 stationary bridges"] += 1
    return D


def variational(q, mu, nu, K, D0):
    G = nu > 0
    f = np.sqrt(mu/q)
    psd(q, K)
    b = .96*np.min(mu[G]/nu[G])
    upper = (D0+2*binary(b))/b-kl(nu, mu)
    D = symmetric_scaling(q, K, nu)
    le(D, upper)
    for t in (-7., 0., 3.):
        h = G*np.exp(t*np.sin(np.arange(len(q))+t))
        Kh = K@h
        lhs = nu[G]@np.log(h[G]/Kh[G])
        le(lhs, D)
        v = np.zeros(len(q))
        v[G] = np.sqrt((nu[G]/mu[G])*(h[G]/Kh[G]))
        r = (f*v*q)@K@(f*v)
        le(r, 1)
        delta = (1-b)/b
        le(2*mu@np.log(v+delta), D0+np.log((f*(v+delta)*q)@K@(f*(v+delta))))
        le(2*b*(nu[G]@np.log(v[G])), D0+2*binary(b))
        equal(2*nu[G]@np.log(v[G]), lhs+kl(nu, mu))
        stats["GM19-20 test functions"] += 1
    return upper


def continuous(q, mu, nu, rates):
    f = np.sqrt(mu/q)
    B, G = mu > 0, nu > 0
    N = len(q)
    a = mu[G].sum()
    gen, ctl, d, E = chain(q, f, rates)
    aug = np.zeros((N+1, N+1))
    aug[:-1, :-1], aug[:-1, -1] = ctl, d
    reverse_check(mu, expm(.37*ctl), G)
    seg = []
    avgcost, ret = [], []
    for t in (.0125, .025, .05, .2, .4, .8, 1.6, 3.2, 6.4):
        U = expm(t*aug)
        T, C = U[:-1, :-1], U[:-1, -1]
        K = np.zeros_like(gen)
        K[np.ix_(B, B)] = expm(t*gen[np.ix_(B, B)])
        equal(mu@C, t*(mu@d))
        equal(mu@T, mu)
        psd(q, K)
        psd(mu, T)
        for i in np.where(B)[0]:
            le(kl(T[i], K[i]), C[i])
        # Forward and reverse have a common conditional path between
        # the same endpoints. Only endpoint densities enter the minimum.
        inside = np.ix_(G, G)
        joint = nu[G, None]*K[inside]
        w = np.sqrt(nu/q)
        aff = (q*w)@K@w
        equal(aff, np.sqrt(joint*joint.T).sum())
        le(aff**2, np.minimum(joint, joint.T).sum()*np.maximum(joint, joint.T).sum())
        H = -gen[np.ix_(B, B)]*np.sqrt(q[B, None]/q[None, B])
        val, basis = np.linalg.eigh(H)
        overlap = np.sqrt(nu*mu).sum()
        limit = 4*E/overlap**2
        weight = np.sum((basis[:, val <= limit+1.e-12].T@np.sqrt(nu[B]))**2)
        le(overlap**2/4, weight)
        le(weight*np.exp(-t*limit), aff)
        stats["GM17 forward-reverse overlap"] += 1
        avgcost.append(C/t)
        ret.append(T@G)
        if t in (.025, .4, 1.6):
            seg.append((K, variational(q, mu, nu, K, 2*t*E)))
        for i in np.where(G)[0]:
            if T[i]@G >= a/16 and C[i] <= 8*E*t/a:
                le(np.log(a/16)-1-128*E*t/a**2, np.log(K[i]@G))
        stats["GM12-17 killed kernels"] += 1
    peak = np.max(avgcost, axis=0)
    for cut in np.unique(peak[B]):
        le(cut*mu[peak >= cut].sum(), mu@d)
    good = G & (peak <= 8*E/a) & (np.min(ret, axis=0) >= a/16)
    le(a/2, mu[good].sum())
    return seg


def discrete(q, mu, nu, mats):
    n = len(q)
    I = np.eye(n)
    B, G = mu > 0, nu > 0
    f, A = np.sqrt(mu/q), np.zeros_like(I)
    A[B] = np.minimum(1, (f[None, :]/f[B, None])**2)
    keep = np.diag(B.astype(float))
    F, Ft, R, Rt = keep.copy(), keep.copy(), I, I
    P, Pt = keep.copy(), keep.copy()
    W = 0.
    for K in mats:
        W += energy(q, K, f)
        lazy = (I+K)/2
        cost = np.sum(mu[:, None]*K*(xlogy(A/2, A)+xlogy(1-A/2, 2-A)))
        le(cost, 4*energy(q, K, f))
        L = .5*A*K
        L += np.diag(1-L.sum(axis=1))
        equal(mu@L, mu)
        F, Ft = F@lazy@keep, keep@lazy@Ft
        R, Rt = R@L, L@Rt
        P, Pt = P@K@keep, keep@K@Pt
    K = F@Ft
    law = R@Rt
    equal(mu@law, mu)
    le(kl(mu[:, None]*law, mu[:, None]*K), 8*W)
    seg = (K, variational(q, mu, nu, K, 8*W))
    le(q@(f-P@f)**2, 4*W)
    le(1-(q*f)@P@f, 2*W)
    paired = (q*f*G)@P@Pt@(f*G)
    le(max(0, mu@G-2*np.sqrt(W))**2, paired)
    le(paired, (mu*G)@P@Pt@G)
    # Non-palindromic path with two checkpoints and hard killing.
    R = P@np.diag(G.astype(float))@mats[0]@np.diag(G.astype(float))
    Rev = np.diag(G.astype(float))@mats[0]@np.diag(G.astype(float))@Pt
    le(2-mu@R.sum(axis=1)-mu@Rev.sum(axis=1),
       4*(W+energy(q, mats[0], f)+2*(1-mu@G)))
    stats["GM18,24-27 scans"] += 1
    return seg


def main_ring():
    for n, beta in itertools.product((4, 5, 6), (.13, .58)):
        ids = np.arange(2**n)
        bits = ((ids[:, None] >> np.arange(n)) & 1)
        spin = 2*bits-1
        q = vec(np.exp(beta*np.sum(spin*np.roll(spin, 1, axis=1), axis=1)
                       + .17*spin[:, 0]))
        p = vec(q*np.exp(.3*spin[:, 1]+.24*np.prod(spin, axis=1)))
        label = np.where(bits.sum(axis=1) < n//2, 0,
                         np.where(bits.sum(axis=1) == n//2, 1, 2))
        mus, nus = [], []
        for j in range(3):
            b = label == j
            g = b & ((ids+2*j) % 3 != 1)
            mus.append(vec(q*b*np.exp(.27*np.cos(1.7*ids+j))))
            nus.append(vec(p*g))
        mus, nus = np.array(mus), np.array(nus)
        masks = [1 << i for i in range(n)]
        masks += [5, 3, 7, (1 << n)-1]
        ej = [wire(q, m, label, mus, nus, ids) for m in masks]
        le(ej[n], ej[0]+ej[2])
        K = [heat(q, ids, m) for m in masks]
        equal(K[0]@K[2], K[n])
        assert np.max(abs(K[0]@K[1]-K[1]@K[0])) > .01
        # A common positive resolvent, then compare every retained subset.
        U = (label[:, None] == np.arange(3))*np.sqrt(p/q)[:, None]
        C = np.eye(len(q))
        Y = np.linalg.solve(C+.18*(2*C-K[0]-K[n+1]), U)
        le(0., Y)
        le(q@(Y.sum(axis=1)**2), 1.)
        overlap = (q[:, None]*U*Y).sum()
        theta, expected = overlap/4, 0.
        for mask in itertools.product((0, 1), repeat=3):
            kept = Y*np.array(mask)
            b = np.column_stack([np.maximum(0., kept[:, i]-np.max(
                np.delete(kept, i, axis=1), axis=1)) for i in range(3)])
            assert np.max((b > 0).sum(axis=1)) <= 1
            expected += theta**sum(mask)*(1-theta)**(3-sum(mask))*(q[:, None]*U*b).sum()
            for P in K:
                le((q[:, None]*b*(b-P@b)).sum(),
                   2*(q[:, None]*Y*(Y-P@Y)).sum())
                stats["GM6-7 positive selection"] += 1
        le(theta*overlap-theta**2, expected)
        # Environment-dependent rate, constant on the redrawn fibre.
        rates = sum((.1+.07*i+.1*bits[:, (i+1) % n, None])*K[i] for i in range(n))
        equal(q[:, None]*rates, rates.T*q)
        for m, u in zip(mus, nus):
            seg = continuous(q, m, u, rates)
            for seq in ((0, 2, 1), (1, n+1, n, 0), (n, 2, 1, n+2)):
                seg.append(discrete(q, m, u, [K[i] for i in seq]))
            G = u > 0
            h = G.astype(float)
            budget = 0.
            for kernel, c in reversed(seg):
                h = G*(kernel@h)
                budget += c
                le(-u[G]@np.log(h[G]), budget)
                le(-np.log(u@h), budget)
                stats["GM21 mixed checkpoints"] += 1


def plaquettes():
    # Recover the 4-valent vertex from each pair of transverse plaquettes.
    L = 6
    def offset(x, i, s):
        y = list(x)
        y[i] = (y[i]+s) % L
        return tuple(y)
    def square(x, i, j, a, b):
        if a < 0:
            x = offset(x, i, -1)
        if b < 0:
            x = offset(x, j, -1)
        return {(x, i), (x, j), (offset(x, i, 1), j), (offset(x, j, 1), i)}
    seen = set()
    for x in itertools.product(range(L), repeat=4):
        for i in (1, 2, 3):
            j, k = sorted({1, 2, 3}-{i})
            for a, b, c, d in itertools.product((-1, 1), repeat=4):
                edges = frozenset(square(x, 0, i, a, b) | square(x, j, k, c, d))
                assert len(edges) == 8 and edges not in seen
                seen.add(edges)
                counts = Counter(z for y, e in edges for z in (y, offset(y, e, 1)))
                assert counts[x] == 4 and sorted(counts.values()) == [2]*6+[4]
    stats["GM28 distinct trace pairs"] = len(seen)


def stress():
    # Exact finite Potts weights in a 2 x 3 graph, open sides.
    links = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
    for m, J in itertools.product((2, 3, 4), (2., 5., 9.)):
        X = np.array(list(itertools.product(range(m), repeat=6)))
        wt = np.exp(-J*sum((X[:, i] != X[:, j]).astype(int) for i, j in links))
        le(wt.sum()/m, (1+(m-1)*np.exp(-J))**5)
        q = vec(wt)
        defect = q[X.min(axis=1) != X.max(axis=1)].sum()
        for i in range(m):
            for l in (1, 2, 4):
                rest = (X[:, l:] == i).all(axis=1)
                leak = 1-1/wt[rest].sum()
                le(leak, defect*wt.sum())
                stats["GM31 Potts"] += 1
    # A forced non-lazy redraw can erase a singularly rare set at O(1) energy.
    for k in (13, 30, 71):
        delta = np.exp(-k)
        E = 1-delta
        assert -np.log(delta) > 8*E
        assert -np.log((1+delta)/2) <= 4*E
        stats["nonlazy stress"] += 1


def small_budget():
    # Direct row propagation with p != q. The upper bound is non-vacuous.
    ids = np.arange(128)
    bits = (ids[:, None] >> np.arange(7)) & 1
    spins = 2*bits-1
    for beta in (3., 3.5, 4.):
        q = vec(np.exp(beta*np.sum(spins*np.roll(spins, 1, axis=1), axis=1)))
        p = vec(q*np.exp(.3*spins[:, 1]*spins[:, 4]+.2*spins[:, 2]))
        seq = [heat(q, ids, mask) for mask in (8, 9, 16, 32, 65, 3, 2)]
        for k in (1, 4, 16):
            fail, cost, miss = 0., 0., 0.
            for j in (0, 1):
                start = p*((bits.sum(axis=1) > 3) == j)
                alive = start*(bits[:, 0] == j)
                B = (bits == j).all(axis=1)
                b = np.sqrt(start/q)*B
                miss += start[~B].sum()
                alive *= B
                for step, K in enumerate(seq*k):
                    cost += energy(q, K, b)
                    alive = (alive@K)*B*(bits[:, step % 7] == j)
                fail += start.sum()-alive.sum()
            upper = 2*miss+8*cost
            le(fail, upper)
            assert 0 < fail < upper < .05
            stats["GM27 small-budget runs"] += 1


def low_sphere(Y):
    # Restrictions to S^3. Omit one diagonal by the sphere relation.
    return np.column_stack([np.ones(len(Y)), Y] +
                           [Y[:, i]*Y[:, j] for i in range(4)
                            for j in range(i, 4) if i+j != 6])


def at_center(z, a):
    # Conditional degree-2 moments. The six transverse points have
    # the exact first two moments of the uniform measure on S^2.
    n = 60
    t = np.arange(1, n+1)*np.pi/(n+1)
    x = np.cos(t)
    w = vec(np.sin(t)**2*np.exp(a*x))
    e = np.array([1., 0., 0., 0.])
    d = z-e
    U = np.eye(4)-2*np.outer(d, d)/(d@d)
    equal(U@e, z)
    moments = np.zeros(14)
    for y in np.row_stack((np.eye(3), -np.eye(3))):
        X = np.column_stack((x, np.sin(t)[:, None]*y))@U.T
        moments += (w@low_sphere(X))/6
    return moments


def recovery():
    ids = np.arange(1, 45, dtype=float)
    centers = np.column_stack((np.cos(.8*ids), np.sin(.47*ids),
                               np.cos(.21*ids), np.sin(1.17*ids)))
    centers /= np.linalg.norm(centers, axis=1)[:, None]
    features = low_sphere(centers)
    assert np.linalg.matrix_rank(features[:30]) == 14
    for a in (.9, 2., 5., 11.):
        conditional = np.array([at_center(z, a) for z in centers])
        T = np.linalg.lstsq(features[:30], conditional[:30], rcond=None)[0]
        equal(features[30:]@T, conditional[30:])
        assert np.linalg.eigvals(T).real.min() > 0.
        for s in (.27, .71, 1.47):
            # Test on a correlated two-centre joint distribution.
            J = np.exp(s*centers@centers.T+np.sin(ids)[:, None])
            J /= J.sum()
            pair = conditional.T@J@conditional
            inv = np.linalg.inv(T)
            equal(inv.T@pair@inv, features.T@J@features)
            stats["GM33 moment inversion"] += 1


def white(F, p):
    M = np.sqrt(p[:, None])*(F-p@F)
    u, s, _ = np.linalg.svd(M, full_matrices=False)
    u = u[:, s > s[0]*1.e-12]
    equal(u.T@np.sqrt(p), 0.)
    return u


def canonical():
    # Finite wall analogue with a latent centre and a q refresh that
    # changes the terminal marginal. Positivity of the Taylor denominator
    # is used at both ends; the covariance metrics differ.
    n = 47
    t = np.arange(1, n+1)*np.pi/(n+1)
    x = np.cos(t)
    h = vec(np.sin(t)**2)
    for a in (.8, 2., 4.):
        y = a*(1+x[:, None]*np.array([-1., 1.]))
        exact = np.exp(y)*h[:, None]
        exact /= exact.sum(axis=0)
        weights = np.array([.46, .54])
        pair0 = (exact*weights)@exact.T
        d = math.ceil((2*a+math.log(84))/math.log(2))
        P = np.ones_like(y)
        for k in range(d, 0, -1):
            P = 1+y*P/k
        P *= weights
        base = P.sum(axis=1)
        R = P/base[:, None]
        F = np.cos(t[:, None]*np.arange(d+1))/base[:, None]
        equal(F@np.linalg.lstsq(F, R, rcond=None)[0], R)
        p = pair0.sum(axis=1)
        q = vec(h*np.exp(.8*x))
        U = white(F, p)
        for s in (0., .08, .64, 1.6):
            J = np.exp(-s)*pair0+(1-np.exp(-s))*np.outer(p, q)
            end = J.sum(axis=0)
            V = white(F, end)
            K = J/np.sqrt(p[:, None]*end[None, :])
            C = U.T@K@V
            sig = np.linalg.svd(C, compute_uv=False)
            le(sig[0], 1)
            assert sig[0] > 1.e-4 and sig[1] < tol
            # Compare whitened form with an independently computed
            # covariance quotient for the one shared latent direction.
            b = (exact[:, 1]-exact[:, 0])@F
            def inv_var(law):
                A = F-law@F
                return b@np.linalg.pinv((A.T*law)@A)@b
            value = np.exp(-s)*np.prod(weights)*np.sqrt(inv_var(p)*inv_var(end))
            equal(value, sig[0])
            if s > 0:
                wrong = np.exp(-s)*np.prod(weights)*inv_var(p)
                assert abs(value-wrong) > 1.e-6
            tau = np.trace(R.T@J@R)
            projected = np.row_stack((np.sqrt(end), V.T))@(K.T@(np.sqrt(p[:, None])*R))
            le(tau**2, (projected**2).sum())
            for beta in (.001, .22, .47):
                le((projected**2).sum(), beta**2+max(p@R)*(1+(sig >= beta).sum()))
            le((p@(R**2).sum(axis=1))-(projected**2).sum(),
               (J*((R[:, None, :]-R[None, :, :])**2).sum(axis=-1)).sum())
            stats["GM35-40 wall matrices"] += 1


def polynomial_smoothing():
    # Independent angular quadrature for the spherical kernel in GM42.
    # The remaining S^2 coordinate is uniform on [-1,1].
    theta = np.pi*np.arange(1, 321)/321
    x = np.cos(theta)
    r = 1-x
    h = vec(np.sin(theta)**2)
    y = np.cos(np.pi*np.arange(1, 81)/81)
    for a, V, k in itertools.product((.2, 1., 2.5), (2, 53), (2, 6)):
        A = a+a*a
        m = math.ceil(2*A)
        n = math.ceil(3*(1+a)*(V*k)**.25)
        raw = ((1+x)/2)**m*(np.sin(n*theta/2)/np.sin(theta/2))**6
        J = vec(h*raw)
        bound = J@(r*np.exp(A*r))
        le(n*n*bound, 20.)
        t = a*np.sin(theta)[None, :]*np.sqrt(1-y[:, None]**2)
        ell = (np.exp(-a*np.outer(y, r))*np.sinh(t)/t)@J
        source = vec((1-y*y)*np.exp(a*y))
        equal(source@ell, 1.)
        le(np.max(abs(ell-1)), A*bound)
        le(V*np.log(source@(ell**k))/k, k*V*(A*bound)**2/2)
        stats["GM42-45 smoothing"] += 1


def hidden_clock():
    # A finite analogue of GM46-48, with distinct visible and hidden
    # coordinates at each site. This is not a simulation of plaquettes.
    ids = np.arange(64)
    X = 2*((ids[:, None] >> np.arange(6)) & 1)-1
    visible, colors = X[:, :3], X[:, 3:]
    for a in (0., .005, .12):
        q = vec(np.exp(2.2*(colors*np.roll(colors, 1, axis=1)).sum(axis=1)+
                       a*(visible*colors).sum(axis=1)))
        K = [heat(q, ids, (1 << i)+(1 << (3+i))) for i in range(3)]
        gen = sum(K)-3*np.eye(64)
        for t in (.01, .2, 1., 7., 40.):
            P = expm(t*gen)
            vis = visible.T@(q[:, None]*(P@visible))
            hid = colors.T@(q[:, None]*(P@colors))
            off = ~np.eye(3, dtype=bool)
            equal(vis[off], np.tanh(a)**2*hid[off])
            assert np.min(hid) > .92
            le(abs(vis[off]), np.tanh(a)**2)
            late = expm((t+1.)*gen)
            cross = visible.T@(q[:, None]*(late@visible))
            le(cross**2, np.outer(np.diag(vis), np.diag(vis)))
            stats["GM46-48 hidden-clock analogue"] += 1


if __name__ == "__main__":
    poly()
    main_ring()
    plaquettes()
    stress()
    small_budget()
    recovery()
    canonical()
    polynomial_smoothing()
    hidden_clock()
    for name, count in stats.items():
        print(f"{name}  {count}")
