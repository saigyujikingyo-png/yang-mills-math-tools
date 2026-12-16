"""Small deterministic checks for the OV lemmas. No field samples or file I/O."""
from itertools import product
from math import log
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def near(x, y, tol=2e-10):
    assert np.allclose(x, y, atol=tol, rtol=tol), np.max(np.abs(x-y))


def psd(x):
    near(x, x.T)
    low = np.linalg.eigvalsh(x)[0]
    assert low > -2e-9, low


def norm(x):
    return x/x.sum()


def kl(x, y):
    return np.sum(x * np.log(x/y))


def states(n):
    return np.array(list(product(range(2), repeat=n)), dtype=int)


def bins(a, cols):
    return a[:, cols] @ (1 << np.arange(len(cols)-1, -1, -1))


def marginal(a, w, cols):
    return np.bincount(bins(a, cols), weights=w, minlength=2**len(cols))


def bridges():
    # Reversible Markov form with unequal stationary masses.
    T = np.array([[2/3, 1/3], [2/9, 7/9]])
    pi = np.array([2/5, 3/5])
    near(T.T@pi, pi)
    t, ell, h, R = 8, 2, 4, 12

    def partition(n):
        return log(np.trace(np.linalg.matrix_power(T, n)))

    def circle(a):
        return norm(np.prod(T[a, np.roll(a, -1, axis=1)], axis=1))

    a, b, ring = states(t), states(R//2+1), states(R)
    p, ref = circle(a), circle(ring)
    for theta in (.21, -.48, .69):
        even = a[:, ::2]
        z = even.sum(axis=1) + (even*np.roll(even, 2, axis=1)).sum(axis=1)
        law = norm(p * np.exp(theta*z))
        near(law, law[bins(a, np.roll(np.arange(t), ell))])
        near(law, law[bins(a, (-np.arange(t)) % t)])
        assert np.max(abs(law-law[bins(a, np.roll(np.arange(t), 1))])) > 1e-4
        xi = marginal(a, law, [0])

        def cost(n):
            arcs = states(n+1)
            base = xi[arcs[:, 0]]*np.prod(T[arcs[:, :-1], arcs[:, 1:]], axis=1)
            return kl(marginal(a, law, list(range(n+1))), base)

        c, ch = cost(ell), cost(h)
        assert 2*c < ch < kl(law, p) + partition(h) - partition(t)
        segment = marginal(a, law, [0, 1, 2])
        arm = xi[b[:, 0]].copy()
        for i in range(0, R//2, ell):
            arm *= segment[bins(b, [i, i+1, i+2])] / xi[b[:, i]]
        near(arm.sum(), 1)
        pair = marginal(b, arm, [0, R//2])
        closed = arm[bins(ring, np.arange(R//2+1))]
        closed *= arm[bins(ring, (-np.arange(R//2+1)) % R)]
        closed /= pair[bins(ring, [0, R//2])]
        near(closed.sum(), 1)
        for j in range(0, R, ell):
            near(marginal(ring, closed, (j+np.arange(ell+1)) % R), segment)
        info = kl(pair, np.outer(xi, xi).ravel())
        near(kl(closed, ref), R/ell*c + partition(R) - info)
        assert kl(closed, ref) < 2*R/t*(kl(law, p)+partition(h)-partition(t))+partition(R)
        # Aligned cells are exact. A cell straddling the join generally is not.
        err = np.abs(marginal(ring, closed, [1, 2, 3])-marginal(a, law, [1, 2, 3]))
        assert err.max() > 1e-5
    print("aligned bridges: 3 tilted laws, 18 cells, 3 off-grid mismatches")


def conditional_checks():
    n = 8
    a = states(n)
    spin = 2*a-1
    pair = (spin*np.roll(spin, 1, axis=1)).sum(axis=1)
    q = norm(np.exp(.33*pair+.09*spin.sum(axis=1)))
    p = norm(q*np.exp(.62*np.prod(spin, axis=1)+.04*spin.sum(axis=1)**2))
    I = np.eye(len(a))
    shifts = [I[bins(a, np.roll(np.arange(n), j))] for j in range(n)]
    Pi = sum(shifts)/n
    near(Pi@Pi, Pi)

    def cond(A):
        idx = bins(a, [j for j in range(n) if j not in A])
        p0 = np.bincount(idx, weights=p)
        pp, qq = p/p0[idx], q/np.bincount(idx, weights=q)[idx]
        logs = np.log(pp/qq)
        d = np.bincount(idx, weights=p*logs)/p0
        affinity = np.bincount(idx, weights=np.sqrt(pp*qq))
        assert np.all(affinity**2 >= np.exp(-d)-1e-12)
        P = np.outer(np.sqrt(qq), np.sqrt(qq))*(idx[:, None] == idx)
        near(P@P, P)
        return P, p0@d, idx, affinity, d

    A, B = {1, 2}, {5, 6}
    P, d1, *_ = cond(A)
    Q, d2, *_ = cond(B)
    G, d12, idx, aff, d = cond(A | B)
    near(G, P@Q)
    assert d12 < d1+d2-1e-5
    labels = np.eye(3)[a.sum(axis=1) % 3]
    exterior = (idx[:, None] == idx) * p[None, :]
    exterior /= exterior.sum(axis=1)[:, None]
    f0 = exterior@labels
    amp = np.sqrt(p[:, None])*f0
    A0 = amp.T@G@amp
    near(A0, f0.T@((p * aff[idx]**2)[:, None]*f0))
    psd(A0-f0.T@((p*np.exp(-d[idx]))[:, None]*f0))
    means = (labels.T@(p*d[idx]))/(labels.T@p)
    psd(labels.T@((p*np.exp(-d[idx]))[:, None]*labels)
        - np.diag((labels.T@p)*np.exp(-means)))
    # Arbitrary anchored updates. Translation averaging counts actual occurrences.
    small = [cond({j, (j+1) % n})[0] for j in range(n)]
    Havg = I - sum(small)/n
    near(Pi@Havg, Havg@Pi)
    assert np.linalg.norm(Pi@small[0]-small[0]@Pi) > .01
    words = ((1, 1, 1, 5), (0, 4, 2, 6), (4, 0, 7, 1, 5, 3, 6, 2))
    for order in words:
        U = Pi
        for k, j in enumerate(order):
            U = small[j]@U
            if k == 1:
                U = Pi@U
        U = Pi@U
        psd(4*len(order)*Pi@Havg@Pi-(2*Pi-U-U.T))
        psd((2*Pi-U-U.T)-(Pi-U.T@U))
    print("binary torus: joint KL, weighted Gram and 3 projected schedules")


def fejer(M, h):
    # C_h(t) = |sum exp(i j theta)/h|^2 with t=(1+cos(theta))/2.
    I = np.eye(len(M))
    Z = 2*M-I
    prev, cur = I, Z
    C = I/h
    for j in range(1, h):
        C = C + (2*(h-j)/h**2)*cur
        prev, cur = cur, 2*Z@cur-prev
    return C, M@M@C


def spectral_checks():
    # Pair averaging projections on a ring. Their noncommutation graph is a cycle.
    n = 128
    I = np.eye(n)
    u = (I-np.roll(I, -1, axis=0))/np.sqrt(2)
    dist = np.minimum(np.arange(n) % (n//2), (-np.arange(n)) % (n//2))
    edge_dist = np.minimum(dist, np.roll(dist, -1))

    def layers(mask):
        mats = []
        for c in (0, 1):
            v = u[mask & (np.arange(n) % 2 == c)]
            mats.append(v.T@v)
        H = mats[0]+mats[1]
        L = (I-mats[1])@(I-mats[0])
        M = L.T@L
        psd(4*H-(I-M))
        psd(4*(I-M)-L.T@H@L)
        psd(4*(I-L@L.T)-L@H@L.T)
        return H, M

    G = I.copy()
    for off in (0, n//2):
        ix = off+np.arange(2, n//2-1)
        G[np.ix_(ix, ix)] = 1/len(ix)
    near(G@G, G)
    H, M = layers(edge_dist >= 0)
    Hs, Ms = layers(edge_dist <= 18)
    _, too_short = layers(edge_dist <= 1)
    assert np.linalg.norm(G@(M-too_short)) > .001
    for j in range(6):
        near(G@np.linalg.matrix_power(M, j), G@np.linalg.matrix_power(Ms, j))
    assert np.linalg.norm(G@(np.linalg.matrix_power(M, 18)
                             -np.linalg.matrix_power(Ms, 18))) > 1e-5

    for h in (1, 2, 3, 4):
        C, F = fejer(M, h)
        _, Fs = fejer(Ms, h)
        near(G@F, G@Fs)
        psd(C)
        psd(I-C)
        psd(I/h**2-(I-M)@C)
        psd(F-F@F)
        psd((4/h**2)*F-F@H@F)
        psd(4*Hs@np.linalg.inv(Hs+I/(4*h**2))-(I-Fs)@(I-Fs))

    # Direct DF4 test. Inactive z use P_z=I.
    k = 17
    psi = np.sin(np.pi*np.arange(1, k+1)/(k+1))*np.sqrt(2/(k+1))
    rhs = np.zeros_like(I)
    active = 0
    for z in range(n):
        ix = (z+np.arange(k+1)) % n
        if np.any(edge_dist[ix[:-1]] <= 18):
            active += 1
            rhs[np.ix_(ix, ix)] += np.eye(k+1)-1/(k+1)
    sigma = 2*(1-np.cos(np.pi/(k+1)))
    assert 0 < active < n
    psd(rhs/psi.sum()**2-Hs@np.linalg.inv(Hs+sigma*I))
    print("ring: 6 light-cone identities, 4 filters, DF4, 2 failed thin/late cuts")

    # Two radii, with nonuniform rates. Evaluate OV27 by its double sum
    # independently of the weighted operator products.
    phi = np.tile(np.clip((dist-8)/6, 0., 1.), 2)
    centers = np.arange(n)
    amp = np.column_stack((np.sin(centers/9), np.cos(centers/11), np.ones(n)))
    amp /= np.linalg.norm(amp)
    for weight in (.15, .5, .83):
        m = np.vstack([np.sqrt(c/2)/r*(I-np.roll(I, -r, axis=0))
                       for r, c in ((1, weight), (3, 1-weight))])
        H = m.T@m
        Hp = m.T@(phi[:, None]*m)
        Hpp = m.T@((phi**2)[:, None]*m)
        Hb = H-Hp
        near(G@Hp, 0)
        near(G@Hpp, 0)
        diff = (phi[:, None]-phi[None, :])**2
        defect = Hp@Hp-(Hpp@H+H@Hpp)/2
        near(defect, -.5*m.T@((m@m.T)*diff)@m)
        assert np.linalg.norm(defect) > 1e-5
        psd(Hb)
        for alpha in (.01, .2, 3.):
            R = alpha*np.linalg.inv(H+alpha*I)
            Z = alpha*np.linalg.solve(Hb+alpha*I, amp)
            RG = R@G
            psd(alpha*R-R@H@R)
            near(RG.T@Hpp@H@RG, -alpha*RG.T@Hpp@RG)
            near((amp-Z).T@(amp-Z)+Z.T@Hb@Z/alpha, amp.T@(amp-Z))
            near(alpha*G@(I-R)@amp,
                 (Hp@RG).T@amp+(Hb@RG).T@(amp-Z)+RG.T@Hb@Z)
    print("mixed ring: 3 scalar weight identities, 9 resolvent identities")


if __name__ == "__main__":
    bridges()
    conditional_checks()
    spectral_checks()
