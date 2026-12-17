"""Deterministic offline checks for RP160. Python 3 and NumPy."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as F
from itertools import combinations, product
from math import acos, exp, log, pi, sqrt, tanh
import numpy as np


ERROR = 0.0


def check(actual, expected, tol=3e-9):
    global ERROR
    err = np.max(np.abs(np.subtract(actual, expected)) /
                 np.maximum(1, np.abs(expected)))
    assert err < tol, (err, actual, expected)
    ERROR = max(ERROR, float(err))


def rates():
    # Exponents of the small powers of beta, no rounded comparisons.
    assert F(31, 832)-F(1, 64)-F(7, 400) > F(3, 800)
    assert F(1, 30)-F(12, 400) == F(1, 300)
    assert F(1, 26)*F(1, 12) > F(1, 456)
    assert F(1, 2)-F(18, 38) == F(1, 38)
    assert F(1, 38)*F(1, 12) == F(1, 456)
    assert F(1, 10)*F(1, 32) > F(1, 456)
    assert min(F(1, 400), F(3, 800), F(1, 300)) > F(1, 456)
    assert F(1, 12)+F(2, 6)-F(1, 2) == -F(1, 12)
    print("RP3, 28, 31, 36, 40 rational exponents checked")


def hodge():
    # Finite torus. Test RP28 against direct variance of a Gaussian
    # quadratic form, not the Wick expression used to derive it.
    shape = (4, 2, 2, 2)
    n = int(np.prod(shape))
    v = int(np.prod(shape[1:]))
    ix = np.arange(n).reshape(shape)
    diff = [np.eye(n)[np.roll(ix, -1, axis=j).ravel()]-np.eye(n)
            for j in range(4)]
    faces = list(combinations(range(4), 2))
    pidx = np.array([k*n+i for k, f in enumerate(faces)
                     if 0 in f for i in range(v)])
    dim = len(faces)*n
    eye = np.eye(dim)
    seam = eye[pidx]
    mask = seam.T @ seam
    count = 0
    for t in [1., .53, .07, .003]:
        d = [u.copy() for u in diff]
        d[0][:v] *= sqrt(t)

        def derivative(r):
            out = []
            for target in combinations(range(4), r+1):
                row = []
                for src in combinations(range(4), r):
                    term = np.zeros((n, n))
                    for j, axis in enumerate(target):
                        if target[:j]+target[j+1:] == src:
                            term = (-1)**j*d[axis]
                    row.append(term)
                out.append(row)
            return np.block(out)

        d1, d2 = derivative(1), derivative(2)
        check(d2 @ d1, 0.)
        lap = d1 @ d1.T + d2.T @ d2
        P = d1 @ np.linalg.pinv(d1, rcond=1e-12)
        check(P@lap, d1@d1.T)
        K = eye-lap/16
        p = seam @ P @ seam.T
        if t == 1.:
            p1 = p
        check(p, t*p1 @ np.linalg.inv(np.eye(len(p))-(1-t)*p1))
        # The finite periodic zero mode is kept exactly as it is.
        def mean(s):
            c = s*p1 @ np.linalg.inv(np.eye(len(p))-(1-s)*p1)
            return 1.5*np.trace(c)
        eps = 2e-5
        baseline = 1.5*np.trace(p@p)
        check(mean(t)-(mean(t*exp(eps))-mean(t*exp(-eps)))/(2*eps),
              baseline)
        assert baseline > 1.
        for R in (1, 3, 9, 24):
            KR = np.linalg.matrix_power(K, R)
            L = sum(np.linalg.matrix_power(K, j) for j in range(R))/16
            coeff = d1.T @ L @ seam.T
            assert np.max(np.sum(coeff**2, axis=0)) <= R/16+1e-12
            A = P @ (eye-KR)
            check(d1@coeff, A@seam.T)
            U = seam @ P @ KR @ seam.T
            W = seam @ P @ KR @ KR @ seam.T
            assert np.linalg.eigvalsh(W-U@U).min() > -1e-10
            residual = .75*np.trace(p@W+U@U)
            B = mask-.5*(mask@A+A@mask)
            check(1.5*np.trace(P@B@P@B), residual)
            assert -1e-10 <= residual <= 1.5*np.trace(W)+1e-10
            # Independent evaluation of both covariance matrices in RP27.
            pm = P @ mask
            ds = np.zeros_like(P)
            for q in pidx:
                ds[q, :] -= .5*A[q]
                ds[:, q] -= .5*A[:, q]
            a = seam @ A @ seam.T
            a2 = seam @ A @ A @ seam.T
            check(1.5*np.trace(P@ds@pm), -1.5*np.sum(a*p))
            check(1.5*np.trace(P@ds@P@ds), .75*np.sum(p*a2+a*a))
            count += 1
    print("RP18-29 weighted complexes, Gaussian variance and trace", count)


def quaternion_group():
    # Probability Haar on Q8, with coordinates 1, i, j, k, -1, -i, -j, -k.
    vectors = np.vstack((np.eye(4, dtype=int), -np.eye(4, dtype=int)))
    mult = np.zeros((8, 8), dtype=int)
    for i, x in enumerate(vectors):
        for j, y in enumerate(vectors):
            z = np.r_[x[0]*y[0]-x[1:]@y[1:],
                      x[0]*y[1:]+x[1:]*y[0]+np.cross(x[1:], y[1:])]
            mult[i, j] = np.argmax(vectors@z)
    inv = np.argmax(mult == 0, axis=1)
    assert mult[1, 2] != mult[2, 1]
    conj = mult[mult, inv[:, None]]
    # Gauge-fix the edge from vertex 0 to 1. Each vertex also has one
    # self-loop. The residual action conjugates both loops together.
    orbits = sorted(set(tuple(sorted(set(zip(conj[:, x], conj[:, y]))))
                        for x, y in product(range(8), repeat=2)))
    assert len(orbits) == 28
    reps = np.array([o[0] for o in orbits])
    volume = np.array([len(o)/64 for o in orbits])
    x, y = reps.T
    E = 1-vectors@vectors.T
    g, h = np.indices((8, 8)).reshape(2, -1)
    loops = E[x[:, None, None], conj[g, x[:, None]][None, :, :]]
    loops += E[y[:, None, None], conj[h, y[:, None]][None, :, :]]
    tree = E[g, h][None, None, :]
    return len(orbits), volume, E[x, y], tree, loops


def gram_factor(K):
    # The electric part of this particular small test is diagonally
    # dominant. Use a nonnegative factor once for a conditional test.
    n = len(K)
    slack = 2*np.diag(K)-K.sum(1)
    assert slack.min() > 0, slack.min()
    E = np.eye(n)
    columns = [sqrt(K[i, j])*(E[i]+E[j]) for i, j in combinations(range(n), 2)]
    return np.column_stack(columns+[np.sqrt(slack[i])*E[i] for i in range(n)])


def normalize(A, dA):
    z = np.sum(A*A)
    dz = 2*np.sum(A*dA)
    return z, dz/z, A/sqrt(z), (dA-.5*dz/z*A)/sqrt(z)


def angle(X, Y):
    A, dA = X[2:]
    B, dB = Y[2:]
    dist = np.linalg.norm(A-B)
    assert dist < 2
    th = 2*np.arcsin(dist/2)
    vel = np.sum((A-B)*(dA-dB))/(max(dist, 1e-24)*sqrt(1-dist**2/4))
    assert abs(vel) <= np.linalg.norm(dA)+np.linalg.norm(dB)+1e-9
    return th, vel


def circles():
    n, vol, magnetic, tree, loops = quaternion_group()
    beta, B = 4.2, 1.15
    k, a, d = 4, 2, 64
    c = (a+d)//2
    v = np.sqrt(vol)*np.exp(-.5*beta*magnetic)
    K = np.exp(-beta*(tree+loops)).mean(-1)
    rawT = K*np.outer(v, v)
    rho = np.linalg.eigvalsh(rawT).max()
    T = rawT/rho
    cp = v[:, None]*gram_factor(K)/sqrt(rho)
    check(cp@cp.T, T)
    ev, vec = np.linalg.eigh(T)
    assert ev.min() > 0
    # Using the smaller square factor for the integration is a fixed
    # isometry on the range and leaves all RP7 norms unchanged.
    U = vec*np.sqrt(ev)
    power = lambda p: np.linalg.matrix_power(T, p)
    E = {j: power(j-1) for j in (a, d, k, c)}
    R = {j: power((j-2)//2) @ U for j in (a, d, k)}
    Z = {j: np.trace(power(j)) for j in (k, 2*k, 2*d, 2*c)}
    W = U.T @ power(k-a-1) @ U/sqrt(Z[k])
    check(np.linalg.norm(W), 1.)
    we, wv = np.linalg.eigh(W)
    Ws = (wv*np.sqrt(np.maximum(we, 0))) @ wv.T

    def sample(kind, x, cp_check=False):
        if kind == 0:
            S, H = B*(tree+x*loops), B*loops
        else:
            S = H = exp(x)*(tree+loops)
        density = np.exp(-S)*np.outer(v, v)[:, :, None]/rho
        C = np.mean(density, axis=-1)
        dC = -np.mean(density*H, axis=-1)
        d2C = np.mean(density*(H*H-kind*H), axis=-1)
        check(C, C.T)
        assert np.linalg.eigvalsh(C).min() >= -2e-11
        D, val, der, variance = {}, {}, {}, {}
        pairs = ((a, a), (d, d), (a, d), (d, a), (k, k), (c, c))
        for i, j in pairs:
            # Distinct pairings in RP1 are integrated directly here.
            L, M = E[i], E[j]
            z = np.trace(L@C@M@C)
            dz = 2*np.trace(L@dC@M@C)
            d2z = 2*np.trace(L@d2C@M@C + L@dC@M@dC)
            val[i, j], der[i, j] = z, dz/z
            variance[i, j] = d2z/z-(dz/z)**2-kind*dz/z
            if i == c:
                continue
            D[i, j] = X = normalize(R[i].T@C@R[j], R[i].T@dC@R[j])
            check(X[:2], (z, dz/z))
            assert 4*np.linalg.norm(X[3])**2 <= variance[i, j]+1e-9
            if cp_check:
                Ri, Rj = power((i-2)//2)@cp, power((j-2)//2)@cp
                A = Ri.T@C@Rj
                dA = Ri.T@dC@Rj
                assert A.min() > 0
                # Conditional mean of both arcs given midpoints.
                mu = -2*dA/A
                check(np.sum(A**2/z*(mu+dz/z)**2), 4*np.sum(X[3]**2))
        plus, vp = angle(D[a, a], D[d, d])
        minus, vm = angle(D[a, d], D[d, a])
        check(np.cos(plus), val[c, c]/sqrt(val[a, a]*val[d, d]))
        check(np.cos(minus), val[c, c]/val[a, d])
        assert minus <= plus+2e-11
        rj = val[a, d]**2/(val[a, a]*val[d, d])
        check(sqrt(rj), np.cos(plus)/np.cos(minus))
        dj = der[a, a]+der[d, d]-2*der[a, d]
        check(dj, 2*(np.tan(plus)*vp-np.tan(minus)*vm))
        Lk = np.trace(E[k]@C)
        dLk = np.trace(E[k]@dC)
        alpha = np.sum(D[a, a][2]*W)
        da = np.sum(D[a, a][3]*W)
        op, dop = (Ws@A@Ws for A in D[a, a][2:])
        gamma = np.linalg.norm(op)
        dg = np.sum(op*dop)/gamma
        check(alpha, Lk/sqrt(Z[k]*val[a, a]))
        check(gamma, sqrt(val[k, k]/(Z[k]*val[a, a])))
        rx = val[k, k]/Lk**2
        dx = 2*dLk/Lk-der[k, k]
        check(gamma*dx, 2*(gamma/alpha*da-dg))
        check(gamma/alpha, sqrt(rx))
        assert 0 < gamma <= alpha+1e-10
        assert gamma*abs(dx) <= 4*np.linalg.norm(D[a, a][3])+1e-10
        if cp_check:
            # Total derivative of the signed response, RP33 for curvature.
            zP = variance[a, a]+variance[d, d]
            zQ = 2*variance[a, d]
            h = 1e-5
            num = (sample(kind, x+h)[0]-sample(kind, x-h)[0])/(2*h)
            check(num, kind*dj-zQ+zP)
        return np.array([dj, dx, vp-vm, da-dg, rj, rx, plus-minus, alpha-gamma])

    start, join, end = sample(0, 0.), sample(0, 1.), sample(1, log(beta))
    check(start[4:], (1., 1., 0., 0.))
    check(join[4:], sample(1, log(B))[4:])
    sample(0, .51, True)
    sample(1, log(2.8), True)
    j = .5*log(Z[k]*Z[2*d])-log(Z[2*c])
    r = Z[2*k]/Z[k]**2
    target = np.array([2*j, -log(r), acos(exp(-j)), 1-sqrt(r)])
    check(end[4:], (exp(-2*j), r, target[2], target[3]))
    points, weights = np.polynomial.legendre.leggauss(48)
    integral = np.zeros(4)
    for kind, left, right in [(0, 0., 1.), (1, log(B), log(beta))]:
        for u, weight in zip(points, weights):
            x = (right+left+u*(right-left))/2
            integral += .5*(right-left)*weight*sample(kind, x)[:4]
    check(integral, target)
    print("RP1-16, 33, 38 Q8 orbits", n, "integrals", integral)



def heat_bath():
    # Non-product law, with the fourth coordinate deliberately fixed.
    x = np.array(list(product(range(3), repeat=4)))
    u = np.cos(2*pi*(x-np.roll(x, 1, axis=1))/3)
    h = 1.9*(2-u[:, 0]-u[:, 2])
    hist = np.exp(.8*u.sum(1)-h)
    p = hist/hist.sum()
    root = np.sqrt(p)
    hc = root*(h-p@h)
    I = np.eye(len(x))
    L, noise, size = np.zeros_like(I), 0., 0.
    for axis in range(3):
        rest = np.delete(x, axis, axis=1)
        same = np.all(rest[:, None] == rest[None, :], axis=-1)
        P = (same*p[None, :])/(same@p)[:, None]
        A = root[:, None]*P/root[None, :]
        check(A, A.T)
        check(A@A, A)
        L += I-A
        d = -(I-A)@hc/2
        check(A@d, 0.)
        noise += d
        size += d@d
    ev, vec = np.linalg.eigh(L)
    assert np.sum(abs(ev) < 1e-11) == 3
    ev = np.maximum(ev, 0.)
    for s in [.025, .2, 1.3, 17., 110.]:
        K = (vec*np.exp(-s*ev))@vec.T
        K2 = (vec*np.exp(-2*s*ev))@vec.T
        actual = np.sum((K@hc)**2)
        check(actual, hc@K2@hc)
        assert actual <= 2*np.sum((hc+noise)**2)+size/(exp(1)*s)+2e-12
    print("RP34-37 actual conditional heat baths on", len(p), "states")


def poisson_path():
    # Explicit noncommuting projections. First enumerate both path laws
    # conditional on one timetable, then average unconstrained clocks.
    x = np.array(list(product(range(2), range(3))))
    n = len(x)
    I = np.eye(n)
    masks = [np.ones((n, n)), x[:, 0, None] == x[None, :, 0],
             x[:, 1, None] == x[None, :, 1]]
    base = np.array([.2, .4, 1., 2., .7, .3])
    H = np.array([1.8, .4, .2, .6, 2.7, 1.2])
    w, nu = 1.7, 2.2
    total = w+2*nu

    def data(y):
        mass = np.exp(-base-y*H)
        p = mass/mass.sum()
        h = np.sqrt(p)
        K = [(M*p[None, :])/(M@p)[:, None] for M in masks]
        S = [h[:, None]*T/h[None, :] for T in K]
        B = total*I-w*S[0]-nu*(S[1]+S[2])
        D = [-.55*(H-T@H) for T in K[1:]]
        residual = H-p@H+sum(D)
        price = p@(residual**2)/w+sum(p@(u*u) for u in D)/nu
        return mass, h, K, S, B, price

    left, h0, *_ = data(0.)
    right, h1, *_ = data(1.)
    times = [0., .19, .4, .7, 1.]
    events = [1, 0, 2]
    index = np.array(list(product(range(n), repeat=4)))
    forward, reverse = h0[index[:, 0]]**2, h1[index[:, -1]]**2
    v = h0.copy()
    for a, event in enumerate(events):
        _, h, K, S, *_ = data(times[a+1])
        i, j = index[:, a], index[:, a+1]
        forward *= K[event][i, j]
        reverse *= K[event][j, i]
        v = S[event]@v
    check(forward.sum(), 1.)
    check(reverse.sum(), 1.)
    check(np.sqrt(forward*reverse).sum(), v@h1)
    work = np.exp(-H[index]@np.diff(times))
    ratio = right.sum()/left.sum()
    check(forward*work, ratio*reverse)
    accepted = forward@np.minimum(1, work)
    assert ratio*np.minimum(forward, reverse).sum() <= accepted <= ratio

    def integrate(m):
        v = h0.copy()
        price = 0.
        for j in range(m):
            *_, B, cost = data((j+.5)/m)
            if j == 0:
                # Average all event sequences at a frozen midpoint by
                # summing over the Poisson count and all event types.
                mat = (total*I-B)/m
                term = exp(-total/m)*I
                step = term.copy()
                for r in range(1, 14):
                    term = term@mat/r
                    step += term
                e, U = np.linalg.eigh(B)
                check(step, (U*np.exp(-e/m))@U.T)
            e, U = np.linalg.eigh(B)
            v = U@(np.exp(-e/m)*(U.T@v))
            price += cost/m
        return np.array([v@h1, price])

    coarse, middle, fine = [integrate(m) for m in (128, 256, 512)]
    check((4*middle-coarse)/3, (4*fine-middle)/3)
    affinity, price = (4*fine-middle)/3
    assert 0 < 1-affinity < (1-affinity**2)**.5*sqrt(price/8)
    print("RP43-48 paths", len(index), "affinity", affinity, "bound", price/4)


def reverse_tests():
    k, a, d = 4, 2, 64
    z = .01

    def pair(i, j):
        y = np.array([2*z**3, z**((i+j-2)/2)])
        return normalize(y, np.array([y[0], 0.]))

    small, big, mixed = pair(a, a), pair(d, d), pair(a, d)
    dj = small[1]+big[1]-2*mixed[1]
    dx = 4/3-pair(k, k)[1]
    assert abs(dj+2) < 1e-6
    check(dx, -4/15)
    largest = max(np.linalg.norm(v[3]) for v in (small, big, mixed))
    gamma = sqrt(pair(k, k)[0]/(small[0]*(1+z**k)))
    assert max(gamma, largest) < .0003

    def oscillator(w):
        r = -np.expm1(-w)
        return 1/tanh(w/2)**2, log(np.expm1(-16.5*w)**2/(r*(-np.expm1(-32*w))))

    check(oscillator(pi)[1], .04417544, 1e-8)
    check(oscillator(pi/2)[1], .23304185, 1e-8)
    w = 1e-7
    X, J = oscillator(w)
    check([X*w*w, J], [4., log(33**2/128)])
    print("RP42 two-state witness", dj, dx, "max speed", largest,
          "Maxwell pair", J)


if __name__ == "__main__":
    rates()
    hodge()
    circles()
    heat_bath()
    poisson_path()
    reverse_tests()
    print("RP160 maximum scaled numerical discrepancy %.3g" % ERROR)

