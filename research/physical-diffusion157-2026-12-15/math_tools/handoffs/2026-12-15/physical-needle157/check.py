"""Independent deterministic checks for ND.  Python 3 + NumPy.  No file I/O."""
from itertools import product
from math import exp, log, log1p, pi, sqrt
import os

for _key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_key] = "1"

import numpy as np

KAPPA = (2 / 7) ** 1.5
MAXERR = 0.0


def close(a, b, tol=4e-11):
    global MAXERR
    a, b = np.asarray(a), np.asarray(b)
    err = float(np.max(np.abs(a - b) / np.maximum(1.0, np.maximum(np.abs(a), np.abs(b)))))
    assert err < tol, (a, b, err)
    MAXERR = max(MAXERR, err)


def haar(n):
    # Gauss-Chebyshev quadrature for the real part on S^3.
    x = pi * np.arange(1, n + 1) / (n + 1)
    return np.cos(x), 2 * np.sin(x) ** 2 / (n + 1)


def check_sphere():
    a = np.linspace(0, (7 - sqrt(45)) / 2, 2049)[:-1]
    x, y = 4 * a - 2 * a * a, 14 * a - 2 * a * a
    # Compare squared densities without dividing by the zero at a=0.
    assert np.min(x * (2 - x) * ((4 - 4*a)/(14 - 4*a))**2
                  - KAPPA**2 * y * (2 - y)) >= -1e-15
    c, w = haar(1024)
    close(w.sum(), 1)
    for b in (0, 0.1, 0.7, 3, 12, 33, 150, 1024, 4096):
        density = w * np.exp(-b * (1 - c))
        density /= density.sum()
        q = density @ np.exp(-10 * b * (1 - np.sqrt((1+c)/2)))
        assert KAPPA < q < 1.00000000001
        if b >= 1024:
            z = np.arange(1, 1001) / 1000 + 1
            cost = 2 * b * np.sin(16 * np.arcsin(np.sqrt(z / (2*b))))**2
            assert min(cost) > 200
            # Lower Riemann bound on the mass of [1,2] using Gamma(3/2)<1.
            assert exp(-2) * sqrt(1 - 1/b) > 1/8
    assert 7 * 2**1.5 * exp(-4) < 0.5
    assert (9/10)**1.5 < 7/8 and KAPPA > 1/7
    # Independently integrate ND6 over g, averaging its imaginary unit axis.
    c, w = haar(88)
    t, h = np.polynomial.legendre.leggauss(24)

    def H(u):
        return np.exp(np.asarray(u)[..., None]*c) @ w

    count = 0
    for b in (0, .25, 1, 3, 8, 15):
        density = w * np.exp(-b*(1-c))
        density /= density.sum()
        lower = density @ np.exp(-10*b*(1-np.sqrt((1+c)/2)))
        for left, right in ((0, 1), (1, 2), (4.5, 5), (5, 5)):
            for dot in (-1, -.4, .65, 1):
                prod = c[:, None]*dot + np.sqrt((1-c[:, None]**2)*(1-dot**2))*t
                sq = left**2 + right**2 + 2*left*right*prod
                num = density @ H(b*np.sqrt(np.maximum(0, sq))) @ (h / 2)
                den = H(b*sqrt(left**2+right**2+2*left*right*dot))
                r = num/den
                assert r >= lower-2e-12
                if left == 0:
                    close(r, 1)
                if b > 0 and left == right and dot == -1:
                    assert r > 1
                count += 1
    return count


def check_moments():
    from math import ceil, comb, e
    c, w = haar(112)
    count = 0
    assert 11+22*(e-1) < 64
    assert KAPPA-8**(-12) > 1/7
    assert 5*(9/8)*(1/8) == 45/64

    def H(u):
        return np.exp(np.asarray(u)[..., None]*c) @ w

    for beta in (0., .25, .8, 2., 6., 16.):
        k = 8
        deg = ceil(64*beta+12*log(2*k))
        for r in (0., 1.5, 3., 5.):
            # A positive rank-one exterior has the same fixed staple r on both sides.
            A, B = r*c, 1+2*r*c+r*r
            val = np.exp(-beta*A)*H(beta*np.sqrt(B))/H(beta)
            closed = w*np.exp(2*beta*A)/H(2*beta*r)
            first = closed @ val
            via_rotation = (w*np.exp(beta*c)) @ H(beta*r*np.sqrt(2+2*c))
            via_rotation /= H(beta)*H(2*beta*r)
            close(first, via_rotation)
            assert KAPPA-1e-11 <= first <= 1+1e-11
            assert closed @ val**(9/8) <= (64/19)**1.5
            # Positive series evaluated by backwards Horner, for both channels.
            for row in (-.5*r, r):
                s2 = 1+2*row+r*r
                t = np.sqrt(s2)*c-row
                for power in (0, 1, 2, 7, 19, 32, 60):
                    direct = w @ ((11+t)/22)**power
                    explicit = sum(comb(power, 2*j)*(11-row)**(power-2*j)*s2**j
                                   *comb(2*j,j)/(4**j*(j+1))
                                   for j in range(1+power//2))/22**power
                    close(direct, explicit)
                    count += 1
                tm = np.r_[t, c-1]
                series = np.ones_like(tm)
                for j in range(deg, 0, -1):
                    series = 1+beta*(11+tm)*series/j
                series *= exp(-11*beta)
                close(series, np.exp(beta*tm))
                close(series[:len(c)] @ w/H(beta),
                      exp(-beta*row)*H(beta*sqrt(s2))/H(beta))
    return count


def qmul(x, y):
    a, b = x[0], y[0]
    u, v = x[1:], y[1:]
    return np.r_[a*b-u@v, a*v+b*u+np.cross(u, v)]


def check_cubes():
    # Deterministic noncommuting quaternions, with actual left and right shifts.
    t = np.arange(1, 4001).reshape(100, 10, 4)
    g = np.sin(.693*t) + np.cos(.0123*t*t)
    g /= np.linalg.norm(g, axis=2, keepdims=True)
    inv = np.array([1., -1., -1., -1.])
    for i, rows in enumerate(g):
        x, y = rows[:4].copy(), rows[4:8].copy()
        e = i % 4
        x[e] = qmul(rows[8], y[e])
        def face(u):
            return qmul(qmul(u[0], u[1]), qmul(inv*u[2], inv*u[3]))
        total = 2-face(x)[0]-face(y)[0]
        total += sum(1-x[j]@y[j] for j in range(4) if j != e)
        assert 1-rows[8, 0] <= 5*total+1e-13
        h = rows[9]
        common = rows[7]
        xh, yh = qmul(h, common), qmul(inv*h, common)
        close(qmul(xh, inv*yh), qmul(h, h))
        close(xh+yh, 2*h[0]*common)
    return len(g)


def quaternion_model(beta):
    # Q8, two spatial self-loops, one commutator face.  Sum the full Gauss space.
    g = np.r_[np.eye(4), -np.eye(4)]
    inv = np.array([0, 5, 6, 7, 4, 1, 2, 3])
    mul = np.array([[int(np.argmax(g @ qmul(x, y))) for y in g] for x in g])
    idx = np.arange(8)
    assert np.all(mul[inv, idx] == 0)
    conj = mul[mul, inv[:, None]]
    X, Y = np.indices((8, 8)).reshape(2, -1)
    orbit = (8*conj[:, X]+conj[:, Y]).min(0)
    S = (orbit[:,None] == np.unique(orbit)).astype(float)
    S /= np.linalg.norm(S, axis=0)
    assert S.shape == (64, 28)
    W = np.exp(beta*(g[:, 0]-1))
    mag = W[mul[mul[mul[X, Y], inv[X]], inv[Y]]]
    M = S.T @ (mag[:, None]*S)
    v = S.T @ (np.sqrt(mag)[:, None]*S)
    U = []
    for k in idx:
        rows = 8*mul[k, X]+Y
        U.append(np.eye(64)[rows])
    U = np.array(U)
    K = np.einsum("g,gij->ij", W/W.sum(), U)
    E = (S.T @ K @ S, S.T @ K.reshape(8,8,8,8).transpose(1,0,3,2).reshape(64,64) @ S)
    I = np.eye(28)
    close(v@v, M)
    close(E[0]@E[1], E[1]@E[0])
    assert np.linalg.eigvalsh(E[0]).min() > -1e-14
    T = v@E[0]@E[1]@v
    assert np.linalg.eigvalsh(T).min() > -1e-14
    return T, I, v, M, E, U, S, W


def power(a, n):
    return np.linalg.matrix_power(a, n)


def gates(beta, m, j, retained):
    T, I, v, M, E, U, S, W = quaternion_model(beta)
    # Divide T by a common scalar for j steps, leaving the insertion unchanged.
    lam = np.linalg.eigvalsh(T)[-1]
    Tj = power(T/lam, j)
    checks = 0
    for phase in ("M", "E"):
        b = 1 if phase == "M" else 2
        N = b*m

        def B(args):
            if phase == "M":
                return (1-args[0])*I+args[0]*M
            c, d = ((1-x)*I+x*e for x, e in zip(args, E))
            return v @ c @ d @ v

        choices = dict((args, Tj @ B(args)) for args in product((0,1), repeat=b))
        masks = []
        masses = []
        for mask in product((0, 1), repeat=N):
            A = I
            for i in range(0, N, b):
                A = A @ choices[mask[i:i+b]]
            masses.append(np.trace(A))
            masks.append(mask)
        masks = np.array(masks)
        masses = np.asarray(masses)
        assert min(masses) > 0
        counts = masks.sum(1)
        coefficients = np.bincount(counts, weights=masses)
        retained.append(coefficients)
        if phase == "M":
            close(coefficients[0], np.trace(power(Tj, m)))
            bridge = coefficients[-1]
        else:
            close(coefficients[0], bridge)
            close(coefficients[-1], np.trace(power(Tj @ T, m)))
        for s in (.02, .25, .5, .8, .98):
            curr = B([s]*b)
            F = np.trace(power(Tj @ curr, m))
            weight = masses * (s**counts)*((1-s)**(N-counts))
            close(weight.sum(), F)
            anchor = masks[:,0]
            R = weight[anchor == 1].sum()*(1-s) / (weight[anchor == 0].sum()*s)
            q = weight @ anchor/F
            close(q, s*R/(1-s+s*R))
            # The two loops are symmetric, so the count can be averaged this way.
            close(q, weight @ counts/(F*N))
            close((s-q)/(s*(1-s)), (1-R)/(1-s+s*R))
            assert 0 < R <= 1+2e-12
            A = power(Tj @ curr, m-1) @ Tj
            close(A, A.T)
            assert np.linalg.eigvalsh(A).min() > -1e-10
            if phase == "E":
                other = (1-s)*I+s*E[1]
                X = other @ v @ A @ v
                # Tr(X U_g) is valid before cyclic symmetrisation by sqrt(other).
                phi = np.einsum("ij,gji->g", S @ X @ S.T, U)/np.trace(X)
                assert min(phi) > 0 and max(phi) <= 1+2e-12
                close(W @ phi/W.sum(), R)
                vals, Q = np.linalg.eigh(E[0])
                # Degenerate eigenspaces need the symmetric sandwich for vector weights.
                eig, O = np.linalg.eigh(other)
                half = (O*np.sqrt(eig)) @ O.T
                rho = half @ v @ A @ v @ half
                pr = np.diag(Q.T @ rho @ Q).copy()
                assert min(pr) >= -2e-12
                pr *= (1-s+s*vals)
                close(pr @ ((1-vals)/(1-s+s*vals))/pr.sum(), (1-R)/(1-s+s*R))
            checks += 1
    return checks


def check_clock():
    tests = 0
    for k in (4,8,12):
        for m in (1, 2, k//2):
            d0, L = k//m, 31*k//(2*m)
            d1 = d0+2*L-1
            N = 3 * (1024*k**3) * m
            assert L*N == 47616*k**4
            for levels in ([0, 1], [0, .13, .48, 5], [0, 0, .04, .07]):
                levels = np.asarray(levels)
                z = np.log(np.exp(-m/k*np.arange(d1+2)[:, None]*levels).sum(1))
                d = -np.diff(z)/(2*N)
                J = (z[d0]+z[d1+1])/2-z[d0+L]
                avg = N*sum(d[j]-d[j+L] for j in range(d0, d0+L))
                close(J, avg)
                low = N*(d[d0]-d[d1])
                assert low <= J+1e-13 and J <= L*low+1e-13
                tests += 1
    # Endpoint slope with an arbitrary, cancelling affine term.
    z = lambda x: 0.3*x+np.log1p(np.exp(-x))
    target = 1/(1+exp(1))-1/(1+exp(32))
    prev = 1.
    for k in (4, 32, 256, 2048, 16384):
        d = ((z(1)-z(1+1/k))-(z(32-1/k)-z(32)))/(6144*k**3)
        err = abs((6144*k**4)*d-target)
        assert err < prev and err < .2/k
        prev = err
    return tests


def logsum(a):
    peak = a.max(axis=-1, keepdims=True)
    return np.squeeze(peak, axis=-1)+np.log(np.exp(a-peak).sum(axis=-1))


def grid(B):
    l = 2*np.log(np.arange(1, B+1)/B)
    return np.r_[l, -l[-2::-1]]


def curve(lc, B, reverse):
    """Compute first and second moments by directly summing the count law."""
    N = len(lc)-1
    powers = np.arange(N+1)
    t = grid(B)
    if reverse:
        t = t[::-1]
    delta = np.diff(t)
    base = t[:-1]
    prob = lc+base[:,None]*powers
    prob -= prob.max(axis=1)[:,None]
    prob -= logsum(prob)[:,None]
    mu = np.exp(prob) @ powers
    assert np.all(mu <= N/(1+np.exp(-base))+1e-11)
    assert np.all(N-mu <= N/(1+KAPPA*np.exp(base))+1e-11)
    ly = delta[:,None]*powers - N*np.diff(np.logaddexp(0., t))[:, None]
    l1 = logsum(prob+ly)
    l2 = logsum(prob+2*ly)
    variance = (l2-2*l1).sum()
    f = lambda v: logsum(lc+v[:,None]*powers)
    diff = f(base+2*delta)-2*f(base+delta)+f(base)
    close(variance, diff.sum(), 3e-9)
    assert variance >= -3e-9 and variance < 193*N/B
    target = (lc[-1]-lc[0])*(-1 if reverse else 1)
    lower = l1.sum()-(1 if reverse else 7)*N/B**2
    assert -1e-9 <= target-lower <= 8*N/B**2+1e-9
    p0 = lc[0]-f(np.array([-2*log(B)]))[0]
    p1 = lc[-1]+2*log(B)*N-f(np.array([2*log(B)]))[0]
    close(l1.sum()+(p1-p0)*(-1 if reverse else 1), target, 3e-9)
    return variance*B/N


def check_counts(coeffs):
    ratios = []
    for c in coeffs:
        for B in (2, 5, 31, 127):
            for reverse in (False, True):
                ratios.append(curve(np.log(c), B, reverse))
    for N in (20, 100, 400):
        # The two branches have equal mass at t=0. Their gate counts differ by O(N).
        x = np.arange(N+1)
        lcomb = np.zeros(N+1)
        lcomb[1:] = np.cumsum(np.log((N+1-x[1:])/x[1:]))
        c = lcomb+np.logaddexp(x*log(KAPPA)+N*log(2/(1+KAPPA)), 0)
        q = np.exp(c-logsum(c))
        var = q @ (x-(q@x))**2
        assert var > .03*N**2
        for B in (2, 17, 64, 191):
            for reverse in (False, True):
                ratios.append(curve(c, B, reverse))
    return len(ratios), max(ratios)


def check_bit():
    # Exhaust the two directions and final clipping for two small gate families.
    for B in (2, 3):
        logs = []
        prob = []
        target = 1.
        for r, rev in ((.45, False), (.8, True)):
            t = grid(B)
            if rev:
                t = t[::-1]
            w = r*np.exp(t[:-1])
            q = w/(1+w)
            logs.extend(np.diff(t))
            prob.extend(q)
            target *= (1/r if rev else r)
        X = np.array(list(product((0., 1.), repeat=len(logs))))
        probabilities = np.prod(np.where(X == 1, prob, 1-np.asarray(prob)), axis=1)
        vals = np.exp(X @ logs-8/B**2)
        mu = probabilities@vals
        sd = sqrt(probabilities @ (vals-mu)**2)
        acc = probabilities @ np.minimum(1, vals)
        assert exp(-8*2/B**2)*target <= mu <= target
        assert mu-.5*sd <= acc+1e-14 and acc <= mu+1e-14
    assert 16*pi*(1+1/sqrt(KAPPA)) < 193
    assert exp(-8/2048**2)*(1-.5*sqrt(exp(193/2048)-1)) > 5/6
    assert log(4/3)/2 < 45/256
    assert exp(-45/128) < .75
    # ND23 at full prescribed width, using one binary gate per curve.
    # The large grid needs no product enumeration, only exact sums at each step.
    B = 2048*2
    for r, rev in ((.45, False), (.8, True)):
        curve(np.array([0., log(r)]), B, rev)


def check_rank():
    # A deletion is a Haar average, not the equality constraint in the time test.
    total = 0
    for beta in (.4, 2., 5.):
        T, I, v, M, E, U, S, W = quaternion_model(beta)
        P1 = S.T @ U.mean(0) @ S
        P2 = S.T @ U.mean(0).reshape(8,8,8,8).transpose(1,0,3,2).reshape(64,64) @ S
        closed = v @ P1 @ P2 @ v
        close(np.linalg.matrix_rank(closed, tol=1e-9), 1)
        h = 4
        Tj = power(T, h-1)
        A = np.trace(Tj @ closed)
        ell = -log(W.mean())
        ratios = []
        for m in (1, 2):
            N = 2*m
            coeff = np.zeros(N+1)
            for mask in product((0, 1), repeat=N):
                prod = I
                for i in range(0, N, 2):
                    left = E[0] if mask[i] else P1
                    right = E[1] if mask[i+1] else P2
                    prod = prod @ Tj @ v @ left @ right @ v
                coeff[sum(mask)] += np.trace(prod)
            close(coeff[0], A**m)
            close(coeff[-1], np.trace(power(T, m*h)))
            ratios.append(coeff[-1]/coeff[0])
            for B in (2, 5, 64):
                for rev in (False, True):
                    left = 2*np.log(np.arange(1,B+1)/B)
                    mid = np.linspace(-ell, 0., 1+int(np.ceil(B*ell)))
                    t = np.r_[left[:-1]-ell, mid, -left[-2::-1]]
                    if rev:
                        t = t[::-1]
                    x = np.arange(N+1)
                    lp = np.log(coeff)+t[:-1,None]*x
                    lp -= logsum(lp)[:,None]
                    avg = np.exp(lp) @ x
                    assert np.all(avg >= N/(1+np.exp(-t[:-1]))-1e-11)
                    assert np.all(avg <= N/(1+np.exp(-t[:-1]-ell))+1e-11)
                    y = np.diff(t)[:,None]*x - N*np.diff(np.logaddexp(t,0))[:,None]
                    sign = -1 if rev else 1
                    lmean = logsum(lp+y).sum()
                    vrel = logsum(lp+2*y).sum()-2*lmean
                    assert -1e-10 < vrel < 102*N/B
                    correction = N*(log1p(1/B**2)-log1p(exp(-ell)/B**2))
                    low = lmean + sign*correction - N/B**2
                    target = sign*log(coeff[-1]/coeff[0])
                    assert -1e-10 < target-low < 2*N/B**2+1e-10
                    total += 1
        close(ratios[1]/ratios[0]**2, np.trace(power(T, 2*h))/np.trace(power(T,h))**2)
    z = log(4/3)/2**54
    assert exp(8*z)*np.expm1(z) < 2**(-53)
    return total


def check_layer_and_limits():
    c, w = haar(768)
    # Coincident aligned staples of norm five. Work with shifted exponents.
    def norm(t):
        return np.exp(np.asarray(t)[...,None]*(c-1)) @ w

    d = []
    for beta in (1., 4., 16., 64., 256., 1024.):
        A = 5*c
        norm2 = 26 + 2*A
        R = np.sqrt(norm2)
        Q = beta*(5-A)
        U2 = beta*(25-A*A)
        lfull = beta*(R-1-A)+np.log(norm(beta*R)/norm(beta))
        llead = -1.5*log(6)+U2/12
        assert np.all(llead <= lfull+1e-12)
        lp = np.log(w)-2*Q-log(norm(10*beta))
        assert logsum(lp+Q/10) < log(7*2**1.5)
        assert logsum(lp+9*lfull/8) <= 1.5*log(64/19)
        diff = np.exp(lp+lfull).sum()-np.exp(lp+llead).sum()
        assert 0 < diff < 1/beta
        d.append(diff)
    assert np.all(np.diff(d)<0)
    # ND25b compares two legal scalar gate oracles, not two Wilson histories.
    for N, D in ((1, 2), (10, 4), (32, 8), (400, 16)):
        a = .5*exp(-2/(N*D))
        assert KAPPA < a < .5
        close((2*a)**(N*D//2), exp(-1))
        for p in (.001, .23, .5, .999):
            q0 = p/(2-p)
            q1 = a*p/(1-p+a*p)
            kl = q0*log(q0/q1)+(1-q0)*log((1-q0)/(1-q1))
            assert kl <= (2/(N*D))**2/8+1e-14
    return d[-1]


def check_geometric():
    runs = 0
    for X in (1., 1.1, 3., 50., 512.):
        for J in (0., 1e-8, .003, .2, 2.):
            r = 1/X
            p = 1/(1+X*np.expm1(2*J))
            terms = np.arange(25000)
            q = r*(1-r)**terms
            close(q @ (terms+1)**2, (2-r)/r**2)
            close(q @ np.exp(-2*(terms+1)*J), p)
            for stop in (4, 64, 1024):
                clipped = q[:stop] @ np.exp(-2*(terms[:stop]+1)*J)
                assert -1e-12 <= p-clipped <= (1-r)**stop+1e-12
            runs += 1
    return runs


def check_obstruction():
    J = .5*log((1+exp(-1))*(1+exp(-32))/(1+exp(-16.5))**2)
    assert .15 < J < .16
    for k in (4, 12, 64):
        ell = 3*1024*k**3
        for m in (1, k//2):
            d0, d1 = k//m, 32*k//m-1
            u, w = np.polynomial.legendre.leggauss(32)
            # Electric marks. Resolve the two commuting eigenvalues in ND26.
            eps = -np.expm1(-1/(k*ell))
            def E(s, j):
                a = 1-s/2
                b = a-s*eps/2
                pr = np.exp(-j*m/k+(m*ell-1)*np.log1p(-s*eps/(2*a)))
                dr = eps/2*pr/(1+pr)
                return (.5+dr)/(a-s*dr), dr
            first, da = E((1+u)/2, d0)
            last, db = E((1+u)/2, d1)
            assert np.all(da >= db) and max(da) < 1/(2*k*ell)
            assert np.all(first >= last)
            # Evaluate the difference without subtracting two O(1) outputs.
            s = (1+u)/2
            dif = (da-db)/((1-s/2-s*da)*(1-s/2-s*db))
            close(dif, first-last)
            low = (ell*m/4)*(w@dif)
            L = 31*k//(2*m)
            assert low <= J <= low*L
    # One transverse pair. Check the two longitudinal limits at the stated t.
    def pair(w):
        return log((-np.expm1(-16.5*w))**2 /
                   ((-np.expm1(-w))*(-np.expm1(-32*w))))
    assert 0 < pair(pi) < pair(pi/2) < pair(pi*1e-9)
    close(pair(pi*1e-9), log(33**2/128))
    return J


def main():
    sphere = check_sphere()
    moments = check_moments()
    cubes = check_cubes()
    coeffs = []
    tested = sum(gates(beta, m, j, coeffs) for beta in (.4, 1.8, 4.)
                 for m,j in ((1,4), (2,2), (3,2)))
    shapes = check_clock()
    curves, peak = check_counts(coeffs)
    check_bit()
    rank = check_rank()
    geo = check_geometric()
    residual = check_layer_and_limits()
    J = check_obstruction()
    print(f"ND sphere={sphere} moments={moments} cubes={cubes} Q8={tested} clocks={shapes}")
    print(f"ND count paths={curves} rank paths={rank} geometric={geo} max scaled log moment={peak:.6g}")
    print(f"ND aligned-staple correction={residual:.5g} J={J:.9g} residual={MAXERR:.3g} OK")


if __name__ == "__main__":
    main()
