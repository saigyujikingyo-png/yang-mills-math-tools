"""Finite controls for RX. Uses CPU arrays and no external data."""
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as Q
from itertools import product
from math import comb, exp, log, pi, sqrt
import numpy as np
from scipy.special import ive


def close(x, y, tol=1e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def score_window():
    """Smooth S1 heat model. Both posterior centerings are tested separately."""
    end = 1.23
    ts, wt = np.polynomial.legendre.leggauss(16)
    ts, wt = (ts+1)*end/2, wt*end/2
    phase = np.arange(64)*2*pi/64
    prior = np.array([[3, 5, 1, 1], [1, 1, 7, 2], [4, 1, 2, 6]], float)
    prior /= prior.sum()
    p1, p2 = prior.sum(1), prior.sum(0)
    centers = (np.array([.3, 1.7, 4]), np.array([.1, 2, 3.2, 5.]))

    def densities(side, clocks):
        p = (p1, p2)[side]
        x = phase[None, :, None] - centers[side][None, None, :]
        scale = .48*np.exp(-np.asarray(clocks)[:, None, None])
        k = (1+scale*np.cos(x)).reshape(-1, len(p))
        d = (-scale*np.sin(x)).reshape(-1, len(p))
        q = k@p
        one = k/q[:, None]
        centered = d/q[:, None] - one*((d@p)/q)[:, None]
        return k, d, q, one, centered

    def corner(s, t):
        *_, q, a, _ = densities(0, [s])
        *_, z, b, _ = densities(1, [t])
        r = (a@prior)@b.T
        w = np.outer(q, z)/len(phase)**2
        return np.array([(w*r*np.log(r)).sum(), (w*(r-1)**2).sum()])

    coupled = corner(0, 0)-corner(end, 0)-corner(0, end)+corner(end, end)
    a, da, q, na, ca = densities(0, ts)
    b, db, z, nb, cb = densities(1, ts)
    joint = (a@prior)@b.T
    r = (na@prior)@nb.T
    dr = (ca@prior)@cb.T
    ls = ((da@prior)@b.T)/joint
    lt = ((a@prior)@db.T)/joint
    both = ((da@prior)@db.T)/joint
    m = both-ls*lt
    ms, mt = (da@p1)/q, (db@p2)/z
    close(dr, r*(m+(ls-ms[:, None])*(lt-mt[None, :])))
    assert np.max(np.abs(dr-r*m)) > 1.e-5
    wt = np.repeat(wt/len(phase), len(phase))
    close(2*((m*m*joint)@wt)@wt, coupled[0])
    close(4*((dr*dr)@(wt*z))@(wt*q), coupled[1])

    def singular(left, right):
        l = np.linalg.qr(left, mode="reduced")[1]
        h = np.linalg.qr(right, mode="reduced")[1]
        return np.linalg.svd(l@(prior-np.outer(p1, p2))@h.T, compute_uv=False)

    s = singular(np.sqrt(2*wt*q)[:, None]*ca, np.sqrt(2*wt*z)[:, None]*cb)
    _, _, q, na, _ = densities(0, [0])
    _, _, z, nb, _ = densities(1, [0])
    t = singular(np.sqrt(q/len(q))[:, None]*na, np.sqrt(z/len(z))[:, None]*nb)
    assert (s <= t+1e-12).all() and t[0] <= 1+1e-12
    close(np.dot(s, s), coupled[1])
    close(np.dot(t, t), corner(0, 0)[1])
    assert np.dot(t-s, t-s) <= corner(0, 0)[1]-coupled[1]+1.e-12
    print("SC47-54 / RX1   mixed information and squared-norm windows", coupled)


def gap_bound():
    """Four interleaved bands of one step each on a finite positive transfer."""
    rng = np.random.default_rng(235)
    k = 0
    for count in (2, 3):
        ix = np.array(list(product(range(count), repeat=8))).T
        for _ in range(12):
            m = rng.uniform(0, 1, (count, count))
            t = m@m.T + 3*np.eye(count)
            t /= np.linalg.eigvalsh(t)[-1]
            lengths = rng.integers(1, 5, 8)
            diag = []
            base, gaps, bound = 1., 1., 1.
            for j, length in enumerate(lengths):
                a = np.linalg.matrix_power(t, int(length))
                x, y = ix[j], ix[(j+1) % 8]
                if j % 2:
                    gaps *= a[x, y]
                    bound *= np.sqrt(a[x, x]*a[y, y])
                    diag.append(np.trace(a))
                else:
                    base *= a[x, y]
            assert (gaps <= bound+1.e-12).all()
            vol = np.trace(np.linalg.matrix_power(t, int(sum(lengths))))
            close((base*gaps).sum(), vol)
            assert (base*bound).sum() <= np.prod(diag)+1.e-10
            joint = ((base*gaps)/vol).reshape((count,)*8).transpose(
                0, 1, 4, 5, 2, 3, 6, 7).reshape(count**4, -1)
            mi = np.sum(joint*np.log(joint/np.outer(joint.sum(1), joint.sum(0))))
            assert -1.e-12 < mi <= log(np.prod(diag)/vol)+1.e-10
            k += 1
    # Small trace and mutual information do not preclude many nearly rare directions.
    d = 32
    t = np.diag([1]+[1/d]*d) + 1.e-22*np.ones((d+1, d+1))
    a = np.linalg.matrix_power(t, 4)
    j = a*a
    j /= j.sum()
    ind = np.outer(j.sum(1), j.sum(0))
    mi = np.sum(j*np.log(j/ind))
    s = np.linalg.svd((j-ind)/np.sqrt(ind), compute_uv=False)
    assert mi < 1e-8 and np.count_nonzero(s > .999999) == d
    print("RX2-3          four-gap tests", k, "rare directions", d, "information", mi)


def ordered_lines(shape):
    n1, n2, n3 = shape
    vertices = list(product(*(range(n) for n in shape)))
    base = {(x, j) for x in vertices for j in range(3) if not any(x[:j])}

    def lines():
        for x2 in range(1, n2):
            yield 2, 1, [(0, x2, x3) for x3 in range(n3)]
        for x1 in range(1, n1):
            for x3 in range(n3):
                yield 1, 0, [(x1, x2, x3) for x2 in range(n2)]
            for x2 in range(n2):
                yield 2, 0, [(x1, x2, x3) for x3 in range(n3)]

    def move(x, j, a=1):
        return x[:j]+((x[j]+a) % shape[j],)+x[j+1:]

    assert len(base) == n1*n2*n3 + n2*n3 + n3
    assert len(base)-len(vertices)+1 == n2*n3 + n3 + 1
    active = set(base)
    n = 0
    for axis, previous, line in lines():
        assert {(move(x, axis), j) for x, j in active} == active
        for i, x in enumerate(line):
            assert x[axis] == i and (x, axis) not in active
            y = move(x, previous, -1)
            assert {(y, axis), (y, previous), (move(y, axis), previous)} <= active
        active.update((x, axis) for x in line)
        n += 1
    assert len(active) == 3*n1*n2*n3
    return n, len(active)-len(base)


def mul(x, y):
    a, b = x[..., 1:], y[..., 1:]
    return np.concatenate((x[..., :1]*y[..., :1]-(a*b).sum(-1, keepdims=True),
                           x[..., :1]*b+y[..., :1]*a+np.cross(a, b)), axis=-1)


def inverse(x):
    return x*np.array([1., -1., -1., -1.])


def cubes():
    rng = np.random.default_rng(605)
    sample = rng.normal(size=(2, 4, 1500, 4))
    sample[..., 0] += np.linspace(0, 90, 1500)
    x, y = sample/np.linalg.norm(sample, axis=-1, keepdims=True)

    def loop(p):
        return mul(mul(p[0], p[1]), mul(p[2], p[3]))

    # Top edges are already transported by the four time links of this cube.
    prices = np.vstack([1-loop(x)[:, 0], 1-loop(y)[:, 0],
                        1-mul(x, inverse(y))[..., 0]])
    for p in prices:
        assert np.all(p <= 5*(prices.sum(axis=0)-p)+1.e-12)
    return prices.size


def bessel_checks():
    n = 0
    for b in (.02, .5, 1., 2., 4., 9., 23., 78., 150.):
        dim = np.arange(1, 90)
        prev = ive(dim, b)/ive(1, b)
        r = prev[1]
        assert (prev <= r**(dim-1)+2.e-13).all()
        for t in (.05, .25, .5, .81, .96):
            x = (1-t)*b
            assert (ive(dim, x)/ive(1, x) <= prev+1.e-12).all()
            assert ive(1, x)/x <= (1-t)**(-1.5)*ive(1, b)/b
            n += 1
        for length in (4, 11, 37, 119):
            q = r**length
            delta = (1+q)/(1-q)**3-1
            assert np.dot(dim**2, prev**length)-1 <= delta+2.e-10
    kappa = 5**(-3)*exp(-1.5)
    close((1/25)**1.5*exp(-37.5/25), kappa)
    assert kappa > 1/600 and -32/3*log(kappa) < 68
    return n


def interpolation_checks():
    linecount, restored = np.sum([ordered_lines(s) for s in
                                  ((4, 4, 4), (4, 5, 6), (7, 6, 4), (6, 9, 5))], axis=0)
    rng = np.random.default_rng(768)
    tested = 0
    for _ in range(100):
        n = rng.integers(2, 10)
        b, c = rng.uniform(.4, 1, (2, n, n))
        b = b@b.T + np.eye(n)
        c = c@c.T/(5*n)
        assert np.linalg.norm(b@c-c@b) > 1.e-6
        r = rng.integers(4, 15)
        z = [np.trace(np.linalg.matrix_power(c, i)@np.linalg.matrix_power(b, r-i))
             for i in range(r+1)]
        ratios = np.array(z[1:])/z[:-1]
        assert np.min(np.diff(ratios)) >= -1.e-12
        assert np.max(ratios) <= 1
        tested += r-1
    print("RX4-10         straight lines", linecount, "restored faces", restored,
          "cube inequalities", cubes(), "Bessel comparisons", bessel_checks(),
          "noncommuting log-convexity checks", tested)


def q8_group():
    units = np.vstack([np.eye(4), -np.eye(4)])
    mult = np.rint(mul(units[:, None, :], units[None, :, :])@units.T).argmax(-1)
    inv = np.rint(inverse(units)@units.T).argmax(-1)
    assert mult[1, 2] != mult[2, 1] and (mult[inv, np.arange(8)] == 0).all()
    assert (mult[mult[:, :, None], np.arange(8)] ==
            mult[np.arange(8)[:, None, None], mult]).all()
    return units, mult, inv


def q8_cycle():
    # Cycles with independently fixed left and right transports.
    units, mult, inv = q8_group()
    rng = np.random.default_rng(9844)
    w = np.exp(-2*(1-units[:, 0]))
    w /= w.mean()
    g = np.arange(8)
    p = w[mult[g[:, None], inv[g]]]/8
    checks = 0
    for size in (4, 5, 13):
        p0 = np.linalg.matrix_power(p, size)
        for _ in range(12):
            xy = rng.integers(0, 8, size=(size, 2))
            trans = np.eye(8)
            x, y = 0, 0
            for a, b in xy:
                x, y = mult[x, a], mult[y, b]
                trans = trans @ (w[mult[mult[mult[a, g], inv[b]], inv[g[:, None]]]]/8)
            close(trans, p0[g[:, None], mult[mult[x, g], inv[y]]])
            checks += 1
    return checks


def q8_integrals():
    """A one-vertex three-direction lattice with three magnetic commutators."""
    units, mult, inv = q8_group()
    vertices = np.array(list(product(range(8), repeat=3)))
    orbits = mult[mult[np.arange(8)[:, None, None], vertices],
                  inv[:, None, None]] @ np.array([64, 8, 1])
    idx, sizes = np.unique(orbits.min(0), return_counts=True)
    x = vertices[idx]
    n = len(x)
    mag = np.zeros(n)
    for j, i in ((0, 1), (1, 2), (2, 0)):
        a, b = x[:, j], x[:, i]
        mag += 1-units[mult[mult[a, b], inv[mult[b, a]]], 0]
    co = mult[mult[np.arange(8)[:, None, None], x], inv[:, None, None]]
    el = np.empty((3, 8, n, n))
    for i in range(3):
        el[i] = 1-units[mult[x[:, i, None], inv[co[:, None, :, i]]], 0]

    def layer_matrices(beta, read_faces=False):
        half = np.exp(-.5*beta*mag)*np.sqrt(sizes/len(vertices))
        factor = np.outer(half, half)
        layers = [factor]
        for i in range(3):
            layers.append(factor*np.exp(-beta*el[:i+1].sum(0)).mean(axis=0))
        assert np.linalg.norm(layers[1]@layers[2]-layers[2]@layers[1]) > 1.e-18
        for z in layers:
            close(z.T, z)
            assert np.linalg.eigvalsh(z)[0] >= -1.e-12
        norm = np.linalg.eigvalsh(layers[-1])[-1]
        if read_faces:
            # The three possible normalized fundamental traces are -1, 0 and 1.
            bins = []
            for i in range(3):
                base = np.exp(-beta*el[:i].sum(0))
                bins.append([factor*(base*(1-el[i] == z)).mean(0)/norm
                             for z in (-1, 0, 1)])
            return [z/norm for z in layers], np.asarray(bins)
        return [z/norm for z in layers]

    return n, layer_matrices


def measure_checks():
    classes, sample = q8_integrals()
    ws = [Q(0), Q(1, 45), Q(43, 35), Q(29, 15), Q(8, 3)]
    probs = [(ws[i+1]-ws[i])/ws[-1] for i in range(4)]
    assert sum(probs) == 1 and all(p > 0 for p in probs)
    count = 0
    for beta in (log(2), log(4), log(7)):
        layers = sample(beta)
        t = layers[-1]
        d, u = np.linalg.eigh(t)
        d = np.maximum(d, 0)
        a = np.stack([u.T@mat@u for mat in layers])

        def gram(h, l):
            return np.einsum("ijk,pjk,j,k->ip", a, a, d**(h-1), d**(l-1))

        def z(k):
            return np.sum(d**k)

        def log_rank(k):
            return 2*log(z(k))-log(z(2*k))

        vals = []
        for h in (4, 8, 16, 32, 64):
            f = gram(h, h)
            close(f[-1, -1], z(2*h))
            close(f[1, -1], np.trace(layers[1]@np.linalg.matrix_power(t, 2*h-1)))
            single = a.diagonal(axis1=1, axis2=2)@(d**(h-1))
            close(single[-1], z(h))
            close(single[0]**2, f[0, 0])
            bstar = log(f[-1, -1]*f[0, 0]/f[0, -1]**2)
            assert bstar >= log(z(2*h))-1.e-11
            signed, ang, y = 0., 0., []
            root = d**((h-1)/2)
            vec = (a*np.outer(root, root)).reshape(len(a), -1)
            vec /= np.linalg.norm(vec, axis=1)[:, None]

            def angle(i, j):
                # The chord remains accurate even when the cosine rounds to one.
                return 2*np.arcsin(np.linalg.norm(vec[i]-vec[j])/2)

            for i in range(len(a)-1):
                p = f[i+1, i]/f[i, i]
                pp = f[i+1, i+1]/f[i, i+1]
                q = f[i+1, i+1]/f[i, i]
                assert -1e-12 <= p <= pp+1e-12 <= 1+1.e-10
                r = max(0., pp/p-1)
                close(q, p*pp)
                close(r, (q-p*p)/(p*p))
                close(np.tan(angle(i, i+1))**2, r)
                close(pp-p, sqrt(q)*r/sqrt(1+r))
                assert pp-p >= sqrt(q)*angle(i, i+1)**2-1.e-12
                ang += angle(i, i+1)
                p1 = single[i+1]/single[i]
                y.append(2*log(p1)-log(p)-log(pp))
                lo = min(p1, sqrt(q))
                assert -2*max(0, pp-p1) <= lo*y[-1]+1.e-12
                assert lo*y[-1] <= 2*max(0, p1-p)+1.e-12
                signed += log(f[i+1, -1]/f[i, -1])-log(f[i+1, 0]/f[i, 0])
                count += 1
            close(signed, bstar)
            close(np.cos(angle(0, -1)), exp(-bstar/2))
            assert angle(0, -1) <= ang+1.e-12
            close(sum(y), log_rank(h))
            vals.append(sum(y))
        mix = float(ws[-1])*sum(float(p)*(v-vals[-1]) for p, v in zip(probs, vals))
        exact = sum(float(w)*(2*log(z(h))-3*log(z(2*h))+log(z(4*h)))
                    for w, h in zip(ws[1:], [4, 8, 16, 32]))
        close(mix, exact)
        for h, l in ((2, 64), (4, 8), (3, 7)):
            xx, yy, xy = [gram(b, c) for b, c in ((h, h), (l, l), (h, l))]
            s = xy.diagonal()/np.sqrt(xx.diagonal()*yy.diagonal())
            close(s[0], 1)
            close(s[-1], z(h+l)/sqrt(z(2*h)*z(2*l)))
            prod, loss = 1., 0.
            for i in range(len(a)-1):
                ratios = []
                for f in (xx, yy, xy):
                    p = f[i+1, i]/f[i, i]
                    pp = f[i+1, i+1]/f[i+1, i]
                    assert 0 < p <= 1+1.e-12 and 0 < pp <= 1+1.e-12
                    ratios.append(p*pp)
                h_i = ratios[-1]/sqrt(ratios[0]*ratios[1])
                close(h_i, s[i+1]/s[i])
                prod *= h_i
                loss += max(0., 1-h_i)
            close(prod, s[-1])
            assert 1-s[-1] <= loss+1.e-11
    print("RX11-24        Q8 classes", classes, "activation ratios", count,
          "transported cycles", q8_cycle())


def sign_control():
    d = 64
    a, b = 2, 64
    t, w = Q(1, 2), Q(d-1, d)
    rho = Q(1, 2*d)
    # Entries for inner diagonal, inner off-diagonal, across, and last diagonal.
    p0 = [Q(1, d)]*4
    p1 = [Q(1, d-1), Q(1, d-1), Q(0), Q(1)]
    identity = [Q(1), Q(0), Q(0), Q(1)]
    for u, v, i in zip(p0, p1, identity):
        s = u+t*(v-u)
        z = s+w*(i-v)
        assert u >= rho*s >= rho*rho*z > 0

    def affinity_squared(extra):
        def tr(order):
            return 1+t**order+extra*w**order
        return tr(a+b)**2/(tr(2*a)*tr(2*b))

    s, x = affinity_squared(0), affinity_squared(d-2)
    assert 0 < s < x < 1
    print("RX22 sign      normalized overlap increases", sqrt(s), "to", sqrt(x))


def bounded_log_checks():
    # Use a mild lower endpoint in the numerical control to keep the sums small.
    c = .25

    def f(x):
        r = (x-c)/c
        return np.where(x >= c, np.log(np.maximum(x, c)),
                        log(c)+r-.5*r*r+r**3/3)

    def coeff(m):
        x = np.arange(m+1)/m
        f2 = np.where(x >= c, -1/np.maximum(x, c)**2, -1/c**2+2*(x-c)/c**3)
        return f(x)-x*(1-x)*f2/(2*m)

    def integral(probs, p):
        n = len(probs)-1
        return sum(v*comb(n, k)*p**k*(1-p)**(n-k) for k, v in enumerate(probs))

    n = 0
    for m in (2, 3, 7, 12, 27, 56, 112):
        y, z = coeff(m), coeff(2*m)
        elevated = []
        for k in range(2*m+1):
            weights = [comb(k, j)*comb(2*m-k, m-j) for j in range(m+1)]
            assert sum(weights) == comb(2*m, m)
            elevated.append(sum(w/comb(2*m, m)*g for w, g in zip(weights, y)))
        diff = z-np.asarray(elevated)
        if m*c >= 1:
            assert np.max(abs(diff)) <= 14*(m*c)**(-1.5)+72*(m*c)**(-2)
        for p in (c, .39, .5, .71, .98, 1.):
            close(integral(z, p), integral(y, p)+integral(diff, p))
            n += 1
    for p in (.05, .2, .66, .95):
        count = np.arange(1., 3000.)
        terms = p*(1-p)**(count-1)
        costs = np.cumsum(1/count)-1/count
        close(terms@costs, -log(p))
        close(terms@(costs**2)-log(p)**2, np.sum((1-p)**count/count**2))
    kappa = exp(-1.5)/125
    assert -2*log(kappa)+11/6+3/32 < 15
    assert (14*16**(-1.5)+72*16**(-2))/(1-2**(-1.5)) < 1
    assert 1+2*(1-2**(-1.5))/(1-2**(-.5)) < 6
    print("RX25-26        hypergeometric telescoping checks", n)


def spin_checks():
    _, sample = q8_integrals()
    d = np.arange(1, 90)
    phi = np.stack(((-1.)**(d-1), np.array([0., 1., 0., -1.])[d % 4]/d,
                    np.ones_like(d)), axis=1)
    count = 0
    for beta in (log(2), log(4), log(7)):
        omega = 2*d*d*ive(d, beta)/beta
        close(omega.sum(), 1.)
        close(omega@phi, np.exp(-beta*np.array([2., 1., 0.])))
        cap = 1+int(np.ceil((exp(1)-1)*beta+5*log(3+2)))
        assert omega[d > cap].sum() <= 5**(-5)
        layers, bins = sample(beta, read_faces=True)
        for i, b in enumerate(bins):
            close(b.sum(axis=0), layers[i])
            close((omega@phi)@b.reshape(3, -1), layers[i+1].ravel())
            # On Q8 these are restrictions of normalized SU(2) characters.
            for row in phi[:4]:
                mat = np.einsum("d,dij->ij", row, b)
                assert np.linalg.eigvalsh(mat)[0] > -1.e-12
            for h in (3, 8, 16):
                left = b@np.linalg.matrix_power(layers[-1], h-1)
                j = np.einsum("ijk,lkj->il", left, left)
                j /= j.sum()
                cross = phi@j@phi.T
                mu = cross[0]
                cov = cross - np.outer(mu, mu)
                assert cross.min() > -1.e-11 and cross.max() < 1.+1.e-11
                assert np.linalg.eigvalsh(cov)[0] > -1.e-10
                w = np.exp(-beta*np.array([2., 1., 0.]))
                var = w@j@w-(w@j.sum(1))**2
                close(omega@cov@omega, var)
                assert var <= omega@cov.diagonal()+1.e-12
                bits = np.triu(np.ones((3, 3)))
                probs = np.diff(np.r_[0., w])
                close(probs@bits, w)
                bit_cov = bits@j@bits.T-np.outer(bits@j.sum(1), bits@j.sum(1))
                assert np.linalg.eigvalsh(bit_cov)[0] > -1.e-11
                psi = probs@bit_cov.diagonal()
                assert var <= psi+1.e-12
                ind = np.outer(j.sum(1), j.sum(0))
                close(2*psi, ((ind-j)*np.abs(w[:, None]-w)).sum())
                flip = w[:, None]*j
                flip /= flip.sum()
                v = flip.sum(0)-j.sum(0)
                assert max(0., w@v) <= probs@np.maximum(0., bits@v)+1.e-12
                for row, target in zip(bits, bit_cov.diagonal()):
                    delta = row[:, None]-row
                    close(.5*np.einsum("ab,cd,ac,bd", j, j, delta, delta), target)
                count += 1
    assert Q(16, 3)*2048*Q(3, 2**15) == 1
    eps = np.tan(2**-28)**2
    assert (1+eps)**8*eps <= 2**-53
    print("RX27-32        Q8 spin and bit checks", count, "representation dimensions", len(d))


if __name__ == "__main__":
    score_window()
    gap_bound()
    interpolation_checks()
    measure_checks()
    sign_control()
    bounded_log_checks()
    spin_checks()
    print("RX checks passed")
