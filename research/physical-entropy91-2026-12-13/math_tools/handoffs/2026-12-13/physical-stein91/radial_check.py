"""Independent quadratures for the spherical and Gaussian paths.

These are floating-point diagnostics.  They are not interval proofs.
"""
import numpy as np
from scipy.special import roots_legendre, roots_hermitenorm, iv, kv, logsumexp


def gl(n, b=1.):
    x, w = roots_legendre(n)
    return (x+1)*b/2, w*b/2


def semi(n):
    a = np.arange(1, n+1) * np.pi / (n+1)
    return np.cos(a), 2*np.sin(a)**2/(n+1)


def mass(r):
    return 2 * iv(1, r)/r


def radius(g, n=100):
    r, w = gl(n, g)
    # The Wronskian gives a representation independent of the nested integral.
    w *= r * iv(1, r) * (kv(1, r) - iv(1, r) * kv(1, g)/iv(1, g))
    assert np.all(w >= 0)
    assert abs(w.sum() - g*iv(2, g)/(2*iv(1, g))) < 3e-11
    return r, w


def one(g):
    """A noncommuting four-element support, first two S^3 coordinates."""
    p = np.array([[.08, .24, .12, .02], [.23, .01, .14, .16]])
    q = np.array([[1, 0], [-1, 0], [0, 1], [0, -1]])
    v, w = gl(36)
    angle = np.arange(192) * (2*np.pi/192)
    points = (np.sqrt(v)[:, None, None] * np.stack((np.cos(angle),
              np.sin(angle)), axis=-1)[None]).reshape(-1, 2)
    wt = np.repeat(w / len(angle), len(angle))
    dots = points @ q.T
    def read(r):
        k = np.exp(r*dots)/mass(r)
        m = k @ p.T
        total = m.sum(axis=1)
        f = ((k * p.sum(axis=0)) @ q) / total[:, None]
        value = 0.
        for j in range(2):
            a = ((k*p[j]) @ q) / m[:, j:j+1]
            value += wt @ (m[:, j] * np.sum((a-f)**2, axis=1))
        info = wt @ np.sum(m * np.log(m/(total[:, None] * p.sum(axis=1))), axis=1)
        return info, value
    r, w = radius(g)
    exact = read(g)[0]
    ans = sum(wi*read(ri)[1] for ri, wi in zip(r, w))
    assert abs(exact-ans) < 3e-11
    return exact, abs(exact-ans)


def two(g, h):
    p = np.array([[.02, .46], [.31, .21]])
    signs = np.array([1., -1.])
    def nodes(b, full):
        u, v = semi(48)
        t, w = radius(b, 52) if full else (np.array([b]), np.array([1.]))
        a = np.outer(t, u).ravel()[:, None]
        k = np.exp(a * signs) / np.repeat(mass(t), len(u))[:, None]
        return k, np.outer(w, v).ravel()
    k, w = nodes(g, False)
    l, v = nodes(h, False)
    f = k @ p @ l.T
    ind = np.outer(k @ p.sum(axis=1), l @ p.sum(axis=0))
    actual = w @ (f*np.log(f/ind)) @ v
    k, w = nodes(g, True)
    l, v = nodes(h, True)
    total = wrong = 0.
    for i in range(0, len(k), 128):
        a = k[i:i+128]
        m = a @ p @ l.T
        co = (a @ (p*np.outer(signs, signs)) @ l.T -
              (a @ (p*signs) @ l.T) * (a @ (p*signs[:, None]) @ l.T)/m)
        total += 2*(w[i:i+128] @ (co**2/m) @ v)
        wrong += 2*(w[i:i+128] @ (co**2/m**2) @ v)
    assert abs(total-actual) < 3e-9
    assert abs(wrong-actual) > .001
    return actual, abs(total-actual)


def gaussian(g):
    # A sphere-embedded two-point output.  Check the extra information carried
    # by a common midpoint, then integrate the conditional mean difference.
    p = np.array([[.30, .12], [.04, .54]])
    s = np.array([-1., 1.])
    k = np.exp(g*np.outer(s, s)) / (2*np.cosh(g))
    y = p @ k
    iy = np.sum(y*np.log(y/np.outer(y.sum(1), y.sum(0))))
    # X and F=Q+Y
    pf = np.array([[u*k[0, 0], u*k[0, 1]+v*k[1, 0], v*k[1, 1]] for u, v in p])
    atoms = np.array([-2., 0., 2.])
    z, w = roots_hermitenorm(148)
    w /= np.sqrt(2*np.pi)
    def read(t):
        zz = np.sqrt(t)*z[:, None]
        b = np.exp(zz*atoms-t*atoms**2/2)
        f = b @ pf.T
        fx = f.sum(1)
        score1 = (b*atoms) @ pf.T / f
        score0 = (b*atoms) @ pf.sum(0) / fx
        value = w @ np.sum((score1-score0[:, None])**2*f, axis=1)/2
        info = w @ np.sum(f*np.log(f/(fx[:, None]*pf.sum(1))), axis=1)
        return info, value
    ir = read(g)[0]
    r, v = gl(56, g)
    check = sum(x*read(t)[1] for x, t in zip(v, r))
    assert iy <= ir + 1e-12 and abs(ir-check) < 3e-9
    return iy, ir, abs(ir-check)


def stein():
    rng = np.random.default_rng(2047)
    checks = 0
    for _ in range(30):
        p = rng.random((3, 4, 5))  # A X U
        p /= p.sum()
        f = rng.uniform(-1, 1, (3, 4, 5, 4))
        mu = p.sum(2)
        pa = p.sum(axis=(1, 2))
        u = rng.uniform(-1, 1, (3, 4))
        v1 = np.sum(p[..., None] * f, axis=2)/mu[..., None]
        v0 = np.sum(v1 * mu[..., None], axis=1) / pa[:, None]
        current = f - u[:, None, None, :]
        for _ in range(4):
            h = p / mu[..., None]
            K = .3*np.eye(5)[None, None] + .7*h[:, :, None, :]
            next_value = K @ current
            base = np.sum(mu[..., None] * (v1-v0[:, None])**2)
            pred = np.sum(pa[:, None]*(v0-u)**2)
            error = np.sum(p[..., None] * (next_value - (v1-u[:, None])[:, :, None, :])**2)
            norm = np.sum(p[..., None]*next_value**2)
            assert abs(norm-base-pred-error) < 2e-12
            products = current @ current.swapaxes(-2, -1)
            pair = (K.swapaxes(-2, -1) * p[:, :, None]) @ K
            stage = np.sum(products * pair)
            assert abs(norm-stage) < 2e-12
            loss = .5*np.sum(pair * np.sum((current[:, :, :, None]-current[:, :, None])**2, axis=-1))
            assert abs(np.sum(p[..., None] * current**2) - norm - loss) < 2e-12
            current = next_value
            checks += 1
    return checks


def rectangular():
    # Four independent families of positive one-dimensional transfers.
    # The pressure is symmetric. All extensive quantities are computed afresh.
    E = np.array([0., .011, .3, .72, 1.4, 4.])
    S = lambda v: logsumexp(-v*E)
    avg = lambda t: np.sum(E*np.exp(-t*E-S(t)))
    p = lambda box: sum(S(t)/t for t in box)
    count = 0
    for s in (4, 8, 12):
        for T in range(s+4, 49, 4):
            for R in range(T+4, 69, 4):
                box = [s, T, T, T]
                star = p(box)
                box[0] = R
                first = p(box)
                Hs = T**3 * (S(s)+s*avg(s))
                d = (S(R)-S(s)+(R-s)*avg(s))/R
                start = d + star - first
                assert abs(start - (1-s/R)*Hs/(s*T**3)) < 1e-12
                for i in range(1, 4):
                    L = T/(T-s)
                    old = p(box)
                    w = s/(1-(T-s)/R)
                    box[i] = w
                    empty = p(box)
                    box[i] = R
                    new = p(box)
                    x = R/(T-s)
                    explicit = x*d*T/R + (S(R)+(x-1)*S(w)-x*S(T))/R
                    d = L*d + new + (L-1)*empty - L*old
                    assert abs(d-explicit) < 1e-11
                    assert -1e-11 <= d and d + star-new <= start*L**i + 1e-11
                upper = (1-s/R)*(L**3*avg(s)+(L**3-1)*S(s)/s)
                assert d <= start*L**3+p(box)-star+1e-11 <= upper+2e-11
                count += 1
    return count


def test():
    vals = [one(g) for g in (.5, 2.1, 5.)]
    duo = two(1.13, 1.53)
    gauss = gaussian(1.22)
    print("Radial maximum absolute discrepancies", max(v[1] for v in vals), duo[1],
          gauss[2], "Gaussian original, midpoint", *gauss[:2])
    print("Stein", stein(), "orthogonal decompositions, rectangles", rectangular())


if __name__ == "__main__":
    test()

