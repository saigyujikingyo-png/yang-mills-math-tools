"""Time-layer, moment and affinity tests. CPython 3, NumPy only.

The finite Wilson example is Z2 on 2 x 2 x time.  Integers check layer
deletion including the Haar normalizations.  Float computations are
separate diagnostics, not interval estimates on a continuum theory.
"""
import math
from fractions import Fraction as Fr
from itertools import product
import numpy as np


def close(a, b, tol=5e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol, equal_nan=False)


def make_table():
    # Each orbit has 8 representatives among 256 sign configurations.
    vertices = [(i, j) for i in (0, 1) for j in (0, 1)]
    edges = [(i, vertices.index((x ^ (k == 0), y ^ (k == 1))))
             for i, (x, y) in enumerate(vertices) for k in range(2)]
    X = np.array(list(product((1, -1), repeat=8)), dtype=np.int64)
    G = np.array([[g[i]*g[j] for i, j in edges]
                  for g in product((1, -1), repeat=4) if g[0] == 1])
    root = np.all(X[:, [0, 1, 2]] == 1, axis=1)
    A = X[root]
    assert A.shape == (32, 8)
    assert np.unique((A[:, None]*G).reshape(-1, 8), axis=0).shape == X.shape
    plaquettes = []
    for i in range(4):
        ex, ey = 2*i, 2*i+1
        sq = [ex, 2*edges[ex][1]+1, 2*edges[ey][1], ey]
        plaquettes.append(X[:, sq].prod(axis=1))
    mag = np.asarray(plaquettes)
    m = (mag > 0).sum(axis=0)
    assert (m % 2 == 0).all()
    # A positive face carries weight 3, a negative one weight 1.
    # This differs by a common per-layer scalar from the price convention.
    root_m = 3**(m[root]//2)
    ends = root_m[:, None]*root_m[None, :]
    # Set the time links in the first gap to +1 by Haar change of variables.
    # The time links in the second gap now carry the true product k.
    C = (A[:, None]*G).reshape(-1, 8)
    bypass = (8 + A @ C.T)//2
    first = (8 + A @ X.T)//2
    last = (8 + C @ X.T)//2
    T = ends * (3**bypass).reshape(32, 32, 8).sum(axis=2)  # denominator 256
    assert np.array_equal(T.T, T)
    # Count, for each pair of endpoints, old 20 and new 8 plaquettes.
    hist = np.zeros((32, 32, 21, 9), dtype=np.int64)
    for i in range(32):
        old = first[i] + m + last
        ind = (np.arange(256)//8)[:, None]*189 + old*9 + bypass[i, :, None]
        hist[i] = np.bincount(ind.ravel(), minlength=32*189).reshape(32, 21, 9)
    assert (hist.sum(axis=(2, 3)) == 2048).all()
    u, v = np.meshgrid(np.arange(21), np.arange(9), indexing="ij")
    def exact(s):
        w = 3**(v if s else u)
        return ((hist.astype(object)*w.astype(object)).sum(axis=(2, 3))
                * ends.astype(object))
    # Both formulae are integer identities, including both time-link averages.
    assert np.array_equal(exact(0), T.astype(object) @ T.astype(object))
    assert np.array_equal(exact(1), 256*T.astype(object))
    def change(s):
        delta = math.log(3.)*(v-u)
        w = 3.**(u+s*(v-u))
        return tuple(ends*np.einsum("ijab,ab->ij", hist, y)/65536.
                     for y in (w, w*delta))

    # Alternative path using only elementary plaquettes, (28). Normalize the
    # first electric layer before forming the derivative near s = 0.
    k = (8 + np.einsum("ie,je,ke->ijk", A, A, G))//2
    lim = np.eye(32)
    raw_e = (3.**k).sum(axis=2)/256
    def elementary(s):
        if s > 0:
            w = 3.**((k-8)/s)
            dw = w*((8-k)*math.log(3.)/s**2)
            a = w.sum(axis=(1, 2))[:, None]
            da = dw.sum(axis=(1, 2))[:, None]
            P = w.sum(axis=2)/a
            J = dw.sum(axis=2)/a-P*da/a
        else:
            P = lim
            J = np.zeros_like(P)
        mag_s = 3.**(s*m[root])
        base = ends*((P*mag_s) @ raw_e)
        ds = ends*(((J+P*(m[root]*math.log(3.)))*mag_s) @ raw_e)
        return base, ds
    close(elementary(0)[0], T/256.)
    close(elementary(1)[0], (T/256.) @ (T/256.)/(3.+1)**8 * 256.)
    magnetic_blindness(T, mag[:, root])
    return T, change, elementary, mag[0, root]


def magnetic_blindness(T, squares):
    """Separate the trivial flux character sector by integer powers."""
    T = T.astype(object)
    cl = np.all(squares[:, :, None] == squares[:, None, :], axis=0).astype(object)
    assert int(np.trace(cl)) == 32 and np.array_equal(cl @ cl, 4*cl)
    assert np.array_equal(T @ cl, cl @ T)
    assert np.array_equal(cl*squares[0, :, None], cl*squares[0, None, :])
    ones = np.ones(len(T), dtype=object)
    # The positive Perron vector lies in Range(cl); the orthogonal
    # complement is "dark" for the plaquette acting on that vector.
    test = np.linalg.matrix_power(T, 20) @ ones
    lower = Fr(int(test @ T @ test), int(test @ test))
    power = 16
    R = np.linalg.matrix_power(T, power)
    total = int(np.trace(R))
    seen = Fr(int(np.trace(cl @ R)), 4)
    dark = total-seen
    assert 0 < (seen-lower**power)*8**power < lower**power
    assert 3**power*dark > 24*total
    print("magnetic occupied-sector excited ratios < 1/8, orthogonal maximum > 1/3")


def exact_ratios(T):
    T = T.astype(object)
    def power(n):
        return np.linalg.matrix_power(T, n)
    for n in (4, 6, 8, 12, 16):
        A, B = power(n), power(n-1)
        z, b, c = (int((U*V).sum()) for U, V in ((A, A), (A, B), (B, B)))
        assert [z, b, c] == [int(np.trace(power(i))) for i in (2*n, 2*n-1, 2*n-2)]
        assert z*c > b*b > 0
        mean = sum(Fr(int(x*x), z)*Fr(int(y), int(x))
                   for x, y in zip(A.flat, B.flat))
        rel = sum(Fr(int(x*x), z)*(Fr(int(y), int(x))-mean)**2
                  for x, y in zip(A.flat, B.flat))/mean**2
        assert mean == Fr(b, z) and 1+rel == Fr(z*c, b*b)
        for r in (1, 256, 10000, 10**6):
            den = z+2*r*b+r*r*c
            p = Fr(r*b, den)
            hi = Fr(r*r*c, den)
            cov = hi-(p+hi)**2
            assert cov > 0 and cov/(p*p) == rel
        print("Z2 integer cross check", 2*n, "relative variance", float(rel))


def unit(M):
    return M/np.linalg.norm(M)


def path_check(T, change, elementary):
    T = T/256.
    T /= np.linalg.eigvalsh(T)[-1]
    def HS(X, Y):
        return float(np.sum(X*Y))
    def sample(C, s, left, right):
        V, dV = C(s)
        W = left @ V @ right
        dW = left @ dV @ right
        norm = np.linalg.norm(W)
        U = W/norm
        dU = (dW-U*HS(U, dW))/norm
        return U, dU

    def length(C, left, right, order, cross=False):
        x, w = np.polynomial.legendre.leggauss(order)
        data = [sample(C, .5*(s+1), left, right) for s in x]
        arc = sum(.5*z*np.linalg.norm(v) for z, (_, v) in zip(w, data))
        if not cross:
            return arc
        delta = 0.
        for a, (u, du) in zip(w, data):
            for b, (v, dv) in zip(w, data):
                p = HS(u, v)
                delta += .25*a*b*(HS(du, dv)/p-HS(du, v)*HS(u, dv)/p**2)
        return arc, delta

    for n in (4, 6, 8, 12):
        L = (n-2)//2
        A = np.linalg.matrix_power(T, L)
        B = np.linalg.matrix_power(T, n-2-L)
        V, W = map(unit, (np.linalg.matrix_power(T, n), np.linalg.matrix_power(T, n-1)))
        aff = HS(V, W)
        hell = np.linalg.norm(V-W)
        angle = math.acos(aff)
        close(hell**2, 2-2*aff)
        logratio = -2*math.log(aff)
        for p in (0, L, n-2):
            a, b = np.linalg.matrix_power(T, p), np.linalg.matrix_power(T, n-2-p)
            for C, forward in ((change, True), (elementary, False)):
                v0, _ = sample(C, 0., a, b)
                v1, _ = sample(C, 1., a, b)
                close(v0, V if forward else W)
                close(v1, W if forward else V)
                s, delta = length(C, a, b, 80, True)
                close(delta, logratio, 5.e-9)
                assert s + 2.e-9 >= angle >= hell - 1.e-12
                if p == L:
                    print("layer", 2*n, C.__name__, "H", hell, "angle", angle,
                          "length", s, "two-parameter residual", abs(delta-logratio))
        # For a balanced half-kernel sum, the two unit vectors add with
        # relative coefficient 1. The Euclidean tangent norm squared equals
        # the marginal Bernoulli covariance. Integrate on a compact interval.
        def blend(t):
            return (1-t)*V+t*W, W-V
        e = np.eye(32)
        close(length(blend, e, e, 20), angle)
        _, deriv = sample(blend, .5, e, e)
        close(HS(deriv, deriv)/16, .25*math.tanh(logratio/4))


def band_check(T, signs):
    lam, vec = np.linalg.eigh(T/256.)
    assert lam[0] > 0
    lam /= lam[-1]
    E = -np.log(lam)
    freq = E[None, :]-E[:, None]
    mask = (freq >= 2.) & (freq < 2.5)
    U = vec.T @ (signs[:, None]*vec)
    assert np.sum(U[(E > .01) & (E < 1.75), -1]**2) < 1.e-20
    tests, worst = 0, 0.
    for R in (8, 12, 16, 24):
        for w in (1, 2):
            alpha = 1-2*w/R
            L = R-2*w
            nu = lam**R
            Z = nu.sum()
            nu /= Z
            B = (lam[:, None]**w)*U
            C = (lam[:, None]**L) * (B.T**2)/Z
            Cr = (lam[None, :]**L) * (B.T**2)/Z
            q = C[mask].sum()
            assert q > 1.e-8
            g, lo = freq[mask].max(), freq[mask].min()
            close(Cr[mask], C[mask]*np.exp(-L*freq[mask]))
            var = nu @ ((E - nu @ E)**2)
            assert math.sqrt(var) >= lo*q**(.5/alpha)/(1+math.exp(R*g/2))
            for t in (1., .5*R, R-2, R-.1, R+.1, R+2, 2.*R):
                nt = lam**t
                nt /= nt.sum()
                H = np.linalg.norm(np.sqrt(nu)-np.sqrt(nt))
                lb = q**(.5/alpha)*(-math.expm1(-abs(R-t)*lo/2))/(1+math.exp(min(t,R)*g/2))
                assert H >= lb > 0
                worst = max(worst, lb/H)
                close(1-H**2/2, (lam**((R+t)/2)).sum()/math.sqrt(Z*(lam**t).sum()))
                tests += 1
    print("band and curvature", tests, "max lower bound / true H", worst)


def centered_curvature():
    """Test the interpolation at one center. Use a prescribed center law."""
    rng = np.random.default_rng(4463928)
    def displacement(probs, E, h):
        logp = np.log(probs)
        J = np.logaddexp.reduce(logp+h*E) + np.logaddexp.reduce(logp-h*E)
        return np.arccosh(np.exp(.5*max(0., J)))/h
    for n in range(2, 37):
        for _ in range(8):
            E = rng.uniform(-2, 2, n)
            mass = rng.uniform(.01, 1, n)
            mass /= mass.sum()
            std = np.sqrt(mass @ (E-mass @ E)**2)
            small = displacement(mass, E, .05)
            large = displacement(mass, E, 1.5)
            assert std <= small + 1e-11 and small <= large + 1e-11
    for j in range(1, 11):
        for h in (.05, .5, 3., 7.):
            close(displacement(np.array([.5,.5]), np.array([0., .25*j]), h), .125*j)
    print("fixed-center comparisons", 280, "equal-probability pairs", 40)


def spectator():
    # M slow local bits times one common fast bit.  The formulas use expm1
    # to avoid underflow in the band and log1p to stay near the shared mass.
    for R in (8, 16, 32, 64, 128):
        M, t, g = R**3, float(R//2), .75
        d = math.exp(-R*R)  # negligible beyond binary64 for R >= 32
        def gap(e):
            # log(1+ (exp(-t e) + exp(-(2R-t)e) - 2exp(-R e)) / ... )
            return math.log1p(math.exp(-e*t)*math.expm1(-(R-t)*e)**2 /
                              (1+math.exp(-R*e))**2)
        J = gap(g)+M*gap(d)
        q = math.exp(-g-d)/((1+math.exp(-R*g))*(1+math.exp(-R*d)))
        assert q > .2
        assert J <= math.exp(-t*g)+M*(R*d)**2
        assert J > 0
        print("slow signs", M, "band mass at least", q, "J exp(gt)/M", J*math.exp(g*t)/M)


def main():
    T, change, elementary, signs = make_table()
    exact_ratios(T)
    path_check(T, change, elementary)
    band_check(T, signs)
    centered_curvature()
    spectator()


if __name__ == "__main__":
    main()
