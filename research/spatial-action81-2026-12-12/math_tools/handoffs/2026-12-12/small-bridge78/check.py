"""Numerical and rational consistency tests for the semisimple axial bridge."""
import os
import re
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

rng = np.random.default_rng(210078)
root = Path(__file__).resolve().parent
norm = np.linalg.norm


def star(z):
    return z.swapaxes(-1, -2).conj()


def bracket(x, y):
    return x@y - y@x


def skew(n, shape):
    z = rng.normal(size=shape+(n, n)) + 1j*rng.normal(size=shape+(n, n))
    z = (z-star(z))/2
    return z-np.trace(z, axis1=-1, axis2=-2)[..., None, None]*np.eye(n)/n


def exp_skew(z):
    e, v = np.linalg.eigh(-1j*z)
    return (v*np.exp(1j*e[..., None, :])) @ star(v)


def rates():
    r, nu, b = F(2, 3), F(7, 10), F(1, 5)
    assert 1-r/2 == r and r/2 < nu/2
    assert min(2-nu-2*b, 2-3*nu/2-b) == F(3, 4)
    assert min(2-2*nu+b/2, 1-nu+F(1, 2)) == nu
    assert min(2-2*b-nu, 4-8*b-2*nu, 3-2*b-2*nu) == F(9, 10)
    assert min(2-b-nu, 2-3*nu/2) == F(19, 20)
    assert min(2*r, r+F(1, 2), F(1)) > nu
    print("exact exponents, target margin", nu-r)


def slow():
    # A scalar quartic model checks the measure change, the contact factors,
    # the dilation identity with a hard boundary, and spectral Jensen.
    kappa = .42
    n = 10
    radius = 1.45
    grid, weights = np.polynomial.legendre.leggauss(100)
    u, weights = radius*grid, radius*weights
    v = np.concatenate([[0.], u])
    measure = np.concatenate([[1.], weights])
    q = v**4/4
    cost = (v[:, None]-v[None, :])**2/kappa
    potential = kappa*(q[:, None]+q[None, :])/2
    b = np.exp(-cost/2-potential) / np.sqrt(2*np.pi*kappa)
    b *= np.sqrt(measure[:, None]*measure[None, :])
    a = b[1:, 1:]
    e = b[0, 1:]
    spectrum = np.linalg.eigvalsh(a)
    assert spectrum.min() > -1e-14
    f = np.sqrt(weights)*np.exp(-u**2/2)
    f /= norm(f)
    assert f@np.linalg.matrix_power(a, n-2)@f >= (f@a@f)**(n-2)-1e-13
    scaled_mass = np.sqrt(kappa)*(e@np.linalg.matrix_power(a, n-2)@e)
    w = v/np.sqrt(kappa)
    weights_w = measure.copy()
    weights_w[1:] /= np.sqrt(kappa)
    delta = (w[:, None]-w[None, :])**2
    kernel = np.exp(-delta/2-potential)/np.sqrt(2*np.pi)
    mark = delta+4*potential
    mass = np.array([1.])
    action = np.array([0.])
    for j in range(n):
        src = slice(0, 1) if j == 0 else slice(1, None)
        dst = slice(0, 1) if j == n-1 else slice(1, None)
        step = kernel[src, dst]*weights_w[dst]
        action = action@step + mass@(step*mark[src, dst])
        mass = mass@step
    assert abs(scaled_mass/mass[0]-1) < 2e-13
    assert action[0]/mass[0] < n-1
    # Heat expansion of Q for the unit-quaternion SU(2) bracket, gamma^2=8.
    x = rng.normal(size=(3, 3))
    noises = np.array(list(product([-1., 1.], repeat=9))).reshape(-1, 3, 3)

    def quartic(y):
        return sum(2*norm(np.cross(y[..., i, :], y[..., j, :]), axis=-1)**2
                   for i, j in combinations(range(3), 2))

    exact = quartic(x)+4*kappa*norm(x)**2+9*kappa**2
    # The mixed quartics here need only the second moment of each coordinate.
    assert abs(quartic(x+np.sqrt(kappa/2)*noises).mean()-exact) < 2e-12
    print("quartic quadrature, increment plus four times potential %.8f <= %d" %
          (action[0]/mass[0], n-1))


def radial():
    # Compute (Delta_h delta)/delta exactly for all indicated center splits.
    total = 0
    for n in range(2, 12):
        for k in range(1, n):
            x = [F(i*i+3*i) for i in range(n)]
            mean = sum(x)/n
            x = [v-mean for v in x]
            different = lambda i, j: (i < k) != (j < k)
            sums = [sum(1/(x[i]-x[j]) for j in range(n) if different(i, j))
                    for i in range(n)]
            diag = sum(s*s for s in sums)
            diag -= sum(1/(x[i]-x[j])**2 for i in range(n)
                        for j in range(n) if different(i, j))
            roots = sum(2*(sums[i]-sums[j])/(x[i]-x[j])
                        for i, j in combinations(range(n), 2) if not different(i, j))
            assert sum(sums) == 0 and diag+roots == 0
            # a/(2pi) has k low and n-k high entries.
            a = [F(k, n)-int(i < k) for i in range(n)]
            norm_a2 = sum(v*v for v in a)/n
            count = 2*k*(n-k)
            assert 2*n*n*norm_a2 == count
            trace = 2*sum(x[j]-x[i] for i in range(k) for j in range(k, n))
            assert trace == 2*n*sum(xi*ai for xi, ai in zip(x, a))
            total += 1
    print("exact Weyl harmonic and trace tests", total)


def radial_ambient(n, k):
    # Direct second derivatives in a basis of block Hermitian matrices.
    # The full identity direction is inert in the Sylvester operator.
    l = n-k

    def sylvester(x):
        return np.kron(x[:l, :l], np.eye(k)) - np.kron(np.eye(l), x[l:, l:].T)

    x = np.diag([3.]*l+[-3.]*k).astype(complex)
    x[:l, :l] += .3j*skew(l, ())
    x[l:, l:] += .3j*skew(k, ())
    inv = np.linalg.inv(sylvester(x))
    laplacian = 0j
    for i, j in product(range(n), repeat=2):
        if (i < l) != (j < l):
            continue
        v = np.zeros_like(x)
        if i == j:
            v[i, i] = 1.
        else:
            v[i, j] = (1. if i < j else 1j)/np.sqrt(2.)
            v[j, i] = v[i, j].conjugate()
        a = inv @ sylvester(v)
        laplacian += np.trace(a)**2-np.trace(a@a)
    assert abs(laplacian) < 3e-13
    return abs(laplacian)


def magnetic(n, k, s):
    # Derive the quadratic obstruction from actual 4^3 matrices.
    shape = (4, 4, 4)
    volume = np.prod(shape)
    l = n-k
    planes = list(combinations(range(3), 2))
    angle = 2*np.pi*(k/n-np.array([0.]*l+[1.]*k))
    gamma = np.broadcast_to(np.eye(n, dtype=complex), (3, n, n)).copy()
    gamma[0] = np.diag(np.exp(1j*s*angle/shape[0]))

    def semisimple():
        x = np.zeros_like(gamma)
        x[:, :l, :l] = skew(l, (3,))
        x[:, l:, l:] = skew(k, (3,))
        return x

    w = semisimple()
    w2 = semisimple()
    velocity = np.diag(np.exp(1j*.001*angle)-1)
    assert abs(np.vdot(velocity, bracket(w[0], w2[0]))) < 1e-13
    c = w/np.sqrt(volume)+1j*np.diag(angle)[None, :, :]*.06
    v = .2*skew(n, shape)
    x = np.stack([v-gamma[i]@np.roll(v, -1, i)@star(gamma[i])+c[i]
                  for i in range(3)], axis=-3)
    kw = np.stack([bracket(w[i], w[j])/volume for i, j in planes])
    h = .039
    kappa = (h*h/volume)**(1/3)
    u = np.sqrt(kappa)*w
    q = sum(norm(bracket(u[i], u[j]))**2 for i, j in planes)/(2*n)
    assert abs(volume*h*h*norm(kw)**2/(2*n)-kappa*q) < 1e-14

    def faces(z):
        edges = [z[..., i, :, :] for i in range(3)]
        return [(edges[i], np.roll(edges[j], -1, i), star(np.roll(edges[i], -1, j)),
                 star(edges[j])) for i, j in planes]

    e0 = np.broadcast_to(gamma, shape+gamma.shape)
    e1 = x@e0
    e2 = x@e1/2
    quad = []
    for a, b, c0 in zip(faces(e0), faces(e1), faces(e2)):
        f0 = np.eye(n)
        f1, f2 = np.zeros_like(f0), np.zeros_like(f0)
        for g0, g1, g2 in zip(a, b, c0):
            f0, f1, f2 = (f0@g0, f0@g1+f1@g0, f0@g2+f1@g1+f2@g0)
        assert norm(f1)+norm(f0-np.eye(n)) < 1e-12
        quad.append(f2)
    quad = np.stack(quad, axis=-3)

    def dft(y, inverse=False):
        fun = np.fft.ifftn if inverse else np.fft.fftn
        return fun(y, axes=(0, 1, 2))

    indices = np.indices(shape)
    shifts = [(indices[i][..., None, None]*2*np.pi +
               (s if i == 0 else 0)*(angle[:, None]-angle[None, :]))/shape[i]
              for i in range(3)]
    symbol = [1-np.exp(1j*t) for t in shifts]
    u = sum(abs(t)**2 for t in symbol)
    hess = dft(quad)
    curlstar = np.zeros_like(hess)
    for p, (i, j) in enumerate(planes):
        curlstar[..., i, :, :] += symbol[j].conj()*hess[..., p, :, :]
        curlstar[..., j, :, :] -= symbol[i].conj()*hess[..., p, :, :]
    pinv = np.zeros_like(hess)
    u = u[..., None, :, :]
    np.divide(-curlstar, u, out=pinv, where=u > 1e-13)
    correction = dft(pinv, True)
    assert norm(correction+star(correction)) < 1e-12
    assert norm(np.trace(correction, axis1=-1, axis2=-2)) < 1e-12
    assert abs(np.vdot(correction, x)) < 1e-11
    curls = np.stack([symbol[j]*pinv[..., i, :, :]-symbol[i]*pinv[..., j, :, :]
                      for i, j in planes], axis=-3)
    residual = norm(quad+dft(curls, True)-kw)
    assert residual < 2e-12 and norm(kw) > 1e-5
    errors = []
    for t in [.006, .003, .0015]:
        y = exp_skew(t*x+t*t*correction) @ e0
        actual = np.stack([a@b@c0@d-np.eye(n) for a, b, c0, d in faces(y)], axis=-3)
        errors.append(norm(actual-t*t*kw))
    ratios = np.array(errors[:-1])/errors[1:]
    assert norm(ratios-8) < .12
    print("SU(%d), k=%d, s=%.2f, obstruction residual %.3g, cubic ratios" %
          (n, k, s, residual), np.round(ratios, 5))


def offset():
    # A finite Fourier model tests the order of the three transformations.
    # Characters on Z/5 give exact, finite positive Fourier measures.
    q = 5
    x = np.indices((q, q, q)).reshape(3, -1)
    f = np.exp(-2j*np.pi*np.outer(np.arange(q), np.arange(q))/q)/np.sqrt(q)
    pairs = list(combinations(range(3), 2))

    def step(t, s, coeff, disp, treated):
        def half(c):
            v = np.ones(x.shape[1])
            for (i, j), (a, b, c0) in zip(pairs, c):
                z = x[i]*x[j]
                if j not in treated:
                    z = z+a*x[i]
                if i not in treated:
                    z = z+b*x[j]
                if i not in treated and j not in treated:
                    z = z+c0
                v *= np.exp(t*(np.cos(2*np.pi*(z % q)/q)-1))
            return v

        g = np.exp(s*(np.cos(2*np.pi*np.arange(q)/q)-1))
        g = g/g.sum()
        heat = 1.
        for i in range(3):
            shift = 0 if i in treated else disp[i]
            heat = heat*g[(x[i, :, None]-x[i, None, :]-shift) % q]
        return half(coeff[0])[:, None]*heat*half(coeff[1])[None, :]

    actual = []
    bare = []
    outside = []
    largest_error = 0.
    for t, s in [(.28, 1.7), (.31, 1.1)]:
        external = .2+rng.random(size=(2, 2))
        outside.append(external)
        blocks = [[], []]
        for i, j in product(range(2), repeat=2):
            coeff = rng.integers(0, q, size=(2, 3, 3))
            disp = rng.integers(0, q, size=3)
            prev = step(t, s, coeff, disp, set())
            blocks[i].append(external[i, j]*prev)
            for a in range(3):
                ft = np.kron(np.eye(q**a), np.kron(f, np.eye(q**(2-a))))
                new = step(t, s, coeff, disp, set(range(a+1)))
                lhs = ft@prev@star(ft)
                rhs = ft@new@star(ft)
                largest_error = max(largest_error, np.max(abs(lhs)-rhs.real),
                                    np.max(abs(rhs.imag)))
                prev = new
        actual.append(np.block(blocks))
        bare.append(prev)
    assert largest_error < 1e-12
    bound = norm(outside[0]@outside[1], 2)*norm(bare[0]@bare[1], 2)
    got = norm(actual[0]@actual[1], 2)
    assert 0 < got <= bound+1e-12
    print("finite Fourier offset comparison, excess %.3g, two-step ratio %.6f" %
          (largest_error, got/bound))


def docs():
    count = 0
    for file in sorted(root.glob("*.md")):
        s = file.read_text(encoding="utf-8")
        for a, b in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
            assert s.count(a) == s.count(b), (file, a)
        for target in re.findall(r"\]\(([^)]+)\)", s):
            assert (root/target.split("#")[0]).is_file(), (file, target)
            count += 1
        for expr in re.findall(r"\\begin\{split\}(.*?)\\end\{split\}", s, flags=re.S):
            assert r"\tag" not in expr, file
    print("local links", count)


if __name__ == "__main__":
    rates()
    slow()
    radial()
    offset()
    lap = [radial_ambient(n, k) for n in range(2, 8) for k in range(1, n)]
    print("ambient determinant Laplacian, maximum relative error %.3g" % max(lap))
    for args in [(3, 1, .07), (3, 2, .77), (4, 1, .51), (4, 2, .95)]:
        magnetic(*args)
    docs()
    print("small-bridge78 checks passed")

