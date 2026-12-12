"""Finite tests of genuine aliasing, product-channel estimates, and moved cuts."""
from itertools import product
from math import prod
import numpy as np


def kernel(n, length, count):
    """Cyclic one-coordinate factor, fine to coarse, parallel and transverse."""
    assert n % length == 0 and length % 2
    step = np.zeros(n)
    step[np.arange(length)-(length//2)] = 1./length
    mass = np.fft.ifft(np.fft.fft(step)**count).real
    coarse = np.array([np.roll(mass, i) for i in range(0, n, length)])
    parallel = sum(np.roll(coarse, i, axis=1) for i in range(length))
    return parallel, coarse


def direct(n, steps):
    offset = np.zeros(n)
    offset[0] = 1.
    p = 1
    for length, count in steps:
        for _ in range(count):
            offset = np.mean([np.roll(offset, p*i)
                              for i in range(-(length//2), length//2+1)], axis=0)
        p *= length
    coarse = np.array([np.roll(offset, i) for i in range(0, n, p)])
    return sum(np.roll(coarse, i, axis=1) for i in range(p)), coarse


def singular(a):
    return np.linalg.svd(a, compute_uv=False)[0]


def planar(side):
    # d* (d d*)^{-1} 1 on a 2-dimensional free box.
    n = side+1
    d = np.zeros((side*side, 2*n*n))
    for x, y in np.ndindex(side, side):
        i, e = n*x+y, side*x+y
        d[e, [i, i+1, n*n+i+n, n*n+i]] = (1., -1., 1., -1.)
    b = d.T @ np.linalg.solve(d @ d.T, np.ones(len(d)))
    assert np.max(abs(d @ b-1.)) < 1e-13
    return b.reshape(2, n, n) / np.linalg.norm(b) / n


def columns():
    residue_min = []
    for k, lengths in [(4, (3,)), (7, (3, 5)), (11, (5, 3)), (16, (3, 3))]:
        steps = [(s, k+len(lengths)-i-1) for i, s in enumerate(lengths)]
        p, m = prod(lengths), 18
        n = p*m
        a, b = direct(n, steps)
        x, y = np.eye(n), np.eye(n)
        t = n
        for size, count in steps:
            v, w = kernel(t, size, count)
            x, y = v @ x, w @ y
            t //= size
        assert np.max(abs(x-a)) < 2e-13 and np.max(abs(y-b)) < 2e-13
        for v, target in [(a, 1.), (b, 1./p)]:
            assert np.max(abs(v.sum(axis=0)-target)) < 1e-13
        assert abs(singular(a)*singular(b)**3-1./p) < 1e-13
        peak = a.max()*b.max()**3
        colnorm = np.linalg.norm(a, axis=0).max()*np.linalg.norm(b, axis=0).max()**3
        assert 0 < peak*k*k*p**3 < 10 and 0 < colnorm*k*p**3 < 5

        # Exact Fourier high-band attenuation before subsampling.
        d, c = kernel(n, p, 1)
        omega = 2*np.pi*np.fft.fftfreq(n)
        high = abs(omega) >= 1./p
        factor = np.fft.fft(c[0])
        attenuation = max(abs(factor[high]))**(k-1)
        assert attenuation < np.exp(-.02*(k-1))
        proj = np.fft.ifft(np.fft.fft(np.eye(n), axis=1)*high, axis=1).real
        assert singular(proj @ proj-proj) < 1e-12
        assert singular(a @ proj) < singular(d) * attenuation + 1e-12
        assert singular(b @ proj) < singular(c) * attenuation + 1e-12

        # Exact maximum over translations in every one of the p^4 classes.
        s = int(np.sqrt(k))
        h = planar(s)[0]
        g = h.shape[0]
        plane = a[:g].T @ h @ b[:g]
        line = b[:g].sum(axis=0)
        mp = np.abs(plane.reshape(m, p, m, p)).max(axis=(0, 2))
        ml = np.abs(line.reshape(m, p)).max(axis=0)
        smallest = mp.min()*ml.min()**2
        residue_min.append(k*p**3*smallest)
        assert .003 < k*p**3*smallest < 5.
        # Conditional information scaling for one Gaussian source
        # measured first by this matched test, then by all noisy rows.
        i_lower = .5*np.log1p(smallest**2)
        i_upper = .5*np.log1p(colnorm**2)
        assert 0 < i_lower <= i_upper <= 16./(k*k*p**6)
    print("matched column test, minimum after multiplying by K p^3", np.round(residue_min, 6))


def relative(p, q):
    mask = p > 0
    return np.dot(p[mask], np.log(p[mask] / q[mask]))


def tensor():
    rng = np.random.default_rng(6505)
    n = 5
    eps, corr = .013, .23
    alpha = eps+(1-eps)*corr*corr
    # Reveal an erasure flag and the original bit when the local seed is bad.
    v = (1-corr)*np.full((2, 2), .5) + corr*np.eye(2)
    one = np.c_[eps*np.eye(2), (1-eps)*v]
    chain = np.ones((1, 1))
    char = np.ones((1, 1))
    for _ in range(n):
        chain = np.kron(chain, one)
        char = np.kron(char, [[1, 1], [1, -1]])
    prior = np.full(2**n, 2.**-n)
    output = prior @ chain
    degrees = np.array([bin(i).count("1") for i in range(len(prior))])
    pull = chain*np.sqrt(prior[:, None]/output)
    singular_values = np.linalg.eigvalsh(pull @ pull.T)
    assert np.max(abs(np.sort(alpha**degrees)-singular_values)) < 1e-13
    for _ in range(20):
        rho = rng.lognormal(sigma=2., size=len(prior))
        rho /= rho.sum()
        assert relative(rho @ chain, output) <= alpha*relative(rho, prior)
        total = 0.
        for flags in product([0, 1], repeat=n):
            axes = tuple(i for i, f in enumerate(flags) if not f)
            weight = eps**sum(flags)*(1-eps)**(n-sum(flags))
            prob = rho.reshape((2,)*n).sum(axis=axes).ravel()
            total += weight*relative(prob, np.full(len(prob), 1/len(prob)))
        assert total <= eps*relative(rho, prior)+1e-14
        f = rng.normal(size=len(output))
        b = chain @ f
        coeff = char.T @ (prior*b)
        loss = output @ (f*f)-prior @ (b*b)
        assert ((alpha**(-degrees)-1) @ (coeff**2)) <= loss + 1e-11
        assert degrees @ (coeff**2) <= alpha*loss/(1-alpha)+1e-13
    # Resolvent comparison in the original measure.
    generator = (char*degrees) @ char.T/len(prior)
    inv = np.linalg.inv(np.eye(len(prior))+(1-alpha)/alpha*generator)
    assert np.linalg.eigvalsh(inv-pull @ pull.T).min() > -2e-13
    print("five independent disclosed local channels, conditional contraction", alpha)


def circle():
    rng = np.random.default_rng(6506)
    n, r = 8, 7
    t = rng.uniform(.02, .55, (n, 5))
    t = t @ t.T + np.diag(np.linspace(1., 3., n))
    t /= np.linalg.eigvalsh(t)[-1]
    k = lambda j: np.linalg.matrix_power(t, j)
    trace = lambda j: np.trace(k(j))
    h = k(r)/np.sqrt(trace(2*r))
    f0 = rng.uniform(-1., 1., (n, n))
    costs = []
    for d in (1, 2, 4, 6):
        p = k(r+d)*k(r-d)/trace(2*r)
        q = k(r+d)**2/trace(2*r+2*d)
        chi = trace(2*r-2*d)*trace(2*r+2*d)/trace(2*r)**2-1
        assert abs(np.sum((p-q)**2/q)-chi) < 1e-13
        for f in (f0, np.sign(f0), f0.T):
            a = f*h
            g = (k(d) @ a) / (k(d) @ h)
            var = (k(d) @ (f*f*h)) / (k(d) @ h) - g*g
            direct_loss = np.sum(p*var)
            longer_loss = np.sum(q*var)
            # Independent four-point representation of (600).
            cross = k(2*d)[:, :, None]*h[:, None, :]*h[None, :, :]
            weight = trace(2*r)/trace(2*r+2*d)
            value = .5*weight*np.sum(cross*(f[:, None, :]-f[None, :, :])**2)
            assert abs(value-longer_loss) < 1e-13
            direct_spectral = np.sum(a*a)-weight*np.sum((k(d) @ a)**2)
            shift = np.sum(h*f*f*(h-weight*k(2*d) @ h))
            assert abs(longer_loss-direct_spectral+shift) < 1e-13
            assert abs(direct_loss-direct_spectral) <= .5*np.sqrt(chi)+1e-12
            assert abs(direct_loss-longer_loss) <= np.sqrt(chi*value*(1-value))+1e-12
            if np.all(abs(f) == 1.):
                assert abs(value-direct_spectral) < 1e-13
        costs.append(chi)
    print("chi-square for moved cuts", np.round(costs, 7))


if __name__ == "__main__":
    columns()
    tensor()
    circle()
