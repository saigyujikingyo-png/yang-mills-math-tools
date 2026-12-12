"""Small periodic exact Gibbs chain, compact sweeps and translated tensors."""
from itertools import product
from math import cos, pi

import numpy as np


def close(a, b, tol=5e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def bits(n):
    return np.asarray(list(product((-1., 1.), repeat=n)))


def transfer(n=6):
    configs = bits(n)
    mu = np.exp(.39 * (configs*np.roll(configs, 1, axis=1)).sum(axis=1))
    mu /= mu.sum()
    sqrt_mu = np.sqrt(mu)
    coords = (np.arange(n)[:, None] + np.arange(n)[None, :]) % n
    shifts = [np.sum(((configs[:, p]+1)/2) * (1 << np.arange(n-1, -1, -1)),
                     axis=1).astype(int) for p in coords]

    def fixed(indices):
        keys = configs[:, indices]
        incidence = np.all(keys[:, None, :] == keys[None, :, :], axis=2)
        kernel = incidence * mu
        kernel /= kernel.sum(axis=1)[:, None]
        return sqrt_mu[:, None] * kernel / sqrt_mu[None, :]

    even = fixed(np.arange(0, n, 2))
    odd = fixed(np.arange(1, n, 2))
    p = (even+odd)/2.
    close(even @ even, even)
    close(odd @ odd, odd)
    close(p @ sqrt_mu, sqrt_mu)
    return configs, mu, shifts, even, odd, p


def pos(a):
    assert np.linalg.eigvalsh((a+a.conj().T)*.5).min() > -5e-9


def heat(p, u):
    d, v = np.linalg.eigh(2*(np.eye(len(p)) - p))
    return (v*np.exp(-u*d)) @ v.T


def sweeps():
    config, mu, shifts, e, o, p = transfer()
    one = np.eye(len(mu))
    pi0 = np.mean([one[s] for s in shifts], axis=0)
    b = 2*(one - p)
    total = 0
    for m in range(2, 7):
        eta = 2**(1-m)
        kappa = m/(1-eta)
        d = (np.linalg.matrix_power(p, m) - (e+o)*2.**(-m))/(1-eta)
        brute = np.zeros_like(d)
        for schedule in product((0, 1), repeat=m):
            if min(schedule) == max(schedule):
                continue
            value = one.copy()
            for choice in schedule:
                value = value @ (e if choice == 0 else o)
            brute += value
            total += 1
        close(brute / (2**m-2), d)
        close(d, d.T)
        assert d.min() > 0
        s = d @ d
        pos(one - s - b/2)
        pos(kappa*b - one + s)
        for proj in (one, pi0):
            close(proj @ d, d @ proj)
            for n in (1, 2, 4, 7):
                w = np.linalg.matrix_power(d, n) @ proj
                joint = np.sqrt(mu[:, None] * mu[None, :]) * w
                reference = np.outer(mu, mu)
                density = joint / reference
                chi = (reference * (density - 1)**2).sum()
                ent = (joint * np.log(density)).sum()
                trace = np.trace(proj @ np.linalg.matrix_power(s, n))
                close(chi, trace - 1)
                assert -.5e-11 <= ent <= np.log(trace) + 1e-10
    # Sector-preserving two-projection eigenvalue identity.
    se = e @ o @ e
    spec, vec = np.linalg.eigh(b)
    low = (spec > 1e-9) & (spec < 1-1e-9)
    close(se @ e @ vec[:, low], (e @ vec[:, low])*(1-spec[low])**2)
    # A scalar test for exact support before the transfer cone reaches it.
    g = np.sqrt(mu)*config[:, 0]
    h = np.sqrt(mu)*config[:, 3]
    close([h @ np.linalg.matrix_power(p, n) @ g for n in (0, 1, 2)], h @ g)
    assert abs(h @ np.linalg.matrix_power(p, 4) @ g - h @ g) > 1e-5
    print("Conditioned time schedules / positive B eigenvalues below one", total, low.sum())


def tensors():
    config, mu, shifts, e, o, p = transfer()
    n = len(shifts)
    eye = np.eye(len(mu))
    root = np.sqrt(mu)
    g = config.copy()
    for _ in range(3):
        g = (g - np.roll(g, 1, axis=1))/2
    # Sparse observation set, projection still taken under all translations.
    sites = [0, 1, 4]
    table = g[:, sites] / np.sqrt(len(sites))
    t = .47
    h = heat(p, t)
    generator = root[:, None] * g
    v = (h @ generator) / root[:, None]
    cov = (mu[:, None] * v[:, :1] * v).sum(axis=0)
    nu = np.fft.fft(cov) / n
    assert nu.real.min() >= -1e-12
    close(nu.imag, 0.)
    sparse = np.sqrt(mu)[:, None] * table
    for ell in (2, 4, 6):
        w = table
        for i in range(ell-1):
            w = (w[:, :, None]*table[:, None, :]).reshape(len(mu), -1)
        w *= root[:, None]
        gram = w @ w.T
        expected = (root[:, None] * root[None, :]) * (table @ table.T)**ell
        close(gram, expected)
        independent = ((table @ table.T)**(2*ell) * np.outer(mu, mu)).sum()
        close((gram**2).sum(), independent)
        projected = np.mean(np.stack([w[j] for j in shifts]), axis=0)
        direct = np.linalg.norm(h @ projected)**2
        pair = 0.
        for j in shifts:
            pair += np.sum((h @ h) * gram[:, j])/n
        close(direct, pair)
        assert direct >= np.mean(cov**ell) - 3e-11
        # Ramification in nonzero sectors is lower-bounded only after the
        # nonnegative Fejer average, not by pointwise Fourier Jensen.
        for width in (1, 2, 3):
            freq = np.fft.fftfreq(n)*n
            weight = np.maximum(0., 1-abs(freq)/width)
            kernel = np.fft.fft(weight).real
            assert kernel.min() > -1e-10
            close(kernel.sum(), n)
            proj = np.einsum('z,zij->ij', kernel, np.stack([eye[j] for j in shifts]))/n
            pos(proj)
            measured = np.trace(proj @ h @ gram @ h)
            lower = np.mean(kernel * cov**ell)
            assert measured >= lower - 3e-11
            dist = nu.real.copy()
            for i in range(1, ell):
                dist = np.array([sum(dist[k] * nu.real[(j-k) % n] for k in range(n))
                                 for j in range(n)])
            close(weight @ dist, lower)
        # Relative displacement reduces the number of independent columns.
        full = g / np.sqrt(n)
        full_gram = np.outer(root, root) * (full @ full.T)**ell
        zero = np.mean(np.stack([eye[j] for j in shifts]), axis=0)
        r = np.linalg.matrix_rank(zero @ full_gram @ zero, tol=2e-10)
        assert r <= n**(ell-1)
        # Arbitrary noncommuting deletions.
        d = np.linalg.qr(np.c_[root, sparse[:, :2]])[0]
        removed = np.trace(d.T @ gram @ d)
        assert removed <= np.sqrt(d.shape[1] * independent) + 2e-10
    print("Even tensors / Fourier boxes / full-shift Jensen", 3, 9, "ok")


def aliases():
    rng = np.random.default_rng(85551)
    for r, step in ((5, 4), (8, 5), (11, 6)):
        n = r*step
        g = rng.normal(size=(n, 5))
        m = np.sum(abs(np.fft.fft(g, axis=0)/n)**2, axis=1)
        folded = m.reshape(step, r).sum(axis=0)
        grouped = np.fft.fft(g.reshape(r, step, 5), axis=0)/r
        close(folded, (abs(grouped)**2).sum(axis=2).mean(axis=1))
        assert m @ m <= folded @ folded + 1e-10
    # A large physical K with coarse h small but not less than 1/K.
    count = 0
    for r, resolution, step in ((8, 75, 15), (12, 105, 21)):
        for k in range(-r*resolution//2+1, r*resolution//2):
            p = 2*pi*k/r
            if abs(1-np.exp(1j*p)) < 1.e-6:
                continue
            u = np.arange(step)/resolution
            mod = abs(np.exp(1j*p*u).mean())
            assert mod + 1.e-10 >= abs(1-np.exp(1j*p))/abs(p)
            count += 1
    print("Aliasing tables / nonzero residual-shift frequency checks", 3, count)


def path():
    # Unnormalized transfer, odd/even bridge denominators, genuine twist.
    signs = bits(3)
    n = len(signs)
    psi = np.array([[.3, 1.15], [1.15, .48]])
    x = ((signs+1)/2).astype(int)
    shift = np.roll(x, -1, axis=1) @ (1 << np.arange(2, -1, -1))
    twists = np.stack([np.eye(n), np.eye(n)[shift], np.eye(n)[shift][shift]])
    max_error = 0.

    def both(beta, sweeps):
        k = np.exp(-beta*psi)
        dk = -psi*k
        k2 = k @ k
        b = -(dk @ k + k @ dk)/k2
        d = np.prod(k2[x, np.roll(x, -1, axis=1)], axis=1)
        scores = np.sum(b[x, np.roll(x, -1, axis=1)], axis=1)
        c = np.empty((n, n))
        a = np.empty_like(c)
        for i in range(n):
            a[i] = (psi[x[i], x]+psi[x, np.roll(x[i], -1)]).sum(axis=1)
            c[i] = np.exp(-beta*a[i])
        close(c.sum(axis=1), d)
        close(c.sum(axis=0), d)
        fwd, rev = c/d[:, None], c.T/d[:, None]
        slope = (fwd*(scores[:, None]-a)) @ rev + fwd @ (rev*(scores[:, None]-a.T))
        sweep = fwd @ rev
        z = np.trace(twists @ np.linalg.matrix_power(sweep, sweeps), axis1=1, axis2=2)
        dz = sweeps*np.trace(twists @ slope @ np.linalg.matrix_power(sweep, sweeps-1),
                             axis1=1, axis2=2)
        assert z.min() > 0.
        if sweeps == 2:
            # Direct evaluation of (799) with two even and two odd arrays.
            for idx, twist in enumerate(twists):
                val = np.einsum('ab,cb,cd,ed,ae->', fwd, rev.T, fwd, rev.T, twist)
                close(val, z[idx])
        return z.mean(), dz.mean()/z.mean()

    nodes, weight = np.polynomial.legendre.leggauss(24)
    for beta, sweeps in product((.1, .5, 1.7), (1, 2, 7)):
        z, _ = both(beta, sweeps)
        integrated = sum(w*both(beta*(1+u)/2, sweeps)[1] for u, w in zip(nodes, weight))*beta/2
        close(np.log(z), integrated, 1.e-9)
        max_error = max(max_error, abs(np.log(z)-integrated))
    print("Twisted path integrals / worst derivative-integral error", 9, max_error)


def run():
    sweeps()
    tensors()
    aliases()
    path()


if __name__ == "__main__":
    run()
