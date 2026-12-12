"""Finite transfer identities, genuine paired reports and incorrect composition."""
import numpy as np


def entropy(p):
    p = np.asarray(p)
    return -np.sum(p[p > 0] * np.log(p[p > 0]))


def info(p):
    return entropy(p.sum(axis=0)) + entropy(p.sum(axis=1)) - entropy(p)


def weighted(kernel, start, end):
    """Conjugate a row kernel from L2(end) to L2(start)."""
    return np.sqrt(start[:, None] / end[None, :]) * kernel


def verify():
    rng = np.random.default_rng(6501)
    n, d = 5, 2
    v = rng.uniform(.1, .55, size=(n, 4))
    k = v @ v.T + np.diag([1.6, 1.9, 2.2, 2.4, 1.8])
    eig, vec = np.linalg.eigh(k)
    psi = np.abs(vec[:, -1])
    k /= eig[-1]
    mu = psi ** 2
    transfer = lambda t: np.linalg.matrix_power(k, t)
    markov = lambda t: transfer(t) * psi[None, :] / psi[:, None]
    s = lambda t: np.log(np.trace(transfer(t)))

    # Conditional code that is strictly coarser than direct sample transmission.
    decoder = .98 * np.eye(n) + .02 * np.ones((n, n)) / n
    p = np.einsum("ax,xb->abx", transfer(d), transfer(d))
    m = p @ np.linalg.inv(decoder)
    assert m.min() > 0.
    coin = rng.uniform(.02, .98, size=m.shape)
    coin = (coin + coin.transpose(1, 0, 2)) / 2
    m = np.concatenate((coin*m, (1-coin)*m), axis=2)
    decoder = np.tile(decoder, (2, 1))
    assert np.max(abs(m @ decoder - p)) < 1e-14
    assert np.max(abs(m.sum(axis=2) - transfer(2*d))) < 1e-14
    encode = lambda f: np.einsum("aby,b->ay", m, f) / (transfer(2*d)@f)[:, None]
    for f in (psi, np.eye(n)[2], np.ones(n), transfer(6)[:, 1]):
        raw = transfer(d) * (transfer(d)@f)[None, :] / (transfer(2*d)@f)[:, None]
        assert np.max(abs(encode(f) @ decoder - raw)) < 1e-14
    b = encode(psi)
    nu = mu @ b
    assert np.max(abs(nu @ decoder - mu)) < 1e-14
    bw = weighted(b, mu, nu)
    dw = weighted(decoder, nu, mu)
    assert np.max(abs(bw @ dw - transfer(d))) < 1e-14
    for a in (bw @ bw.T, dw.T @ dw):
        assert np.linalg.eigvalsh(a - transfer(2*d)).min() > -1e-13
        assert np.linalg.eigvalsh(a).max() < 1 + 1e-13

    def pair(t):
        return np.einsum("a,aby,bc,cdz,d->yz", psi, m, transfer(t-2*d), m, psi)

    def circle(t):
        gap = transfer(t//2-2*d)
        return np.einsum("aby,bc,cdz,da->yz", m, gap, m, gap)/np.exp(s(t))

    for t in (5, 6, 10, 11, 17):
        pp = pair(t)
        q = weighted(pp / nu[:, None], nu, nu)
        assert np.max(abs(q-bw.T @ transfer(t-2*d) @ bw)) < 1e-13
        assert np.max(abs(dw.T @ q @ dw-transfer(t))) < 1e-13
        assert np.max(abs(decoder.T @ pp @ decoder - mu[:, None] * markov(t))) < 1e-13
        lq = np.linalg.eigvalsh(q)[::-1]
        ll = np.linalg.eigvalsh(transfer(t))[::-1]
        lu = np.linalg.eigvalsh(transfer(t-2*d))[::-1]
        assert np.min(lq[:n]-ll) > -1e-13 and np.min(lu-lq[:n]) > -1e-13
        assert np.max(abs(lq[n:])) < 1e-13
        for r in (1, 2, 8):
            tr = np.sum(lq**r)
            assert np.exp(s(r*t))-1e-12 <= tr <= np.exp(s(r*(t-2*d)))+1e-12
        if t > 4*d:
            assert info(pp) <= s(2*t-4*d)+1e-13 <= info(circle(2*t-4*d))+2e-13
    q6 = pair(6)/nu[:, None]
    lapse = abs(q6@q6 - pair(12)/nu[:, None]).max()
    assert lapse > 1e-5
    print("bridge and spectral comparisons passed; spurious composition error", lapse)

    for t in (10, 12, 14, 18, 24, 48):
        c = circle(t)
        assert np.max(abs(decoder.T@c@decoder - transfer(t//2)**2/np.exp(s(t)))) < 1e-13
        assert s(t)-1e-12 <= info(c) <= 2*s(t//2-2*d)-s(t)+1e-12
    t, r = 10, 16
    j = s(t)+s(2*r-t)-2*s(r)
    hz = -2*np.log(np.sum(np.sqrt(circle(t)*circle(2*r-t))))
    assert 0 < j < hz
    vk, correction = r, 0.
    for i in range(1, 7):
        vk = 2*vk + 4*d
        correction += info(circle(vk))/2**i
    assert correction <= s(r)+1e-12
    assert j < info(circle(t))+info(circle(2*r-t))-2*correction
    print("two-circle curvature, report affinity cost, subtracted correction", j, hz, correction)

    # Independent bits with Y_i=(X_i, X_{i-1}+X_{i+1}).
    # The second component at a separation of two shares one input bit.
    p2 = np.zeros((3, 3))
    for a, b0, c in np.ndindex(2, 2, 2):
        p2[a+b0, b0+c] += 1/8
    stationary = p2.sum(axis=1)
    transition = p2/stationary[:, None]
    assert abs(np.linalg.eigvals(transition).real.max()-1.) < 1e-13
    assert np.max(abs(transition@transition-stationary[None, :])) > .1

    # A rare persistent sector can have arbitrarily many slow vectors.
    rare = 10000
    eps = 1/rare
    pi = np.r_[1-eps, np.full(rare, eps/rare)]
    assert entropy(pi) < .003
    thermal = np.log1p(rare*(1-eps**2)**(2*rare))
    assert thermal > 9.
    print("rare-sector witness, stationary entropy and finite-time log trace", entropy(pi), thermal)


if __name__ == "__main__":
    verify()
