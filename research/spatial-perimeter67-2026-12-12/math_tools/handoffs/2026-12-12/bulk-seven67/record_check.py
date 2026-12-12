"""Tilted posterior, signed local tests, thermal records and the hidden-shift cost."""
from itertools import product
from math import log, sqrt

import numpy as np

from active_check import bits, close, heat, pos, transfer


def entropy(p):
    return -(p[p > 0]*np.log(p[p > 0])).sum()


def info(p):
    close(p.sum(), 1.)
    assert p.min() > -1e-11
    return entropy(p.sum(axis=0)) + entropy(p.sum(axis=1)) - entropy(p)


def conditional_bits(channel, labels):
    return np.prod((1. + channel[:, None, :] * labels[None, :, :]) / 2., axis=2)


def bit_innovations(marginal, labels):
    ans = np.empty_like(labels)
    for i in range(labels.shape[1]):
        key = labels[:, :i]
        same = np.all(key[:, None, :] == key[None, :, :], axis=2)
        den = same @ marginal
        ans[:, i] = labels[:, i] - (same @ (marginal*labels[:, i])) / den
    return ans


def observation():
    n = 8
    config, mu, shifts, e, o, p = transfer(n)
    root = np.sqrt(mu)
    eye = np.eye(len(mu))
    # A genuine stochastic terminal channel at every site of a finite Gibbs chain.
    signal = .84 * config
    channel = conditional_bits(signal, config)
    close(channel @ config, signal)
    close(channel.sum(axis=1), 1.)
    row_sites = [0, 4]
    labels = bits(len(row_sites))
    row = conditional_bits(signal[:, row_sites], labels)
    marginal = mu @ row
    mart = bit_innovations(marginal, labels)
    close(marginal @ mart, 0.)
    close(np.einsum('i,ij,ik->jk', marginal, mart, mart)[0, 1], 0.)
    pulls = root[:, None] * (row @ mart)
    raw = root[:, None] * signal[:, row_sites]
    previous = raw - pulls
    assert np.linalg.norm(previous[:, 1]) > .001
    close(np.linalg.norm(previous[:, 0]), 0.)
    residual = (2*eye + eye[shifts[1]] + eye[shifts[-1]]) / 4
    pos(residual)
    q = eye - p
    close(np.diag(previous.T @ residual @ q @ raw), 0.)
    close(np.diag(pulls.T @ residual @ q @ raw),
          np.diag(raw.T @ residual @ q @ raw))
    q = np.eye(len(mu)) - p
    # Compare the shifted conditional law to the same martingale predictor.
    worst = 0.
    for t in (0., .3, 1., 4., 12.):
        h = heat(p, t)
        translated = []
        products = []
        for c in range(0, n, 2):
            hshift = (h @ residual @ eye[shifts[c]])
            joint = row.T @ ((root[:, None]*hshift)*root[None, :]) @ channel
            translated.append(joint)
            pair = config[:, [(i-c) % n for i in row_sites]]
            # Each label in the shifted endpoint is evaluated with the
            # original, unshifted prefix law.
            index = np.sum((pair+1)/2 * np.array([2, 1]), axis=1).astype(int)
            products.append(np.diag(mart.T @ joint @ mart[index]))
            wanted = np.diag(pulls.T @ h @ residual @ pulls)
            worst = max(worst, float(np.max(abs(products[-1]-wanted))))
            close(products[-1], wanted)
        full = np.mean([info(joint) for joint in translated])
        hidden = info(np.mean(translated, axis=0))
        assert hidden <= full + 1e-10
        assert hidden >= full - log(n/2) - 1e-10
        assert full >= np.sum(np.mean(products, axis=0)**2) / 8 - 1e-10
        assert full <= entropy(marginal) + 1e-10
        assert entropy(marginal) <= len(row_sites)*log(2) + 1e-10
    # A projected positive semigroup need not have a semigroup composition law.
    h = heat(p, .7)
    sub = np.linalg.qr(np.c_[root, pulls])[0]
    err = sub.T @ (h @ h) @ sub - (sub.T @ h @ sub) @ (sub.T @ h @ sub)
    pos(err)
    assert np.linalg.norm(err) > 1e-4
    print("Martingale tests / worst hidden-shift identity error / false semigroup error",
          5*4*2, worst, np.linalg.norm(err))


def hidden():
    # One-dimensional version of (770). The group size replaces R^4.
    count = 0
    for size in (5, 6, 8):
        ys = bits(size)
        for k in range(1, size//2+1):
            xs = bits(k)
            for rho in (0.1, .35, .85, 1.):
                f = np.zeros((len(xs), len(ys)))
                for shift in range(size):
                    response = ys[:, (shift+np.arange(k)) % size]
                    f += np.prod(1 + rho*xs[:, None, :]*response[None, :, :], axis=2)/size
                chi = np.mean((f-1)**2)
                close(chi, ((1+rho**2)**k-1)/size)
                assert info(f/f.size) <= np.log1p(chi) + 1e-11
                count += 1
    print("Exact independent sign channels with a hidden translation", count)


def local_filter():
    # Poissonized nearest-neighbor walk via a sufficiently large periodic
    # Fourier table. Verify the uniform error and the zero Taylor value.
    count = 0
    largest = 0.
    for a, eps in product((.5, .25, .125, .0625), (.5, .1, .03)):
        m = int(np.ceil(sqrt(6/eps)/a))
        n = 8*m+1
        freq = np.fft.fftfreq(n)*2*np.pi
        x = (1-np.cos(freq))/2
        poly = []
        for t in (1., 2.):
            target = np.exp(-2*t*x/(a*a))
            p = np.fft.fft(target).real/n
            assert p.min() > -5.e-12
            truncated = p.copy()
            truncated[m+1:-m] = 0.
            truncated[0] += 1.-truncated.sum()
            degree_test = np.fft.ifft(truncated).real*n
            poly.append(degree_test)
            assert np.max(abs(degree_test-target)) < 2*t/(a*m)**2 + 1e-9
        q = np.exp(-2*x/(a*a)) - np.exp(-4*x/(a*a))
        delta = poly[0]-poly[1]-q
        close(delta[0], 0.)
        assert np.max(np.abs(delta)) <= eps
        largest = max(largest, float(np.max(np.abs(delta))))
        count += 1
    print("Positive-window polynomial tests / largest uniform error", count, largest)


def run():
    observation()
    hidden()
    local_filter()


if __name__ == "__main__":
    run()
