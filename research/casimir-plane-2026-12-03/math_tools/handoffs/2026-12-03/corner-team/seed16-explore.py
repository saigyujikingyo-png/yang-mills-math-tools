"""Independent checks for seed16-explore.md. No input archives or output files."""

from fractions import Fraction as Q
from math import ceil, cos, exp, factorial, lgamma, log, pi

import numpy as np
from scipy.special import iv


def angular_contact():
    # For an isolated face all contacts vanish. After deleting a face, four
    # separate heat baths have a much faster character tail, even when aligned.
    estimates = []
    for beta in (2.0, 2.299188, 3.25, 4.0):
        d = ceil(16 * beta)
        j = np.arange(d + 1)
        h = (j + 1) * iv(j + 1, beta) / iv(1, beta)
        h0 = (j + 1) * (iv(j + 1, 5 * beta) / iv(1, 5 * beta))**4
        deriv = j[:-1] / beta + iv(j[:-1] + 2, beta) / iv(j[:-1] + 1, beta)
        def residual(v):
            return (np.r_[0., v[:-2]] + v[1:]) / 2 - deriv * v[:-1]
        assert np.max(abs(residual(h))) < 2e-14
        assert 0 <= h0[-1] < h[-1] / 2
        assert max(deriv) < 17
        log_delta = -2 * beta + d * log(beta / 72) - log(2) - lgamma(d + 1)
        contact = exp(-beta) * np.max(abs(residual(h0)))
        assert log(contact) >= log_delta
        log_ap = log(6) + 4 * beta
        log_ag = 4 * beta + max(i * log(2 / beta) + lgamma(i+1) for i in range(d))
        # alpha = 1. This is a scale diagnostic for the conservative cutoff.
        log_j0 = log(20) + log_ap + log_ag - log_delta
        estimates.append((beta, d, round(log_delta/log(10), 3),
                          round((log(24)+log_j0)/log(10), 3)))
    print("beta, d, log10(delta), approximate log10(length cutoff at alpha=1)")
    print(estimates)


def rational_filter():
    count = 0
    for J in range(1, 18):
        nodes = [1 + Q(2*i+1, J) for i in range(J)]
        weights = []
        for i, u in enumerate(nodes):
            w = u**(J-1)
            for k, v in enumerate(nodes):
                if i != k:
                    w /= u - v
            weights.append(w)
        assert sum(weights) == 1
        assert sum(map(abs, weights)) <= Q((12*J)**(J-1), factorial(J-1))
        for s in (Q(0), Q(1, 10), Q(2), Q(7), Q(9, 2), Q(10**6)):
            r = s**(J-1)
            for u in nodes:
                r /= s + u
            lhs = sum(w/(s+u) for w, u in zip(weights, nodes))
            assert lhs == r and 0 <= r <= Q(1, J)
            count += 1
        for L in (24*J, 24*J+2, 56*J+4, 132*J+6):
            # Frequencies are 2*pi*n/L. Left half of J cells in [pi/3,2pi/3).
            rows = []
            for i in range(J):
                a = Q(L*(2*J+2*i), 12*J)
                b = a + Q(L, 12*J)
                rows.append(range(ceil(a), ceil(b)))
            assert min(map(len, rows)) >= Q(L, 24*J)
            for group in zip(*rows):
                u = [2 - 2*cos(2*pi*k/L) for k in group]
                assert min(u) >= 1-1e-13 and max(u) <= 3+1e-13
                assert all(b-a >= 1/(2*J) for a,b in zip(u,u[1:]))
    print("exact signed Stieltjes checks", count, "and 68 frequency grids")


def finite_transfer():
    # A product of five Z2 link convolutions with a nonconstant nearest-neighbor
    # magnetic weight. This checks the matrix algebra, not a Wilson simulation.
    size, beta, L = 5, .78, 14
    x = 2*((np.arange(2**size)[:, None] >> np.arange(size)) & 1) - 1.
    mag = np.exp(.091 * (x * np.roll(x, -1, axis=1)).sum(1))
    k = np.exp(beta * (x @ x.T)) / len(x)
    transfer = mag[:, None] * k * mag[None, :]
    transfer /= np.linalg.eigvalsh(transfer)[-1]
    lam, V = np.linalg.eigh(transfer)
    assert min(lam) > 0
    z = sum(lam**L)
    rel = (x[:, None, :] * x[None, :, :]).transpose(2, 0, 1)
    words = np.concatenate((rel, np.exp(-beta*rel), rel*np.exp(-beta*rel)))
    B = words * transfer
    E = np.linalg.solve(transfer, B)
    C = V.T @ B @ V
    def moment(n):
        factors = lam[:, None]**(L-n-1) * lam[None, :]**(n-1) / z
        return np.einsum("aij,bij,ij->ab", C, C, factors)
    def trace(T):
        return np.einsum("...ij,ji->...", T, np.linalg.matrix_power(transfer, L))/z
    # Contact covariance is computed independently by inserting the two
    # functions into a single transition kernel, without spectral extension.
    same = np.einsum("aij,bij,ij,ji->ab", words, words, transfer,
                     np.linalg.matrix_power(transfer, L-1))/z
    contact = same - moment(0)
    es = E.transpose(0, 2, 1)
    comm = trace(es[:, None] @ E[None, :] - E[None, :] @ es[:, None])
    np.testing.assert_allclose(comm, moment(-1)-moment(1), atol=8e-13)
    np.testing.assert_allclose(trace(E[:, None] @ E[None, :]), moment(0), atol=8e-13)
    assert np.linalg.eigvalsh(comm)[0] > -1e-12
    indices = np.arange(len(E)) % size
    dist = abs(indices[:, None] - indices[None, :])
    dist = np.minimum(dist, size-dist)
    assert np.max(abs(contact[dist > 0])) < 2e-13
    assert np.max(abs(comm[dist > 1])) < 2e-13
    assert np.max(abs(contact)) > .005
    a,b = np.triu_indices(len(lam), 1)
    ratio = lam[a] / lam[b]
    s = ratio + 1/ratio - 2
    mass = lam[b]**L / (lam[a]*lam[b]*z) * (1/ratio-ratio) * (1-ratio**L)
    def integral(w):
        return (C[:, a, b]*w) @ C[:, a, b].T
    np.testing.assert_allclose(comm, integral(mass), atol=1e-12)
    moments = np.array([same]+[moment(n) for n in range(1, L)])
    spectrum = np.fft.fft(moments, axis=0)
    error = 0.
    for n in range(1, L):
        u = 2-2*cos(2*pi*n/L)
        error = max(error, np.max(abs(spectrum[n]-contact-integral(mass/(u+s)))))
    assert error < 2e-12
    print("finite transfer, max error, contact off edge, commutator beyond neighbors",
          "%.3g" % error, "%.3g" % np.max(abs(contact[dist > 0])),
          "%.3g" % np.max(abs(comm[dist > 1])))


if __name__ == "__main__":
    angular_contact()
    rational_filter()
    finite_transfer()
