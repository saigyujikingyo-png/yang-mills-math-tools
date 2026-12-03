"""Finite checks for seed16-proof.md. NumPy and the standard library, no saved data."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod
import numpy as np


def check_contact(beta):
    # Conservative lower bound on the max over the first r contact probes.
    with localcontext() as ctx:
        ctx.prec = 70
        b = D(beta)
        a0 = a = D(0)
        for r in range(1, 1501):
            m = r-1
            a0, a = a, 2*(1 + D(m)/b)*a + a0 + 2
            low = (-b).exp() * (b/2)**r / D(factorial(r))
            high = D(r+1)*((5*b/2)**r / D(factorial(r+1)))**4
            if low > 2*high:
                bound = (-b).exp()*(low-high)/a
                assert bound > 0
                print(f"beta={beta} probes 0..{m}, log10 of contact bound = {bound.log10():.6f}")
                return
        raise AssertionError("enlarge the search for r")


def interpolate(m):
    u = [1+Q(2*j+1, 2*m) for j in range(m)]
    d = [(-v)**(m-1)/prod(w-v for w in u if w != v) for v in u]
    assert sum(d) == 1
    assert sum(map(abs, d)) <= Q((8*m)**(m-1), factorial(m-1))
    for s in [Q(0), Q(1, 8), Q(1), Q(m-1), Q(m), Q(40), Q(10**6)]:
        z = sum(c/(s+v) for c, v in zip(d, u))
        assert z == s**(m-1)/prod(s+v for v in u) and 0 <= z <= Q(1, m)
    print(f"interpolation m={m}, sum |d|={float(sum(map(abs,d))):.8g}")


def toy():
    # An exactly diagonalizable product electric kernel, with magnetic neighbours.
    n, L, beta = 5, 14, .61
    x = np.array(list(product([-1., 1.], repeat=n)))
    mag = .14*(x*np.roll(x, -1, axis=1)).sum(1) + x @ np.linspace(-.13, .19, n)
    m = np.exp(mag/2)
    T = np.outer(m, m)*np.exp(beta*x @ x.T)
    T = T / np.linalg.eigvalsh(T)[-1]
    t, U = np.linalg.eigh(T)
    assert t[0] > 0
    powT = lambda j: (U*t**j) @ U.T
    Z = (t**L).sum()
    p = np.array([np.outer(v, v) for v in x.T])
    B = T*p
    F = powT(-1) @ B
    tp = powT(L)
    raw = np.zeros((L, n, n))
    contact = np.zeros((n, n))
    ward = np.zeros_like(contact)
    for i, j in product(range(n), repeat=2):
        raw[0, i, j] = np.trace(powT(L-1) @ (T*p[i]*p[j]))/Z
        contact[i, j] = raw[0, i, j] - np.trace(powT(L-1) @ B[i] @ F[j])/Z
        ward[i, j] = np.trace(tp @ (F[i].T @ F[j] - F[j] @ F[i].T))/Z
        for r in range(1, L):
            raw[r, i, j] = np.trace(powT(L-1-r) @ B[i] @ powT(r-1) @ B[j])/Z
    bm = (U.T @ B @ U) / np.sqrt(np.outer(t, t))
    nodes, weights = [], []
    for a in range(len(t)):
        for b in range(a):
            z = t[b]/t[a]
            if 1-z < 1e-13:
                continue
            nodes.append((1-z)**2/z)
            weights.append((t[a]**L-t[b]**L)*(1/z-z)/Z*np.outer(bm[:, a, b], bm[:, a, b]))
    W, s = np.array(weights), np.array(nodes)
    fourier = np.fft.fft(raw, axis=0)
    errs = [np.max(np.abs(contact - np.diag(np.diag(contact)))),
            np.max(np.abs(ward-W.sum(0)))]
    for k in range(1, L):
        u = 2-2*np.cos(2*np.pi*k/L)
        predict = contact + (W/(s+u)[:, None, None]).sum(0)
        errs.append(np.max(np.abs(fourier[k]-predict)))
    assert max(errs) < 3e-11
    tv = abs(W[:, 0, 2]).sum()
    assert abs(ward[0, 2]) < 1e-12 and tv > 1e-3
    assert abs(fourier[1, 0, 2]) > 1e-4
    assert np.linalg.eigvalsh(ward)[0] > -1e-11
    print(f"finite transfer: largest identity error {max(errs):.3g}")
    print(f"non-neighbour pair: mass={ward[0,2]:.3g}, sum of absolute spectral contributions={tv:.7g}")
    print(f"cross transform at first nonzero frequency = {fourier[1,0,2].real:.9g}")


if __name__ == "__main__":
    for b in ["2", "2.299188", "2.510363", "5", "10"]:
        check_contact(b)
    for m in [1, 3, 7, 12]:
        interpolate(m)
    toy()
