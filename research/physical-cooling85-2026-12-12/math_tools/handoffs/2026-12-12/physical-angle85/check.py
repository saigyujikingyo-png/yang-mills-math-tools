"""Independent finite checks for the angle and half-circle arguments.

Run with python3 -B check.py. Only NumPy is required beyond Python 3.
The matrices are synthetic positive transfers, not a Wilson production ensemble.
"""
from cmath import exp as cexp, phase
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as Rat
from itertools import product
from math import exp, log, log1p, pi, prod, sin, sqrt

import numpy as np


def close(a, b, tol=2e-10):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def complex_roots():
    """Finite Newton determinant, a persistent multiplicity, and a crossing."""
    count = 0
    for z in (0.31 + 1.7j, 1.5 + 0.4j, 0.61, 1, 1.85, 0.91 - 1.3j):
        for eta in (0.3, 1.1):
            roots = np.array([1] + [cexp(-eta * z)] * 2 + [cexp(-eta / z)] * 3)
            distinct, mult = np.unique(roots, return_counts=True)
            q = len(distinct)
            assert q == (2 if z == 1 else 3)
            ps = [sum(roots ** i) for i in range(13)]
            ds = [1.0 + 0j]
            for j in range(1, 11):
                ds.append(-sum(ds[j - n] * ps[n] for n in range(1, j + 1)) / j)
            direct = np.array([1.0 + 0j])
            for root in roots:
                direct = np.convolve(direct, [1, -root])
            close(ds[:7], direct)
            close(ds[7:], 0)
            hankel = np.array([[ps[i + j] for j in range(q)] for i in range(q)])
            vand = prod((distinct[j] - distinct[i]) ** 2
                        for i in range(q) for j in range(i + 1, q))
            close(np.linalg.det(hankel), prod(mult) * vand)
            for mu in roots:
                assert abs(mu) <= 1 + 1e-14
                assert abs(phase(1 - mu * exp(-eta * 0.13))) <= abs(phase(z - 0.1)) + 1e-13
                count += 1
    return count


gamma = pi / 12


def oscillator(q):
    """Return F and -F' with a direct large-q sum and the small-q identity."""
    if q < 1:
        f, m = oscillator(1 / q)
        return gamma * (1 / q - q) + f, gamma * (1 + 1 / q**2) - m / q**2
    f = m = 0.0
    for j in range(24):
        level = (2 * j + 1) * pi
        u = exp(-level * q)
        f += 2 * log1p(u)
        m += 2 * level * u / (1 + u)
    return f, m


def thermal_bounds():
    total = 0
    for x, y, z in product((0.7, 1.25, 3, 8), (0.8, 3.1, 6), (1.1, 4.5)):
        W = y * z
        coeff = (1 / (x * W), W / x, x * z / y, x * y / z)
        mt = sum(a * oscillator(x * a)[1] for a in coeff)
        g0 = gamma * (W + 1 / W)
        gx = g0 / x
        for rfrac, vfrac in product((0.2, 0.48, 0.8), (1.1, 2, 4)):
            r, v = x * rfrac, x * vfrac
            B = g0 / r - gx
            assert (1 - x**2 / v**2) * gx <= (1 + 2*x*(1 + (v - x)*B)/(x-r))*mt + 1e-10
            slope = (g0 / v - g0 / r) / (v - r)
            chord = g0 / r + slope * (x-r)
            kappa = pi / ((v-r) * sin(pi * (x-r) / (v-r)))
            for a, b in ((0, 0), (pi/W, 0), (0, pi*y/z), (pi*W, 3*pi*z/y)):
                energy = a/x + b*x
                lam_prime = -g0/x**2 + a/x**2 - b
                assert abs(lam_prime - slope) <= kappa*(chord - gx + energy) + 1e-9
                total += 1
    for T in (1.1, 2, 4, 8):
        f, m = oscillator(T*T)
        f2, m2 = oscillator(T**-2)
        A = log(4) + gamma*T*T + f
        H = log(4) + (3*(f + T*T*m) + f2 + m2/T**2) / 4
        close(4*(A-H), 2*T*T*(gamma-m))
        close(A, log(4) + gamma/T**2 + f2)
    Q = 1 - 0.75 * exp(-oscillator(64)[0])
    close(Q, 0.25)
    # The two infinite tails in (T3) cancel for each power A(T) = T^j.
    alpha = Rat(7, 8)
    for j in range(4):
        direct = (alpha**(j-3) - alpha) / (4-j)
        small_interval = alpha*(alpha**(j-4)-1) / (4-j)
        assert direct == small_interval
    return total, Q


def polynomials():
    count = 0
    for r in range(1, 8):
        nodes = [Rat(0)] + [Rat(10 + i, 10) for i in range(1, r + 1)]
        for t in (Rat(2, 3), Rat(1), Rat(3, 2)):
            coeff = [prod((t-u)/(v-u) for u in nodes if u != v) for v in nodes[1:]]
            for j in range(1, r + 1):
                assert sum(a * v**j for a, v in zip(coeff, nodes[1:])) == t**j
                count += 1
            if t not in nodes:
                assert sum(coeff) != 1
    return count


def exterior():
    """Exact thermal power sums of a truncated Fock space, numerically at high precision."""
    # There are 64 independent fermionic modes. Only their moment values are needed.
    # This truncation tests the algebra and threshold rate, not full shape symmetry.
    rates = []
    with localcontext() as ctx:
        ctx.prec = 210
        mass, k, h = 0.75, 3, 6
        for aspect in ((1,1,1), (1,1.5,2), (0.75,1.25,3)):
            trace = []
            for T in (8, 16, 32, 64, 128):
                levels = [sqrt(mass**2 + sum(((2*j+1)*pi/(T*a))**2
                                            for j, a in zip(ns, aspect)))
                          for ns in product(range(-2,2), repeat=3)]
                u = [Dec(str(-T*e)).exp() for e in levels]
                Z = [None] + [k * prod(1 + x**n for x in u) for n in range(1, h+1)]
                moments = [None] + [Z[n]/Z[1]**n for n in range(1, h+1)]
                delta = [Dec(1)]
                for j in range(1, h+1):
                    delta.append(sum((-1)**(n+1) * moments[n] * delta[j-n]
                                     for n in range(1, j+1))/j)
                assert 0 < delta[h] <= 1
                assert delta[h] >= max(u)**(h-k)/Z[1]**h
                rate = float(-delta[h].ln() / (T*(h-k)))
                trace.append(rate)
            assert abs(trace[-1]-mass) < 0.025
            rates.append([round(x, 6) for x in trace])
    return rates


def information(p):
    ref = p.sum(0)[None, :] * p.sum(1)[:, None]
    return np.sum(p * np.log(p/ref))


def parity():
    """Finite-lattice analogue of (P1)-(P2), tested along all four choices of time."""
    mass = 0.67
    tests = 0
    for shape in ((2, 3, 4, 5), (3, 3, 4, 4), (2, 2, 3, 7)):
        direct = {}
        for twists in product((0,1), repeat=4):
            d = mass**2
            for i, (m, a) in enumerate(zip(shape, twists)):
                frequencies = pi*(np.arange(m)+a/2)/m
                along = [1]*4
                along[i] = m
                d = d + 4*np.sin(frequencies.reshape(along))**2
            direct[twists] = -0.5*np.log(d).sum()
        target = np.logaddexp.reduce(list(direct.values())) - log(2)
        for time, T in enumerate(shape):
            projected = []
            space = tuple(shape[i] for i in range(4) if i != time)
            for tau in product((0,1), repeat=3):
                d = mass**2
                for i, (m, a) in enumerate(zip(space, tau)):
                    frequencies = pi*(np.arange(m)+a/2)/m
                    along = [1]*3
                    along[i] = m
                    d = d + 4*np.sin(frequencies.reshape(along))**2
                E = 2*np.arcsinh(np.sqrt(d)/2)
                pair = []
                for a in (0,1):
                    log_det = -0.5*T*E.sum()-np.log1p(-(-1)**a*np.exp(-T*E)).sum()
                    close(log_det, direct[tau[:time]+(a,)+tau[time:]])
                    pair.append(log_det)
                    tests += 1
                projected.append(np.logaddexp(*pair)-log(2))
            close(np.logaddexp.reduce(projected), target)
    return tests


def bridges():
    rng = np.random.default_rng(8151)
    count = 0
    worst = 0.0
    for n in (3, 5, 8):
        raw = rng.uniform(0.1, 1, (n, n))
        K = np.eye(n) + (raw @ raw.T) / n
        K /= np.linalg.eigvalsh(K)[-1]
        for R in (12, 16, 20):
            L = R//2
            powers = [np.linalg.matrix_power(K, j) for j in range(R+1)]
            Z = powers[R].trace()
            marginal = powers[R].diagonal()/Z
            normal = np.sqrt(np.outer(marginal, marginal))
            I = [None]
            h = [None]
            for l in range(1, R):
                pair = powers[l] * powers[R-l]/Z
                I.append(information(pair))
                h.append(np.sum(pair * np.log(powers[l]/normal)))
            assert I[L] + 1e-11 >= log(Z)
            for b in range(1, L//2):
                s = L-2*b
                P = np.einsum("xu,uv,vy,xy->xuvy", powers[b], powers[s],
                              powers[b], powers[L])/Z
                end = P.sum((1,2))
                left = P.sum(2)
                right = P.sum(1)
                Q = left[:,:,None,:] * right[:,None,:,:]/end[:,None,None,:]
                cmi = np.sum(P*np.log(P/Q))
                close(cmi, h[s]+h[L]-2*h[s+b])
                assert cmi <= I[s]-I[L]+2e-11
                assert I[s]-I[L] <= (L-s)*(I[s]-I[s+1])+2e-11
                for eta in (-1, 1):
                    U = rng.uniform(-1, 1, (n,n))
                    A = K * (U + eta*U.T)/2
                    B = powers[b-1] @ A
                    read = B/powers[b]
                    cov = np.sum((P-Q)*read[:,:,None,None]*read.T[None,None,:,:])
                    calc = (np.trace(powers[L] @ B @ powers[s] @ B.T)
                            - np.trace(np.linalg.matrix_power(B @ powers[s+b], 2))) / Z
                    M = powers[2*b-1] @ A
                    gram = powers[s//2] @ (M-M.T) @ powers[s//2]
                    square = np.sum(gram**2)/(2*Z)
                    close(cov, calc)
                    close(calc, square)
                    assert cmi + 1e-11 >= 0.5*cov**2
                    worst = max(worst, abs(cov-calc), abs(calc-square))
                    count += 1
    return count, worst


def momenta():
    count = 0
    for R, w in ((14, 2), (22, 3)):
        n = R
        eye = np.eye(n)
        shift = np.roll(eye, -1, axis=0)
        K = 0.57*eye + 0.15*(shift+shift.T) + 0.13/n
        U = np.exp(2j*pi*np.outer(np.arange(n), np.arange(n))/n)/sqrt(n)
        eig = np.real(np.diag(U.conj().T @ K @ U))
        assert min(eig)>0
        E = -np.log(eig)
        Z = sum(eig**R)
        nu = eig**R / Z
        KR = np.linalg.matrix_power(K, R)
        half = np.linalg.matrix_power(K, R//2)
        f = [np.trace(np.roll(KR, -j, axis=0))/Z for j in range(n)]
        W = [np.dot(nu, np.roll(nu, -h)) for h in range(n)]
        close(np.fft.fft(np.square(f))/n, W)
        for j in range(n):
            close(1-f[j], np.sum((half-np.roll(half, j, axis=1))**2)/(2*Z))
        close(1-f[n//2], 2*sum(nu[1::2]))
        a = np.sin(2*pi*np.arange(n)/n)
        B = np.linalg.matrix_power(K,w) * np.outer(a, np.roll(a,1))
        amp = U.conj().T @ B @ U
        r = R-2*w
        C = (eig**r)[:,None] * abs(amp.T)**2 / Z
        D = (eig**r)[None,:] * abs(amp.T)**2 / Z
        freq = E[None,:] - E[:,None]
        close(C, D*np.exp(r*freq))
        p = R//(2*w)
        alpha = 1-1/p
        factor = (sum(eig**(2*p*w))/Z)**(1/p)
        for a0 in range(n):
            for length in range(1, n+1):
                ids = (a0 + np.arange(length)) % n
                assert C[ids,:].sum() <= factor*sum(nu[ids])**alpha + 1e-12
                assert D[:,ids].sum() <= factor*sum(nu[ids])**alpha + 1e-12
                count += 2
        for l in (0,1,2,3):
            coeff = [sum(C[i,(i+h)%n]*exp(-l*freq[i,(i+h)%n]) for i in range(n))
                     for h in range(n)]
            measured = []
            for j in range(n):
                roll = np.linalg.matrix_power(shift,j)
                val = np.trace(np.linalg.matrix_power(K,r-l) @ B.T
                               @ np.linalg.matrix_power(K,l) @ roll @ B @ roll.T)
                measured.append(val/Z)
            close(np.fft.fft(measured)/n, coeff)
    return count


if __name__ == "__main__":
    print("finite determinant and angle tests", complex_roots())
    print("energy and strip bounds, direct-sum tail", thermal_bounds())
    print("exact polynomial cancellations", polynomials())
    print("exterior rates per extra label, target 0.75", exterior())
    print("even-sector determinant checks", parity())
    print("bridge checks and largest error", bridges())
    print("thermal Fourier tests and marginal bounds", momenta())
    print("PASS")

