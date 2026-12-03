"""Finite-strip checks for seed14-proof.md. Uses only NumPy and the standard library."""
from math import exp, log2
import numpy as np


def gap(a):
    return float(np.linalg.eigvalsh((a + a.T) / 2)[0])


def check_gaussian():
    nt, nx, mass = 24, 30, 0.28
    N, L, k, ell = nt // 2, nx // 2, 8, 5
    n = nt * nx
    t, x = np.indices((nt, nx)).reshape(2, -1)

    def site(t0, x0):
        return (t0 % nt) * nx + (x0 % nx)

    def points(times, space):
        return [site(i, j) for i in times for j in space]

    def probe(tc, xc):
        z = np.zeros(n)
        for i, wi in [(-1, 1), (0, 2), (1, 1)]:
            for j, wj in [(-1, 1), (0, 2), (1, 1)]:
                z[site(tc + i, xc + j)] = wi * wj / 16
        return z

    lam = (mass**2 + 4 * np.sin(np.pi * np.arange(nt)[:, None] / nt)**2
           + 4 * np.sin(np.pi * np.arange(nx)[None, :] / nx)**2)
    c = np.fft.ifft2(1 / lam).real
    C = c[(t[:, None] - t) % nt, (x[:, None] - x) % nx]

    def ip(a, b):
        return a.T @ (C @ b)

    def gram(a):
        return ip(a, a)

    def project(indices, a):
        out = np.zeros_like(a)
        if indices:
            out[indices] = np.linalg.solve(C[np.ix_(indices, indices)], C[indices] @ a)
        return out

    def rt(a):
        return a[site(-t, x)]

    def rx(a):
        return a[site(t, -x)]

    def shift(a):
        return a[site(t, x-k)]

    def hx(a):
        return ip(rx(a), a)

    walls = points([0, N], range(nx))
    strip = range(-ell, 1)
    band = points(strip, range(1, k+1))
    edge = [site(i, j) for i in strip for j in range(1, 8)
            if i in (-ell, 0) or j in (1, 7)]
    F = np.column_stack([probe(5, 4), probe(7, 5)])
    G = np.column_stack([probe(2, 4), probe(3, 5)])
    W = rt(G)
    m, g, Z = project(walls, F), project(walls, G), project(edge, W)
    D, S, K, H, B = gram(m), gram(g), gram(Z), hx(G), ip(g, m)
    checks = [np.max(np.abs(a-b)) for a, b in
              [(S, ip(W, G)), (D, ip(rt(F), F)), (B, ip(W, F)),
               (K, ip(W, Z)), (B, ip(Z, F)), (B, ip(Z, m)),
               (H, hx(Z)), (S, ip(Z, G)), (hx(G+Z), hx(G+W))]]
    assert gap(K-S) >= -1e-11 and gap(gram(W)-K) >= -1e-11
    old_r = gram(g - project(points([0], range(1, k+1)), G))
    sharp_r = gram(g - project(band, G))
    assert gap(old_r-sharp_r) > 1e-10 and gap(sharp_r) > 1e-10
    proxy_r = S - S @ np.linalg.solve(K, S)
    assert gap(proxy_r-sharp_r) >= -1e-11
    estimates = [H + sharp_r, H + proxy_r]
    for a in [0.25, 1., 4., 16.]:
        M = ip(Z, G) - ip(rx(Z), G) / (a+2)
        estimates.append(S + a/(a+2)*H - M.T @ np.linalg.solve(K + hx(Z)/(a*(a+2)), M))
    avg = 0.
    least = 1.
    missed = []
    for l in range(L+1):
        A = points(strip, range(1-l, 1))
        AB = A + band
        pf, qf, pg, qg = (project(A, m), project(AB, m), project(A, g), project(AB, g))
        V = gram(qf-pf)
        avg += V[0, 0] / D[0, 0] / (L+1)
        missed.append(gram(g-qg)[0, 0])
        checks.extend([np.max(abs(pg-project(A, G))), np.max(abs(project(A, Z)-project(A, W))),
                       np.max(abs(qg-project(AB, G)))])
        least = min(least, gap(H-gram(project(A, Z))), gap(H-gram(pg)))
        exterior = gram(pg)+gram(g-qg)
        for E in estimates:
            least = min(least, gap(E-exterior))
        for gram_test, E in [(K, H)] + [(S, E) for E in estimates]:
            for tau in [0.07, 0.25, 0.5, 0.85]:
                opt = B.T @ np.linalg.solve(gram_test + (1/tau-1)*E, B)
                least = min(least, gap((1-tau)*V + tau*D - opt))
    cshift = ip(m, shift(m))[0, 0] / D[0, 0]
    top = k/(L+1) + (1-k/(L+1))*np.sqrt(1-cshift**2)
    ell_sq = B[0, 0]**2/(D[0, 0]*S[0, 0])
    e = min(1., estimates[0][0, 0]/S[0, 0])
    lower = max(0., np.sqrt(ell_sq*(1-e))-np.sqrt((1-ell_sq)*e))**2
    assert max(checks) < 1e-11 and least > -1e-11
    assert min(missed) > 1e-10 and 0 < lower <= avg + 1e-11 <= top + 2e-11
    print("free lattice, component 1")
    print(" D, Sigma, K, raw, H =", *(f"{v[0,0]:.10g}" for v in [D,S,K,gram(W),H]))
    print(" residual wall, band, box proxy =", *(f"{v[0,0]:.10g}" for v in [old_r,sharp_r,proxy_r]))
    print(f" min over prefixes of missing square = {min(missed):.9g}")
    print(f" lower <= average <= upper : {lower:.8f} <= {avg:.8f} <= {top:.8f}")
    print(f" max identity error = {max(checks):.2g}, worst PSD violation = {max(0.,-least):.2g}")


def check_noise():
    # Two independent kinds of Ising chains. Conditional expectation on their
    # two end spins is linear, by simultaneous sign reversal.
    print("line noise: 1/a, raw square, local conditional square, log2 upper bound on separated fourth")
    for n in [8, 16, 32, 64, 128]:
        mu, M = .55, 3
        coords = np.arange(1, 2*n)
        def corr(d):
            return (np.exp(-mu*d/n) + np.exp(-mu*(8*n-d)/n)) / (1+exp(-8*mu))
        c = corr(2*n)
        u, v = corr(coords), corr(2*n-coords)
        ss = (u*u + v*v - 2*c*u*v) / (1-c*c)
        h2 = np.zeros_like(u)
        z = (coords/n-1)/.8
        use = np.abs(z) < 1
        h2[use] = np.exp(2 - 2/(1-z[use]**2))
        raw = n**(2*M-8) * h2.sum()**4
        box = n**(2*M-8) * h2.sum()**2 * (h2 @ ss)**2
        # n_colours = 2**(4*n). Distinct sites have no two-point pairings.
        four = 4*M*log2(n)-4*n
        assert exp(-4*mu) * raw <= box <= raw * (1+1e-12)
        print(f" {n:3d}  {raw:13.6g}  {box:13.6g}  {four:6.1f}")


def check_wrong_side():
    m, s, r = .7, 4., .8
    D = exp(-2*m*s)
    ratios = [exp(-2*m*(s-u))/D for u in [-r, r]]
    assert ratios[0] < 1 < ratios[1]
    print("OU normalized squared response, opposite and own side =", *(f"{v:.8f}" for v in ratios))


if __name__ == "__main__":
    check_gaussian()
    check_noise()
    check_wrong_side()
