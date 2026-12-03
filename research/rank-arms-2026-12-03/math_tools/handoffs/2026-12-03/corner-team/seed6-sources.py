"""Check one-layer seams, odd/even traces, and the collision-entropy sum.

The small spin strip gives a noncommuting check. The 2D SU(2) computation
uses the exact Wilson interpolation and numerical Haar / character quadrature.
No near-continuum four-dimensional estimates are inferred.
"""

from itertools import product
from math import log

import numpy as np
from scipy.special import ive, roots_legendre


def close(a, b, tol=2e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def gauss(order):
    x, w = roots_legendre(order)
    return (1 + x) / 2, w / 2


def metric(a, d, weights, c):
    """Rows hold the arm and its derivative, each with a free scalar normalization."""
    g = a @ a.T
    assert (g > 0).all()
    dg = d @ a.T
    conn = (d @ d.T) / g - (dg / g) * (dg.T / g)
    close(weights @ conn @ weights, c)
    norm = np.linalg.norm(a, axis=1, keepdims=True)
    h = a / norm
    dh = (d - h * (h * d).sum(axis=1, keepdims=True)) / norm
    val = (dh * dh).sum(axis=1)
    close(val, conn.diagonal())
    energy = weights @ val
    length = weights @ np.sqrt(val)
    chord = -2 * np.expm1(-c / 2)
    assert chord <= length**2 + 2e-11 and length**2 <= energy + 2e-11
    if energy < 2:
        assert c <= -2 * np.log1p(-energy / 2) + 2e-11
    if length < np.pi / 2:
        assert c <= -2 * np.log(np.cos(length)) + 2e-11
    return np.array((c, chord, length**2, energy))


def spin_strip():
    """Two spins per row and one horizontal bond. The row measure is uniform."""
    rows = np.array(list(product((-1, 1), repeat=2)))
    mag = .37 * np.prod(rows, axis=1)
    vert = .61 * rows @ rows.T
    old = (mag[:, None] + mag[None, :]) / 2 + vert
    # Indices are (left row, right row, new row).
    delta = (vert[:, None, :] + vert[None, :, :] + mag[None, None, :]
             - vert[:, :, None])

    def seam(u):
        raw = np.exp(old[:, :, None] + u * delta) / len(rows)**2
        return raw.sum(axis=2), (raw * delta).sum(axis=2), raw

    t = seam(0)[0]
    close(seam(1)[0], t @ t)
    assert np.linalg.norm(t @ seam(.43)[0] - seam(.43)[0] @ t) > 1e-4
    ev, u = np.linalg.eigh(t)
    assert ev.min() > 0

    def power(s):
        return (u * ev**s) @ u.T

    nodes, weights = gauss(32)
    for n in (4, 5, 6, 7, 12, 13):
        p, q = (n - 2) // 2, (n - 1) // 2
        assert p + q == n - 2
        a, b = power(p / 2), power(q / 2)
        g0, g1 = power(p), power(q)
        for v, w in ((0, 0), (0, 1), (1, 0), (1, 1), (.27, .27), (.22, .83)):
            s, ds, raw1 = seam(v)
            h, dh, raw2 = seam(w)
            # Six explicit row indices give the two local insertions under the path law.
            measure = np.einsum("abe,bc,cdf,da->abcdef", raw1, g0, raw2, g1)
            z = measure.sum()
            left = delta[:, :, None, None, :, None]
            right = delta[None, None, :, :, None, :]
            cov = (measure * left * right).sum() / z - (
                (measure * left).sum() * (measure * right).sum() / z**2)
            close(z, np.sum((a @ s @ b) * (a @ h @ b)))
            close(cov, np.trace(ds @ g0 @ dh @ g1) / z -
                  np.trace(ds @ g0 @ h @ g1) * np.trace(s @ g0 @ dh @ g1) / z**2)
            if v in (0, 1) and w in (0, 1):
                close(z, (ev**(n + v + w)).sum())
            if v == w:
                assert cov >= -2e-13
        f = [log((ev**k).sum()) for k in (n, n + 1, n + 2)]
        arms, derivatives = zip(*[((a @ s @ b).ravel(), (a @ ds @ b).ravel())
                                   for s, ds, _ in map(seam, nodes)])
        values = metric(np.array(arms), np.array(derivatives), weights, f[0] + f[2] - 2 * f[1])
        print(f"spin n={n:2}", values)


def su2(space, beta, periods, radial, order, cutoff):
    """SU(2) Wilson on a spatial circle. A new time row has no magnetic plaquettes."""
    theta = np.pi * np.arange(1, radial + 1) / (radial + 1)
    w = 2 * np.sin(theta)**2 / (radial + 1)
    x = np.cos(theta)
    dims = np.arange(1, cutoff + 1)
    char = np.sin(theta[:, None] * dims) / np.sin(theta)[:, None]
    fourier = w[:, None] * char / dims
    base = ive(dims, beta) / ive(1, beta)
    rho = base**space
    root = np.sqrt(2 + 2 * x)

    def seam(u):
        # k_u(g) = exp((1-u) beta x) z(u beta sqrt(2+2x)), x=Tr(g)/2.
        arg = beta * u * root
        if u == 0:
            z, dz = np.ones_like(x), np.zeros_like(x)
        else:
            z = 2 * ive(1, arg) * np.exp(arg) / arg
            dz = beta * root * ive(2, arg) / ive(1, arg)
        k = np.exp((1 - u) * beta * x) * z
        g = k @ fourier
        dg = (k * (-beta * x + dz)) @ fourier
        r = g / g[0]
        dr = (dg - r * dg[0]) / g[0]
        return r**space, space * r**(space - 1) * dr

    close(seam(0)[0], rho)
    close(seam(1)[0], rho**2)
    nodes, weights = gauss(order)
    a, d = map(np.array, zip(*(seam(u) for u in nodes)))
    results = []
    for n in periods:
        f = [log((rho**k).sum()) for k in (n, n + 1, n + 2)]
        damping = rho**((n - 2) / 2)
        results.append(metric(a * damping, d * damping, weights, f[0] + f[2] - 2 * f[1]))
    return np.array(results)


def entropy():
    # Verify every coefficient of the exact entropy difference by integer arithmetic.
    checks = 0
    for n in range(5, 100):
        for t in range(4, n):
            r = np.arange(t + 1, 2 * n)
            w = np.minimum(2 * (r - t), r) - np.minimum(2 * np.maximum(r - n, 0), r)
            tent = np.maximum(np.minimum(r - t, 2 * n - t - r), 0)
            assert ((0 <= tent) & (tent <= w) & (w <= r)).all()
            coeff = np.zeros(2 * n + 1, dtype=int)
            coeff[r - 1] += w
            coeff[r] -= 2 * w
            coeff[r + 1] += w
            target = np.zeros_like(coeff)
            for k, val in ((t, 2), (2 * t, -1), (n, -2), (2 * n, 1)):
                target[k] += val
            assert np.array_equal(target, coeff)
            checks += 1
    print("integer entropy and triangular coefficient tests:", checks)
    for mult in (1, 3, 60):
        eig = np.array([1.] * mult + [.93, .87, .51, .4])
        f = np.log((eig**np.arange(1503)[:, None]).sum(axis=1))
        c = np.diff(f, 2)
        for s in (4, 9, 14, 40):
            tau = np.minimum(2 * np.maximum(np.arange(len(c)) + 1 - s, 0),
                             np.arange(len(c)) + 1)
            close(log(mult) + tau @ c, 2 * f[s] - f[2 * s])


def long_tail():
    """Four oriented species on a symmetric 4-torus, two states per species."""
    nodes, weights = gauss(80)
    for side in (8, 16, 32, 64):
        horizon = side**3
        b = 10 * np.log(side)
        lam = np.tanh(b / 2)
        lam_log = np.log1p(-2 * np.exp(-b) / (1 + np.exp(-b)))
        h = 2 * np.exp(-b) / (1 + np.exp(-2 * b * nodes))
        dlogh = 2 * b / (1 + np.exp(2 * b * nodes))
        r = (1 - h) / (1 + h)
        dlogr = -2 * h * dlogh / (1 - h**2)
        def logz(k):
            return np.log1p(np.exp(k * lam_log))
        def f(u, v):
            ns = np.array([u, v, 1, 1]) * side
            return np.prod(ns) * np.sum(logz(ns) / ns)
        shape = (4 * f(.25, 2) + f(3, 1) - 5 * f(1, 1)) / 6
        h2 = side**3 * (2 * logz(side) - logz(2 * side))
        vcap = 8 * side**3 * b**2 * np.exp(-2 * b)
        for n in (4, side, 2 * side, horizon):
            q = r**2 * lam**(n - 2)
            test = side**3 * q / (1 + q)**2 * dlogr**2
            assert test.max() <= vcap and weights @ test <= vcap
        assert abs(h2 / side**3 - log(2)) < 1e-6
        assert abs(shape / side**3 - log(2) / 2) < 1e-6
        total_cap = ((horizon + 1) * (horizon + 2) / 2 - 10) * vcap
        print(f"oriented N={side:2} R={horizon:6}, weighted cap={total_cap:.9g} "
              f"H2/N^3={h2 / side**3:.10g} logW/N^3={shape / side**3:.10g}")


def finite_shape(order):
    """A periodic Ising rectangle verifies the perpendicular entropy difference.

    The extra spin is absent at u=0 and fully present at u=1. Its temporal
    interaction and its two new spatial bonds are turned on together.
    """
    n, beta = 8, .41
    a = n // 4
    nodes, weights = gauss(order)

    def strip(m):
        rows = np.array(list(product((-1., 1.), repeat=m + 1)))
        old = rows[:, :m]
        mag = (old * np.roll(old, 1, axis=1)).sum(axis=1)
        delta = (rows * np.roll(rows, 1, axis=1)).sum(axis=1) - mag
        base = beta * (old @ old.T + (mag[:, None] + mag[None, :]) / 2)
        score = beta * (np.outer(rows[:, -1], rows[:, -1]) +
                        (delta[:, None] + delta[None, :]) / 2)

        def analyze(u):
            t = np.exp(base + u * score) / len(rows)
            val, basis = np.linalg.eigh(t)
            assert val.min() > -2e-12
            val = np.maximum(0., val)
            z = {k: (val**k).sum() for k in range(2, 3 * n + 1)}
            r = basis.T @ (t * score) @ basis
            def mean(k):
                return (r.diagonal() @ (val**(k - 1))) / z[k]
            pres = 0.
            for k in range(n, 2 * n):
                p, q = (k - 2) // 2, (k - 1) // 2
                cov = ((val**p) @ (r**2) @ (val**q)) / z[k] - mean(k)**2
                assert cov >= -1e-11
                c = log(z[k] * z[k+2] / z[k+1]**2)
                bound = sqrt_clip(cov * np.expm1(c))
                assert abs(mean(k) - mean(k + 1)) <= bound + 2e-11
                pres += bound
            return z, 2 * n * (mean(n) - mean(2 * n)), 2 * n * pres
        return analyze

    def sqrt_clip(x):
        return np.sqrt(max(0., x))

    signed, upper = 0., 0.
    for m in range(a, n):
        run = strip(m)
        if m == a:
            small = run(0.)[0]
        for node, wt in zip(nodes, weights):
            _, integrand, bound = run(node)
            signed += wt * integrand
            upper += wt * bound
    z = run(1.)[0]
    f = {k: log(v) for k, v in z.items()}
    close(log(small[n]), f[a])
    difference = (2 * f[n] - f[2 * n]) - (2 * log(small[n]) - log(small[2 * n]))
    close(signed, difference, 3e-10)
    assert abs(signed) <= upper + 3e-10
    direct = (4 * log(small[2 * n]) + f[3 * n] - 5 * f[n]) / 6
    same = sum(min(4 * (r - a), 3 * (2 * n - r)) *
               (f[r-1] + f[r+1] - 2 * f[r]) for r in range(a + 1, 2 * n)) / 3
    same += (f[n] - 2 * f[2 * n] + f[3 * n]) / 6
    close(same + 2 * signed / 3, direct, 3e-10)
    return np.array((direct, same, difference, upper))


if __name__ == "__main__":
    np.set_printoptions(precision=10)
    print("curvature, squared chord, squared length, integrated covariance")
    spin_strip()
    for width, coupling in ((3, 4.), (6, 11.), (12, 44.)):
        ns = (4, 5, 8, 9)
        a = su2(width, coupling, ns, 80, 36, 12)
        b = su2(width, coupling, ns, 140, 64, 20)
        close(a, b, 3e-10)
        for n, vals in zip(ns, b):
            print(f"SU(2) L={width:2} beta={coupling:4} n={n}", vals)
    entropy()
    long_tail()
    coarser, shape = finite_shape(32), finite_shape(48)
    close(coarser[:3], shape[:3], 2e-10)
    # Square roots in the integrated upper envelope slow down the quadrature.
    close(coarser[3], shape[3], 2e-6)
    print("Ising shape, same-axis term, transverse difference, bound:", shape)
