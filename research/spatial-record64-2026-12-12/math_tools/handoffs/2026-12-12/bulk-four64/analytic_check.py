"""Independent checks of the analytic extension used only for (505)."""
import numpy as np
from flat_check import inv, mul, log_quat
from station_check import geometry, update, solve, unpack, unit, routes_product


def polynomial():
    # The exact forward differences of a bounded low-frequency wave.
    s = 1300.
    z = np.array([21.+18j, -13.+14j, 12.-12j, 9.+3j])
    k = np.array([.91, -1.1, .63, .11])
    d = np.expm1(1j*k/s)
    n = 14
    p = np.array([1.+0j])
    for i in range(4):
        a = np.ones(n, complex)
        for m in range(1, n):
            a[m] = a[m-1]*(z[i]-m+1)*d[i]/m
        p = np.convolve(p, a)[:n]
    exact = np.exp(1j*(k @ z)/s)
    assert abs(p.sum()-exact) < 1.e-13
    print("complex Newton error", abs(p.sum()-exact))


def extension():
    routes, straight, weight, n = geometry()
    rng = np.random.default_rng(6507)
    b = .018*rng.normal(size=(n, 3))
    v = .023*rng.normal(size=(n, 3))
    def products(table, paths):
        a = np.vstack((np.zeros(3, complex), table))
        # The real analytic expressions use a bilinear extension.
        r = np.sqrt((a*a).sum(axis=1, keepdims=True))
        u = np.concatenate((np.cos(r), a*np.sinc(r/np.pi)), axis=1)
        x = u[abs(paths)]
        x[..., 1:] *= np.where(paths >= 0, 1., -1.)[..., None]
        q = np.array([1., 0., 0., 0.], complex)
        for i in range(x.shape[-2]):
            q = mul(q, x[..., i, :])
        return q
    def norm(q):
        return q/np.sqrt((q*q).sum(axis=-1, keepdims=True))
    def value(z):
        a = b+z*v
        u = products(a, routes).mean(axis=-2)
        h = np.zeros((2, 9, 4), complex)
        h[..., 0] = 1.
        for _ in range(30):
            h1 = norm(update(h, u))
            h1 = mul(inv(h1[:, 4:5]), h1)
            err = np.max(abs(h1-h))
            h = h1
            if err < 1.e-15:
                break
        assert err < 1.e-13
        p = norm(np.einsum("x,sxa->sa", weight, h))
        pairs = mul(h[0], mul(products(a, straight), inv(h[1])))
        pred = norm(weight @ pairs)
        raw = mul(inv(p[0]), mul(pred, p[1]))
        r = np.sqrt(raw[1:] @ raw[1:])
        return np.arcsin(r)/r*raw[1:]
    def real(z):
        a = b+z*v
        u = routes_product(a, routes).mean(axis=-2)
        h = unpack(solve(u))
        p = unit(np.einsum("x,sxa->sa", weight, h))
        pairs = mul(h[0], mul(routes_product(a, straight), inv(h[1])))
        pred = unit(weight @ pairs)
        return log_quat(mul(inv(p[0]), mul(pred, p[1])))

    samples = np.array([value(np.exp(1j*t)) for t in np.arange(48)*(2*np.pi/48)])
    coeffs = np.fft.fft(samples, axis=0)/48
    error = np.max(abs(coeffs[24:]))
    assert error < 2.e-12 and np.max(abs(coeffs.imag)) < 1.e-12
    observed = []
    for x in (-.2, .07, .11, .16):
        restored = (x**np.arange(12)) @ coeffs[:12]
        observed.append(np.max(abs(real(x)-restored)))
    assert max(observed) < 1.e-12
    print("reduced analytic station negative modes and real-axis error",
          error, max(observed))


def main():
    polynomial()
    extension()


if __name__ == "__main__":
    main()
