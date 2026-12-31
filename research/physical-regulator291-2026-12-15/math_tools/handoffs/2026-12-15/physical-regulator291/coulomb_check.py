"""Numerical checks of the root-fixed Coulomb change of variables and its derivative.

Only finite algebra and deterministic examples. No sampling of a Wilson field.
Run with python3 -IB from the project root. Requires NumPy.
"""
import importlib.util
from pathlib import Path
from itertools import product, combinations

import numpy as np

spec = importlib.util.spec_from_file_location("local_regulator", Path(__file__).with_name("first.py"))
local_regulator = importlib.util.module_from_spec(spec)
spec.loader.exec_module(local_regulator)
multiply, prod, inv, rot = (getattr(local_regulator, k) for k in ("multiply", "prod", "inv", "rot"))
AXES = range(4)
RNG = np.random.default_rng(2911230)


def exponential(v):
    t = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate((np.cos(t), np.sinc(t/np.pi)*v), axis=-1)


def logarithm(u):
    vec = u[..., 1:]
    r = np.linalg.norm(vec, axis=-1, keepdims=True)
    theta = np.arctan2(r, u[..., 0:1])
    assert not np.any((r < 1e-14) & (u[..., 0:1] < 0))
    return np.divide(theta, r, out=np.ones_like(theta), where=(r > 0))*vec


def adjoint(u, v):
    zeros = np.zeros_like(v[..., 0:1])
    return rot(u, np.concatenate((zeros, v), axis=-1))[..., 1:]


def torus_table(n):
    freq = 2-2*np.cos(2*np.pi*np.arange(n)/n)
    den = sum(np.meshgrid(*([freq]*4), indexing="ij", sparse=True))
    den[(0,)*4] = np.inf
    return np.fft.ifftn(1/den).real


class FiniteBox:
    def __init__(self, b):
        self.n = 2*b+1
        self.sites = np.array(list(product(range(self.n), repeat=4)))
        vertex = {tuple(x): i for i, x in enumerate(self.sites)}
        self.root = vertex[(b,)*4]
        edges = list(local_regulator.edges(b))
        self.pos = np.array([x for x, _ in edges])
        self.axes = np.array([i for _, i in edges])
        self.start = np.array([vertex[x] for x, _ in edges])
        self.end = np.array([vertex[local_regulator.shift(x, j, 1)] for x, j in edges])
        e, v = len(edges), len(vertex)
        self.d = np.zeros((e, v))
        self.d[np.arange(e), self.start] = -1.
        self.d[np.arange(e), self.end] = 1.
        self.N = np.linalg.pinv(self.d, rcond=1e-12)
        self.root_N = self.N - self.N[self.root]
        self.proj = np.eye(e) - self.d @ self.N
        self.D = np.linalg.svd(self.d, full_matrices=True)[0][:, v-1:]
        np.testing.assert_allclose(self.D @ self.D.T, self.proj, atol=2e-13)
        idx = {item: i for i, item in enumerate(edges)}
        curl = []
        for site in self.sites:
            x = tuple(site)
            for a, c in combinations(AXES, 2):
                if max(x[a], x[c]) < self.n-1:
                    row = np.zeros(e)
                    row[idx[x, a]] = row[idx[local_regulator.shift(x, a, 1), c]] = 1
                    row[idx[x, c]] = row[idx[local_regulator.shift(x, c, 1), a]] = -1
                    curl.append(row)
        self.curl = np.array(curl)
        np.testing.assert_array_equal(self.curl @ self.d, np.zeros((len(curl), v)))
        assert self.D.shape[1] + v - 1 == e

    def gauge(self, u, g):
        return prod(g[self.start], u, inv(g[self.end]))

    def solve_small(self, u):
        r = np.zeros((len(self.sites), 3))
        for step in range(120):
            c = exponential(r)
            w = self.gauge(u, c)
            z = logarithm(w)
            if np.max(abs(self.d.T @ z)) < 1.e-14:
                return c, w, z, step
            r += self.root_N @ z
        raise RuntimeError("small-chart iteration did not converge")

    def check_neumann(self):
        # Even reflection in each pair of exterior half-grid planes.
        table = torus_table(2*self.n)
        x = self.sites
        green = np.zeros((len(x),)*2)
        for flip in product((False, True), repeat=4):
            y = np.where(flip, -1-x, x)
            delta = x[:, None, :]-y[None, :, :]
            green += table[tuple(np.moveaxis(delta, -1, 0))]
        err = np.max(abs(green @ self.d.T - self.N))
        assert err < 2e-13
        print(f"C4 reflected_neumann sites={len(x)} N_residual={err:.3e}")

    def check_differential(self):
        e = len(self.start)
        u = exponential(.014*RNG.normal(size=(e, 3)))
        c, w, z, iterations = self.solve_small(u)
        assert np.max(abs(c[self.root]-local_regulator.ONE)) < 1e-15
        # The torus substitutes only for checking deterministic matrix identities.
        table = torus_table(12)
        delta = self.pos[:, None, :] - self.pos[None, :, :]
        green = table[tuple(np.moveaxis(delta, -1, 0))] * (self.axes[:, None] == self.axes)
        m = self.D.T @ green @ self.D
        source = green @ self.curl.T
        projection = self.proj @ source
        aerr = np.max(abs(self.D.T @ projection - m @ self.D.T @ self.curl.T))
        assert aerr < 2.e-13
        potential = self.root_N @ source
        np.testing.assert_allclose(projection+self.d @ potential, source, atol=2e-13)
        assert np.max(abs(potential[self.root])) < 1e-13
        coeff = np.array([local_regulator.exp_diff(x) for x in z])
        worst, wrong, gauge_error = 0., 0., 0.
        for _ in range(12):
            weights = RNG.normal(size=(len(self.curl), 3))
            v = potential @ weights
            a = projection @ weights
            raw = source @ weights
            add = np.einsum("eij,ej->ei", coeff, a) - v[self.start] + adjoint(w, v[self.end])
            h = 1.e-6
            for exact, direction in ((True, add), (False, raw)):
                def shifted(t):
                    quat = adjoint(inv(c[self.start]), direction)
                    return self.solve_small(multiply(exponential(t*quat), u))
                plus, minus = shifted(h), shifted(-h)
                actual = (plus[2]-minus[2])/(2*h)
                err = np.max(abs(actual-a))
                if exact:
                    worst = max(worst, err)
                    dc = (plus[0]-minus[0])/(2*h)
                    zeta = multiply(dc, inv(c))[..., 1:]
                    gauge_error = max(gauge_error, np.max(abs(zeta-v)))
                else:
                    wrong = max(wrong, err)
        assert worst < 5e-9 and gauge_error < 5e-9 and wrong > .001
        print(f"C6,C14-C15 k={m.shape[0]} iterations={iterations} "
              f"co_closed={np.max(abs(self.d.T @ z)):.2e} matrix_error={aerr:.2e} "
              f"field_error={worst:.2e} root_gauge_error={gauge_error:.2e} "
              f"without_correction={wrong:.3e}")

    def check_coverage(self):
        # A numerical stationary point suffices as a witness for this finite example.
        # The global minimizer argument proving coverage is in the text.
        u = RNG.normal(size=(len(self.start), 4))
        u /= np.linalg.norm(u, axis=-1, keepdims=True)
        g = np.tile(local_regulator.ONE, (len(self.sites), 1))
        for step in range(5000):
            z = logarithm(self.gauge(u, g))
            div = self.d.T @ z
            if np.max(abs(div)) < 1e-11:
                break
            g = multiply(exponential(div/12), g)
            g = multiply(inv(g[self.root]), g)
            g /= np.linalg.norm(g, axis=-1, keepdims=True)
        assert np.max(abs(div)) < 1e-11
        restored = self.gauge(exponential(self.D @ (self.D.T @ z)), inv(g))
        err = np.max(abs(restored-u))
        assert err < 2e-10
        print(f"C19 finite_coverage iterations={step} max_angle={np.max(np.linalg.norm(z, axis=1)):.8f} "
              f"reconstruction={err:.2e}")


def prefix_telescoping():
    worst = 0.
    for n in (2, 4, 9, 31, 61):
        prefix = local_regulator.ONE
        k0 = local_regulator.ONE
        main = np.zeros(3)
        for _ in range(n):
            u = exponential(RNG.normal(size=3))
            k1 = exponential(RNG.normal(size=3))*RNG.uniform(.5, 1.)
            t = prod(k0, u, inv(k1)) + multiply(prefix-k0, prod(u, inv(k1))-inv(k0))
            main += t[1:]
            prefix = multiply(prefix, u)
            k0 = k1
        worst = max(worst, np.max(abs(main-prod(prefix, inv(k0))[1:])))
    assert worst < 2.e-13
    print(f"W5 nonunit_prefix_residual={worst:.3e}")


if __name__ == "__main__":
    assert __debug__
    box = FiniteBox(1)
    box.check_neumann()
    box.check_differential()
    box.check_coverage()
    prefix_telescoping()
