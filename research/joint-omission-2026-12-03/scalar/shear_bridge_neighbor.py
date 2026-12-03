"""Controls on the two adjacent layers for the original r1 bridge."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from . import shear_r1_bridge as bridge
from .shear_local_score_cost import neighbor


BETA = Q("2.299188")


def coefficients(c, beta, goal):
    """One cost-reduced row, charged once, in the frozen 16-column order."""
    if len(c) != 3 or not any(c) or not 0 <= goal <= 1:
        raise ValueError("three nonzero-as-a-vector coefficients and target in [0,1] required")
    degree = max(i+1 for i, x in enumerate(c) if x)
    drop = Q(neighbor(degree, beta, beta, 2)["relative_cost_drop"])
    row = [2*x for x in c]
    row += [-(1-drop)*(1 if i == j else 2)*c[i]*c[j] for i, j in bridge.TRI]
    return row + [Q(0)]*6 + [-goal]


def evaluate(field, coefficients, beta=float(BETA)):
    """Return five raw averages on (time,z,y,x,direction,quaternion) data.

    Columns are R, G, controlled R, controlled G and ||r1||^2. Only the two
    adjacent layers are differentiated. All signed spatial products are kept.
    """
    q = np.asarray(field, dtype=float)
    if (q.ndim != 6 or q.shape[0] < 21 or q.shape[-2:] != (4, 4)
            or any(n < 4 or n % 2 for n in q.shape[1:4])):
        raise ValueError("need a time period >= 21 and even spatial periods >= 4")
    if len(coefficients) != 3 or beta < 0:
        raise ValueError("expected three coefficients and nonnegative beta")
    if not np.isfinite(q).all() or np.max(abs((q*q).sum(axis=-1)-1)) > 1e-9:
        raise ValueError("expected unit quaternions")
    root = np.sqrt(np.prod(q.shape[1:4]))
    a, b, c, d = np.moveaxis(q, -1, 0)
    u = np.empty(a.shape+(2, 2), dtype=complex)
    u[..., 0, 0], u[..., 0, 1] = a + 1j*b, c + 1j*d
    u[..., 1, 0], u[..., 1, 1] = -c + 1j*d, a - 1j*b
    gen = np.array([[[1j, 0], [0, -1j]], [[0, 1], [-1, 0]], [[0, 1j], [1j, 0]]])
    step = 1 / (2*(3+18*beta))

    def at(x, mu, offset=1):
        return np.roll(x, -offset, axis=(0, 3, 2, 1)[mu])

    def adj(x):
        return x.conj().swapaxes(-1, -2)

    def dot(x, y):
        return (x.conj()*y).sum(axis=(-1, -2)).real/2

    def scale(x, y):
        return x[..., None, None]*y

    def spatial(x):
        return x.sum(axis=(1, 2, 3))

    def pair(mu, nu):
        x, y = u[..., mu, :, :], u[..., nu, :, :]
        l, r = x@at(y, mu), y@at(x, nu)
        return (spatial(dot(l, r))/root,
                spatial(dot(l@at(at(y, mu), nu), y@at(y, nu)@at(at(x, nu), nu)))/root)

    def staples(mu, nu):
        x, y = u[..., mu, :, :], u[..., nu, :, :]
        forward = y@at(x, nu)@adj(at(y, mu))
        reverse = adj(at(y, nu, -1))@at(x, nu, -1)@at(at(y, nu, -1), mu)
        return forward + reverse

    output = []
    derivative_error = 0.
    for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        mi, ri = pair(i, k)
        mj, rj = pair(j, k)
        M = mi-mj
        J = (M+ri-rj)/64
        E = pair(0, i)[0]-pair(0, j)[0]
        F = E-at(E, 0)+(M-at(M, 0, 2))/2
        right = at(F, 0, 8)-at(J, 0, 4)
        left = -at(F, 0, -10)-at(J, 0, -4)
        si, sj = staples(k, i), staples(k, j)
        g, hs = si-sj, si+sj
        x, b = u[..., k, :, :], hs/4
        p, z = dot(x, g), dot(x, b)
        c0, c1, c2 = map(float, coefficients)
        value = c0+c1*z+c2*(2*z*z-1)
        deriv = c1+4*c2*z
        lap = 3*p*value+(5*p*z-2*dot(g, b))*deriv-4*c2*p*(dot(b, b)-z*z)
        grad = scale(value, g-scale(p, x))+scale(p*deriv, b-scale(z, x))
        force = -(beta/root)*grad
        static = spatial(lap/root+dot(force, hs))
        full = hs+staples(k, 0)
        y = u[..., 0, :, :]
        past, future = at(y, 0, -1), y
        terms = []
        for sign, linear in ((-1, past@force@adj(at(past, k))),
                             (1, adj(future)@force@at(future, k))):
            v, h = at(x, 0, sign), at(full, 0, sign)
            w = dot(linear, v)
            correction = 3*w + beta*(w*dot(v, h)-dot(linear, h))
            check = sum(dot(linear, a@v)*dot(h, a@v) for a in gen)
            derivative_error = max(derivative_error, float(abs(correction-3*w+beta*check).max()))
            terms.append((spatial(w), spatial(w-step*correction)))
        row = []
        for minus, plus in zip(*terms):
            response = (right*(static+2*minus)+left*(static+2*plus))/2
            row.extend([response.mean(), np.mean((static+minus+plus)**2)])
        output.append(row+[np.mean(right*left)])
    return np.mean(output, axis=0), derivative_error


def fixture():
    results = {}
    c = [Q(1), Q(-1, 3), Q(1, 8)]
    for side in (4, 6):
        with TemporaryDirectory() as folder:
            exe = bridge.build(Path(folder), side)
            raw = subprocess.check_output([exe, "--fixture", "field"])
            field = np.frombuffer(raw, np.float64).reshape(24, side, side, side, 4, 4)
            sample = np.fromstring(subprocess.check_output([exe, "--fixture"]).decode(), sep=",")
        values, error = evaluate(field, c)
        original = sample[2:18]
        weights = bridge.coefficients(c+[Q(0)]*9)
        expected = [np.dot(list(map(float, c)), original[:3]),
                    -np.dot(list(map(float, weights[3:9])), original[3:9]), original[15]]
        mismatch = float(np.max(abs(values[[0, 1, 4]]-expected)))
        assert mismatch < 1e-11 and error < 1e-11
        results[str(side)] = {"base_max_error": mismatch, "generator_max_error": error,
                              "single_fixture_only": values.tolist()}
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="mode", required=True)
    commands.add_parser("fixture")
    item = commands.add_parser("row")
    item.add_argument("coefficients", nargs=3, type=Q)
    item.add_argument("--beta", type=Q, default=BETA)
    item.add_argument("--target", type=Q, default=Q(0))
    args = cli.parse_args()
    if args.mode == "row":
        result = list(map(str, coefficients(args.coefficients, args.beta, args.target)))
    else:
        result = fixture()
    print(json.dumps(result, indent=2))
