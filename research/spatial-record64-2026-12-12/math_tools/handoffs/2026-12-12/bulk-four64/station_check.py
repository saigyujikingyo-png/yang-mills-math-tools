"""Reduced SU(2) station test for the implicit second derivative in (488).

This small patch uses two active axes and a prescribed positive weight.
It tests the station algebra. Its geometry is smaller than the Run patch.
"""
from itertools import product
import numpy as np
from flat_check import exp_quat, log_quat, inv, mul


UNITY = np.array([1., 0., 0., 0.])


def unit(q):
    return q/np.linalg.norm(q, axis=-1, keepdims=True)


def geometry():
    coords = list(product(range(-1, 2), repeat=2))
    assert coords[4] == (0, 0)
    weight = np.array([(2-abs(x))*(2-abs(y)) for x, y in coords])/16.
    assert weight.sum() == 1.
    edges = {}
    def edge(z, direction):
        return edges.setdefault((tuple(z), direction), len(edges)+1)
    def path(x, y, order, n):
        z = list(x)
        out = []
        for direction in order:
            while z[direction] != y[direction]:
                if z[direction] < y[direction]:
                    out.append(edge(z, direction))
                    z[direction] += 1
                else:
                    z[direction] -= 1
                    out.append(-edge(z, direction))
        assert tuple(z) == y and len(out) <= n
        return out+[0]*(n-len(out))

    shifted = [[(k+a, b) for a, b in coords] for k in (0, 3)]
    routes = np.array([[[[path(x, y, order, 4) for order in ((0, 1), (1, 0))]
                         for y in frame] for x in frame] for frame in shifted])
    straight = np.array([path(x, y, (0, 1), 3) for x, y in zip(*shifted)])
    assert len(edges) == 27 and straight.min() > 0
    return routes, straight, weight, len(edges)


def routes_product(table, routes):
    u = exp_quat(np.vstack((np.zeros(3), table)))
    seq = u[abs(routes)]
    seq[..., 1:] *= np.where(routes >= 0, 1., -1.)[..., None]
    out = UNITY.copy()
    for j in range(seq.shape[-2]):
        out = mul(out, seq[..., j, :])
    return out


def pack(h):
    return log_quat(np.delete(h, 4, axis=1)).reshape(-1)


def unpack(x):
    a = np.zeros((2, 9, 3))
    a[:, np.arange(9) != 4] = x.reshape(2, 8, 3)
    return exp_quat(a)


def update(h, u):
    return np.mean(mul(h[:, None, :, :], inv(u)), axis=2)


def equation(q, links):
    h = unpack(q)
    station = mul(h, inv(update(h, links)))[..., 1:]
    station -= station[:, 4:5].copy()
    return np.delete(station, 4, axis=1).reshape(-1)


def solve(links):
    h = np.tile(UNITY, (2, 9, 1))
    for _ in range(60):
        h1 = unit(update(h, links))
        h1 = mul(inv(h1[:, 4:5]), h1)
        err = np.max(abs(h1-h))
        h = h1
        if err < 8.e-16:
            break
    q = pack(h)
    assert np.max(abs(equation(q, links))) < 2.e-14
    return q


def verify():
    routes, straight, weight, n = geometry()
    rng = np.random.default_rng(6477)
    b = .046*rng.normal(size=(n, 3))
    direction = .4*rng.normal(size=(n, 3))
    def links(z):
        u = routes_product(z, routes).mean(axis=-2)
        assert np.max(abs(inv(u)-u.swapaxes(1, 2))) < 1.e-14
        return u
    def value(z, q):
        h = unpack(q)
        p = unit(np.einsum("x,sxa->sa", weight, h))
        long = routes_product(z, straight)
        zz = mul(h[0], mul(long, inv(h[1])))
        pred = unit(weight @ zz)
        return log_quat(mul(inv(p[0]), mul(pred, p[1])))
    def true(z):
        return value(z, solve(links(z)))

    h = 2.e-5
    flat = weight @ direction[straight-1].sum(axis=1)
    linear = (true(h*direction)-true(-h*direction))/(2*h)
    assert np.max(abs(flat-linear)) < 3.e-8
    ub = links(b)
    q = solve(ub)
    dq = np.eye(q.size)*h
    jac = np.array([(equation(q+row, ub)-equation(q-row, ub))/(2*h)
                    for row in dq]).T
    d1 = -(equation(q, links(b+h*direction))-equation(q, links(b-h*direction)))/(2*h)
    q1 = np.linalg.solve(jac, d1)
    # Second jet from the differentiated station equation.
    def centered(fun, step):
        return (fun(step)+fun(-step)-2*fun(0.))/(step*step)
    def richardson(fun):
        h2 = .001
        return (4*centered(fun, h2/2)-centered(fun, h2))/3
    d2 = -richardson(lambda t: equation(q+t*q1, links(b+t*direction)))
    q2 = np.linalg.solve(jac, d2)
    q2_true = richardson(lambda t: solve(links(b+t*direction)))
    stn = np.max(abs(q2-q2_true))
    output = richardson(lambda t: true(b+t*direction))
    implicit = richardson(lambda t: value(b+t*direction, q+t*q1+.5*t*t*q2))
    missing = richardson(lambda t: value(b+t*direction, q+t*q1))
    full_err = np.max(abs(output-implicit))
    omitted_err = np.max(abs(output-missing))
    assert stn < 1.e-7 and full_err < 1.e-7 and omitted_err > 1.e-5
    print("reduced SU(2) patch, station/output second derivative errors",
          n, stn, full_err, "omitting station curvature", omitted_err)


if __name__ == "__main__":
    verify()
