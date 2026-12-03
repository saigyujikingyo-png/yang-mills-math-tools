"""Independent oriented 2x2 Wilson products and derivatives at every link."""

from io import BytesIO
import subprocess

import numpy as np


def reference(q):
    t, l = q.shape[:2]
    root = l**1.5
    a, b, c, d = np.moveaxis(q, -1, 0)
    u = np.empty(a.shape+(2, 2), complex)
    u[..., 0, 0], u[..., 0, 1] = a+1j*b, c+1j*d
    u[..., 1, 0], u[..., 1, 1] = -c+1j*d, a-1j*b
    gen = np.asarray([[[1j, 0], [0, -1j]], [[0, 1], [-1, 0]], [[0, 1j], [1j, 0]]])
    beta = 2.299188

    def adj(x):
        return x.conj().swapaxes(-1, -2)

    def at(x, mu, jump=1):
        return np.roll(x, -jump, axis=(0, 3, 2, 1)[mu])

    def trace(x):
        return (x[..., 0, 0].real+x[..., 1, 1].real)/2

    def dot(x, y):
        return (x.conj()*y).sum(axis=(-1, -2)).real/2

    def total(x):
        return x.sum(axis=(1, 2, 3))

    def quad(x):
        return np.stack([x[..., 0, 0].real, x[..., 0, 0].imag, x[..., 0, 1].real, x[..., 0, 1].imag], axis=-1)

    def plaq(i, j):
        x, y = u[..., i, :, :], u[..., j, :, :]
        return total(dot(x@at(y, i), y@at(x, j)))/root

    deriv = np.zeros(q.shape[:-1]+(3,))
    lap = np.zeros(q.shape[:-1])

    def rectangle(i, j, sign):
        x, y = u[..., i, :, :], u[..., j, :, :]
        edges = [x, at(y, i), at(at(y, i), j), adj(at(x, j, 2)), adj(at(y, j)), adj(y)]
        path = [(i, ()), (j, (i,)), (j, (i, j)), (i, (j, j)), (j, (j,)), (j, ())]
        value = trace(edges[0]@edges[1]@edges[2]@edges[3]@edges[4]@edges[5])
        for slot, (mu, shifts) in enumerate(path):
            def reindex(z):
                for axis in shifts:
                    z = at(z, axis, -1)
                return z
            lap[..., mu] += sign*reindex(value)/root
            for g, generator in enumerate(gen):
                factors = edges.copy()
                factors[slot] = generator@edges[slot] if slot < 3 else -edges[slot]@generator
                product = factors[0]
                for other in factors[1:]:
                    product = product@other
                deriv[..., mu, g] += sign*reindex(trace(product))/(3*root)
        return total(value)/root

    axes = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
    rect, words, sources = [], [], []
    for i, j, k in axes:
        r = rectangle(i, k, 1)-rectangle(j, k, -1)
        m = plaq(i, k)-plaq(j, k)
        e = plaq(0, i)-plaq(0, j)
        rect.append(r)
        words.append((r+m)/64)
        sources.append(e-at(e, 0)+(m-at(m, 0, 2))/2)
    U = np.mean(rect, axis=0)
    rows = [float(np.mean(U*at(U, 0, j))) for j in range(5)]
    foot = np.zeros(q.shape[:4]+(3, 6))
    coords = np.indices((l, l, l))
    mask_rows = []
    for a, (i, j, k) in enumerate(axes):
        link = u[..., k, :, :]
        force = sum((-beta*deriv[..., k, m, None, None])*(g@link) for m, g in enumerate(gen))
        def pins(direction):
            other = u[..., direction, :, :]
            pos = other@at(link, direction)@adj(at(other, k))
            neg = adj(at(other, direction, -1))@at(link, direction, -1)@at(at(other, k), direction, -1)
            return neg, pos
        spatial = sum(pins(i)+pins(j))
        stat = lap[..., k]+dot(force, spatial)
        rate = .2402907280+.019*np.maximum(0., dot(spatial, spatial)-1/64-1.e-9)
        foot[..., k-1, :4] = quad(force)
        foot[..., k-1, 4] = stat
        foot[..., k-1, 5] = rate
        minus, plus = (dot(force, v) for v in pins(0))
        right = at(sources[a], 0, 2)-at(words[a], 0)
        left = -at(sources[a], 0, -4)-at(words[a], 0, -1)
        inv = (1/at(rate, 0)+1/at(rate, 0, -1))/2
        for parity in (0, 1):
            mask = (coords[3-i]+coords[3-j]) % 2 == parity
            backward = total((stat+2*minus)*mask)
            forward = total((stat+2*plus)*mask)
            z = mask*(stat+minus+plus)
            g = total(z)**2
            mask_rows.append([np.mean((at(U, 0)*backward+at(U, 0, -1)*forward)/2),
                              np.mean((right*backward+left*forward)/2),
                              np.mean(g+total((inv-1)*z*z)),
                              np.mean(total((1/.2402907280-inv)*z*z)), np.mean(g)])
    return foot, np.array(rows+list(np.mean(mask_rows, axis=0)))


def independent(exe):
    results = {}
    for index in (-1, -2):
        params = [str(index), "1", "0", "1", "2", "8583915", "77128961"]
        stream = BytesIO(subprocess.check_output([exe, *params]))
        def block(shape):
            return np.frombuffer(stream.read(int(np.prod(shape))*8), np.float64).reshape(shape)
        field = block((32, 4, 4, 4, 4, 4))
        foot = block((32, 4, 4, 4, 3, 6))
        raw = np.fromstring(stream.read().decode(), sep=",")[2:].reshape(2, 10)[0]
        tangent, report = reference(field)
        errors = np.max(abs(foot-tangent), axis=(0, 1, 2, 3, 4))
        diff = np.max(abs(raw-report))
        assert max(errors) < 2.e-12 and diff < 2.e-11, (errors, diff)
        results["cold" if index == -1 else "hot"] = {
            "links": int(np.prod(foot.shape[:-1])), "force_max": float(max(errors[:4])),
            "static_max": float(errors[4]), "rate_max": float(errors[5]), "ten_raw_max": float(diff)}
    return results
