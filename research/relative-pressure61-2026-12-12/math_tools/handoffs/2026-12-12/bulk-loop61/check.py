"""Finite independent checks for bulk-loop61. Requires Python and NumPy.

Optional --source-root points at the fixed October Lean checkout. No file
is fetched by this script. Tests are finite checks, not limit proofs.
"""

from argparse import ArgumentParser
from fractions import Fraction as Fr
from hashlib import sha1
from itertools import product
from math import pi, sqrt
from pathlib import Path
import re

import numpy as np


SEED = 611212
rng = np.random.default_rng(SEED)
COMMIT = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"
BLOBS = {
    "YM/RG/Patch.lean": "1ba0ee683120d9355e9501b8139a31e8b8b752b8",
    "YM/RG/Block.lean": "b5b53828c5fb3fe94e1a69a4b0a24625371290ad",
    "YM/RG/History.lean": "33365810cb4e12dac569e2e3b8d5436268614c0f",
    "YM/Push/GRID_APPROXIMATION/Iterate.lean": "d5f61d22761bd6cbd9168bfb3eff7360fd259494",
    "YM/Overlay/Prior.lean": "7b0c7ea3a96af78557a50eb08e44ee17c709296c",
    "YM/Push/RELAY_DIFFERENCE/CalendarPrices.lean": "33337a958915e0b650a6e43175e953c47e87b68f",
    "YM/FullVolume/Cross.lean": "a47dd0344cd9314c051f0732c41776b16ab144ea",
    "YM/Lattice/Box.lean": "0c8b43f24038c312ea8d355e0b38cd6e8a755f28",
    "YM/Gauge/MatrixGroup.lean": "9db6c958d7502f354bb0562cec862ac6b7fd2364"
}
ONE = np.array([1., 0., 0., 0.])


def verify_anchors(source_root):
    here = Path(__file__).parent
    source = (here/"SOURCE.md").read_text(encoding="utf-8")
    source_links = re.findall(r"/blob/([a-f0-9]+)/([^#]+)#L(\d+)-L(\d+)", source)
    assert len(source_links) == 13 and {row[1] for row in source_links} == set(BLOBS)
    for commit, path, lower, upper in source_links:
        assert commit == COMMIT and path in BLOBS and 0 < int(lower) <= int(upper)
        if source_root:
            assert int(upper) <= len((source_root/path).read_bytes().splitlines())
    if source_root:
        for path, digest in BLOBS.items():
            data = (source_root/path).read_bytes()
            assert sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest() == digest
    return len(source_links), len(BLOBS) if source_root else 0


def mul(p, q):
    p, q = np.asarray(p), np.asarray(q)
    r, v, s, w = p[..., :1], p[..., 1:], q[..., :1], q[..., 1:]
    scalar = r*s-np.sum(v*w, axis=-1, keepdims=True)
    return np.concatenate([scalar, r*w+s*v+np.cross(v, w)], axis=-1)


def inv(q):
    return np.asarray(q)*np.array([1., -1., -1., -1.])


def chain(*factors):
    out = ONE
    for factor in factors:
        out = mul(out, factor)
    return out


def qexp(v):
    t = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(t), np.sinc(t/pi)*v], axis=-1)


def imaginary(v):
    return np.concatenate([np.zeros_like(v[..., :1]), v], axis=-1)


def act(p, v):
    return chain(p, imaginary(v), inv(p))[..., 1:]


def normalize(q):
    return q/np.linalg.norm(q, axis=-1, keepdims=True)


def maxabs(x):
    return float(np.max(np.abs(x)))


def check_residues_and_first_order():
    trials = 0
    for length in (3, 5, 7, 9, 13):
        for order in (2, 4, 7, 13):
            counts = np.array([1], dtype=object)
            for _ in range(order):
                counts = np.convolve(counts, np.ones(length, dtype=object))
            support = range(-(len(counts)//2), len(counts)//2+1)
            for residue in range(length):
                selected = [(x, p) for x, p in zip(support, counts) if x%length == residue]
                assert sum(p for _, p in selected) == length**(order-1)
                assert sum(x*p for x, p in selected) == 0
            overlap = sum(min(x, y) for x, y in zip(counts[length:], counts[:-length]))
            assert Fr(overlap, length**order) >= Fr(1, 6)
            assert max(counts)*length*sqrt(order)/length**order < 2
            trials += 1
    # The first order term (230) in a periodic plane, arbitrary small
    # background and constant (noncommuting) Lie input.
    length, order, count = 3, 4, 5
    n = count*length
    weights = np.array([1.])
    for _ in range(order):
        weights = np.convolve(weights, np.ones(length)/length)
    sites = np.array(list(product(range(count), repeat=2)))
    shifts = np.array(list(product(range(len(weights)), repeat=2)))
    probability = np.prod(weights[shifts], axis=1)
    shifts -= len(weights)//2
    values = rng.normal(size=(2, 3))
    a = rng.normal(size=(n, n, 2, 3))
    phi = rng.normal(size=(count, count, len(shifts), 3))
    predicted = rng.normal(size=(count, count, 2, 3))
    total = 0.
    for s in sites:
        for i in range(2):
            step = np.eye(2, dtype=int)[i]
            t = (s+step)%count
            perturb = phi[tuple(s)]-phi[tuple(t)]-predicted[tuple(s)+(i,)]
            for r in range(length):
                x = (length*s+shifts+r*step)%n
                perturb += a[x[:, 0], x[:, 1], i]
            comm = 2*np.cross(values[i], (shifts/length) @ values)
            total += np.sum(probability[:, None]*comm*perturb)
    assert abs(total) < 1.e-11
    return trials, abs(total)


def check_area_limit():
    # Fourier quadrature in four dimensions for one unit coarse face.
    # Symmetric pairs of variables reduce the fourth-dimensional arrays.
    n = 49
    x, weights = np.polynomial.legendre.leggauss(n)
    u = (1+x)*18
    weights *= 18/pi
    answers = []
    for order in (16, 64, 256, 1024):
        length = 101
        theta = u/(length*sqrt(order))
        w = np.sinc(length*theta/(2*pi))/np.sinc(theta/(2*pi))
        a = weights*w**(2*order)
        sine = np.sin(theta/2)**2
        pair_sine = (sine[:, None]+sine[None, :]).ravel()
        numerator = np.outer(a*w*w, a*w*w).ravel()
        denominator = np.outer(a, a).ravel()
        ratio = pair_sine[:, None]/(pair_sine[:, None]+pair_sine[None, :])
        answers.append(float(numerator @ (ratio @ denominator)))
    ideal = 9/(2*pi*pi)
    assert all(abs(x-ideal) > abs(y-ideal) for x, y in zip(answers, answers[1:]))
    assert abs(answers[-1]-ideal) < 0.001
    return answers, ideal


def check_frame_and_prediction():
    # A small 2-D analogue. Recompute the full two-endpoint frame minimum
    # at every perturbation. The test uses a common predictor offset law.
    m, length = 5, 3
    pts = list(product(range(m), repeat=2))
    index = {point: i for i, point in enumerate(pts)}
    center = index[(m//2, m//2)]
    weights = np.outer([1, 3, 5, 3, 1], [1, 3, 5, 3, 1]).ravel()/169
    velocity = rng.normal(size=(m+length, m, 2, 3))
    base = qexp(0.025*rng.normal(size=velocity.shape))

    def frames(field, offset):
        mat = np.zeros((len(pts), len(pts), 4))
        for sx, sy in pts:
            x = index[(sx, sy)]
            for tx, ty in pts[x:]:
                y = index[(tx, ty)]
                paths = []
                for axes in ((0, 1), (1, 0)):
                    position = [offset+sx, sy]
                    target = [offset+tx, ty]
                    u = ONE
                    for j in axes:
                        while position[j] < target[j]:
                            u = mul(u, field[tuple(position)+(j,)])
                            position[j] += 1
                        while position[j] > target[j]:
                            position[j] -= 1
                            u = mul(u, inv(field[tuple(position)+(j,)]))
                    paths.append(u)
                mat[x, y] = sum(paths)/2
                mat[y, x] = inv(mat[x, y])
        frame = np.broadcast_to(ONE, (len(pts), 4))
        for _ in range(40):
            trial = normalize(np.mean(mul(frame[None, :, :], inv(mat)), axis=1))
            trial = mul(inv(trial[center]), trial)
            if maxabs(trial-frame) < 8.e-15:
                break
            frame = trial
        else:
            raise AssertionError("frame iteration")
        return trial

    def read(tau):
        field = mul(qexp(tau*velocity), base)
        first, second = frames(field, 0), frames(field, length)
        prefix = first
        k = np.zeros((len(pts), 3))
        x, y = np.array(pts).T
        for h in range(length):
            k += act(prefix, velocity[x+h, y, 0])
            prefix = mul(prefix, field[x+h, y, 0])
        connector = mul(prefix, inv(second))
        q = normalize(weights @ connector)
        return first, second, k, connector, q

    at = read(0.)
    dt = 2.e-6
    minus, plus = read(-dt), read(dt)

    def slope(i):
        return mul((plus[i]-minus[i])/(2*dt), inv(at[i]))[..., 1:]

    eta_s, eta_t, qdot = slope(0), slope(1), slope(4)
    omega = mul(at[3], inv(at[4]))
    left = qdot-weights @ eta_s+act(at[4], weights @ eta_t)
    reduced_s = eta_s-weights @ eta_s
    reduced_t = act(at[4], eta_t-weights @ eta_t)
    p_term = mul(imaginary(at[2]), omega)
    f_term = mul(imaginary(reduced_s), omega-ONE)-mul(omega-ONE, imaginary(reduced_t))
    right = (weights @ (p_term+f_term))[1:]/(weights @ omega[:, 0])
    error = maxabs(right-left)
    assert error < 1.e-8
    assert np.linalg.norm(weights @ f_term) > 1.e-5
    return error, float(np.linalg.norm(weights @ f_term))


def check_inverse():
    # Free square: d maps edge fields to oriented face curls.  Its
    # Moore-Penrose inverse is the minimum-norm discrete potential.
    n = 6
    edges = [(x, y, i) for x, y in product(range(n), repeat=2)
             for i in range(2) if (x, y)[i] < n-1]
    indices = {e: j for j, e in enumerate(edges)}
    cells = list(product(range(n-1), repeat=2))
    curl = np.zeros((3*len(cells), 3*len(edges)))
    bmap = np.zeros_like(curl)
    link = qexp(0.005*rng.normal(size=(len(edges), 3)))
    for row, (x, y) in enumerate(cells):
        walk = [(x, y, 0), (x+1, y, 1), (x, y+1, 0), (x, y, 1)]
        prefix = ONE
        for edge, sign in zip(walk, (1, 1, -1, -1)):
            e = indices[edge]
            if sign == -1:
                prefix = mul(prefix, inv(link[e]))
            loc = np.s_[3*row:3*row+3, 3*e:3*e+3]
            curl[loc] = sign*np.eye(3)
            bmap[loc] = sign*(np.eye(3)-act(prefix, np.eye(3)).T)
            if sign == 1:
                prefix = mul(prefix, link[e])
    k0 = rng.normal(size=3*len(edges))
    hd = np.linalg.pinv(curl)
    k = np.linalg.solve(np.eye(len(k0))-hd @ bmap, k0)
    d1 = k-k0
    defect = bmap @ k-curl @ d1
    ce = rng.uniform(size=len(k))
    cf = rng.uniform(size=len(defect))
    # Same trial for each of the three Lie coordinates.
    ce = np.repeat(ce[::3], 3)
    cf = np.repeat(cf[::3], 3)
    left = (curl-bmap) @ (ce*k)
    right = (curl @ (ce*k0)-cf*defect+curl @ (ce*d1)-cf*(curl @ d1)
             -bmap @ (ce*k)+cf*(bmap @ k))
    error = max(maxabs(left-right), maxabs(curl.T @ defect))
    assert error < 1.e-12
    return error


def check_likelihoods():
    # Full overlap of all predictor perturbations on the same coarse keys.
    theta = np.arange(1, 150)*pi/150
    haar = 2*np.sin(theta)**2/150

    def logz(k):
        t = np.atleast_1d(k)[..., None]
        return np.log(np.exp((np.cos(theta)-1)*t) @ haar)+np.atleast_1d(k)

    largest = 0.
    for k in (0.3, 1.1, 5., 40.):
        for _ in range(6):
            h = rng.uniform(0.05, 1., size=(14, 6))
            h /= np.linalg.norm(h, ord=2)
            lengths = rng.uniform(0.2, 2., size=h.shape[1])
            axes = normalize(rng.normal(size=h.shape+(3,)))
            q = qexp(axes*(h*lengths[None, :]/sqrt(k))[..., None])
            effective = np.linalg.norm(q[:, :, None]+q[:, None, :]-ONE, axis=-1)
            log_cross = np.sum(logz(k*effective)-logz(k), axis=0)
            envelope = np.outer(lengths, lengths)*(h.T @ h)
            assert maxabs(log_cross/envelope) < 2.
            scale = lengths*np.exp(lengths**2)
            gram = np.expm1(log_cross)/np.outer(scale, scale)
            ev = np.linalg.eigvalsh(gram)
            assert ev[0] >= -1.e-11 and ev[-1] < 2.
            largest = max(largest, float(ev[-1]))
    return largest


def check_alignment():
    # Genuine four directions. Two arbitrary fields agree on exactly the
    # exterior links. Before comparing the two arrays we align their columns.
    maximum, counted = 0., 0
    for s in (1, 2, 3, 5):
        n = s+2
        shape = (n,)*4
        inside = np.zeros(shape, dtype=bool)
        inside[1:-1, 1:-1, 1:-1, 1:-1] = True
        u, v = [normalize(rng.normal(size=shape+(4, 4))) for _ in range(2)]
        for i in range(4):
            fixed = ~(inside | np.roll(inside, -1, axis=i))
            v[..., i, :][fixed] = u[..., i, :][fixed]
        g = np.broadcast_to(ONE, shape+(4,)).copy()
        for t in range(s):
            g[..., t+1, :] = chain(inv(u[..., t, 3, :]), g[..., t, :], v[..., t, 3, :])
        aligned = v.copy()
        for i in range(4):
            aligned[..., i, :] = chain(g, v[..., i, :], inv(np.roll(g, -1, axis=i)))
        maximum = max(maximum, maxabs(aligned[..., :s, 3, :]-u[..., :s, 3, :]))

        def rectangle(field, roots, axis, distance, height):
            sites = roots.copy()
            value = np.broadcast_to(ONE, (len(sites), 4)).copy()
            for j, count, sign in [(axis, distance, 1), (3, height, 1),
                                   (axis, distance, -1), (3, height, -1)]:
                for _ in range(count):
                    if sign < 0:
                        sites[:, j] -= 1
                    link = field[tuple(sites.T)+(j,)]
                    value = mul(value, link if sign > 0 else inv(link))
                    if sign > 0:
                        sites[:, j] += 1
            assert np.all(roots == sites)
            return value

        for i in range(3):
            for t in range(1, s+1):
                changed = inside | np.roll(inside, -1, axis=i)
                sites = np.argwhere(changed)
                sites = sites[sites[:, 3] == t]
                roots = sites.copy()
                roots[:, 3] = 0
                delta = aligned[tuple(sites.T)+(i,)]-u[tuple(sites.T)+(i,)]
                measured = rectangle(u, roots, i, 1, t)-rectangle(v, roots, i, 1, t)
                counted += len(sites)
                maximum = max(maximum, maxabs(np.linalg.norm(delta, axis=1)-
                                               np.linalg.norm(measured, axis=1)))
        for x in range(1, s+1):
            sites = np.array([(x, a, b, s) for a, b in product(range(1, s+1), repeat=2)])
            roots = sites.copy()
            roots[:, 0] = roots[:, 3] = 0
            delta = aligned[tuple(sites.T)+(3,)]-u[tuple(sites.T)+(3,)]
            measured = rectangle(u, roots, 0, x, s+1)-rectangle(v, roots, 0, x, s+1)
            counted += len(sites)
            maximum = max(maximum, maxabs(np.linalg.norm(delta, axis=1)-
                                           np.linalg.norm(measured, axis=1)))
    assert maximum < 2.e-12
    return counted, maximum


def check_noncommuting_background():
    # SU(2) with two nontrivial constant link axes and the two other axes
    # trivial. The full patch reduces exactly to two coordinates. Each pair
    # of active axes occurs equally often in the two possible orders.
    length, order = 3, 4
    radius = (order+3)*length
    coordinates = np.arange(-radius, radius+1)
    delta = coordinates[None, :]-coordinates[:, None]
    weights = np.array([1.])
    for _ in range(order):
        weights = np.convolve(weights, np.ones(length)/length)
    weights = np.pad(weights, radius-len(weights)//2)
    assert abs(weights.sum()-1.) < 1.e-13

    def predict(a, b):
        ca, sa = np.cos(a*delta), np.sin(a*delta)
        cb, sb = np.cos(b*delta), np.sin(b*delta)
        left, right = np.eye(4)[1:3]
        f = np.broadcast_to(ONE, (len(coordinates), len(coordinates), 4))

        def link_sum(v, x, y):
            return np.stack([x @ v[..., i] @ y.T for i in range(4)], axis=2)

        for _ in range(50):
            # h_y times the inverse of the averaged x-to-y transporter.
            f1 = normalize(link_sum(f, ca, cb)-mul(link_sum(f, sa, cb), left)
                           -mul(link_sum(f, ca, sb), right))
            f1 = mul(inv(f1[radius, radius]), f1)
            if maxabs(f1-f) < 2.e-15:
                break
            f = f1
        else:
            raise AssertionError("constant background frame iteration")
        raw = qexp(length*np.array([[a, 0., 0.], [0., b, 0.]]))
        center = np.stack([np.einsum("i,j,ijk->k", weights, weights,
                                     chain(f1, link, inv(f1))) for link in raw])
        pred = normalize(center)
        return np.arctan2(np.linalg.norm(pred[:, 1:], axis=1), pred[:, 0])

    expected = 4*order*(length**2-1)/12
    observed = []
    for t in (0.004, 0.002, 0.001, 0.0005):
        dt = 2.e-6
        projected = (predict(t+dt, t-dt)-predict(t-dt, t+dt))/(2*dt)
        ratio = np.sum(projected**2)/(2*length**2)
        observed.append(float((ratio-1)/t**2))
    assert max(abs(v-expected) for v in observed) < 0.1
    assert abs(observed[-1]-expected) < 0.002
    assert all(abs(a-expected) > 2*abs(b-expected)
               for a, b in zip(observed, observed[1:]))
    return observed, expected


def check_powers():
    q = Fr(21, 4)
    assert 5 < q < Fr(11, 2)
    assert 5-q < 0 and 7-q < 2
    # Log exponents in the three errors after weighting by J.
    errors = (Fr(1, 2)+q+2-8, Fr(1, 2)+Fr(3, 2)-4,
              Fr(3, 2)+4-8)
    assert max(errors) < 0
    return tuple(float(x) for x in errors)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    args = parser.parse_args()
    print("Fixed source line anchors, checked Git blobs", verify_anchors(args.source_root))
    print("Free inverse and common cutoff residual", check_inverse())
    print("Residue trials and constant-input cancellation", check_residues_and_first_order())
    print("Frame and predictor, residual and nonzero correction", check_frame_and_prediction())
    print("Basic area variance quadratures, expected limit", check_area_limit())
    print("Maximum common-likelihood Gram eigenvalue", check_likelihoods())
    print("Aligned cross-links and maximal chord residual", check_alignment())
    print("Full-patch positive quadratic coefficients, target", check_noncommuting_background())
    print("Logarithmic power checks at q=21/4", check_powers())
