"""Finite algebra checks for Joint.md. No sampling of the Wilson measure."""
from itertools import combinations, product
from pathlib import Path
import re

import numpy as np

AXES = range(4)
FACES = tuple(combinations(AXES, 2))
rng = np.random.default_rng(288031)


def derivative(a, i):
    return np.roll(a, -1, axis=i) - a


def adjoint(a, i):
    return np.roll(a, 1, axis=i) - a


def gradient(a):
    return np.stack([derivative(a[j], i) - derivative(a[i], j) for i, j in FACES])


def boundary(t):
    a = np.zeros((4,) + t.shape[1:], dtype=t.dtype)
    for field, (i, j) in zip(t, FACES):
        a[j] += adjoint(field, i)
        a[i] -= adjoint(field, j)
    return a


def laplacian(a):
    return sum(adjoint(derivative(a, i), i) for i in AXES)


def inner(a, b):
    return int(np.sum(a * b))


def cutoff_identity(n=11):
    shape = (n,) * 4
    a = rng.integers(-6, 7, (4,) + shape)
    v = np.zeros((6,) + shape, dtype=np.int64)
    v[(slice(None),) + (slice(3, -3),) * 4] = rng.integers(-2, 3, (6,) + (n-6,) * 4)
    sig = np.zeros_like(v)
    sig[(4,) + (n//2,) * 4] = 1
    psi = sig - np.stack([laplacian(h) for h in v])
    u = boundary(v)
    assert np.array_equal(boundary(gradient(u)), np.stack([laplacian(h) for h in u]))
    da = gradient(a)
    lhs = inner(a, boundary(sig))
    main = inner(da, gradient(u))
    tail = inner(da, psi)
    assert lhs == main + tail
    rectangle_sum = 0
    for f, weight, (i, j) in zip(da, psi, FACES):
        prefixes = np.cumsum(np.cumsum(f, axis=i), axis=j)
        mixed = derivative(derivative(weight, i), j)
        assert inner(f, weight) == inner(prefixes, mixed)
        rectangle_sum += inner(prefixes, mixed)
    assert tail == rectangle_sum
    print(f"A7 integers: lhs={lhs}, interior={main}, boundary={tail}, prefix={rectangle_sum}")


def finite_green(n):
    # Periodic zero-mode removal changes the variance by 1/(2*n**4).
    shape = (n,) * 4
    angles = np.meshgrid(*([2*np.pi*np.arange(n)/n]*4), indexing='ij', sparse=True)
    power = sum(2*(1-np.cos(x)) for x in angles)
    power[(0,) * 4] = np.inf
    # Six one-face circulations and their correlations.
    currents = []
    for k in range(6):
        sig = np.zeros((6,) + shape)
        sig[(k,) + (0,) * 4] = 1.
        j = boundary(sig)
        assert np.all(sum(adjoint(j[i], i) for i in AXES) == 0)
        load = np.fft.fftn(j, axes=(1, 2, 3, 4)) / np.sqrt(power)
        currents.append(load.ravel())
    basis = np.array(currents)
    cov = (basis @ basis.conj().T).real / n**4
    np.testing.assert_allclose(np.diag(cov), (1-n**-4)/2, atol=3e-14, rtol=0.)
    eig = np.linalg.eigvalsh(cov)
    assert eig[0] > 0 and np.max(abs(cov - np.diag(np.diag(cov)))) > .01
    print(f"F1 n={n}, tau={cov[0,0]:.12f}, min_eig={eig[0]:.9f}")


def multiply(a, b):
    return np.r_[a[0]*b[0] - a[1:] @ b[1:], a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:])]


def prod(*args):
    out = np.array([1, 0, 0, 0])
    for q in args:
        out = multiply(out, q)
    return out


def inv(a):
    return a * np.array([1, -1, -1, -1])


def group_derivative():
    # Positive edges 0->y, y->c (chord), 0->x, x->c. W uses two inverse edges.
    edges = rng.normal(size=(4, 4))
    edges /= np.linalg.norm(edges, axis=1)[:, None]
    one = np.array([1., 0., 0., 0.])
    frames = (one, edges[0], one, edges[2])
    def word(u):
        return prod(u[0], u[1], inv(u[3]), inv(u[2]))
    w = word(edges)
    max_err = 0.
    for unit in np.eye(4)[1:]:
        for cochain in (np.ones(4), *np.eye(4), rng.normal(size=4)):
            def flow(h):
                return word([prod(inv(t), np.cos(h*c)*one + np.sin(h*c)*unit, t, u)
                             for t, c, u in zip(frames, cochain, edges)])
            h = 2e-6
            actual = (flow(h)-flow(-h))/(2*h)
            predicted = sum(cochain[:2])*prod(unit, w) - sum(cochain[2:])*prod(w, unit)
            max_err = max(max_err, np.linalg.norm(actual-predicted))
    assert max_err < 2e-9
    print(f"A11 group derivative: 18 directions, max residual={max_err:.3e}")


def quaternion_checks():
    # The Q8 average checks a character identity only, not the full Haar law.
    q8 = np.vstack((np.eye(4, dtype=int), -np.eye(4, dtype=int)))
    values = [int(prod(a, b, inv(a), inv(b))[0]) for a, b in product(q8, repeat=2)]
    assert values.count(1) == 40 and values.count(-1) == 24
    a = np.array([0., 2., 3., 5.])
    b = np.array([0., 7., 11., 13.])
    np.testing.assert_array_equal(prod(a, b)-prod(b, a), np.r_[0., 2*np.cross(a[1:], b[1:])])
    print("Q8 commutator mean=(40-24)/64=1/4; Lie bracket=2 cross product")


def shared_words():
    # B A B^{-2} and B^{-1} C^{-1} B^2. A and C are the two private edges.
    values = rng.normal(size=(3, 4))
    values /= np.linalg.norm(values, axis=1)[:, None]
    def read(u):
        a, b, c = u
        return [prod(b, a, inv(b), inv(b)), prod(inv(b), inv(c), b, b)]
    base = read(values)
    def left_derivative(directions):
        def flow(t):
            out = []
            for d, x in zip(directions, values):
                n = np.linalg.norm(d)
                u = np.r_[np.cos(n*t), np.sinc(n*t/np.pi)*t*d]
                out.append(prod(u, x))
            return np.array(read(out))
        h = 2e-6
        d = (flow(h)-flow(-h))/(2*h)
        return np.array([prod(y, inv(x))[1:] for x, y in zip(base, d)])
    def rotation(p):
        return np.array([prod(p, e, inv(p))[1:] for e in np.eye(4)[1:]]).T
    _, b, c = values
    mats = [rotation(b), -rotation(prod(inv(b), inv(c)))]
    max_err = 0.
    for _ in range(8):
        d = rng.normal(size=(3, 3))
        target = rng.normal(size=(2, 3))
        diff = target - left_derivative(d)
        for index, mat, correction in zip((0, 2), mats, diff):
            d[index] += mat.T @ correction
        max_err = max(max_err, np.linalg.norm(left_derivative(d)-target))
    assert max_err < 3e-9
    print(f"A15 shared words: 8 simultaneous corrections, max residual={max_err:.3e}")


def heat_normalization():
    indices = np.arange(1, 250)
    max_err = 0.
    for t, angle in product((.15, .43, 1.1), (.01, .1, .5, 1., 2., np.pi-.05)):
        d = angle + 2*np.pi*np.arange(-30, 31)
        image_sum = np.sum(d*np.exp(-d*d/(2*t)))
        image_sum *= np.exp(t/2)*np.sqrt(2*np.pi)/(2*t**1.5*np.sin(angle))
        char_sum = np.sum(indices*np.exp(-t*(indices**2-1)/2)*np.sin(indices*angle))/np.sin(angle)
        max_err = max(max_err, abs(image_sum-char_sum))
    assert max_err < 2e-12
    print(f"A15 heat normalization: 18 checks, max residual={max_err:.3e}")


def links():
    here = Path(__file__).resolve().parent
    for doc in here.glob('*.md'):
        for target in re.findall(r'\]\(([^)]+\.md)\)', doc.read_text()):
            if target.startswith(("https://", "http://")):
                continue
            assert (here / target).is_file(), (doc, target)


if __name__ == "__main__":
    assert __debug__
    cutoff_identity()
    for size in (4, 7, 11):
        finite_green(size)
    group_derivative()
    quaternion_checks()
    shared_words()
    heat_normalization()
    links()
