"""Cold checks of the SU(2) axial bridge.  Requires Python 3 and NumPy."""
import os
import re
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

rng = np.random.default_rng(7619977)
norm = np.linalg.norm
root = Path(__file__).resolve().parent


def powers():
    nu, b, c, q = F(7, 10), F(1, 5), F(2, 5), F(1, 2)
    assert 2*c-nu == F(1, 10) and 2-b-2*c == 1 and nu/2 > F(1, 3)
    mag = (2-nu-2*b, 2-b-3*nu/2, 2-2*nu+b/2, 2-3*nu/2+b/2,
           2-q-nu, F(1))
    kin = (2-nu, F(1, 3)+q, 2-2*b-nu, 4-8*b-2*nu, 3-2*b-2*nu,
           2-b-nu, 1, 2-3*nu/2)
    vacuum = (1-q+F(2, 3), F(4, 3))
    assert min(mag) == nu < min(kin) == F(5, 6)
    assert min(vacuum) == F(7, 6) and nu-F(2, 3) == F(1, 30)
    print("exact rates, magnetic / electric / vacuum", min(mag), min(kin), min(vacuum))


def pinned():
    worst = 0.
    for count in [1, 2, 57, 110]:
        for shift in [-1, 0, 1, 5]:
            s = np.linspace(-.2, 1.2, count+2)[1:-1].clip(0, 1)
            u = 4*np.sin(np.pi*(s+shift)/5)**2
            if shift == 5:
                u *= 0
            for delta in [.2, 1e-3, 1e-6]:
                v = 2*np.arcsinh(np.sqrt(u+delta**2)*.5)
                d = np.eye(count+2)[1:] - np.eye(count+2)[:-1]
                d = d[:, 1:-1]
                a = d.T@d + np.diag(u+delta**2)
                sign, logdet = np.linalg.slogdet(a)
                assert sign > 0
                matrix = np.eye(2)
                bound = v.sum()
                last = None
                for z in v:
                    p = np.array([[np.exp(z), np.exp(-z)], [1., 1.]])
                    m = np.array([[2*np.cosh(z), -1.], [1., 0.]])
                    assert norm(m@p - p @ np.diag([np.exp(z), np.exp(-z)])) < 1e-12
                    matrix = m @ matrix
                    bound += np.log(norm(np.linalg.solve(p, np.eye(2) if last is None else last), 2))
                    last = p
                bound += np.log(norm(last, 2))
                err = abs(np.log(matrix[0, 0])-logdet)
                worst = max(worst, err)
                assert err < 5e-10 and logdet <= bound+1e-10
                cov = np.linalg.inv(a)
                assert np.max(np.diag(d@cov@d.T)) <= 1+1e-10
                assert np.max(u*cov.diagonal()) <= 1+1e-10
                assert np.max(delta*cov.diagonal()) <= 1+1e-10
    print("pinned determinants and covariance, maximum log error", "%.3g" % worst)


def pure(v):
    return np.concatenate([np.zeros_like(v[..., :1]), v], axis=-1)


def qmul(x, y):
    a, b = x[..., :1], x[..., 1:]
    c, d = y[..., :1], y[..., 1:]
    return np.concatenate((a*c-(b*d).sum(-1, keepdims=True),
                           a*d+b*c+np.cross(b, d)), axis=-1)


def qstar(a):
    return a*np.array([1., -1., -1., -1.])


def qexp(v):
    t = norm(v, axis=-1, keepdims=True)
    return np.concatenate((np.cos(t), v*np.sinc(t/np.pi)), axis=-1)


def adj(g, x):
    return qmul(qmul(g, pure(x)), qstar(g))[..., 1:]


def sign_check():
    w, y = rng.normal(size=(2, 6))
    o, _ = np.linalg.qr(rng.normal(size=(6, 6)))
    p, _ = np.linalg.qr(o+1e-4*rng.normal(size=o.shape))
    signs = np.array(list(product([-1, 1], repeat=6)))
    x = ((signs*w)@o.T).reshape(-1, 2, 3)
    z = ((signs*y)@p.T).reshape(-1, 2, 3)
    delta = ((x-z)**2).sum()/len(signs)-norm(w-y)**2
    assert abs(delta - (norm(o-p, axis=0)**2*w*y).sum()) < 1e-13
    axes = (o.T.reshape(-1, 2, 3), p.T.reshape(-1, 2, 3))
    assert norm(np.cross(x, z).mean(axis=0) -
                ((w*y)[:, None, None]*np.cross(*axes)).sum(axis=0)) < 1e-13
    h = 1e-4
    a, b = qexp(h*x), qexp(h*z)
    r = qexp(h*np.array([0., 0., .4]))
    one = np.array([1., 0., 0., 0.])
    lhs = norm(qmul(a, r)-b, axis=-1)**2
    rhs = norm(r-one)**2+norm(a-b, axis=-1)**2+2*((r-one)*(one-qmul(qstar(a), b))).sum(-1)
    assert np.max(abs(lhs-rhs)) < 1e-17
    tx = pure(x-z)
    approx = tx-h/2*qmul(tx, tx)+h*pure(np.cross(x, z))
    err = norm((one-qmul(qstar(a), b))/h-approx, axis=-1)
    assert np.max(err) < h*h*(np.max(norm(x, axis=-1))+np.max(norm(z, axis=-1)))**3
    print("sign symmetry and exact quaternion electric identity ok")


def geometry():
    box = (4, 4, 4)
    n = 9*int(np.prod(box))
    unit = np.array([1., 0., 0., 0.])
    planes = list(combinations(range(3), 2))

    def plaquettes(edges):
        return [(edges[..., i, :], np.roll(edges[..., j, :], -1, axis=i),
                 qstar(np.roll(edges[..., i, :], -1, axis=j)), qstar(edges[..., j, :]))
                for i, j in planes]

    def magnetic(edges):
        return np.stack([qmul(qmul(a, b), qmul(c, d))-unit
                         for a, b, c, d in plaquettes(edges)], axis=-2)

    for s in [0., .07, .5, .93, 1.]:
        gamma = qexp(np.diag([0., 0., np.pi*s/box[2]]))
        # Actual color twists are in the third coordinate.
        def shift(field, i):
            return adj(gamma[i], np.roll(field, -1, axis=field.ndim-4+i))

        basis = np.eye(n).reshape((n,)+box+(3, 3))
        curls = []
        for i, j in planes:
            a = basis[..., i, :]
            b = basis[..., j, :]
            curls.append(a-shift(a, j)-b+shift(b, i))
        curl = np.stack(curls, axis=-2).reshape(n, n).T
        left, singular, right = np.linalg.svd(curl, full_matrices=False)
        rank = int(np.sum(singular > 1e-8))
        expected = []
        for p in np.ndindex(*box):
            for charge in [0, 1, -1]:
                theta = (np.array(p)+[0, 0, charge*s])*2*np.pi/np.array(box)
                freq = norm(1-np.exp(1j*theta))
                expected.extend((freq, freq, 0.))
        assert np.max(abs(np.sort(expected)-singular[::-1])) < 2e-13
        assert rank == 2*(3*np.prod(box)-(3 if s in (0., 1.) else 1))
        if s in (0., 1.):
            continue
        gauge = rng.normal(size=box+(3,))
        x = np.stack([gauge-shift(gauge, i) for i in range(3)], axis=-2)
        x[..., 2] += np.array([.04, .09, .15])
        x /= np.max(norm(x, axis=-1))
        assert norm(curl @ x.ravel()) < 1e-13
        # Compute the second Taylor coefficient directly using quaternion jets.
        e0 = np.broadcast_to(gamma, box+(3, 4))
        e1 = qmul(pure(x), e0)
        e2 = -.5*norm(x, axis=-1, keepdims=True)**2*e0
        q = []
        for a, b, c in zip(*(plaquettes(t) for t in (e0, e1, e2))):
            f0, f1, f2 = unit, np.zeros(4), np.zeros(4)
            for g0, g1, g2 in zip(a, b, c):
                f0, f1, f2 = (qmul(f0, g0),
                              qmul(f1, g0)+qmul(f0, g1),
                              qmul(f2, g0)+qmul(f1, g1)+qmul(f0, g2))
            assert norm(f0-unit)+norm(f1)+norm(f2[..., 0]) < 2e-13
            q.append(f2[..., 1:])
        q = np.stack(q, axis=-2).ravel()
        correction = -right[:rank].T @ ((left[:, :rank].T @ q)/singular[:rank])
        resid = norm(curl@correction+q)
        assert resid < 1e-12 and norm(right[rank:] @ correction) < 1e-12
        errors = []
        for t in [.01, .005, .0025]:
            trial = qmul(qexp(t*x+t**2*correction.reshape(x.shape)), gamma)
            errors.append(norm(magnetic(trial)))
        ratio = np.array(errors[:-1])/errors[1:]
        assert np.min(ratio) > 7.8 and np.max(ratio) < 8.2
        print("moving kernel s=%.2f, rank %d, residual %.3g, cubic ratios" % (s, rank, resid),
              np.round(ratio, 5))


def links():
    count = 0
    for path in sorted(root.glob("*.md")):
        body = path.read_text(encoding="utf-8")
        for a, b in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
            assert body.count(a) == body.count(b), (path, a, b)
        for target in re.findall(r"\]\(([^)]+)\)", body):
            assert (root/target.split("#")[0]).is_file(), (path, target)
            count += 1
    print("local links", count)


if __name__ == "__main__":
    powers()
    pinned()
    sign_check()
    geometry()
    links()
    print("small-bridge77 checks passed")

