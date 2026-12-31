"""Independent numerical tests for TW1, TW3, the heat constants and lag signs."""
from itertools import product
from math import pi
import numpy as np


def gauss(n):
    return np.polynomial.legendre.leggauss(n)


def sphere(t, n):
    theta = np.arange(1, n + 1) * (pi / (n + 1))
    x = np.cos(theta)
    weight = np.sin(theta)**2 * np.exp(t * (x - 1))
    return x, weight / weight.sum()


def su2(w, x, y, z):
    return np.moveaxis(np.array([[w+1j*x, y+1j*z],
                                 [-y+1j*z, w-1j*x]]), (0, 1), (-2, -1))


def class_rule(t):
    w, rw = sphere(t, 28)
    z, rz = gauss(3)
    u, v, p = np.meshgrid(w, z, np.arange(6)*pi/3, indexing="ij")
    r = np.sqrt(1-u*u)
    s = r*np.sqrt(1-v*v)
    g = su2(u, s*np.cos(p), s*np.sin(p), r*v).reshape(-1, 2, 2)
    weights = np.repeat((rw[:, None]*rz[None, :]/12).ravel(), 6)
    return g, weights


def adj(a):
    return a.conj().swapaxes(-1, -2)


def tensor(a, b):
    a, b = np.asarray(a), np.asarray(b)
    k = np.einsum("...ij,...kl->...ikjl", a, b)
    dim = a.shape[-1]*b.shape[-1]
    return k.reshape(k.shape[:-4]+(dim, dim))


def rep(i, g):
    if i == 1:
        return g
    assert i == 2
    r = 1/np.sqrt(2.)
    e = np.array([[1, 0, 0, 0], [0, r, r, 0], [0, 0, 0, 1]])
    return e @ tensor(g, g) @ e.T


def mean(w, a):
    return np.einsum("n,nij->ij", w, a)


def frame_test():
    u, wu = class_rule(4.3)
    v, wv = class_rule(7.1)
    a = su2(3/5, 4/5, 0, 0)
    b = su2(5/13, 0, 12/13, 0)
    x2 = su2(7/25, 0, 0, 24/25)
    assert np.linalg.norm(a @ b - b @ a) > 1
    for i, j in product((1, 2), repeat=2):
        def R(g):
            return tensor(rep(i, g), np.eye(j+1))

        def Q(g):
            return tensor(np.eye(i+1), rep(j, g).conj())

        def joint(g, h):
            return tensor(rep(i, g), rep(j, h).conj())

        f = mean(wu, joint(u, u))
        B = b @ v
        left, right = joint(a, B @ a), R(B)
        t = mean(wv, R(v) @ f @ adj(R(v)))
        left_sq = left @ f @ adj(left)
        right_sq = adj(right) @ f @ right
        assert np.max(abs(left_sq-right_sq)) < 1e-13
        assert np.max(abs(mean(wv, left_sq) - Q(b) @ t @ adj(Q(b)))) < 1e-13
        for k in (0, 89, 319):
            direct = mean(wu, joint(a @ u @ B[k] @ x2, B[k] @ a @ u @ x2))
            factored = left[k] @ f @ right[k] @ joint(x2, x2)
            assert np.max(abs(direct-factored)) < 1e-13
        step = mean(wv, left @ f @ right) @ joint(x2, x2)
        bound = np.linalg.norm(t, 2)
        assert np.linalg.norm(step, 2) <= bound + 1e-13
        if i == j:
            omega = np.eye(i+1).ravel()/np.sqrt(i+1)
            center = mean(wv, Q(v) @ f @ R(v)) @ joint(x2, x2)
            assert np.max(abs(center @ omega-bound*omega)) < 1e-13
            assert np.max(abs(adj(center) @ omega-bound*omega)) < 1e-13
            if i == 1:
                alpha = (wu @ u[:, 0, 0].real)/4.3
                gamma = (wv @ v[:, 0, 0].real)/7.1
                assert abs(bound-(1-12*alpha*gamma)) < 1e-13
        print(f"TW matrices {i} {j}  norm={np.linalg.norm(step, 2):.12f}  "
              f"Cauchy={bound:.12f}")


def heat_test():
    errors = []
    for H in (20, 80, 320):
        x, w = sphere(H, 128)
        u, z = gauss(12)
        a = np.multiply.outer(1-x*x, 1-x*x)
        y = 1-2*a[:, :, None]*(1-u*u)
        wt = np.outer(w, w)[:, :, None] * z/2
        prev, cur = 1, 2*y
        coeff = []
        for i in range(1, 11):
            coeff.append(np.sum(wt*cur)/(i+1))
            prev, cur = cur, 2*y*cur-prev
        coeff = np.array(coeff)
        assert abs(coeff[0]-(1-12*((w @ x)/H)**2)) < 2e-14
        nsq = np.arange(2, 12)**2
        dist = nsq @ (coeff**(H*H//4))
        heat = nsq @ np.exp(1.-nsq)
        late_d = round(H*H*np.log(H)/3)
        ratio = nsq @ ((coeff/coeff[0])**late_d)/4
        errors.append(abs(dist-heat))
        assert 1 <= ratio < 1.0001
        print(f"TW finite modes H={H}  H²(1-a1)={H**2*(1-coeff[0]):.9f}  "
              f"distance={dist:.9f}  heat={heat:.9f}  late ratio={ratio:.12f}")
    assert errors[2] < errors[1] < errors[0]


def lag_rule(n, count):
    # h=h'=1. Integrate out p_x, then apply separate quadrature in y,z,w.
    nodes, weights = gauss(n)
    p, w = (1+nodes)*pi/2, weights/2
    q = 2-2*np.cos(p)
    qzw = q[:, None]+q[None, :]
    lam = q[:, None, None] + qzw
    root = np.sqrt(lam*(lam+4))
    xi = 2/(2+lam+root)
    weight = w[:, None, None]*w[None, :, None]*w[None, None, :]
    mu = weight*qzw/root
    delta = []
    entries = []
    for r in range(count):
        line = mu.sum(axis=(1, 2))
        diag = (r == 0)-line.sum()
        off = line @ np.cos(p)
        entries.append((diag, off))
        delta.append(diag*diag-off*off)
        mu *= xi
    return np.array(delta), np.array(entries)


def direct_lag_rule(n):
    nodes, weights = gauss(n)
    p, w = (1+nodes)*pi/2, weights/2
    q = 2-2*np.cos(p)
    pair = q[:, None]+q[None, :]
    kernel = pair[:, :, None, None]/(pair[:, :, None, None]+pair)
    kernel = (kernel * np.outer(w, w)).sum(axis=(2, 3))
    return np.array([((w*np.cos(r*p)) @ kernel @ w,
                      -(w*np.cos(r*p)) @ kernel @ (w*np.cos(p))) for r in range(3)])


def lag_test():
    previous = None
    for n in (28, 52, 76):
        delta, entries = lag_rule(n, 48)
        assert abs(entries[0, 0]-0.5) < 1e-7
        assert np.all(delta[:-1] > delta[1:]) and delta[-1] > 0
        coeff = np.array([4*(delta[0]+2*sum(delta[1:]*(-1.)**np.arange(1, len(delta)))),
                          4*(delta[0]-delta[1]),
                          4*delta[0], 4*(delta[0]+2*sum(delta[1:]))])
        assert 1/9 < coeff[0] < coeff[1] < coeff[2] < coeff[3]
        if previous is not None:
            assert np.max(abs(previous-coeff)) < 1e-7
        previous = coeff
        print(f"n={n}  4×(alt, two-step, same-time, constant)  "
              + " ".join(f"{z:.11f}" for z in coeff))
    assert np.max(abs(direct_lag_rule(36)-entries[:3])) < 1e-7
    print("det(C_r), r=0..4", " ".join(f"{x:.12g}" for x in delta[:5]))
    for d in range(2, 12):
        m = np.arange(d)
        toeplitz = delta[np.abs(m[:, None]-m[None, :])]
        words = np.array(list(product((-1, 1), repeat=d)))
        energy = np.sum(words*(words @ toeplitz), axis=1)
        winners = words[energy <= energy.min()+1e-12]
        assert len(winners) == 2 and (winners[:, 1:] != winners[:, :-1]).all()
    print("Finite enumeration, d=2..11, exactly the two alternating minimizers.")


if __name__ == "__main__":
    frame_test()
    heat_test()
    lag_test()
