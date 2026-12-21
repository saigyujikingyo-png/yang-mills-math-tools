"""Finite algebra checks for STI. No simulation of Wilson spectra."""
import numpy as np


def check(seed=20261221, runs=128):
    rng = np.random.default_rng(seed)
    labels = np.repeat(np.arange(8), 4)
    n = len(labels)
    box = np.eye(8)[labels]
    chars = np.array([[(-1)**((i & j).bit_count()) for i in range(8)]
                      for j in range(8)], dtype=float)
    bits = np.array([[(j >> i) & 1 for i in range(3)] for j in range(8)])
    worst = 0.0

    def equal(x, y):
        nonlocal worst
        err = np.max(np.abs(x-y)) / max(1., np.max(np.abs(y)))
        worst = max(worst, float(err))
        assert err < 2.e-11, err

    for _ in range(runs):
        # Preserve the constant column while perturbing all seven others.
        A = rng.normal(size=(n, n))
        P = np.eye(n)-np.ones((n, n))/n
        A = 1.e-5*P@(A-A.T)@P
        Q = np.linalg.solve(np.eye(n)-A, np.eye(n)+A)
        U = Q@chars[labels]
        equal(U.T@U/n, np.eye(8))
        equal(U[:, 0], np.ones(n))
        rates = bits@rng.uniform(.4, .85, size=3)
        diagonal = np.exp(-rates)
        D = np.diag(diagonal)
        H = U@D@U.T
        equal(H.mean(axis=1), np.ones(n))
        assert H.min() > 0.
        a = chars.T@rng.dirichlet(np.ones(8))
        b, c = rng.normal(size=(2, 8))
        b[0] = c[0] = 0.
        F = U@D@a
        assert F.min() > 0.
        raw = F[:, None]*H*F[None, :]/(n*n)
        Z = raw.sum()
        equal(Z, a@(D@D@D)@a)
        prob = raw/Z
        z = box.T@raw@box
        moments = np.einsum("na,ni,nj->aij", box, U, U)/n
        matrices = (D@moments@D)[:, None]@(moments@D)[None, :]
        equal(z, a@matrices@a)
        for c0 in (c, -b):
            left, right = U@D@b/F, U@D@c0/F
            R = left[:, None]+right[None, :]
            q = box.T@(raw*R)@box
            equal(q, b@matrices@a+a@matrices@c0)
            centered = R-(prob*R).sum()
            full = (prob*centered**2).sum()
            coarse = ((q*q/z).sum()/Z-(q.sum()/Z)**2)
            residual = R-box@(q/z)@box.T
            equal(full, coarse+(prob*residual**2).sum())
            energy = sum(.5*(prob*(r[:, None]-r[None, :])**2).sum()
                         for r in (left, right))
            assert energy <= full+1.e-12
            if np.array_equal(c0, -b):
                equal(q, -q.T)
                equal(full, energy)
                equal(coarse, 2*np.triu(q*q/z, 1).sum()/Z)
        # Characteristic recurrence including the constant mode.
        poly = np.poly(diagonal)
        sequence = [(U[0]*(diagonal**j))@U[-1] for j in range(1, 17)]
        for j in range(8, 16):
            equal(sequence[j], -poly[1:]@sequence[j-8:j][::-1])

    # In an ideal label chain an opposite derivative vanishes at both
    # extreme scales and has a positive signal at the transition.
    for time in (1.e-4, .5, 3., 12.):
        scale = np.exp(-time)
        H = chars@np.diag(np.exp(-time*bits.sum(axis=1)))@chars.T
        g = scale*chars[:, 1]
        equal(np.sum(H*(g[:, None]-g[None, :])**2)/64.,
              2.*scale**2*(1.-scale))
    print(f"STI checks passed: {runs} perturbed eight-state models, "
          f"4 antisymmetric scales, max scaled error {worst:.3g}")


if __name__ == "__main__":
    check()
