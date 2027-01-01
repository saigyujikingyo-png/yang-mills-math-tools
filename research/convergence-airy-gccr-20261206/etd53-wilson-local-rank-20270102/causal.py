"""Finite algebra checks for CAUSAL.md. NumPy only. No Wilson sampling."""
import math
import numpy as np


def check(T, flat=False):
    vals, vecs = np.linalg.eigh(T)
    vals, vecs = vals[::-1], vecs[:, ::-1]
    assert vals[-1] > 0 and np.min(T) >= 0
    T = T / vals[0]
    E = -np.log(vals / vals[0])
    # The flat case is known analytically to have one (n-1)-fold root.
    if flat:
        assert np.ptp(E[1:]) < 1e-11
        E[1:] = E[1]
    start = np.unique(E)
    assert len(start) == (2 if flat else T.shape[0])

    def F(s):
        return math.log(np.sum(np.exp(-s * E)))

    norms = []
    for energy in start:
        d = np.count_nonzero(E <= energy)
        P = vecs[:, :d] @ vecs[:, :d].T
        p = np.sqrt(np.diag(P))
        scale = np.outer(p, p)
        c = P / scale
        assert abs(np.sum(scale**2 * c**2) - d) < 1e-9
        for k in (2, 4, 8, 16):
            B = scale * c**k
            Q = np.sum(B**2)
            assert 0 < Q <= d + 1e-8
            for m in (1, 2, 4, 8):
                R = np.linalg.matrix_power(T, m)
                mu = R * scale / d
                assert mu.sum() <= 1 + 1e-9
                assert np.sum(mu*c) >= np.exp(-m*energy) - 1e-9
                assert np.sum(mu*c**k) >= np.sum(mu*c)**k - 1e-9
                assert 2*math.log(d) - math.log(Q) <= F(2*m) + 2*k*m*energy + 1e-8
            if k == 16:
                norms.append((float(d)**6 * Q)**0.125)
                if d == len(E):
                    assert abs(Q - d) < 1e-8
    for s in (4, 8, 16, 32):
        X = max(1, 2*F(s/2))
        edges = np.minimum(s*start, X)
        integral = np.diff(np.append(edges, X)) @ norms
        pieces = np.exp(-edges) - np.exp(-np.append(edges[1:], X))
        head = pieces @ np.searchsorted(E, start, side="right")
        tail = np.sum(np.exp(-np.maximum(X, s*E)))
        assert abs(head+tail-math.exp(F(s))) < 1e-8
        assert tail <= 2 + 1e-9
        assert head <= math.exp(F(s/2)/8)*integral + 1e-8
        assert F(s) - F(s/2)/8 <= math.log(2+integral) + 1e-8
        # CC5 induction with z = K w_i just large enough at this step.
        z = max(2*math.log(2), F(s/2)/8)
        count = np.count_nonzero(s*E <= 16*z)
        assert np.sum(np.exp(-s*E[s*E > 16*z])) <= 1 + 1e-8
        if math.log(count) <= z/2:
            assert F(s) <= z + 1e-8
    return len(start)


def main():
    rng = np.random.default_rng(390)
    num = 0
    for n in (7, 18, 33):
        A = rng.random((n, n+3))
        for a in (0.001, 1, 8):
            num += check(np.eye(n) + a*(A @ A.T)/n)
        num += check(0.8*np.eye(n) + 0.2*np.ones((n, n))/n, flat=True)
    for k in (2, 4, 8, 14, 16):
        t = k**(-0.25)
        coeff = (t**-3 + 3*k*t)/4
        assert abs(coeff - k**0.75) < 1e-12
        assert (coeff < 8) if k < 16 else abs(coeff - 8) < 1e-12
    print(f"CC2-CC5 OK: 12 positive matrices, {num} closed windows, "
          "3 flat-spectrum obstructions, critical k=16")


if __name__ == "__main__":
    main()
