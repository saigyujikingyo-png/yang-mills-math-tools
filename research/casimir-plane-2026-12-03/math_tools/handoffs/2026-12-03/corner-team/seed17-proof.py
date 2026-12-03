"""Independent algebra checks for seed17-proof.md. No field files required."""
from fractions import Fraction as Q
from math import sqrt
from itertools import product
import numpy as np


def add(out, key, val):
    out[key] = out.get(key, Q(0)) + val
    if not out[key]:
        del out[key]


def shifted(out, src, c, ds=0):
    for (r, k), v in src.items():
        add(out, (r+ds, k), c*v)


def next_casimir(poly):
    # Variable pair s=1/beta and y=beta*(1-p).
    out = {}
    for (r, k), v in poly.items():
        for d, w in [(0, 1), (1, -2*k), (2, k*(k-1))]:
            if d <= k:
                add(out, (r, k-d+1), v*w*2)
                add(out, (r+1, k-d+2), -v*w)
        for d, w in [(0, -1), (1, k)]:
            if d <= k:
                add(out, (r, k-d), 3*v*w)
                add(out, (r+1, k-d+1), -3*v*w)
    return out


def jets(m):
    G = [{(0, 0): Q(1)}]
    for j in range(1, m+1):
        G.append(next_casimir(G[-1]))
        assert G[j][0, j] == 2**j and all(k <= j+r for r, k in G[j])
    target = {(0, 1): Q(1)}
    rem, sol = target.copy(), {}
    for r in range(m):
        for j in range(r+1, -1, -1):
            coeff = rem.get((r, j), Q(0)) / 2**j
            if coeff:
                sol[r, j] = coeff
                shifted(rem, G[j], -coeff, r)
        assert all(a > r for a, b in rem)
    assert all(a >= m and b <= 2*m for a, b in rem)
    rebuild = rem.copy()
    for (r, j), coeff in sol.items():
        shifted(rebuild, G[j], coeff, r)
    assert rebuild == target
    if m <= 3:
        print(f"m={m}, c[r,j] =", {key:str(v) for key,v in sol.items()})
    return G, rem, sol


def ratios():
    worst = 0.
    for beta in (2., 2.299188, 3., 8., 20., 100., 500.):
        # Consecutive I_(l+2)/I_(l+1) from a backwards positive fraction.
        r = 0.
        for l in reversed(range(6000)):
            r = beta/(2*(l+2)+beta*r)
            if l > 1200:
                continue
            s = (l+1.5)/beta
            err = max(abs(sqrt(r)-(1-s/2)), abs(1/sqrt(r)-(1+s/2)))/(s*s)
            worst = max(err, worst)
            assert 0 < r < 1 and r >= 1-s-1e-12
    print(f"sampled max adjacent square-root remainder / s^2 = {worst:.8f}")
    assert worst < 5.


def finite_transfer():
    # This spin model checks the signs and powers of T, not SU(2) estimates.
    n, L, beta = 6, 8, 1.02
    x = np.array(list(product([-1., 1.], repeat=n)))
    mag = .21*np.sum(x*np.roll(x, -1, axis=1), axis=1) + x @ np.linspace(.03, .11, n)
    m = np.exp(mag/2)
    K = np.exp(beta*(x @ x.T))
    T = K*np.outer(m, m)
    scale = np.linalg.eigvalsh(T)[-1]
    K, T = K/scale, T/scale
    eig, U = np.linalg.eigh(T)
    Z = np.sum(eig**L)
    pt = lambda j: (U*eig**j) @ U.T
    D = np.zeros((n, len(x), len(x)))
    ix = np.arange(len(x))
    for i in range(n):
        D[i, ix, ix ^ (1 << (n-1-i))] = 1.
        D[i, ix, ix] = -1.
    E = D*(m[None,:]/m[:,None])
    B = T @ E
    J = pt(-1) @ E @ T
    R = D*((m[None,:]/m[:,None])**2)
    assert np.max(abs(B-B.transpose(0,2,1))) < 1e-12
    assert np.max(abs(J-(np.linalg.inv(K) @ R @ K)*(m[None,:]/m[:,None]))) < 1e-10
    raw = U.T @ B @ U
    def moment(r):
        return np.einsum('iab,jab,a,b->ij', raw, raw, eig**(L-r-1), eig**(r-1))/Z
    diff = moment(-2)-moment(2)
    ward = np.zeros((n,n))
    for i, j in product(range(n), repeat=2):
        ward[i,j] = np.trace(pt(L) @ (E[i].T @ J[j]-J[j] @ E[i].T))/Z
    eigK, V = np.linalg.eigh(K)
    half = (V*eigK**(-.5)) @ V.T
    aux = half @ R @ K @ (m[:,None]*pt((L-1)/2))
    minus2 = np.einsum("iab,jab->ij", aux, aux)/Z
    err = max(np.max(abs(ward-diff)), np.max(abs(minus2-moment(-2))))
    assert err < 1e-9 and np.linalg.eigvalsh(diff)[0] > -1e-9
    assert abs(diff[0, 3]) < 1e-10 and abs(diff[0, 2]) > 1e-5
    print(f"six-edge transfer: max inverse or commutator error {err:.3g}")
    print("mass row =", [f"{x:.7g}" for x in diff[0]])


if __name__ == "__main__":
    for j in range(1, 11):
        jets(j)
    ratios()
    finite_transfer()
