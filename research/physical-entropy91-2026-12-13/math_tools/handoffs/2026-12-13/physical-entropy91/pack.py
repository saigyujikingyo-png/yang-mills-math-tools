"""Tests for the local thermal entropy estimate and a shared-mode obstruction."""
import math
from itertools import product

import numpy as np

from encode import entropy, prefix, qubit_entropy_bound


def test_spin(N, seed):
    rng = np.random.default_rng(seed)
    basis = np.asarray(list(product([-1., 1.], repeat=N)))
    dim = len(basis)
    A = rng.normal(size=(N, N))
    pot = np.diag(np.sum((basis @ A)*basis, axis=1))
    H = pot + np.diag(np.prod(basis, axis=1) * rng.normal())
    for i in range(N):
        pair = np.arange(dim) ^ (1 << i)
        H[np.arange(dim), pair] = -rng.random() - 0.2
    e, O = np.linalg.eigh(H)
    H -= e[0]*np.eye(dim)
    e -= e[0]
    R = math.exp(rng.uniform(-1.5, 2))
    s = R*math.exp(rng.uniform(-2, 2))
    Q = (O * np.exp(-R * e)) @ O.T
    Q /= np.trace(Q)
    p = np.diag(Q)
    er = np.trace(H @ Q)
    lam = np.exp(-R * e)
    lam /= lam.sum()
    x = e[None, :] - e[:, None]
    V = prefix(basis, p)
    moments = []
    for i in range(N):
        F = np.diag(basis[:, i])
        B = 1j*(H @ F - F @ H)
        for j in range(N):
            if j != i:
                G = np.diag(basis[:, j])
                assert np.linalg.norm(G @ B - B @ G) < 1e-10
        mu = lam[:, None] * (O.T @ F @ O) ** 2
        m1 = (x*mu).sum()
        m2 = (x*x*mu).sum()
        b = np.linalg.norm(B, ord=2)
        assert abs(np.trace(Q @ F @ B) - 1j*m1) < 2e-11
        assert abs(np.trace(Q @ B @ B) - m2) < 2e-11
        moments.append((m1, m2, b))
    m1, m2, b = np.asarray(moments).T
    assert (m1 > 0).all()
    vstar = m1*m1/m2
    assert np.all(vstar <= V + 1e-9)
    logK = math.log(np.exp(-s*e).sum())
    for typ in range(2):
        u = rng.random(N) * .499 if typ else np.exp(-2 - s*m2/m1)/(1 + 2*s*b/vstar)
        u = np.maximum(u, 1e-250)
        costs = u * m1 + u**2*b
        geom = np.cos((basis[:, None, :] - basis[None, :, :]) * np.sqrt(u)).prod(axis=2)
        system = Q*geom
        change = np.trace(H @ (system-Q))
        enc = np.sqrt(p[:,None]*p) * geom
        eout = entropy(np.linalg.eigvalsh(enc))
        lb = qubit_entropy_bound(vstar, u)
        assert change <= costs.sum() + 1e-9
        assert eout + 1e-9 >= qubit_entropy_bound(V, u)
        assert 2*logK + 2*s*er + 1e-9 >= eout-s*change
        assert lb - s*costs.sum() <= 2*logK+2*s*er+1e-9
        if not typ:
            assert lb - s*costs.sum() + 1e-10 >= u @ vstar
    return float((vstar/V).min())


def packet(k, R, h):
    """SU(2) one spatial circle, heat generator k(k+2)/2 and trace/2."""
    E = np.arange(k+3)*np.arange(2,k+5)/2
    change = np.diff(E)
    # test taper by convolution of a compact triangular time kernel
    filt = np.sinc(h*change/(2*np.pi))**2
    K = np.exp(-R*E)
    Z = K.sum()
    x = change[:k+1]
    u = filt[:k+1]
    a = float((x*u*u @ (K[:k+1]-K[1:k+2]))/(4*Z))
    b = float((x*x*u*u @ (K[:k+1]+K[1:k+2]))/(4*Z))
    p = 0.25*(K[:k+1]+K[1:k+2])*u*u/Z
    assert 0 <= a*a/b <= p.sum()+1e-10
    return a, b


def shared(N, R=120., s=2.5):
    # Tensor-product energy transfer, with one shared fast spin.
    g = 1.
    slow = 1/(N*R)**2
    def f(t, rate):
        return 1/(1+np.exp(t*rate))
    logK = np.log1p(np.exp(-s*g)) + N*np.log1p(np.exp(-s*slow))
    er = g*f(R,g) + N*slow*f(R,slow)
    sr = np.log1p(np.exp(-R*g)) + N*np.log1p(np.exp(-R*slow))
    gr = g*np.tanh(R*g/2)
    dr = slow*np.tanh(R*slow/2)
    m1 = gr+dr
    m2 = g*g+slow*slow+2*gr*dr
    cost = N*(m1**2/m2)
    # The total entropy includes all the slow spins. A test with J alone is different.
    assert cost < N+1e-8 and logK+sr + (R+s)*er > N
    J = (np.log1p(np.exp(-s*g)) + np.log1p(np.exp(-(2*R-s)*g))
         -2*np.log1p(np.exp(-R*g)) + N*(np.log1p(np.exp(-s*slow))
         +np.log1p(np.exp(-(2*R-s)*slow))-2*np.log1p(np.exp(-R*slow))))
    assert .075 < J < .085
    return round(J,6), round(cost,6)


def run():
    a = [test_spin(n, n*10000+seed) for n in (2,3,4,5,6) for seed in range(40)]
    print("PACK", 2*len(a), "entropy-energy tests", "min ratio", round(min(a), 9))
    print("rotor", [tuple(round(x, 9) for x in packet(18,R,.5)) for R in (.2,1,2,16)])
    print("shared", [shared(n) for n in (2, 64, 4096, 2**20)])


if __name__ == "__main__":
    run()
