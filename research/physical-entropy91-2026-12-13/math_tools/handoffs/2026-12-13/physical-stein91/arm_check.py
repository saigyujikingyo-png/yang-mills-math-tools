"""Exact signs, two real arms, path records, and finite-group checks."""
from fractions import Fraction as F
from itertools import product
from math import prod
import numpy as np


def H(x):
    return 1 - max(0, 1 - x)**2


def actual_thermal(A):
    """Numerical independent entropy checks on a positive finite transfer."""
    assert np.max(abs(A - A.T)) < 1e-13
    v = np.linalg.eigvalsh(A)
    assert v.min() > 0
    T = A / v[-1]
    z = lambda s: np.sum((v / v[-1]) ** s)
    n = len(T)
    j = 0
    for s in range(4, 21, 2):
        u = s // 2
        a = np.linalg.matrix_power(T, s)
        pi = np.diag(a) / np.trace(a)
        hs = []
        for t in range(1, s):
            arm = np.linalg.matrix_power(T, t)
            p = arm * np.linalg.matrix_power(T, s - t) / z(s)
            assert abs(p.sum() - 1) < 1e-11
            hs.append(np.sum(p * np.log(arm / np.sqrt(np.outer(pi, pi)))))
            if t < u:
                I = np.sum(p * np.log(p / np.outer(pi, pi)))
                lower = np.log(z(s)) + (u - t) / 2 * np.log(z(s) / z(s + 2))
                assert I + 1e-11 >= lower
                j += 1
        assert np.min(np.diff(hs, n=2)) >= -1e-11
        assert min(hs) + 1e-11 >= np.log(z(s))
        a = np.linalg.matrix_power(T, u)
        p = np.einsum("ij,kl->ikjl", a, a)
        r = p.swapaxes(2, 3) / p
        density = p**2 / z(s)**2
        purity = z(2*s) / z(s)**2
        for val, want in ((r, purity), (Hnp(r), purity), (r * r, 1)):
            assert abs(np.sum(val * density) - want) < 2e-11
        # A segment smaller than the half circle uses the true s-circle law.
        for tau in range(1, u + 1):
            b = np.linalg.matrix_power(T, tau)
            c = np.linalg.matrix_power(T, s - tau)
            p = np.einsum("ij,kl->ikjl", b, b)
            r = p.swapaxes(2, 3) / p
            density = np.einsum("ij,kl->ikjl", b*c, b*c) / z(s)**2
            assert abs(np.sum(r * density) - purity) < 2e-11
            assert np.sum(Hnp(r) * density) <= purity + 2e-11
    return j


def Hnp(x):
    return 1 - np.maximum(0, 1 - x)**2


def synthetic_transfer():
    rng = np.random.default_rng(982671)
    count = 0
    for n in range(2, 9):
        A = rng.uniform(.02, 2, (n, n))
        T = A.T @ A + np.identity(n) * .5
        count += actual_thermal(T)
    return count


def kernel8():
    """Q8, original three commutator faces, all orbit multiplicities."""
    u = [(i, s) for i in range(4) for s in (-1, 1)]
    def mul(a, b):
        i, x = a
        j, y = b
        return i ^ j, x*y*(-1 if (i == j != 0 or (i, j) in ((1, 3), (3, 2), (2, 1))) else 1)
    def inv(a):
        i, x = a
        return i, -x if i else x
    def conj(a, g):
        return mul(g, mul(a, inv(g)))
    def inner(a, b):
        return a[1] * b[1] if a[0] == b[0] else 0
    def mag(x):
        return sum(inner(mul(x[i], x[j]), mul(x[j], x[i]))
                   for i, j in ((0, 1), (0, 2), (1, 2)))
    states = {}
    for x in product(u, repeat=3):
        f = min(tuple(conj(a, g) for a in x) for g in u)
        states[f] = states.get(f, 0) + 1
    assert len(states) == 176 and sum(states.values()) == 512
    c = list(states)
    a = np.zeros((176, 176), dtype=np.int64)
    # beta=log(2); all row factors include a common power of two.
    for i, x in enumerate(c):
        for j, y in enumerate(c):
            a[i, j] = sum(2 ** (3 + sum(inner(z, conj(w, g)) for z, w in zip(x, y))) for g in u)
    assert np.array_equal(a, a.T)
    w = np.sqrt(np.array([states[x] * 2 ** (3 + mag(x)) for x in c]))
    return np.outer(w, w) * a


def q8():
    T = kernel8()
    T /= np.linalg.eigvalsh(T)[-1]
    rng = np.random.default_rng(61239)
    for n in (4, 6, 8):
        f = rng.uniform(0, 1, size=T.shape)
        f = (f + f.T) * .5
        B = T * f
        # This B is symmetric and has negative spectrum.
        assert np.linalg.eigvalsh(B)[0] < 0
        den = np.trace(np.linalg.matrix_power(T, 2*n))
        p = np.trace(B @ np.linalg.matrix_power(T, 2*n - 1)) / den
        q = np.trace(np.linalg.matrix_power(B, n) @ np.linalg.matrix_power(T, n)) / den
        assert q >= p**n - 1e-12
        # No fourth-order endpoint array.  Compute (45) by two fixed inputs.
        A = np.linalg.matrix_power(T, n)
        purity_numer = np.trace(np.linalg.matrix_power(A, 4))
        got = 0.
        for i in range(len(A)):
            # k is diagonalized analytically by summing in blocks.
            for j in range(0, len(A), 16):
                # Checking the correction on a partition keeps memory bounded.
                if i < 2 or j == 0:
                    q0 = A[i][None, :, None] * A[j:j+16, None, :]
                    q1 = q0.swapaxes(1, 2)
                    diff = np.sum(q0 * q0 * Hnp(q1/q0) - q0 * q1)
                    assert abs(diff) < 1e-13
                got += np.sum((A[j:j+16] @ A[i])**2)
        assert abs(got - purity_numer) < 1e-11
    return len(T)


def path_example():
    """Three segments with a common four-point record, exact disintegration."""
    segments = [
        ([7, 1], [2, 3], [1, 4]),
        ([3, 2], [1, 1], [8, 1]),
        ([1, 5], [3, 4], [1, 2])
    ]
    records = []
    for f0, f1, f2 in segments:
        # Partial refresh with k(z,w)=1/3 I+2/3 pi(w), self adjoint.
        K = lambda z, w: F(int(z == w), 3) + F(2*f1[w], 3*sum(f1))
        rec = []
        for z, w in product(range(2), repeat=2):
            a, b = f0[z] * K(z, w), f2[w] * K(w, z)
            assert b/a == F(f1[z], f0[z]) * F(f2[w], f1[w])
            rec.append((a, b))
        assert sum(x[0] for x in rec) == sum(f0)
        assert sum(x[1] for x in rec) == sum(f2)
        records.append(rec)
    direct = crossed = mean = gain = mean_wrong = 0
    odd = [j for j in product(range(2), repeat=3) if sum(j) % 2]
    estimates = [F(0) for _ in odd]
    n = 0
    for row in product(*records):
        x = prod(a + b for a, b in row)
        y = prod(a - b for a, b in row)
        wstar = (x-y) / (x+y)
        assert wstar >= max(min(a/b, b/a) for a, b in row)
        for pat in product(range(2), repeat=3):
            p = prod(z[i] for z, i in zip(row, pat))
            if sum(pat) % 2:
                crossed += p
                continue
            direct += p
            mean += p * wstar
            r = [q[1-j] / q[j] for q, j in zip(row, pat)]
            gain += p * (H(wstar) - H(r[1]))
            for i, indices in enumerate(odd):
                estimates[i] += p * prod(a for a, flag in zip(r, indices) if flag)
            for noise in (F(1, 2), F(3, 2)):
                # Each single estimate is unbiased, but insertion in (48)
                # without a joint record does not preserve the ratio.
                z = [noise * r[0], *r[1:]]
                d = prod((1-w)/(1+w) for w in z)
                mean_wrong += p * (1-d)/(1+d) / 2
            n += 1
    assert mean == crossed == estimates[0] == estimates[1] == estimates[2] == estimates[3]
    assert mean_wrong != crossed and gain > 0
    assert H(crossed / direct) >= sum(
        H((prod(a+b for a, b in v) - prod(a-b for a, b in v)) /
          (prod(a+b for a, b in v) + prod(a-b for a, b in v))) *
        (prod(a+b for a, b in v) + prod(a-b for a, b in v)) / (2 * direct)
        for v in product(*records))
    # Exhaustive check of the positive gain (50).
    for x, y in product([F(i, 17) for i in range(57)], repeat=2):
        assert H((x+y)/2) - (H(x)+H(y))/2 >= (max(0, 1-x)-max(0, 1-y))**2/4
    return n


def test():
    assert path_example() == 256
    print("Arms", synthetic_transfer(), "entropy inequalities, 256 exact paths, Q8 orbits", q8())


if __name__ == "__main__":
    test()

