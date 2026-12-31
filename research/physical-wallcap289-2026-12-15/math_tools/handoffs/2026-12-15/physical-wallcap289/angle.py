"""Independent finite checks of AS1–13, AP1–7, SP1–9. No Wilson sampling."""
from fractions import Fraction as Fr
from math import isqrt, log
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

seed = 289031
rng = np.random.default_rng(seed)


def quat_mul(a, b):
    r, v = a[..., :1], a[..., 1:]
    s, w = b[..., :1], b[..., 1:]
    return np.concatenate((r * s - (v * w).sum(axis=-1, keepdims=True),
                           r * w + s * v + np.cross(v, w)), axis=-1)


def quat_exp(v):
    m = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate((np.cos(m), np.sinc(m / np.pi) * v), axis=-1)


def ad(q):
    qstar = q * np.array([1, -1, -1, -1])
    pts = np.eye(4)[1:, :]
    return quat_mul(quat_mul(q[..., None, :], pts), qstar[..., None, :])[..., 1:].swapaxes(-1, -2)


def angle_spectrum():
    count, edges = 0, 0
    for size in (4, 5, 7):
        n = size**2
        idx = np.arange(n).reshape(size, size)
        for sigma in (0.001, 0.15, 1.0):
            paths = [(int(a), int(b)) for d in range(2)
                     for a, b in zip(idx.flat, np.roll(idx, -1, axis=d).flat)]
            V = quat_exp(sigma * rng.normal(size=(2 * n, 3)))
            A = 0.25 * rng.normal(size=(n, 3))
            D = np.zeros((6 * n, 3 * n))
            for r, ((a, b), R) in enumerate(zip(paths, ad(V))):
                D[3*r:3*r+3, 3*a:3*a+3] = np.eye(3)
                D[3*r:3*r+3, 3*b:3*b+3] = -R
            T = D.T @ D
            lam, P = np.linalg.eigh(T)
            assert lam.min() > 0 and lam.max() <= 8 + 1e-13
            g = quat_exp(A)
            dist = np.sum((D @ A.ravel())**2)
            lhs = quat_mul(V, g[[b for a, b in paths]])
            rhs = quat_mul(g[[a for a, b in paths]], V)
            assert np.sum((lhs - rhs)**2) <= dist + 1e-12
            for r in (16, 128, 4096):
                h = 1 + np.log(np.maximum(1, np.minimum(r, lam**(-0.5))))
                weight = lam * h**3
                a = P.T @ A.ravel()
                for rho in (0.01, 0.4, 1.0):
                    f = rho * a / (rho + weight)
                    value = np.dot(rho * weight / (rho + weight), a**2)
                    assert abs(np.dot(weight, f**2) + rho * np.sum((a-f)**2) - value) < 1e-10
                    trial = f + rng.normal(size=f.size)
                    diff = np.dot(weight, trial**2) + rho * np.sum((a-trial)**2) - value
                    assert abs(diff - np.dot(rho + weight, (trial-f)**2)) < 2e-10
                    assert value <= rho * np.dot(a, a) + 1e-12
                    count += 1
            edges += len(paths)
    return count, edges


def hardy():
    trials = 0
    for k in (1, 4, 10, 25, 65):
        H = [8 << n for n in range(k)]
        mult = [(h+2)*(h+3)//2 for h in H]
        for _ in range(28):
            z = [int(j) for j in rng.integers(0, 1 << 20, size=k)]
            value = Fr(0)
            tail = Fr(0)
            for i in reversed(range(k)):
                tail += Fr(z[i], H[i])
                value += (mult[i] - (mult[i-1] if i else 0)) * tail**2
            assert value <= 4 * sum(a*a for a in z)
            trials += 1
    return trials


def families(s, r, q, kind):
    """P1 boxes. Return j/t intervals and inclusive y/z sizes in local coordinates."""
    if kind < 3:
        short = min(q, (2 if kind == 2 else 1) * r)
        u = 1 << (isqrt(short).bit_length()-1)
        j, t = [((0, r), (-r, -r + u-1)),
                ((0, r), (r, r + u-1)),
                ((r, r + u-1), (-r, r))][kind]
        return j, t, q+1, u
    v = r//2
    if s == 1:
        j, t = (0, r), (-r, r)
    else:
        j, t = [((0, r), (-r, -v)), ((v, r), (-v, v)), ((0, r), (v, r))][kind-3]
    short = min(j[1]-j[0], t[1]-t[0])
    u = 1 << (isqrt(short).bit_length()-1)
    return j, t, u, u


def overlap(x, y):
    return x[0] <= y[1] and y[0] <= x[1]


def annulus_counts():
    tests = 0
    worst = [Fr(0)] * 6
    for s in (1, 2, 4, 8, 16, 32, 64, 128):
        for q in (12*s, 16*s, 20*s):
            for kind in range(6):
                family = [families(s, r, q, kind) for r in range(8*s, 9*s+1)]
                for j, t, y, z in family:
                    if s >= 2:
                        assert max(j[0], t[0], -t[1]) >= 3*s
                    assert max(j[1], abs(t[0]), abs(t[1])) <= 16*s
                    # Count all relative integer shifts on the two transverse axes.
                    count = sum((y+v-1)*(z+w-1)
                                for a, b, v, w in family if overlap(j, a) and overlap(t, b))
                    worst[kind] = max(worst[kind], Fr(count, s*s))
                    assert count <= 8000*s*s
                    tests += 1
    return tests, tuple(map(str, worst))


def recursion():
    trials = 0
    for n in (12, 27, 84):
        for _ in range(30):
            Z = abs(rng.standard_normal((n, n)))
            T = Z.copy()
            for a in range(1, n):
                T[a] += 0.5 * T[a-1]
            for a in range(n):
                h = np.arange(a+1)
                # The second axis labels the inherited set from the parent shell a.
                weighted = np.dot(2.0**(-1.5*h), Z[a::-1, a]**2)
                assert T[a, a]**2 <= weighted / (1 - 2.0**(-0.5)) + 1e-12
                trials += 1
    return trials


def exact_product(u, v):
    r, x, y, z = u
    s, a, b, c = v
    return (r*s-x*a-y*b-z*c, r*a+x*s+y*c-z*b, r*b-x*c+y*s+z*a, r*c+x*b-y*a+z*s)


def inverse(u):
    return (u[0], -u[1], -u[2], -u[3])


def pyth(n, axis):
    x = [Fr(n*n-1, n*n+1), Fr(0), Fr(0), Fr(0)]
    x[axis] = Fr(2*n, n*n+1)
    return tuple(x)


def dist2(x, y):
    return sum((a-b)**2 for a, b in zip(x, y))


def contrast():
    count = 0
    one = (1, 0, 0, 0)
    for d in (4, 20, 68, 150):
        T = pyth(1 << d, 1)
        drift = pyth(1 << (d+4), 1)
        assert 16*dist2(drift, one) <= dist2(T, one)
        for _ in range(12):
            R = pyth(int(rng.integers(1, 40)), 1)
            Rp = exact_product(R, drift)
            B = exact_product(pyth(int(rng.integers(1, 40)), 2), pyth(int(rng.integers(1, 40)), 3))
            upper = exact_product(exact_product(exact_product(R, T), B), inverse(R))
            lower = exact_product(exact_product(Rp, B), inverse(Rp))
            for first in (B, upper, lower, one):
                assert 8*(dist2(first, upper) + dist2(first, lower)) >= dist2(T, one)
                count += 1
    return count


def spectral_profile():
    vals = []
    for w in (4, 8, 16, 32, 64):
        N = 4*w
        Y, Z = np.indices((2*N+5, 2*N+5)) - (N+2)
        r = np.maximum(abs(Y), abs(Z))
        A = np.clip(np.log(N / np.maximum(r, 1))/log(N/w), 0, 1)
        lap = sum(2*A-np.roll(A, -1, axis=d)-np.roll(A, 1, axis=d) for d in range(2))
        energy = sum((8*j+4)*(log(1+1/j)/log(N/w))**2 for j in range(w, N))
        assert abs((A * lap).sum() - energy) < 1e-12
        val = (lap*lap).sum()*w*log(N/w)**2
        assert 1 < val < 50
        vals.append(round(float(val), 6))
    return vals


def face_bound():
    n = 14400
    A = rng.normal(size=(4, n, 3))
    A[:] = A[0]
    c = rng.uniform(-1, 1, size=(4, n, 1))
    R = rng.normal(size=(4, n, 3)) * rng.random(size=(1, n, 1))**5
    P = c*A + R
    W = quat_exp(rng.normal(size=(n, 3)) * rng.random(size=(n, 1))**4)
    M = (np.linalg.norm(P, axis=-1)+np.linalg.norm(c*A, axis=-1)).sum(axis=0)
    N = np.linalg.norm(c.sum(axis=0)*A[0], axis=-1) + np.linalg.norm(R, axis=-1).sum(axis=0)
    assert (N <= 2*M + 1e-13).all()
    def Q(sign):
        u = quat_exp(sign * P)
        return quat_mul(quat_mul(u[0], u[1]), quat_mul(u[2], u[3]))
    q1, q2 = Q(1), Q(-1)
    assert (np.linalg.norm((q1+q2)[:, 1:], axis=-1) <= 50*M*N + 2e-13).all()
    diff = 2*W[:, 0] - quat_mul(q1+q2, W)[:, 0]
    v = np.maximum(1-W[:, 0], 0)
    assert (diff >= -100*(M*M*v+M*N*np.sqrt(v))-2e-13).all()
    return n


if __name__ == "__main__":
    assert __debug__
    print("seed", seed)
    print("AS5 minimizers, covariant edges", angle_spectrum())
    print("AS11 rational sums", hardy())
    print("AP1 expanded boxes, largest multiplicity divided by s^2", annulus_counts())
    print("AP2 changing-set inequalities", recursion())
    print("SP8 exact contrast checks", contrast())
    print("SP6 radial Laplacian ratios", spectral_profile())
    print("SP9 signed faces", face_bound())
