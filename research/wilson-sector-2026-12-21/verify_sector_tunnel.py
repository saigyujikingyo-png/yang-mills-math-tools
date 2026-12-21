"""Finite algebra checks for ST. No asymptotic Wilson spectral estimate."""
import itertools
import numpy as np

rng = np.random.default_rng(20261221)


def mul(a, b):
    s, x = a[..., :1], a[..., 1:]
    t, y = b[..., :1], b[..., 1:]
    return np.concatenate((s*t - (x*y).sum(-1, keepdims=True),
                           s*y + t*x + np.cross(x, y)), -1)


def inv(a):
    return a * [1., -1., -1., -1.]


def unit(n):
    x = rng.normal(size=(n, 4))
    return x / np.linalg.norm(x, axis=1, keepdims=True)


# ST2. All directed pairs of seam assignments on the periodic lattice.
shape = (4, 5, 6)
sites = np.indices(shape)
bits = np.array(list(itertools.product([0, 1], repeat=3)))
pairs = np.array(list(itertools.product(bits, repeat=2)))
angles = np.pi * (pairs[:, 0] * .37 + pairs[:, 1] * .63)
seams = []
for i in range(3):
    a = angles[:, i, None, None, None] * (sites[i] == shape[i]-1)
    seams.append(np.stack((np.cos(a), np.sin(a), a*0, a*0), -1))
for i, j in itertools.combinations(range(3), 2):
    lhs = mul(seams[i], np.roll(seams[j], -1, axis=i+1))
    rhs = mul(seams[j], np.roll(seams[i], -1, axis=j+1))
    np.testing.assert_allclose(lhs, rhs, atol=1e-14)
print("ST2: 64 seam pairs, all magnetic faces flat")

# ST5. Single site has three incoming and three outgoing links.
x, y, h, g = [unit(768).reshape(128, 6, 4) for _ in range(4)]
h, g = h[:, :1], g[:, :1]


def act(a, z):
    return np.concatenate((mul(z, a[:, :3]), mul(a[:, 3:], inv(z))), 1)


b = np.stack([(x * act(y, e)).sum((1, 2)) for e in np.eye(4)], -1)
assert np.max(np.linalg.norm(b, axis=1)) <= 6
direct = (act(x, h) * act(y, g)).sum((1, 2))
linear = (b * mul(inv(h), g)[:, 0]).sum(1)
np.testing.assert_allclose(direct, linear, atol=1e-14)
print("ST5: vertex exponent identity max error", np.max(abs(linear-direct)))

# ST3 and ST10-11. A finite product with eight characters and one fast mode.
def binary(t):
    return np.array([[1-t, t], [t, 1-t]])


T = np.eye(1)
rates = np.array([.004, .009, .016])
for r in rates:
    T = np.kron(T, binary(r))
T = np.kron(T, [[.63, .18], [.18, .44]])
vals, vecs = np.linalg.eigh(T)
lam, phi = vals[-1], abs(vecs[:, -1])
A = T / lam
F = rng.normal(size=(16, 48))
for t in (1, 11, 29, 120):
    Q = np.linalg.matrix_power(A, t)
    u = F / phi[:, None]
    rhs = .5 * np.einsum('ij,ijm->m', Q*np.outer(phi, phi), (u[:, None]-u)**2)
    np.testing.assert_allclose(rhs, (F*(F-Q@F)).sum(0), atol=3e-13)
    H = Q / np.outer(phi, phi)
    np.testing.assert_allclose(((H-1)**2) @ (phi**2), np.diag(Q@Q)/phi**2-1,
                               atol=5e-14)
    slow = (1-2*rates)**t
    fast = (vals[7] / lam)**t
    prediction = (1+slow).prod() * (1+fast*(1/(8*min(phi)**2)-1))-1
    np.testing.assert_allclose(abs(H-1).max(), prediction, atol=3e-13)
print("ST3, ST10-11: 192 forms and four finite heat profiles")
