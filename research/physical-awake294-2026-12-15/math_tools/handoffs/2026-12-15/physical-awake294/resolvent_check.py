"""Small deterministic checks of E4 and the current-length identity, using NumPy."""

import numpy as np


def two_angle_check():
    # Smooth periodic density with nonzero drift and a nonsymmetric linear part.
    size = 128
    angles = np.arange(size) * (2*np.pi / size)
    x = np.stack(np.meshgrid(angles, angles, indexing='ij'), axis=-1).reshape(-1, 2)
    beta, coupling = 3.5, .83
    mass, field = np.array([1.33, 1.7]), np.array([.5, -.74])
    lap = np.diag(mass) + coupling*np.array([[1., -1.], [-1., 1.]])
    G = np.linalg.inv(lap)
    density = np.exp(beta*(np.cos(x)@mass + np.sin(x)@field
                           + coupling*np.cos(x[:, 0] - x[:, 1])))
    prob = density/density.sum()

    def mean(f):
        return np.einsum('n,n...->...', prob, f)

    def moment(a, b):
        return np.einsum('n,ni,nj->ij', prob, a, b)

    def derivative_R(y):
        c = np.cos(y)
        mixed = np.cos(y[:, 0] - y[:, 1])
        jac = np.empty((len(y), 2, 2))
        for i in range(2):
            j = 1-i
            jac[:, i, i] = coupling*(c[:, i]-mixed) - field[i]*np.sin(y[:, i])
            jac[:, i, j] = coupling*(mixed-c[:, j])
        return jac

    # A=sin(x), score/beta = -lap A + field + R. Choose B in the A chart.
    a = np.sin(x)
    u = mean(a)
    X = a-u
    R = coupling*(a-a[:, ::-1]-np.sin(x-x[:, ::-1])) + field*(np.cos(x)-1)
    y = np.arcsin(u)[None, :]
    B = derivative_R(y)[0]/np.cos(y[0])[None, :]
    assert np.max(np.abs(B-B.T)) > 1e-3
    eta = R-mean(R)-X@B.T
    D = np.diag(mean(np.cos(x)))
    J = mean(derivative_R(x))-B@D
    C = moment(X, X)
    H = G@moment(eta, X)
    rhs1 = G@D/beta + G@B@C + H
    rhs2 = G@J@G/beta + G@moment(eta, eta)@G + H@B.T@G
    e1 = np.max(np.abs(C-rhs1))
    e2 = np.max(np.abs(H-rhs2))
    assert e1 < 1e-13 and e2 < 1e-13
    print(f"Two-angle E4 residuals {e1:.3g}, {e2:.3g}")


def box_check(n):
    # Invert the free graph Laplacian by the normalized cosine basis.
    coord = np.arange(n)
    basis = np.sqrt(2/n)*np.cos(np.pi*(coord[:, None]+.5)*coord[None, :]/n)
    basis[:, 0] /= np.sqrt(2)
    values = 4*np.sin(np.pi*coord/(2*n))**2
    eigen = values[:, None, None]+values[None, :, None]+values[None, None, :]
    inv = np.divide(1, eigen, out=np.zeros_like(eigen), where=eigen != 0)

    def transform(v, matrix):
        return np.einsum('ia,jb,kc,abc->ijk', matrix, matrix, matrix, v, optimize=True)

    nu = np.zeros((n, n, n))
    nu[n//2, n//2, n//2] = 1
    nu[-1, :, :] -= 1/n**2
    pot = transform(transform(nu, basis.T)*inv, basis)
    current = [np.diff(pot, axis=i) for i in range(3)]
    energy = sum(np.square(row).sum() for row in current)
    cost = sum(np.abs(row).sum() for row in current)
    assert abs(energy - (nu*pot).sum()) < 1e-12
    assert (n-1)/2 <= cost <= 5*n
    print(f"Neumann side {n}, energy {energy:.7f}, mean steps / side {cost/n:.6f}")


if __name__ == '__main__':
    two_angle_check()
    for side in [5, 9, 17, 33]:
        box_check(side)
