"""Independent finite radial audit. No Wilson configurations or external files."""
import numpy as np
from scipy.linalg import eigh_tridiagonal, eigvalsh
from scipy.special import gamma, roots_jacobi, roots_laguerre


def top(k):
    i = np.arange(k, dtype=float)
    return eigh_tridiagonal(2*i+2.5, np.sqrt((i[:-1]+1)*(i[:-1]+2.5)),
                            eigvals_only=True, select="i", select_range=(k-1, k-1))[0]


def basis(k, x):
    p = np.empty((x.size, k))
    p[:, 0] = 1 / np.sqrt(gamma(2.5))
    for j in range(1, k):
        v = (x-2*j-0.5)*p[:, j-1]
        if j > 1:
            v -= np.sqrt((j-1)*(j+0.5))*p[:, j-2]
        p[:, j] = v / np.sqrt(j*(j+1.5))
    return p


def gram(k, a):
    # Split at a**2. Above the split, the product with x**(3/2) is linear.
    b = a*a
    y, w = roots_laguerre(k+2)
    p = basis(k, y+b)
    q = p*np.sqrt(w*np.exp(-b)*a*(1.5*y+b))[:, None]
    t, v = roots_jacobi(2*k+14, 0., 1.5)
    x = b*(t+1)/2
    r = basis(k, x)*np.sqrt(v*(b/2)**2.5*np.exp(-x))[:, None]
    return q.T @ q + r.T @ r


def audit():
    z = np.linspace(0, 3, 50001)
    f = np.where(z < 1, (3*z-z**3)/2, 1.)
    assert np.min(f-1.5*z/np.sqrt(1+2.25*z*z)) >= -1e-15
    print(" K       a          lower          min eig        upper        ratio to 3a/(4 sqrt K)")
    for k in (3, 8, 24, 64, 128):
        for a in (.6, 1e-7):
            lo = 1.5*a/np.sqrt(top(k)+2.25*a*a)
            up = min(1., 1.5*a/np.sqrt(top(k-1)))
            val = eigvalsh(gram(k, a), subset_by_index=[0, 0])[0]
            assert lo*(1-2e-10) <= val <= up*(1+2e-10)
            print(f"{k:3d} {a:8.1g}  {lo:13.6g}  {val:13.6g}  {up:13.6g}  {val*4*np.sqrt(k)/(3*a):12.8f}")
    print("T, K, absolute L2 allowance / thin-window norm scale")
    for m in (8, 16, 24, 32):
        T, K = 2**m, 2**(3*m//4)
        print(T, K, np.sqrt(K/T) * K**.25)


if __name__ == "__main__":
    audit()
