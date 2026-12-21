"""Finite identities and comparison checks for HF. No Wilson-law asymptotic sampling."""
import math
import numpy as np
from scipy.linalg import solve_sylvester, solve_banded
from scipy.spatial.transform import Rotation

rng = np.random.default_rng(6735226)


def gaussian_quadratic(n):
    # Centered quadratic source, tridiagonal confining potential.
    a = np.diag(1.0 + rng.random(n))
    diff = np.diff(np.eye(n), axis=0)
    a += diff.T @ np.diag(rng.uniform(.8, 4., n-1)) @ diff
    c = np.linalg.inv(a)
    sigma = rng.uniform(.1, 1.9)
    g = np.zeros((n, n))
    k = n//3
    top = rng.normal(size=(k, k))
    g[:k, :k] = top + top.T
    b = solve_sylvester(a, a + sigma*np.eye(n), g)
    eta = np.clip((np.arange(n)-k+1)/(n-2*k), 0., 1.)
    y = eta[:, None]*b
    s = (a@y + (a@y).T)/2
    delta = 2*np.trace(s@c@s@c)
    curl = np.sum((y-y.T)**2)/2
    mass = sigma*np.trace(y@c@y.T)
    rhs = -.5*np.sum((eta[:, None]-eta[None, :])**2*a*(b@c@b.T))
    j = n-2
    signal = .5*((c@(g-sigma*b)@c)[j, j]/c[j, j])**2
    proj = 2*((c@s@c)[j, j]/c[j, j])**2
    assert abs(signal-proj) < 1.e-11
    assert signal <= delta+1.e-12
    assert curl > 1.e-10
    err = abs(delta+curl+mass-rhs)/max(abs(rhs), 1.e-12)
    assert err < 1.e-10
    return err


def gaussian_line(m, frac, theta):
    # h=(A+sigma)^(-1)e_b, beta=1. Compare the continuum HF6/7
    # bounds only on the stated sample, not as general finite inequalities.
    n = 3*m-1
    b = int(m*frac)
    tau = (m-1)**2/64
    sigma = theta/tau
    source = np.eye(1, n, b)[0]
    def solve(rate):
        a = np.full((3,n), -1.)
        a[1] = 2+rate
        return solve_banded((1,1), a, source)
    h = solve(sigma)
    h0 = solve(0)
    d = h0[m-1]**2 / ((2/3)*m)
    D = h[m-1]**2 / ((2/3)*m)
    K = (h0[b]-solve(1/tau)[b])/d
    z = 8*math.sqrt(theta)*(1-frac)
    cost = np.dot(h,h)*sigma
    y = math.sqrt(D/d)
    hf6 = cost/(math.sinh(z)**2*D)
    hf7 = ((math.cosh(z)*y)**2-2*y+1)/(K*max(1,theta))
    assert hf6 > 1 and 0 < hf7 <= 1
    return hf6, hf7


def cross(v):
    x,y,z = v
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])


def ward():
    # A random SU(2) plaquette; all four links are positively oriented
    # along its boundary. Bind external vertices with four further links.
    links = Rotation.random(4, random_state=rng)
    root = int(rng.integers(4))
    def field(u):
        p = u[root]
        for j in range(1,4):
            p = p*u[(root+j)%4]
        return -p.as_quat()[:3]  # grad Re(P) in left-multiplication frame
    h = field(links)
    T = np.zeros((3,24))
    D = np.zeros((24,12))
    M = np.zeros((3,12))
    eps = 2.e-6
    for i in range(4):
        p = slice(3*i,3*i+3)
        q = slice(3*((i+1)%4), 3*((i+1)%4)+3)
        D[p,p] = np.eye(3)
        D[p,q] = -links[i].as_matrix()
        if i == root:
            M[:,p] = np.eye(3)/2
            M[:,q] = links[i].as_matrix()/2
        for j,v in enumerate(np.eye(3)):
            up,um = links[:],links[:]
            up[i] = Rotation.from_rotvec(2*eps*v)*links[i]
            um[i] = Rotation.from_rotvec(-2*eps*v)*links[i]
            T[:,3*i+j] = (field(up)-field(um))/(2*eps)
            if i==root:
                T[:,3*i+j] -= np.cross(v,h)
    D[12:] = np.eye(12)
    err = np.max(np.abs(T@D+2*cross(h)@M))
    assert err < 1.e-8
    weights = np.repeat(rng.uniform(1.,20.,8),3)
    gram = D.T @ (D/weights[:,None])
    gamma = np.linalg.inv(M @ np.linalg.solve(gram,M.T))
    lower = 4*np.dot(h,h)/np.linalg.eigvalsh(gamma)[1]
    assert np.sum(weights*T*T)+1.e-8 >= lower
    return err


if __name__ == '__main__':
    quadratic = [gaussian_quadratic(n) for n in range(6,26) for _ in range(5)]
    line = [gaussian_line(m,frac,t) for m in (64,256,1024)
            for frac in (0,1/16,1/8) for t in (1/64,1/4,1,4)]
    rotations = [ward() for _ in range(100)]
    print('HF1, n, max relative error:',len(quadratic),max(quadratic))
    print('HF6-7, n, min ratio for HF6, max ratio for HF7:',len(line),
          min(x[0] for x in line), max(x[1] for x in line))
    print('HF9-10, n, max Ward error:',len(rotations),max(rotations))
