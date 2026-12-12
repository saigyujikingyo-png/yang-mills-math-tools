"""Compare raw curl matrices with the frequency formulas, on open spatial boxes."""
from itertools import product
from math import acosh, cos, cosh, log, pi, sin, sinh, tanh
import numpy as np
from treecheck import geometry, chords


def rotation(angle, rng):
    R = np.array([[cos(angle), -sin(angle), 0], [sin(angle), cos(angle), 0], [0., 0., 1.]])
    U = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    return U @ R @ U.T


def assembled(dims, period, angle, rng, seed):
    e, D, C = geometry(dims, False)
    n, v = D.shape
    order = list(range(n)) if seed == 0 else rng.permutation(n)
    _, free = chords(D, order)
    E = np.eye(n)[:, free]
    # All times are coupled by true gradient and oriented square matrices.
    M = np.zeros((3*n*period, 3*n*period))
    twists = [rotation(rng.uniform(-2, 2), rng) for _ in range(period)]
    H = rotation(angle, rng)
    all_arms = []
    for t in range(period):
        other = (t+1) % period
        R = twists[t].T @ (np.eye(3) if other else H) @ twists[other]
        now = slice(t*3*n, t*3*n + 3*len(free))
        after = slice(other*3*n, other*3*n + 3*len(free))
        between = slice(t*3*n + 3*len(free), (t+1)*3*n)
        all_arms.append(np.arange(now.start, now.stop))
        F = np.kron(C @ E, np.eye(3))
        M[now, now] += F.T @ F
        T = np.hstack((np.kron(E, np.eye(3)),
                       np.kron(D[:, 1:], np.eye(3)), -np.kron(E, R)))
        ix = np.r_[now, between, after]
        M[np.ix_(ix, ix)] += T.T @ T
    return M, all_arms


def modes(dims):
    for k in product(*(range(n) for n in dims)):
        lap = 4*sum(sin(pi*j/(2*n))**2 for j, n in zip(k, dims))
        for _ in range(sum(j > 0 for j in k)-1):
            yield acosh(1+lap/2)


def joint_info(q, ix0, ix1):
    A, B, C = q[np.ix_(ix0, ix0)], q[np.ix_(ix1, ix1)], q[np.ix_(ix0, ix1)]
    J = np.block([[A,C],[C.T,B]])
    logdet = lambda X: 2*np.log(np.diag(np.linalg.cholesky(X))).sum()
    # Verify the cumulant formula also by integrating the log density ratio directly.
    L = np.linalg.cholesky(J)
    H = L.T @ (np.linalg.inv(np.block([[A, C*0], [C.T*0, B]]))
               - np.linalg.inv(J)) @ L
    roots = np.linalg.eigvalsh(H)
    info = (logdet(A)+logdet(B)-logdet(J))/2
    for t in (-1., -.8, .2, .5, 1.):
        assert -np.log(1-t*roots).sum()/2 <= t*t*info + 1.e-10
    return info, roots


def verify():
    rng = np.random.default_rng(627684)
    cases = 0
    worst = 0.
    for dims, n in [((2,2,2),4), ((3,2,2),5), ((2,3,2),6), ((3,2,3),7), ((2,2,2),10)]:
        wavenumbers = list(modes(dims))
        for seed, ph in product((0,1), (0., .421, 2.557, pi)):
            M, a = assembled(dims, n, ph, rng, seed)
            det = np.linalg.slogdet(M)
            assert det[0] == 1 and len(a[0]) == 3*len(wavenumbers)
            expected = sum(log(2*(cosh(n*w)-cos(p))) for w in wavenumbers for p in (0, ph, -ph))
            worst = max(worst, abs(expected-det[1]))
            twistfee = (expected - 3*sum(log(2*(cosh(n*w)-1)) for w in wavenumbers))/2
            assert twistfee >= -1.e-10
            q = np.linalg.inv(M)
            for j in range(1,n):
                info, roots = joint_info(q, a[0], a[j])
                scalars = []
                free = 0
                for w in wavenumbers:
                    x, y = sinh(j*w), sinh((n-j)*w)
                    for p in (0., ph, -ph):
                        s = abs(x+y*complex(cos(p),sin(p)))/sinh(n*w)
                        scalars += [s, -s]
                        free -= log(1-((x+y)/sinh(n*w))**2)/2
                worst = max(worst, abs(free-twistfee-info), max(abs(roots - np.sort(scalars))))
                if j*2 == n:
                    antipodal = -3*sum(log(tanh(n*w/2)) for w in wavenumbers)
                    worst = max(worst, abs(antipodal-free))
                cases += 1
            # Conditional covariance after pinning the spatial links of the two end slices.
            for b in range(2, (n-1)//2+1):
                ends = np.r_[a[0], a[2*b]]
                bridge = q - q[:,ends] @ np.linalg.solve(q[np.ix_(ends,ends)], q[ends,:])
                for j in range(1, b):
                    info, _ = joint_info(bridge, a[b], a[b+j])
                    goal = -1.5*sum(log(1-sinh((b-j)*w)/sinh((b+j)*w)) for w in wavenumbers)
                    expanded = 1.5*sum(-log(1-np.exp(-2*j*w))
                        + log((1-np.exp(-2*(b+j)*w))/(1+np.exp(-2*b*w))) for w in wavenumbers)
                    worst = max(worst, abs(info-goal), abs(goal-expanded))
                    cases += 1
    assert worst < 2.e-9
    return cases, worst


def diagonal_constants():
    # The finite integrals approach the two constants at different speeds.
    # Use a tensor product in scaled momenta and truncate the small exponential tail.
    roots, weights = np.polynomial.legendre.leggauss(110)
    t = (roots+1.)*24.
    weights = weights*24./pi
    vol = weights[:,None,None]*weights[None,:,None]*weights[None,None,:]
    vals = []
    for k in (30, 60, 120, 240):
        z = np.sin(t/(2*k))**2
        omega = 2*k*np.arcsinh(np.sqrt(z[:,None,None]+z[None,:,None]+z[None,None,:]))
        x = np.exp(-omega)
        i = (2*vol*(np.log1p(x)-np.log1p(-x))).sum()
        j = -(vol*np.log1p(-x*x)).sum()
        vals.append((float(i),float(j)))
    assert abs(i-pi*pi/24) < 1.e-4
    assert abs(j-pi*pi/720) < 1.e-5
    return vals


if __name__ == "__main__":
    print("Gaussian and twist checks", verify())
    print("integral per color, antipodal N^3 and vacuum w^3", diagonal_constants())
