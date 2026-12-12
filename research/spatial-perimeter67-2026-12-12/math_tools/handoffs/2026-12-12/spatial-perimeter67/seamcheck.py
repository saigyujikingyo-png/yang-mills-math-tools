"""Checks (1)-(3), (14), (35) and the common-link and common-frame rules.

The finite abelian example uses independent compact-group states on two
parallel edges. The SU(2) tube integral uses a specified flat exterior.
Neither calculation is a thermodynamic or statistical certificate.
"""
from math import pi, sqrt
import numpy as np
from scipy.special import ive, logsumexp


def seam(n, beta, lam, length):
    # Cyclic subgroup of U(1).  Its real coordinates are unit two-vectors.
    x, y = (np.indices((n, n)).reshape(2, -1))
    phase = np.exp(2j*pi*np.arange(n)/n)
    edges = np.stack((phase[x], phase[y]), axis=1)
    gauge = (x - y) % n
    proj = (gauge[:, None] == gauge[None, :]).astype(float) / n
    half = np.exp((lam/2)*(phase[gauge].real-1))
    B = np.exp(beta*((edges @ edges.conj().T).real-2))
    B *= np.outer(half, half)
    assert np.max(np.abs(B @ proj - proj @ B)) < 1e-12
    # Powers are scaled to avoid under/overflow.
    B /= np.max(np.linalg.eigvalsh(B))
    powers = [np.eye(n*n)]
    for _ in range(length):
        powers.append(powers[-1] @ B)
    zz = np.trace(proj @ powers[-1])
    # Normalized plane-valued radial projection in a unit Gaussian field
    # has this mean in the true angular direction.
    z = beta / 4
    alpha = sqrt(pi*beta/8) * (ive(0, z)+ive(1, z))
    count, largest = 0, 0.
    for r in (0., .125, .5, .75, 1.):
        M = edges @ np.array((r, 1-r))
        mm = np.outer(M, M.conj()).real
        seq = []
        for j in range(length):
            mass = powers[j] * (proj @ powers[length-j]).T / zz
            assert abs(mass.sum()-1) < 1e-11
            c = np.sum(mass*mm)
            seq.append(c)
            if j == 1:
                cost = 2*(seq[0]-seq[1])
                direct = np.sum(mass * np.abs(M[:, None]-M[None, :])**2)
                assert abs(direct-cost) < 1e-11
                upper = (alpha**-2-1)*(r*r+(1-r)**2)
                assert 0 < direct <= upper+1e-11,(n,beta,length,r,cost,direct,upper)
                largest = max(largest, direct/upper)
                bad = np.sum((proj @ B)*mm*(proj @ powers[length-1]).T)/zz
                assert abs(bad) < 1e-12 and abs(c) > 1e-5
        a = np.array(seq)
        assert np.min(a) > 0.
        assert np.min(a[2:]*a[:-2]-a[1:-1]**2) > -1e-11
        assert np.min(a-a[0]*(a[1]/a[0])**np.arange(length)) > -1e-11
        count += 1
    return count, largest


def tube(beta, order=2048):
    # Three collinear active longitudinal SU(2) links. All pins identity.
    # Haar class variable has density proportional to sin(theta)^2.
    # A leaf sees five exterior pins and the center. Integrate both leaves.
    theta = pi*np.arange(1, order+1)/(order+1)
    t = np.cos(theta)
    arg = beta*np.sqrt(26 + 10*t)
    loga = arg + np.log(2*ive(1, arg)/arg)
    logw = 2*np.log(np.sin(theta)) + 4*beta*(t-1)+2*(loga-6*beta)
    w = np.exp(logw-logsumexp(logw))
    column = np.array([1., 0., 0.])
    a = np.array([[6., -1., -1.], [-1., 6., 0.], [-1., 0., 6.]])
    gd = column @ np.linalg.solve(a, column)
    assert abs(gd-3/17) < 1e-14
    errors = []
    for n in (2, 3, 4, 7):
        cas = n*n-1
        c = w @ (np.sin(n*theta)/(n*np.sin(theta)))
        assert abs(c) <= (1+cas*gd/beta)**(-.5) + 5e-12
        residual = abs((1-c)*2*beta/cas - gd)
        errors.append(residual)
    return np.array(errors)


def network(size=3):
    # Independent kernels on two unit squares with a shared edge. Fixed
    # translations of the seven kernels are compared before and after
    # averaging the six common vertex gauges. Cyclic heat kernels.
    a = np.arange(size)
    mu = 1-np.cos(2*pi*a/size)
    mass = [np.fft.ifft(np.exp(-time*mu)).real
            for time in (1., .4, .75, 1.15, .6, .9, 1.4)]
    edges = np.array([(0,1), (1,2), (3,4), (4,5), (0,3), (1,4), (2,5)])
    vertices = np.indices((size,)*5).reshape(5,-1)
    frames = np.vstack([np.zeros(vertices.shape[1],dtype=int), vertices])
    dv = (frames[edges[:,1]]-frames[edges[:,0]]) % size
    words = np.indices((size,)*7).reshape(7,-1)
    def joint(shift):
        x = np.ones(words.shape[1])
        for p, local, h in zip(mass, words, shift):
            x *= p[(local-h)%size]
        return x.reshape((size,)*7)
    def mix(x):
        ans = np.zeros_like(x)
        for shift in dv.T:
            ans += np.roll(x, shift, axis=tuple(range(7)))
        return (ans/dv.shape[1]).ravel()
    raw = joint(np.zeros(7, int))
    gauged = mix(raw)
    other = joint([0, 0, 0, 0, 0, 1, 0])
    gauged_other = mix(other)
    flat = mix(joint(dv[:, -1]))
    assert np.max(abs(flat-gauged)) < 1e-14
    assert abs(gauged.sum()-1) < 1e-13
    assert np.max(abs(np.bincount(words[0], weights=gauged)-1/size)) < 1e-13
    def rel(x,y):
        return (x*np.log(x/y)).sum()
    assert 0 < rel(gauged, gauged_other) < rel(raw, other)
    assert 0 < rel(gauged_other, gauged) < rel(other, raw)
    loops = np.array([[1,0,-1,0,-1,1,0],[0,1,0,-1,0,-1,1]])
    assert not np.any((loops @ dv)%size)
    chars = np.exp(2j*pi*(loops @ words)/size)
    moments = [(c @ gauged).real for c in chars]
    paired = ((chars[0]*chars[1]) @ gauged).real
    assert paired > np.prod(moments)+1e-5
    assert abs(paired - np.prod(moments)*np.exp(2*mu[1]*.9)) < 1e-13
    return rel(gauged,gauged_other), paired


def main():
    checks = [seam(n, b, .6, t)
              for n in (4, 5, 7, 9) for b in (.5,1.,2.299188,6.,20.)
              for t in (4,7)]
    n = sum(row[0] for row in checks)
    print(f"charged finite checks {n}, largest unit-step fraction {max(row[1] for row in checks):.10g}")
    q = np.array([tube(b) for b in (8., 32., 128., 512., 2048.)])
    assert np.max(q[1:]/q[:-1]) < .5 and q[-1].max() < .0003
    print(f"SU(2) tube, max scaled coefficient error at 2048 {q[-1].max():.9g}")
    print("two squares, KL %.10g, product of shared-edge characters %.10g" % network())


if __name__ == "__main__":
    main()
