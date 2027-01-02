"""GT checks. Finite signals with continuous Gaussian noise. No Wilson simulation."""
from math import exp, sqrt, pi
from itertools import product
import numpy as np

Y = np.array(list(product((-1., 1.), repeat=2))) * [1.05, 1.28]
wlaw = np.array([[.82, .18], [.63, .37], [.25, .75], [.13, .87]])


def posterior(joint, r, delta, keep=(0, 1)):
    """Likelihoods relative to standard Gaussian measure in the retained directions."""
    u, v = Y[:, list(keep)], r[:, list(keep)]
    a = np.exp(sqrt(delta) * v @ u.T - .5 * delta * (u*u).sum(1))
    p = a @ joint
    q = p.sum(1)
    yw = np.einsum('ni,iw,ij->nwj', a, joint, Y) / p[:, :, None]
    y = ((a * joint.sum(1)) @ Y) / q[:, None]
    ll = np.log(p/q[:, None]/joint.sum(0))
    return p, q, yw-y[:, None, :], ll


def check(prior, z, t, delta, independent):
    # Condition the same hidden field on a fixed early record.
    joint = wlaw * (prior*np.exp(Y @ z - .5*t*(Y*Y).sum(1)))[:, None]
    joint /= joint.sum()
    x, g = np.polynomial.hermite_e.hermegauss(64)
    r = np.array(list(product(x, repeat=2)))
    weights = np.outer(g, g).ravel()/(2*pi)
    p, q, d, ll = posterior(joint, r, delta)
    base = posterior(joint, r[:1], delta, ())[2][0]
    m = (joint.sum(0)[:, None]*base**2).sum()
    assert np.max(np.abs(weights @ p-joint.sum(0))) < 1e-12
    assert np.max(np.abs((weights[:, None]*p).T @ r
                         -sqrt(delta)*joint.T @ Y)) < 1e-12
    a = np.array([.6, -.8])
    lam = .63
    F = np.exp(lam*r @ a)
    Z = (weights*q) @ F
    U = float((weights*q) @ (F*np.log(F/Z)))
    I = float(np.sum((weights[:, None]*p)*ll))
    P = 1 + 8*delta*exp(2*delta)
    C = 4+(2+18*delta)*P
    v = 1+4*delta
    B, J, T, end = 0., 0., 0., 0.
    for e in range(2):
        pm, qm, dm, lm = posterior(joint, r, delta, (1-e,))
        # Future mean shift and the conditional log-density score.
        h = np.eye(2)[e]*1e-5
        dl = (posterior(joint, r+h, delta)[3] -
              posterior(joint, r-h, delta)[3])/2e-5
        assert np.max(np.abs(dl-sqrt(delta)*d[:, :, e])) < 1e-8
        endpoint = np.sum(weights[:, None]*p*d[:, :, e]**2)
        b = np.sum(weights[:, None]*pm*dm[:, :, e]**2)
        j = np.sum(weights[:, None]*p*(ll-lm))
        assert abs(j - (I - np.sum(weights[:, None]*pm*lm))) < 1e-12
        assert -1e-12 < j <= .25*C*delta*endpoint + 1e-11
        assert b <= 2*v*j/delta + 1e-11
        # Conditional entropy of a linear exponential test under the same law.
        u = 1-e
        aq = np.exp(np.outer(sqrt(delta)*r[:, u], Y[:, u])
                    - .5*delta*Y[:, u]**2)
        center = lam*a[e]*sqrt(delta)*Y[:, e]
        ef = ((aq @ (joint.sum(1)*np.exp(center))) / qm
              * np.exp(.5*(lam*a[e])**2 + lam*r[:, u]*a[u]))
        te = (weights*q) @ (F*np.log(F/ef))
        assert -1e-11 <= te <= .5*(lam*a[e])**2*v*Z + 1e-11
        B, J, T, end = B+b, J+j, T+te, end+endpoint
    assert B <= .5*v*C*end+1e-11
    # Measured ratios for these tests only, not a uniform AT theorem.
    k1, k2 = max(1., I/J), max(1., U/T)
    if independent:
        assert k1 <= 1+1e-9 and k2 <= 1+1e-9
    K = np.max((Y*Y).sum(1))
    vv = 1+delta*K
    assert m <= 2*vv*I/delta + 1e-10
    assert m <= .5*k1*vv*C*end + 1e-10
    # GT5. The tilt of the increments is exactly a change of hidden source.
    tmu = weights*q*F/Z
    centered = r-tmu@r
    direct = (centered.T*tmu)@centered
    law = joint.sum(1)*np.exp(sqrt(delta)*lam*Y@a)
    law /= law.sum()
    yc = Y-law@Y
    assert np.max(np.abs(direct-np.eye(2)-delta*((yc.T*law)@yc))) < 1e-11
    # GT6. Add a hidden layer that is retained in the local update.
    tests = np.column_stack((np.exp(ll), F))
    cond = np.exp(sqrt(delta)*r@Y.T-.5*delta*(Y*Y).sum(1))
    A = (cond.T*weights)@tests
    hidden = joint.sum(1)[:,None]*np.array([[.9,.1],[.2,.8],[.5,.5],[.1,.9]])
    def h(x):
        return x*np.log(x)
    avg = hidden.sum(1)@A
    ent = hidden.sum(1)@h(A)-h(avg)
    local = np.zeros_like(ent)
    for e in range(2):
        for sign in (-1, 1):
            mask = Y[:,1-e]*sign>0
            for hidden_weights in hidden[mask].T:
                local += hidden_weights@h(A[mask])-hidden_weights.sum()*h(
                    (hidden_weights@A[mask])/hidden_weights.sum())
    # One ratio for the pair of likelihoods and another for the exponential.
    kw = max(1., (joint.sum(0)@ent[:2])/(joint.sum(0)@local[:2]))
    kf = max(1., ent[-1]/local[-1])
    assert I <= kw*J+1e-10 and U <= kf*T+1e-10
    return I, J


def bridge(rng):
    for delta in (.1, .8, 2., 5.):
        x = rng.normal(size=(100, 4))
        a, b = rng.normal(size=(2, 100, 4))
        a *= 2*sqrt(delta)/np.linalg.norm(a, axis=1, keepdims=True)
        b *= 2*sqrt(delta)/np.linalg.norm(b, axis=1, keepdims=True)
        def den(c):
            return np.exp(-.5*np.sum((x-c)**2, axis=1))
        for u in np.linspace(0, 1, 17):
            c = (1-u)*a+u*b
            B = exp(2*delta)*((1-u)*den(a)+u*den(b))
            assert np.all(den(c) <= B*(1+1e-12))


def repeated():
    # Two copies of one binary latent observed through independent erasures.
    for p in (.25, .03, .001):
        I = (1-p*p)*np.log(2.)
        Jsum = 2*p*(1-p)*np.log(2.)
        assert I > Jsum
        assert abs(I/Jsum-(1+p)/(2*p)) < 1e-10


if __name__ == '__main__':
    rng = np.random.default_rng(6305)
    bridge(rng)
    repeated()
    for delta in (.05, .3, .7, 1.3):
        for _ in range(3):
            z = rng.normal(size=2)*.35
            check(np.ones(4)/4, z, .42, delta, True)
            check(np.array([.485, .015, .015, .485]), z, .42, delta, False)
    print("GT: 24 Gaussian quadratures and source shifts, 48 entropy transfers, 6800 mixture bridges, 3 redundancy checks.")
