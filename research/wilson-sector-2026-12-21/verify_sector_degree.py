"""Local SD algebra on a synthetic smooth, coupled eight-label family.

Checks the simultaneous two-end normalization, the reflected labels,
the volume inequality and the log-sum Hessian.  This is not a Wilson
simulation or a test of the Agmon asymptotic.
"""
from itertools import product

import numpy as np


S = np.array(list(product((-1., 1.), repeat=3)))
COEF = np.array([1., .85, 1.2])
A = np.array([[0., .08, .02], [.08, 0., -.04], [.02, -.04, 0.]])


def quantities(t, h):
    x = S*np.cos(t)
    dx = -S*np.sin(t)
    f = x@COEF+.5*np.sum(x*(x@A), axis=1)
    df = (COEF+x@A)*dx
    ddf = dx[:, :, None]*A*dx[:, None, :]
    ddf -= np.eye(3)*((COEF+x@A)*x)[:, :, None]
    q = np.exp(2*(f-f.max())/h)
    p = q/q.sum()
    grad = p@df
    score = 2*(df-grad)/h
    fisher = score.T@(p[:, None]*score)
    db = S.T@(p[:, None]*score)
    hessian = np.einsum("k,kij->ij", p, ddf)+.5*h*fisher
    return p, p@S, grad, db, fisher, hessian


def main():
    rng = np.random.default_rng(41021)
    err = np.zeros(4)
    for _ in range(192):
        h = rng.uniform(.05, .30)
        t = np.pi/2 + h*rng.uniform(-1.4, 1.4, 3)
        p, b, grad, db, fisher, hessian = quantities(t, h)
        fdr = np.empty((3, 8))
        fdg = np.empty((3, 3))
        fdb = np.empty((3, 3))
        eps = 2e-5*h
        for k, u in enumerate(np.eye(3)):
            a = quantities(t+eps*u, h)
            c = quantities(t-eps*u, h)
            fdr[k] = (a[0]-c[0])/(2*eps)
            fdb[k] = (a[1]-c[1])/(2*eps)
            fdg[k] = (a[2]-c[2])/(2*eps)
            flip = quantities(t+u*(np.pi-2*t[k]), h)
            err[0] = max(err[0], abs(flip[1]-b*(1-2*u)).max())
        err[1] = max(err[1], h*abs(fdb.T-db).max())
        err[2] = max(err[2], h*abs(fdg.T-hessian).max())
        err[3] = max(err[3], h**2*abs((fdr/p)@fdr.T-fisher).max())
        assert abs(np.linalg.det(db)) <= np.sqrt(np.linalg.det(fisher))*(1+1e-11)
        assert np.linalg.eigvalsh(hessian+3*np.eye(3)-.5*h*fisher).min() > .1
    assert err.max() < 2e-7, err
    print("coupled labels, 192 trials, scaled errors:", *err)
    # For f_s = sum_i s_i cos(t_i), one-dimensional information equals
    # (2 sin(t)/h)^2 sech^2(2 cos(t)/h). Product gives all principal minors.
    grid = (np.arange(32768)+.5)*np.pi/32768
    for h in (.125, .0625, .03125, .015625):
        root = 2*np.sin(grid)/h/np.cosh(2*np.cos(grid)/h)
        length = np.pi*np.mean(root)
        norm = h*np.pi*np.mean(root**2)
        print("h, product length^3, h^3 times determinant integral:", h, length**3, norm**3)
        assert abs(length-np.pi) < 1e-6 and abs(norm-4) < .01


if __name__ == "__main__":
    main()
