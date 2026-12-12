"""Deterministic finite checks for the innovation and local channel formulas."""
from itertools import permutations, product
from math import pi
import numpy as np


def inner_products():
    # The 24 proper signed permutations have the SU(2) adjoint second
    # moment. Construct the average on the 171 real symmetric components.
    d = 18
    a, b = np.triu_indices(d)
    basis = np.zeros((len(a), d, d))
    basis[np.arange(len(a)), a, b] = 1.
    basis += basis.transpose(0, 2, 1)
    basis /= np.linalg.norm(basis, axis=(1, 2))[:, None, None]
    projected = np.zeros_like(basis)
    count = 0
    for perm, signs in product(permutations(range(3)), product((-1., 1.), repeat=3)):
        g = np.eye(3)[list(perm)]*np.array(signs)
        if np.linalg.det(g) > .5:
            r = np.kron(np.eye(6), g)
            projected += r @ basis @ r.T
            count += 1
    assert count == 24
    mat = (projected.reshape(len(a), -1) @ basis.reshape(len(a), -1).T/count)
    assert np.max(abs(mat @ mat-mat)) < 2.e-15
    rank = np.linalg.matrix_rank(mat)
    assert rank == 21
    # In the orthonormal matrix basis, covariance of the centered
    # XX^T components is 2 I, and likewise for YY^T.
    var_h = np.trace(mat @ (2*np.eye(len(a))) @ mat.T @ (2*np.eye(len(a))))/4
    assert abs(var_h-rank) < 1.e-12
    return rank, float(var_h/2)


def interval(lo, hi, n):
    u, p = np.polynomial.legendre.leggauss(n)
    return (lo+hi)/2+u*(hi-lo)/2, p*(hi-lo)/2


def true_noise_score(k, drift, scale):
    # n=exp(x/sqrt(k)), G the unit quaternions. Use the spherical angle
    # z=x_1/|x|, uniform on [-1,1]. Radial Haar is sin(u)^2 du.
    z, dz = interval(-1, 1, 72)
    lhs, rhs, mass = 0., 0., 0.
    for lo, hi in ((0., 4.), (4., 6.), (6., pi*np.sqrt(k))):
        r, dr = interval(lo, hi, 120)
        r = r[:, None]
        u = r/np.sqrt(k)
        y = np.clip((r-4)/2, 0, 1)
        cutoff = 1-y**3*(10-15*y+6*y*y)
        derivative = -15*y*y*(1-y)**2
        price = 2*k*np.sin(u/2)**2
        radial = dr[:, None]*np.sin(u)**2*np.exp(-price)
        weights = radial*dz/2
        score = (np.sqrt(k)*np.sin(u)
                 -2*(1/np.tan(u)-1/u)/np.sqrt(k))*cutoff*z-derivative*z
        norm = np.sqrt(1+drift**2+(scale*r)**2+2*drift*scale*r*z)
        value = np.tanh(norm-drift)
        df = (1-value**2)*scale*(drift+scale*r*z)/norm
        lhs += np.sum(weights*score*value)
        rhs += np.sum(weights*cutoff*df)
        mass += weights.sum()
    assert rhs > 0 and abs(lhs-rhs) < rhs*2.e-12
    return float(lhs/(mass*scale)), float(abs(lhs-rhs)/mass)


def mixed_chi_square():
    rng = np.random.default_rng(6212)
    b = rng.normal(size=(4, 6))*.042
    x = np.array(list(product((-1., 1.), repeat=6)))
    chi = np.exp((x @ b.T) @ (b @ x.T)).mean()-1
    c = b @ b.T
    exact_bound = np.linalg.det(np.eye(4)-c @ c)**(-.5)-1
    assert 0 < chi <= exact_bound <= np.expm1(np.sum(c*c))
    return float(chi), float(exact_bound)


def radial_channel(t):
    # Independent one-vector SU(2) radial integral, covariance v=1.
    # Angular Haar integral gives sinh(t r s)/(t r s).
    r, dr = interval(0., 14., 176)
    weights = np.sqrt(2/pi)*dr*r*r*np.exp(-r*r/2)
    x, y = r[:, None], r[None, :]
    arg = t*x*y
    log_l = -t**2*x*x/2+np.log(np.sinh(arg)/arg)
    log_base = -1.5*np.log1p(t*t)+t*t*y*y/(2*(1+t*t))
    joint_weights = weights[:, None]*weights[None, :]*np.exp(log_l)
    assert abs(joint_weights.sum()-1) < 1.e-12
    information = np.sum(joint_weights*(log_l-log_base))
    conditional = np.sum(weights*np.exp(log_l-y*y/2), axis=1)
    variance = np.sum(weights*(conditional-weights @ conditional)**2)
    return float(information/t**4), float(variance/t**4)


if __name__ == "__main__":
    print("SU(2) six-copy second moment rank and v=1 information constant",
          inner_products())
    print("binary mixture chi² and Gaussian bound", mixed_chi_square())
    for k, scale in ((16, .2), (64, .05), (1024, .001)):
        print("true Haar score per scale and integration-by-parts error",
              k, scale, true_noise_score(k, 12., scale))
    vals = []
    for t in (.2, .1, .05, .025):
        vals.append(radial_channel(t))
        print("one-vector radial information and test variance over t⁴", t, vals[-1])
    err = abs(np.array(vals)-np.array([.5, 3/64]))
    assert np.all(err[1:] < err[:-1]/3) and max(err[-1]) < .001
