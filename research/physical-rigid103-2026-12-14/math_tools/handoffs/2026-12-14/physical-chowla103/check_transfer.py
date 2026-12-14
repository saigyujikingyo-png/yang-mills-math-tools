"""Optional floating-point regression for TRANSFER.md. Requires NumPy.

This intentionally uses a finite angular grid. Analytic claims rely on the
proof. The main check.py is exact and uses only the standard library.
"""

import numpy as np


def verify(cutoff):
    size = 1024
    modes = (np.fft.fftfreq(size)*size)[:, None, None]

    def inverse(f):
        return (np.fft.ifft(f, axis=0)*size).real

    def fourier(g):
        return np.fft.fft(g, axis=0)/size

    def dot(x, y):
        return float(np.sum(x*y)/size)

    def close(x, y, tol=1e-8):
        assert np.allclose(x, y, atol=tol, rtol=tol), np.max(np.abs(x-y))

    def le(x, y, tol=2e-6):
        assert np.all(x <= y+tol*(1+np.abs(y))), np.max(x-y)

    # Three base points. Matrices use the orthonormal basis, i.e. entries
    # equal kernel values / 3 for the uniform probability measure.
    # Each summand is a nonnegative rank-one weight times a shifted Fejer
    # kernel. The three phase patterns give noncommuting Fourier blocks.
    terms = (
        (1, 0.09, [1, 1, 1], [0, 0, 0]),
        (4, 0.71, [3, 1, 0], [0.03, -0.2, 0.19]),
        (6, 0.62, [1, 4, 0], [-0.45, 0.27, 0.02]),
        (7, 2.71, [0.02, 0.03, 5], [0.16, -0.15, 0.4]),
    )
    ghat = np.zeros((size, 3, 3), dtype=complex)
    for n, mass, v, phase in terms:
        base = np.asarray(v)/np.linalg.norm(v)
        f = base[None, :, None]*np.exp(1j*modes*np.asarray(phase)[None, :, None])
        ghat += mass*np.maximum(1-np.abs(modes)/n, 0)*(f@f.conj().transpose(0, 2, 1))
    g = inverse(ghat)
    assert g.min() > 0 and np.linalg.norm(ghat[0]@ghat[1]-ghat[1]@ghat[0]) > 0.01
    values, basis = np.linalg.eigh(ghat)
    assert values.min() > -1e-12
    high = values > cutoff
    eta = values.max()

    def spectral(coeff):
        return (basis*coeff[:, None, :])@basis.conj().transpose(0, 2, 1)

    defect = values*(values-1)
    low_defect = spectral(defect*(~high))
    low_field = inverse(low_defect)
    high_field = spectral(values*high)
    j = ((np.abs(basis)*(defect*high)[:, None, :])@np.abs(basis).transpose(0, 2, 1)).sum(axis=0)
    delta2 = dot(low_field, low_field)
    p = float(eta*np.sum(defect*high))
    le(dot(g, j), p)
    le(np.abs(inverse(ghat@ghat-ghat-low_defect)), j)
    s_mass = dot(g-g.mean(axis=0), g-g.mean(axis=0))
    sums = np.zeros(9)
    step = 1/8
    sign_changes = 0
    levels = np.array([0.25, 1, 3, 8, 15])
    threshold_sums = np.zeros_like(levels)
    for k in range(-128, 129):
        r = np.exp(k*step)*modes
        q = 1/(1+r*r)
        uhat = q*ghat
        u, w = inverse(uhat), inverse(q*uhat)
        ell = inverse(q*q*low_defect)+j
        sign_changes += int(np.any((ell.max(axis=0)>1e-6) & (ell.min(axis=0)<-1e-6)))
        den = w+np.maximum(ell, 0)
        z = inverse(1j*r*q*q*ghat)
        c = inverse(1j*r*q*q*low_defect)
        for i, level in enumerate(levels):
            z_t = (z-level*c)*(w < level*ell)
            threshold_sums[i] += 6*step*dot(z_t, z_t)
        zh = inverse(1j*r*q*q*high_field)
        a = u*z/den
        t = inverse(1j*r*q*(ghat-high_field))
        ut = inverse(uhat@fourier(t))
        err = ut-z
        close(err, c-zh)
        le(inverse(uhat@uhat), den)
        x = dot(a, z)
        le(2*dot(a, inverse(uhat@fourier(a))), x)
        le(2*x, dot(t, ut)-4*dot(a, err))

        tau = w/den
        b = np.abs(z)/w
        d = 1-tau
        kappa = (ell>0)*tau**2*b**2*(1+2*tau*(1+4*b)/15)/3
        le(kappa, 5/9)
        v = (7*d+d*d)/9
        mixed = dot(kappa*z, c)
        le(dot((8/9-v)*z, z)-mixed, x)
        threshold = dot(np.maximum(v-113/2304, 0)*z, z)
        sums += 6*step*np.array([dot(z, z), x, dot(t, ut), dot(z, ut),
                                 dot(err, err), dot(c, c), mixed, threshold,
                                 dot((0.75*z-2*a), err)])
    ss, xx, prod, corr, ee, cc, mixed, threshold, centered = sums
    close(ss, s_mass)
    close(prod, 1.5*corr)
    le(ee, delta2+p)
    le(cc, delta2)
    le(xx-0.75*ss, centered)
    le(threshold_sums, 3*levels*p+1.5*levels**2*delta2)
    le(threshold, 6*1.526*p+42*delta2)
    le((23/256)*ss, xx-0.75*ss+mixed+threshold)
    le(ss, 1600*(delta2+p))
    assert sign_changes > 0 and bool(high.any()) == (cutoff == 2)
    return ss, delta2, p, sign_changes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that all checks execute.")
    for threshold in (2, 8):
        mass, defect2, high_cost, changes = verify(threshold)
        print(f"PASS  cutoff={threshold}  S={mass:.8f}  delta^2={defect2:.8f}"
              f"  p={high_cost:.8f}  sign-changing scales={changes}/257")
