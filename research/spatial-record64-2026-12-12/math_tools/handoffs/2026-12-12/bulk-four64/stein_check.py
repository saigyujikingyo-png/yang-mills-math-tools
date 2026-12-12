"""Verify the two integrations by parts with a nonzero nonlinear drift.

An independent angle with its cosine density is included in the interpolation.
The two real coordinates are a finite test for the algebra, not a gauge law.
"""
import numpy as np


def verify():
    beta, kappa = 36., 33.
    d = np.array([[1.65, -.35], [-.35, 1.23]])
    k = np.linalg.inv(d)
    external = np.array([.27, -.18])
    l = np.array([[.6, -.4], [.4, .8], [.25, -.9]])
    cubic = np.array([.41, .52, -.68])
    quartic = np.array([.49, .51, .82])
    # j is the additive logarithm of a volume element.
    jj = np.array([[-.054, -.037], [-.037, -.12]])
    nodes, weights = np.polynomial.legendre.leggauss(144)
    nodes = 2.1*nodes
    coords = np.stack(np.meshgrid(nodes, nodes), axis=-1).reshape(-1, 2)
    xx = coords @ l.T
    price = (.5*np.sum((coords @ d)*coords, axis=1)+coords @ external
             +np.sum(xx**3*cubic/6+xx**4*quartic/24, axis=1))
    volume = .5*np.sum((coords @ jj)*coords, axis=1)
    den = np.outer(weights, weights).reshape(-1)*np.exp(volume-beta*price)
    den /= np.sum(den)
    u = den @ coords
    x = coords-u
    cov = (x.T*den) @ x
    g = ((xx**2*cubic*.5+xx**3*quartic/6) @ l+external-coords @ jj/beta)
    r = g @ k
    centered = r-den @ r
    covr = (centered.T*den) @ centered
    correction = (l.T*(den @ (xx*cubic+xx**2*quartic*.5))) @ l-jj/beta
    lhs = beta*cov
    first = k-beta*((centered.T*den) @ x)
    second = k-k @ correction @ k+beta*covr
    err = max(np.max(abs(lhs-first)), np.max(abs(lhs-second)))
    wrong = np.max(abs(lhs-(k-k @ correction @ k-beta*covr)))
    assert err < 1.e-12 and wrong > 1.e-3, (err, wrong)
    third = np.einsum("n,ni,nj,nk->ijk", den, x, x, x)
    by_parts = -np.einsum("n,ni,nj,nk->ijk", den, centered, x, x)
    assert np.max(abs(third-by_parts)) < 1.e-12
    print("interior Stein identity and wrong-sign error", err, wrong)

    v = np.array([1.33, 1.41])
    angle = np.cos(nodes)
    noise = weights*np.exp(kappa*(angle-1))
    noise /= np.sum(noise)
    raw, axial = coords @ v, x @ v
    direct = ((den @ np.exp(1j*raw))*(noise @ np.exp(1j*nodes))).imag-np.sin(u @ v)
    tk, tw = np.polynomial.legendre.leggauss(22)
    exact, no_drift, ftheorem = 0., 0., 0.
    r1 = centered @ v
    r2 = np.sin(nodes)-nodes
    for s, w in zip((1+tk)/2, tw/2):
        a = den*np.exp(1j*(u @ v+s*axial))
        z = noise*np.exp(1j*s*nodes)
        sine = (a.sum()*z.sum()).imag
        gaussian = -s*(v @ k @ v/beta+1/kappa)*sine
        correction = ((a @ r1)*z.sum()+a.sum()*(z @ r2)).real
        original = ((a @ axial)*z.sum()+a.sum()*(z @ nodes)).real
        exact += w*(gaussian-correction)
        no_drift += w*gaussian
        ftheorem += w*original
    err = max(abs(direct-exact), abs(direct-ftheorem))
    assert err < 1.e-12 and abs(direct-no_drift) > 1.e-4
    print("interpolation error and missing-drift error", err, abs(direct-no_drift))


if __name__ == "__main__":
    verify()
