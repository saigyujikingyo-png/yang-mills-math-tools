"""Single-link analytic and archived Wilson controls, no output files."""
from pathlib import Path
import hashlib
from fractions import Fraction as Q
from math import pi
import numpy as np
from scipy.special import iv, roots_chebyu, roots_legendre


def dn(beta, r, t, order):
    """D_beta exp(r t), t is the cosine on S^3."""
    assert np.min(r) > 0
    prev, curr, ans = 0., 1., 0.
    for j in range(order+1):
        d = j/beta + iv(j+2, beta)/iv(j+1, beta)
        ans = ans + d * 2*(j+1) * (iv(j+1, r)/r) * curr
        prev, curr = curr, 2*t*curr-prev
    return ans


def local(n, order):
    # z=h+beta*a. b is the opposite staple. Azimuths give uniform [-1,1].
    t, wt = roots_chebyu(n)
    s, ws = roots_legendre(n)
    wt = wt*2/pi
    ws = ws/2
    worst, diag = 0., 0.
    for beta in (0.75, 2.299188, 4.0):
        for r in (.3*beta, beta, 3.7*beta, 5*beta):
            y = dn(beta, r, t, order)
            for corr in (-1., -.6, 0., .3, 1.):
                bu = (corr*t[:, None] +
                      np.sqrt((1-corr**2)*(1-t[:, None]**2))*s[None, :])
                fac = wt[:, None] * ws[None, :] * np.exp(beta*bu)
                rhs = np.exp(r * t[:, None])
                norm = np.sum(fac*rhs)
                error = np.sum(fac*(y[:, None]-bu*rhs))/norm
                worst = max(worst, abs(error))
                if r == beta:
                    diag = max(diag, np.max(abs(y-t*np.exp(beta*t))))
    return worst, diag


def circle():
    # Exact cosine checks of the forward spectral component, no floating FFT.
    checks = 0
    for length in (4, 6, 8, 10, 12):
        for j in range(10):
            u = Q(j, 10)
            for k in range(-10, 11):
                z = Q(k, 10)
                den = 1-2*u*z+u*u
                off = 2*((z-u)-u**(length-1)*(1-u*z))/den
                floor = 2*(1+u**(length-1))/(1+u)
                residual = 2*(1-u)*(1-u**length)*(1+z)/((1+u)*den)
                assert off + floor == residual
                gap = floor - (1+u**(length-2))
                assert 0 <= (1-z)*residual <= 2*Q(length, length-2)*gap
                checks += 1
    return checks


def mul(a, b):
    v, w = a[..., 1:], b[..., 1:]
    t = a[..., 0]*b[..., 0] - np.sum(v*w, axis=-1)
    s = a[..., :1]*w + b[..., :1]*v + np.cross(v, w)
    return np.concatenate((t[..., None], s), axis=-1)


def observe(field, beta, order=48):
    axis = (0, 3, 2, 1)
    star = np.array([1.,-1.,-1.,-1.])
    u = field[..., 3, :]
    paths = []
    for i in (0, 1, 2):
        a = field[..., i, :]
        az = np.roll(a, -1, axis=axis[3])
        lo = mul(mul(a*star, u), az)
        hi = mul(mul(a, np.roll(u, -1, axis=axis[i])), az*star)
        paths += [np.roll(lo, 1, axis=axis[i]), hi]
    h = beta*sum(paths[:-2])
    def side(path):
        p = np.sum(u*path, axis=-1)
        z = h + beta*path
        r = np.linalg.norm(z, axis=-1)
        proj = np.sum(u*z, axis=-1)
        return p, np.exp(-proj)*dn(beta, r, proj/r, order)-p
    p0, a0 = side(paths[-2])
    p1, a1 = side(paths[-1])
    assert np.max(abs(p0-np.roll(p1, 1, axis=2))) < 1.e-13
    delta = p1-p0
    f = (p1-np.roll(p1, -2, axis=2))/2
    row = np.mean(f.sum(axis=3)**2)/field.shape[3]
    cross = lambda a, b, k: np.mean(a*np.roll(b, k, axis=3))
    diag = np.mean(delta**2 + a0*a1)
    off = [cross(delta,delta,k)+cross(a0,a1,k) for k in (2,4,6)]
    return np.array([row, np.mean(delta**2), np.mean(a0*a1), diag, *off])


def archive():
    path = Path(__file__).resolve().parents[4]/"scalar"/"mixed_paired_cover_probe_data"
    if not (path/"chain0_draw16.f32").is_file():
        print("Optional archived fields absent, analytic checks completed.")
        return
    digest = hashlib.sha256()
    rows, diff = [], 0.
    for i in range(8):
        pair = []
        for j in (16, 48):
            data = (path/f"chain{i}_draw{j}.f32").read_bytes()
            digest.update(data)
            q = np.frombuffer(data, dtype="<f4").reshape(6,12,12,12,4,4).astype(float)
            q /= np.linalg.norm(q, axis=-1, keepdims=True)
            row = observe(q, 2.299188)
            if i == 0:
                diff = max(diff, np.max(abs(row-observe(q, 2.299188, 60))))
            pair.append(row)
        rows.append(np.mean(pair, axis=0))
    assert digest.hexdigest() == "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
    assert diff < 1e-10
    print("x sum, one-step variance, reflected term, diagonal, residuals x=2,4,6")
    print("mean",np.asarray(rows).mean(axis=0))
    print("chain se",np.asarray(rows).std(axis=0,ddof=1)/np.sqrt(len(rows)))
    print("48 versus 60 on first chain",diff)


if __name__ == "__main__":
    for n in (48, 72):
        err, plane = local(n, 85)
        print("S3 quadrature",n,err,"plane wave",plane)
        assert err < 1e-9 and plane < 1e-10
    print("rational frequency checks",circle())
    archive()
