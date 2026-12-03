"""One-wall bridge, local flip selectors, and Gaussian wall scores.  No outputs on disk."""

from math import ceil, exp, lgamma, log2, pi, sqrt
import numpy as np


def bridge():
    rng = np.random.default_rng(120435)
    err, slack, ratio = [], [], []
    for sample in range(100):
        n = 5+sample % 6
        l, u = 8+2*(sample % 4), 1+sample % 3
        a = rng.random((n, n))
        a = (a+a.T+a[::-1, ::-1]+a[::-1, ::-1].T)/(4*n)
        eig, w = np.linalg.eigh(a)
        eig -= eig[-1]
        phi = abs(w[:, -1])
        def k(t):
            return (w*np.exp(t*eig)) @ w.T
        near, far, half = k(u), k(l-u), k(l)
        d, short = np.diag(k(2*l)), np.diag(k(2*l-2*u))
        z = d.sum()
        px = d/z
        cond_y = half**2 / d[:, None]
        joint = half**2 / z
        psi = np.sqrt(short)
        a_x = near @ psi
        q = near*psi/a_x[:, None]
        chi = a_x**2/d-1
        cs = px @ chi
        cv = short.sum()/z-1
        assert cs >= -2e-13 and cv >= cs-2e-13
        ratio.append(cs/cv)
        for h, expected in [(psi, cs), (phi, cv)]:
            prob = near*h/(near @ h)[:, None]
            lr = (near @ h)[:, None, None]*far[None, :, :] / (
                h[None, :, None]*half[:, None, :])
            obs = np.einsum("xy,xz,xzy->x", cond_y, prob, (lr-1)**2)
            err.append(abs(px @ obs-expected))
            if h is psi:
                err.append(np.max(abs(obs-chi)))

        f = rng.normal(size=(3, n, n))
        b = near*f
        m = (b @ far)/half
        dxy = (m**2).sum(axis=0)
        d_x = np.sum(dxy*cond_y, axis=1)
        den = d_x @ px
        m_x = np.sum(m*cond_y, axis=2)
        res = d_x-(m_x**2).sum(axis=0)
        mu = (f*q).sum(axis=2)
        var = (((f-mu[:, :, None])**2)*q).sum(axis=(0, 2))
        slack.extend((var*chi-res).tolist())
        v2 = (abs(m**2 - m[:, ::-1, ::-1]**2)*joint).sum()/(2*den)
        s = (m**2*cond_y).sum(axis=2)
        v1 = (abs(s-s[:, ::-1])*px).sum()/(2*den)
        r = (res @ px)/den
        assert -2e-12 <= v2-v1 <= 2*sqrt(max(0, r))+2e-12
        # Remove the empty arm kernel before projecting the far coordinate.
        amp = (b @ far)/sqrt(z)
        ground = (b @ phi)/sqrt(z)
        remainder = amp - ground[:, :, None]*phi
        tau = np.sum(remainder**2)/den
        qtr = b @ k(l/2-u)
        grams = np.swapaxes(qtr, 1, 2) @ qtr
        moment = np.linalg.norm(grams, axis=(1, 2)).sum()/sqrt(z)
        assert abs(tau + np.sum(ground**2)/den-1) < 2e-12
        assert tau*den <= moment*sqrt(max(0, 1-1/z))+2e-12
        assert v2-v1 <= 2*sqrt(tau)+2e-12
        # The best invariant nonnegative row direction uses both translates.
        pair0 = abs(amp)
        pair1 = abs(amp[:, ::-1, ::-1])
        g00, g11 = np.sum(pair0**2, axis=-1), np.sum(pair1**2, axis=-1)
        g01 = np.sum(pair0*pair1, axis=-1)
        e2 = (g00+g11-np.hypot(g00-g11, 2*g01))/4
        opt = e2.sum()/den
        assert opt <= min(tau, r) + 2e-12
        assert v2-v1 <= 2*sqrt(max(0, opt))+2e-12
        # Ordinary one-wall probe, with a signed cross term.
        cross = (amp*amp[:, ::-1, ::-1]).sum(axis=-1)
        loss = np.sum(g00+g11-np.hypot(g00-g11, 2*cross))/(4*den)
        det = np.sqrt(np.maximum(g00*g11-cross**2, 0)).sum()/den
        assert opt <= loss + 2e-12 and loss <= min(tau, r) + 2e-12
        assert v2-v1 <= det + 2e-12 and det <= 2*sqrt(max(0, loss*(1-loss)))+2e-12
        # The centered angular kernel bound uses no division by the short kernel.
        b0 = b-mu[:, :, None]*near
        ortho_sq = short[None, :]-k(2*l-u)**2/d[:, None]
        side = (np.sqrt(np.sum(b0*b0, axis=0))*np.sqrt(np.maximum(ortho_sq, 0))).sum(axis=1)**2
        slack.extend((side/d-res).tolist())
    assert max(err) < 2e-12 and min(slack) > -2e-12
    print(f"100 positive bridges  chi error={max(err):.3g}  min slack={min(slack):.3g}")
    print(f"optimal/vacuum cost range  {min(ratio):.8f}  {max(ratio):.8f}")


def tensor(factors):
    ans = np.ones((1, 1))
    for f in factors:
        ans = np.kron(ans, f)
    return ans


def selector():
    # Four spatial sites, one hidden bit each, local single and pair flip layers.
    m, period, a = 4, 8, 0.25
    kappa, lam = 0.8, 0.05
    flip = np.array([[0., 1.], [1., 0.]])
    eye = np.eye(2)
    had = tensor([np.array([[1., 1.], [1., -1.]])/sqrt(2)]*m)
    nu = 1-2*((np.arange(2**m)[:, None] >> np.arange(m-1, -1, -1)) & 1)
    ep = kappa * (1-nu*np.roll(nu, 1, axis=1)).sum(axis=1)
    energy = ep + lam*(1-nu).sum(axis=1)
    def sem(spectrum, length):
        return (had*np.exp(-length*spectrum)) @ had.T
    step = 0.5*(eye+flip) + 0.5*np.exp(-2*a*lam)*(eye-flip)
    ratio = (flip @ step)/step
    hd = sem(ep, a/2)
    kernel = sem(energy, a)
    assert np.max(abs(hd @ tensor([step]*m) @ hd-kernel)) < 3e-15
    errors = []
    for x in range(m):
        for y in range(x+1, m):
            mat = [step]*m
            mat[x], mat[y] = step*(1+ratio)/2, step*(1-ratio)/2
            mark = (nu[:, x] == 1) & (nu[:, y] == -1)
            ins = hd @ tensor(mat) @ hd
            ref = (had*(mark*np.exp(-a*energy))) @ had.T
            errors.append(np.max(abs(ins-ref)))
            rest = sem(energy, period-a)
            diag = np.diag(ins @ rest)/np.diag(sem(energy, period))
            want = mark @ np.exp(-period*energy)/np.exp(-period*energy).sum()
            errors.append(np.max(abs(diag-want)))
    assert max(errors) < 3e-14 and (step*(1-ratio)).min() < 0

    # For a single field and a translated copy, integrate the two Gaussian
    # conditional squares exactly after conditioning on the hidden walls.
    rho = 0.61
    half = sem(energy, period/2)
    joint = half**2/np.sum(half**2)
    def coeff(x):
        return np.stack([((had*((nu[:, x] == s)*np.exp(-period*energy/2))) @ had.T)/half
                         for s in (-1, 1)], axis=0)
    c, d = coeff(0), coeff(1)
    vx, vy, cv = (c*c).sum(0), (d*d).sum(0), rho*(c*d).sum(0)
    scale = np.sqrt((vx+vy)**2-4*cv**2)
    cor = np.clip((vx-vy)/scale, -1, 1)
    v2 = (joint * scale*(np.sqrt(1-cor**2)+cor*np.arcsin(cor))).sum()/pi
    ideal = 2/pi*sqrt(1-rho*rho)
    diff_prob = (nu[:, 0] != nu[:, 1]) @ np.exp(-period*energy) / np.exp(-period*energy).sum()
    assert abs((joint*vx).sum()-1) < 2e-13
    assert abs((joint*((c-d)**2).sum(0)).sum()-2*diff_prob) < 2e-13
    assert abs(v2-ideal) <= sqrt(2*diff_prob)+1e-12
    print(f"local selector  kernel and wall error={max(errors):.3g}  maximum pulse={ratio.max():.7g}")
    print(f"two walls  computed={v2:.10f}  aligned={ideal:.10f}  mismatch={diff_prob:.3g}")


def gaussian_walls():
    rho = 0.61
    t = sqrt(1-rho*rho)
    for count in (1, 2, 8, 32, 128, 512, 2048):
        v1 = t*2*exp(lgamma((count+1)/2)-lgamma(count/2))/(count*sqrt(pi))
        print(f"K={count:4d}  averaged Gaussian single wall={v1:.9f}  two walls={2*t/pi:.9f}")
        assert v1 <= t/sqrt(count)+1e-12
    # Real nearest-neighbor massive lattice scalar. Each row uses a fixed
    # spatial box and the same bare transfer at both time lengths.
    for p in (8, 12, 16, 24, 32):
        mass, a, u = 1.0, 0.5, 1.0
        size = round(p/a)
        count = 2**ceil(2*log2(p))
        v = (2/a*np.sin(np.pi*np.arange(size)/size))**2
        e = 2/a*np.arcsinh(a/2*np.sqrt(mass**2+v[:, None, None]+v[None, :, None]+v[None, None, :]))
        log_cost = count*np.sum(np.log1p(-np.exp(-p*e))-np.log1p(-np.exp(-(p-2*u)*e)))
        print(f"P={p:2d}  K={count:4d}  visible log trace ratio={log_cost:.9g}")
        assert log_cost > 0


if __name__ == "__main__":
    bridge()
    selector()
    gaussian_walls()
