"""Finite heat time on SU(2) faces. Exact-model quadratures, no Markov samples."""
import math
import numpy as np
from scipy.special import eval_gegenbauer, ive, roots_legendre
from scipy.integrate import quad


def check(x, y, eps=3e-10):
    np.testing.assert_allclose(x, y, atol=eps, rtol=eps)


def grid(n):
    theta = np.arange(1, n+1)*np.pi/(n+1)
    d = np.arange(1, n+1)
    chi = np.sin(theta[:, None]*d) / np.sin(theta[:, None])
    deriv = np.zeros_like(chi)
    deriv[:, 1:] = 2*eval_gegenbauer(d[None, 1:]-2, 2, np.cos(theta)[:, None])
    return np.cos(theta), 2*np.sin(theta)**2/(n+1), chi, deriv, d


def wilson(n, nt, neutral=False, beta=30., length=8, k=3, h=9):
    """2D SU(2), two antipodal holonomies. Keep both center-projected arms."""
    x, wh, chi, dc, d = grid(n)
    area = wh[:, None]*wh
    ev = (ive(d, beta)/ive(1, beta))**length
    if neutral:
        ev[d % 2 == 0] = 0.
    s, l = [(chi * ev**j) @ chi.T for j in (k, h)]
    assert min(s.min(), l.min()) > 0
    z0, zm, z1 = [(ev**j).sum() for j in (2*k, k+h, 2*h)]
    law = np.stack((s*s/z0, l*l/z1, s*l/zm))
    check((law*area).sum((1,2)), np.ones(3))
    coeff = chi.T @ (law*area) @ chi
    lam = (d*d-1)[:, None] + (d*d-1)
    target = -2*math.log(zm/math.sqrt(z0*z1))
    # KL and affinity losses at time s, their negative derivatives, and Haar return.
    def read(t):
        co = coeff*np.exp(-t*lam)
        a = chi @ co @ chi.T
        assert a.min() > 0
        p, q, r = a
        f = np.sqrt(p*q)
        aff = (f*area).sum()
        kl = (r*(2*np.log(r)-np.log(p)-np.log(q))*area).sum()
        grad = np.stack(((dc @ co @ chi.T)/a * np.sqrt(1-x*x)[:, None],
                         (chi @ co @ dc.T)/a * np.sqrt(1-x*x)[None, :]), axis=1)
        gp, gq, gr = grad
        xi = (area*r*((gp-gr)**2+(gq-gr)**2).sum(axis=0)).sum()
        slope = (area*f*((gp-gq)**2).sum(axis=0)).sum()/(4*aff)
        # Since P_t F_0=A_0 r_t, the survival probability is A_0 r_t/F_t.
        survive = np.exp(-target/2)*r/f
        assert survive.min() > 0 and survive.max() < 1+1e-10
        check((f*survive*area).sum(), np.exp(-target/2))
        return np.array([kl, -np.log(aff), xi, slope, (area*survive).sum()])
    T = math.log(64*2)/6
    g, w = roots_legendre(nt)
    scores = np.array([read((u+1)*T/2)[2:4] for u in g])
    integral = w @ scores*(T/2)
    start, end = read(0), read(T)
    check(start[:2], np.array([target,target/2]))
    check(integral, start[:2]-end[:2], 1e-9)
    theta = math.sqrt(math.expm1(5/64))
    assert end[0] <= theta*target+1e-10 and end[1] <= theta*target/2+1e-10
    assert integral[0] <= target+1e-9 <= integral[0]/(1-theta)+2e-9
    # At twice the horizon, the Haar comparison is by pointwise constants.
    u = read(2*T)[4]
    a = math.exp(-target/2)
    assert (59/64)*u <= a <= math.exp(5/64)*u
    assert (59/64)*(1-u) <= 1-a <= 25/24*math.exp(5/64)*(1-u)
    return np.array([target, integral[0], end[0], integral[1], end[4]])


def saturation(beta, n_short=2, n_long=6):
    """The same positive rank-two transfer, with two different circle lengths."""
    rates = np.array([2.,4.,6.])
    z = 2*ive(1,beta*rates)/(beta*rates)
    overlap = z[1]/math.sqrt(z[0]*z[2])
    gram = np.array([[1., overlap],[overlap, 1.]])
    def mix(n):
        v = np.linalg.matrix_power(gram,n-1)
        w = np.array([v[0,0],2*v[0,1]*overlap,v[1,1]])/np.trace(v @ gram)
        check(w.sum(), 1)
        return w/z
    params = np.array([mix(n_short),mix(n_long)])
    root = math.sqrt(beta)
    def values(r):
        angle = r/root
        s = 2*beta*math.sin(angle/2)**2
        terms = params*np.exp(-(rates-2)*s)
        mass = terms.sum(axis=1)
        slopes = (terms @ rates)/mass
        w = 2/math.pi*math.sin(angle)**2/root
        return (w*.5*math.exp(-2*s)*(math.sqrt(mass[0])-math.sqrt(mass[1]))**2,
                w*(beta*math.sin(angle))**2*(slopes[0]-slopes[1])**2)
    loss, force = [quad(lambda y: values(y)[j], 0, np.pi*root,
                        points=[.5,1,2,3,4], epsabs=1e-15)[0] for j in range(2)]
    cap = 1/z[-1]
    assert -math.log1p(-loss) <= min(cap,5*cap**(1/3))*force/24
    return -math.log1p(-loss), root*force, -math.log1p(-loss)/(root*force)


def fixed_staples():
    """Verify pure-field constants including the nearly flat case."""
    def f(r):
        return r+math.log(2*ive(1,r)/r) if r else 0.
    worst = [0.,0.]
    for r in (0.,.001,.25,2.,6.,100.):
        mean = ive(2,r)/ive(1,r) if r else 0.
        for s in (0.,.001,.75,4.,15.,100.):
            for cosine in (-1.,-.1,.5,1.):
                dist = r*r+s*s-2*r*s*cosine
                if dist == 0.:
                    continue
                mid = .5*math.sqrt(r*r+s*s+2*r*s*cosine)
                aff = (f(r)+f(s))/2-f(mid)
                kl = f(s)-f(r)-mean*(s*cosine-r)
                ratios = [32*aff/dist,8*kl/dist]
                assert min(ratios) > -1e-9 and max(ratios) < 1+1e-6
                worst = np.maximum(worst,ratios)
    check(worst,np.ones(2),1e-6)
    return worst


def moment_bound(d, alpha):
    u = .75/math.sqrt(d)
    t = math.log(64*d)/6
    n = np.arange(2,40,dtype=float)
    var = (n*n*np.exp(-2*t*(n*n-1))).sum()
    side = 1 if alpha*(alpha-1)*(alpha-2) >= 0 else -1
    z = 1+side*u
    b = 1-side*var/u
    prob = var/(u*u+var)
    # Quadratic majorant with a double contact at b.
    slope = alpha*b**(alpha-1)
    second = (z**alpha-b**alpha-slope*(z-b))/(z-b)**2
    xx = np.linspace(1-u,1+u,601)
    assert (b**alpha+slope*(xx-b)+second*(xx-b)**2-xx**alpha).min() >= -2e-10
    bound = prob*z**alpha+(1-prob)*b**alpha
    x, w, chi, _, degree = grid(80)
    density = chi @ (degree*np.exp(-t*(degree**2-1)))
    check(w @ density,1)
    check(w @ (density-1)**2,var)
    assert w @ density**alpha <= bound+1e-10
    return bound**d


if __name__ == "__main__":
    np.set_printoptions(precision=12)
    print("fixed staples: maximal normalized affinity and KL costs", fixed_staples())
    for neutral in (False,True):
        a,b = wilson(36,48,neutral),wilson(52,80,neutral)
        check(a,b,2e-9)
        print("2D neutral" if neutral else "2D full", b, "grid change",abs(a-b).max())
    data = []
    for beta in (4,16,64,256,1024,4096):
        data.append(saturation(beta))
        print("beta, -log A, sqrt(beta)*W, ratio:",beta,*(f"{u:.10g}" for u in data[-1]))
    check(np.array(data[-1])/data[-2],np.ones(3),.002)
    assert min(data[-1]) > 0
    for d in (1,2,128,4*24**3+2):
        moments = [moment_bound(d,r) for r in (-2., 1.5, 3.)]
        print("block",d,"moment caps",*(f"{b:.9g}" for b in moments))
