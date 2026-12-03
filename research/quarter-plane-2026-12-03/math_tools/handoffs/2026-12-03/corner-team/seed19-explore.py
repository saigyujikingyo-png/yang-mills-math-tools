"""Offline checks for the three normal bands. Python 3 with NumPy, no files."""
from fractions import Fraction as F
from math import asinh, atan, exp, expm1, log, pi, sqrt, tanh
import numpy as np


def energy(s):
    return 2*asinh(sqrt(s)/2)


def budget(c, z, w):
    k = 1+c
    q = (1+z/(4*sqrt(k)))/(1+sqrt(k*(1-z/8)/(1+z/4)))
    return 1/k+(1-1/k)*(q+w*sqrt(z/k))


def exact_thresholds():
    """Upper bounds use rational endpoints, log series and atan(d) <= d."""
    def ln_upper(x):
        j = 0
        while x >= 2:
            x /= 2
            j += 1
        def core(t):
            z = (t-1)/(t+1)
            n = 16
            return 2*(sum(z**k/k for k in range(1, 2*n, 2))
                      +z**(2*n+1)/((2*n+1)*(1-z*z)))
        return j*core(F(2))+core(x)
    def atan_bounds(z):
        a = sum((-1)**j*z**(2*j+1)/(2*j+1) for j in range(10))
        return a, a+z**21/21
    pi_lo = 16*atan_bounds(F(1, 5))[0]-4*atan_bounds(F(1, 239))[1]
    b_lo, b_hi = F(44721359, 10**8), F(44721360, 10**8)
    root = F(14142136, 10**7)
    assert 5*b_lo*b_lo < 1 < 5*b_hi*b_hi and root*root > 2
    assert F(17320509, 10**7)**2 > 3
    for x, y in [(F(513, 10**5), F(4, 5)), (F(1668, 10**5), F(9, 10))]:
        d = root*x
        g = d*(ln_upper(1+1/(d*d))+2)/pi_lo
        bound = 1/(3*b_lo)+4*b_hi*x/3+F(7, 3)*(1-b_lo)*(F(17320509, 10**7)*d+g)
        assert bound < y
        print("rational upper", float(x), format(float(bound), ".12g"))


def scalar_checks():
    count = 0
    worst = 0.
    for c in (.01, 1, 4, 10, 100):
        k = 1+c
        for w in (0, 1, 3, 20, 10000):
            for z in (1e-12, 1e-6, .1, 1):
                for A in z*np.geomspace(1e-7, 1, 51):
                    b, d = energy(A*(1-A/8)), energy(A/k)
                    # Sum e^{-d|n|} e^{-b(|n|-w)_+} by geometric series.
                    num = 1+2*(exp(-d)*expm1(-w*d)/expm1(-d)
                               +exp(-w*d)/expm1(d+b))
                    val = 1/k+(1-1/k)*tanh(d/2)*num
                    mid = 1/k+(1-1/k)*tanh(d/2)*(1/tanh((d+b)/2)+2*w)
                    assert val <= mid+1e-10 and mid <= budget(c, z, w)+1e-10
                    assert min(1., budget(c, z, w)) <= (1/sqrt(5)+(1-1/sqrt(5))*min(1., (w+1)*sqrt(z))+1e-12) or c != 4
                    worst = max(worst, val/budget(c, z, w))
                    count += 1
    print("band sums", count, "largest ratio", format(worst, ".12g"))
    # With tan(tau/2) = tanh(E/2) tan(theta), theta uniform.
    x = np.tan((np.arange(32768)+.5)*pi/(2*32768))
    err = 0.
    for s in np.geomspace(1e-14, 1, 51):
        t2 = x*x*s/(4+s)
        u = 4*t2/(1+t2)
        err = max(err, abs(np.mean(s/(s+u))-(2+s)/(4+s)))
    assert err < 1e-12
    print("Poisson moment max error", format(err, ".3g"))
    for x in (1e-2, 1e-3, 1e-4, 1e-6):
        print("pair loss", x, "upper", format(pair_upper(x), ".12g"))
    for eta in (.75, .8, .9, 1.):
        lo, hi = 0., 1.
        for _ in range(60):
            mid = (lo+hi)/2
            if pair_upper(mid) < eta:
                lo = mid
            else:
                hi = mid
        print("mean hit", eta, "min loss", format(lo, ".10g"))


def pair_upper(x):
    d = sqrt(2)*x
    G = d/pi*log(1+1/d**2)+2/pi*atan(d) if x else 0.
    return (sqrt(5)/3+4/(3*sqrt(5))*min(.5, x)
            +7/3*(1-1/sqrt(5))*min(1, sqrt(3)*d+G))


def lifting():
    """Intertwining test on finitely many input lags of a unilateral shift."""
    rng = np.random.default_rng(1903)
    n, r, steps = 44, 4, 12
    V = np.eye(n, k=-1)
    p = np.array([0., .11, .54, .91])
    P = np.diag(p)
    D = np.diag(np.sqrt(1-p*p))
    Q = rng.normal(size=(r, 1))*p[:, None]**np.arange(n)
    Q *= .83/np.linalg.norm(Q, 2)
    rows = [Q]
    err, top = 0., 0.
    for j in range(steps):
        Y = np.vstack(rows)
        vals, U = np.linalg.eigh(np.eye(n)-Y.T@Y)
        assert vals.min() > -1e-10
        defect = (U*np.sqrt(np.maximum(vals, 0.)))@U.T
        target = D@Q if j == 0 else rows[-1]
        # A right-hand vector g must have its shift inside the section.
        L = target[:, :-1]@np.linalg.pinv((defect@V)[:, :-1])
        assert np.linalg.norm(L, 2) <= 1+1e-10
        new = L@defect
        err = max(err, np.max(np.abs((new@V-target)[:, :-1])))
        rows.append(new)
        top = max(top, np.linalg.norm(np.vstack(rows), 2))
    assert err < 1e-10 and top < 1+1e-10
    print("lifting", steps, "defect", format(err, ".3g"), "norm", format(top, ".9g"))


def countercheck():
    """Normal y model with transverse mass delta, log-spaced p_y."""
    for n in (8, 16, 32, 64, 128, 256):
        delta = exp(-n)
        # p = delta*sinh(u); evenness cancels in the quotient.
        L = np.arcsinh(pi/delta)
        u = L*(np.arange(65536)+.5)/65536
        p = delta*np.sinh(u)
        E = 2*np.arcsinh(np.hypot(delta, 2*np.sin(p/2))/2)
        weights = delta*np.cosh(u)/(2*np.sinh(E))
        wave = np.exp(-n*E)
        hit = np.sum(weights*wave)**2/(np.sum(weights)*np.sum(weights*wave**2))
        print("single normal", n, format(hit, ".10f"))
    assert hit > .97


if __name__ == "__main__":
    exact_thresholds()
    scalar_checks()
    lifting()
    countercheck()
