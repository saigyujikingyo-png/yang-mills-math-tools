"""Local checks for MEAN, SHARP, HEAT. Python 3 and NumPy, no writes."""

from fractions import Fraction as Q
from math import comb, factorial, log, sqrt

import numpy as np


def exact():
    # Integrate r^(2u-1)/(1+r^2)^v after y=r^2/(1+r^2).
    def beta(u, v):
        return Q(factorial(u - 1) * factorial(v - u - 1), 2 * factorial(v - 1))

    assert [beta(1, 4), beta(2, 4), beta(1, 2)] == [Q(1, 6), Q(1, 12), Q(1, 2)]
    # Each identity below is polynomial of degree at most 5 in a, affine in d.
    for j in range(8):
        a = Q(j, 7)
        for d in (Q(0), Q(1, 4), Q(1)):
            psi = a**3 * (1 + 4 * a) / 15
            der = a**2 * (3 + 16 * a) / 15
            h = 2 * (1 - a) * (1 - 2 * a)**2 + (3 + 16 * a) * d
            assert 2 * a * psi + (2*a - 1 + d - a*a) * der == a*a*(a*a - Q(1, 3) + h/15)
            assert 2*psi - a*der == -a**3 * (1 + 8*a) / 15
            if d == 1:
                assert h - 5 == a * (6 + 16*a - 8*a*a)
            if d == Q(1, 4):
                assert h - 2 == 12*(a - Q(1, 4))**2 + 4*a**2*(1 - 2*a)

    # 2*atanh(1/3). A geometric bound controls the whole positive remainder.
    m = 9
    lo = sum(2 * Q(1, 3)**(2*j + 1) / (2*j + 1) for j in range(m))
    hi = lo + 2 * Q(1, 3)**(2*m + 1) / (2*m + 1) * Q(9, 8)
    assert Q(693, 1000) < lo < hi < Q(694, 1000)
    assert 3 * (6*hi - 1 + Q(1, 64)) / (Q(1,16) - Q(1,64)) == 384*hi - 63 < 204
    gap = Q(8, 9) - Q(3, 4) - Q(37, 720)
    assert gap == Q(7, 80)
    for u in (lo, hi):
        integral = (37*4*u + 4*2*u - 3 - Q(37*15, 16)) / 45
        assert 3*integral/gap == (832*u - 201)/7 < 54
    assert 5*hi - 1 + Q(1, 32) < Q(5, 2)
    assert 16 - 5*lo - Q(1, 64) < 13
    assert (Q(8, 9)*(1-Q(1,32))-Q(3,4))/6 == Q(1,54)
    c = Q(20,9) + Q(4,45) + Q(5,6)
    assert 54*(c*174 + Q(104,9)) < 174**2 < 31000
    assert (Q(20,9) + Q(4,45))*3 + Q(8,12) == Q(38,5)
    a, b = 54*Q(38,5)/2, Q(54*104)
    assert a == Q(1026,5) and (a+1)**2 < a*a+b < (425-a-1)**2
    print("exact rational identities and bounds passed")
    print("Chowla constants", 384*log(2)-63, (832*log(2)-201)/7)


def sharp_weight():
    n = 32
    p = [Q(comb(n,k)*(-2)**k, factorial(k)) for k in range(n+1)]
    normalizer = sum(c*(-1)**k for k,c in enumerate(p))
    p = [c/normalizer for c in p]
    p2 = [sum(p[j]*p[k-j] for j in range(max(0,k-n), min(n,k)+1))
          for k in range(2*n+1)]
    q = [1-p2[0]]
    for coeff in p2[1:-1]:
        q.append(-coeff-q[-1])
    assert q[-1] == -p2[-1]
    def weighted(c):
        return sum(v*Q(factorial(j),2**(j+1)) for j,v in enumerate(c))
    lower = 8*weighted(q)-2
    upper = lower + 8*weighted(p2)
    assert Q(89062893510,10**11) < lower < upper < Q(89062893513,10**11)
    print("optimal smoothed overlap, exact rational bracket", float(lower), float(upper))


def close(x, y, tol=3e-9):
    assert np.max(np.abs(x - y)) <= tol * (1 + np.max(np.abs(y))), (x, y)


def le(x, y, tol=3e-9):
    assert np.all(np.asarray(x) <= np.asarray(y) + tol*(1+np.abs(y))), (np.max(x-y),)


def scalar_test():
    # Even k and digits 0,...,4 imply distinct differences and an exact zero.
    basis = [1, 5, 25, 125]
    e = sorted({a-b for a in basis for b in basis if a != b})
    n, k, size = len(e), len(basis), 4096
    d = k*(k-1)
    assert n == d and sum(1 if a % 8 == 1 else -1 for a in basis) == 0
    m = np.fft.fftfreq(size) * size
    c = np.zeros(size)
    c[e] = 1
    c[0] = k
    def inv(z):
        return np.fft.ifft(z*size).real
    g = inv(c)
    close(g.min(), 0)
    for s in [0.002, 0.006, 0.02, 0.1, 0.5, 1., 3.]:
        t = m*s
        q = 1/(1+t*t)
        u, w = inv(c*q), inv(c*q**2)
        b, bp = inv(1j*t*c*q**2), inv(-t*t*c*q**2)
        r = w+d
        close(inv((c*q)**2), r)
        close(w-bp, u)
        le(abs(b), w-u/2)
        i, l = (b*b).mean(), (bp*bp).mean()
        x = (u*b*b/r).mean()
        a = np.fft.fft(u*b/r)/size
        mixed = (abs(a)**2*c*q).sum()
        le(2*mixed, x)
        le(x*x, mixed*(i+l))
        close(x, i-(d*b*b/r).mean()-(b**4/r**2).mean()/3)
        v = (37*d/r + np.maximum(4*d/r-1, 0))/45
        le(8*i/9-(v*b*b).mean(), x)
        # Test the scalar scale derivative identity without numerical differentiation.
        h = 1/(1+w)**2
        close((h*b**2).mean(), ((u-w)*w/(1+w)).mean())
        le((h*b**2).mean(), ((u-w)*u/(1+u)).mean())
    # Estimate the two multipliers by a separate log-scale quadrature.
    logs = np.arange(-21, 19, 0.1)
    t2 = (np.exp(logs)[:,None]*np.array(e))**2
    close((t2/(1+t2)**4).sum()*0.1, n/6)
    close((t2**2/(1+t2)**4).sum()*0.1, n/12)
    print("scalar exact difference set, 7 scales and full multiplier sums passed")


def signed_approximation():
    size = 2048
    x = np.arange(size)*2*np.pi/size
    m = np.fft.fftfreq(size)*size
    fhat = np.isin(abs(m), [1, 3, 4, 7]).astype(float)
    def inv(c):
        return np.fft.ifft(size*c).real
    def fw(v):
        return np.fft.fft(v)/size
    def mean(v):
        return np.mean(v)
    def proj(v):
        return inv(fhat*fw(v))
    u = (1-np.cos(x)+0.4*np.cos(3*x))**2
    assert fw(u)[1].real < 0
    b = u - inv(fhat)
    sigma2 = mean(b*b)
    h1 = abs(2*proj(b)-b+2*proj(abs(b)))
    h = h1 + 3*sigma2
    le(mean(h1*h1), 9*sigma2)
    le(inv(fw(u)**2+2*fw(u)*fw(abs(b)))-u, h)
    for s in [0.01, .2, .5, 1.5]:
        q = 1/(1+(s*m)**2)
        us = inv(q*fw(u))
        r = inv(q*q*fw(u+h))
        z = inv(1j*m*s*q*q*fw(u))
        a = us*z/r
        xval = mean(a*z)
        le(2*mean(a*inv(q*fhat*fw(a))), xval)
        t = inv(fhat*fw(z)/q)
        e = proj(z)-z
        close(mean(t*e), 0)
        le(2*xval, mean(t*z)-4*mean(a*e))
    print("nonnegative input with a negative Fourier coefficient passed")


def negative_controls():
    # Replacing the circle by a finite group leaves an actual projection.
    for order in (2, 3, 17):
        delta = np.array([order]+[0]*(order-1))
        circular = [sum(int(delta[x])*int(delta[(j-x)%order]) for x in range(order))
                    for j in range(order)]
        assert circular == (order*delta).tolist()
        assert sum(int(z-1)**2 for z in delta) == order*(order-1)
    # A Fejer kernel has mean one, positive variance and a nonzero defect.
    for n in (4, 10):
        coeff = [Q(n-m,n) for m in range(1, n)]
        assert 2*sum(c*c for c in coeff) > 0
        assert 2*sum((c*c-c)**2 for c in coeff) > 0
    print("finite-group and Fejer negative controls passed")


def kernel_test(cut):
    # Counting measure on three points, probability on the added circle.
    # A sum of two phase-shifted Fejer kernels has noncommuting base blocks.
    size = 1024
    m = (np.fft.fftfreq(size)*size)[:,None,None]
    def inv(a):
        return np.fft.ifft(a*size, axis=0).real
    def fw(a):
        return np.fft.fft(a, axis=0)/size
    def total(a):
        return np.sum(a)/size
    def sq(a):
        return total(a*a)
    def dot(a,b):
        return total(a*b)
    ghat = np.zeros((size, 3, 3), dtype=complex)
    for n, mass, vec, phase in [(3, 2.1, [1,1,2], [0,.2,.55]),
                                (5, 3.2, [1,2,1], [0,-.32,.95])]:
        v = np.array(vec)/sqrt(6)
        v = v[None,:,None] * np.exp(1j*m*np.array(phase)[None,:,None])
        ghat += np.maximum(1-abs(m)/(n+1), 0)*mass*(v@v.conj().transpose(0,2,1))
    g = inv(ghat)
    le(0, g)
    assert abs(ghat.imag).max() > 0.1
    eig, basis = np.linalg.eigh(ghat)
    le(0, eig)
    eta = eig.max()
    lo, hi = eig <= cut, eig > cut
    def spectral(values):
        return (basis*values[:,None,:])@basis.conj().transpose(0,2,1)
    pl = spectral(lo.astype(float))
    dlhat = spectral(eig*(eig-1)*lo)
    j = ((abs(basis)*(eig*(eig-1)*hi)[:,None,:])@abs(basis).transpose(0,2,1)).sum(axis=0)
    p = eta * (eig*(eig-1)*hi).sum()
    delta = np.sqrt(sq(inv(dlhat)))
    shs = sq(g-g.mean(axis=0))
    le((g.mean(axis=0)*j).sum(), p)
    h = abs(inv(dlhat)) + j
    hhat = fw(h)
    le(abs(inv(ghat@ghat-ghat)), h)
    assert hi.any() == (cut < eta)
    assert shs < 31000*(p+delta**2)
    scale_sums = np.zeros(8)
    for log_s in np.arange(-16., 16., .15):
        s = np.exp(log_s)
        t = m*s
        q = 1/(1+t*t)
        u, w, l = inv(q*ghat), inv(q**2*ghat), inv(q**2*hhat)
        z, c = inv(1j*t*q**2*ghat), inv(1j*t*q**2*hhat)
        r = w+l
        a = u*z/r
        x = dot(a,z)
        t_hat = pl@(1j*t*q*ghat)
        t_field = inv(t_hat)
        e = inv((q*ghat)@t_hat)-z
        le(inv(q**2*(ghat@ghat)), r)
        le(2*dot(a,inv((q*ghat)@fw(a))), x)
        le(2*x, dot(t_field,z)+dot(t_field-4*a,e))
        le(8/9*total(w*z*z/r)-8/15*total(abs(z*c)), x)
        scale_sums += .15*np.array([sq(z),sq(u-w),sq(c),sq(e),sq(t_field),x,
                                    total(l*z*z/r),total(np.maximum(l/r-1/32,0)*z*z)])
    i, ll, cc, ee, tt, xx, pp, ph = scale_sums
    close(i, shs/6, 2e-7)
    close(ll, shs/12, 2e-7)
    le(cc, delta**2/6, 2e-7)
    le(ee, (p+delta**2)/6, 2e-7)
    le(tt, shs/2, 2e-7)
    le(2*xx, shs/4+(8+sqrt(3))*sqrt(shs*(delta**2+p))/6)
    le(8/9*(i-pp)-4/45*sqrt(shs)*delta, xx)
    a0, b0 = log(32)-1+1/32, 16-log(32)-1/64
    le(pp-i/32, ph)
    le(ph, a0*sqrt(shs)*delta+b0*delta**2+a0*p/2)
    print(f"matrix cutoff {cut:g}  S={shs:.8f}  delta^2={delta**2:.8f}  p={p:.8f} passed")


if __name__ == "__main__":
    exact()
    sharp_weight()
    scalar_test()
    signed_approximation()
    negative_controls()
    for cutoff in [2.2, 8]:
        kernel_test(cutoff)
