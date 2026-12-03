"""Offline checks for seed17-explore.md. Requires Python 3 and mpmath."""

from fractions import Fraction
from math import ceil

import mpmath as mp


def c0(z):
    return 2 * mp.besseli(1, z) / z if z else mp.mpf(1)


def c0_second(z):
    if not z:
        return mp.mpf(1) / 4
    return c0(z) * (1 - 3 * mp.besseli(2, z) / (z * mp.besseli(1, z)))


def ratios(z, n):
    """I_{j+1}(z) / I_j(z) for 1 <= j <= n, via a backward recurrence."""
    assert z > 0
    out = [mp.mpf(0)] * (n + 1)
    r = mp.mpf(0)
    for j in range(n + ceil(float(z)) + mp.mp.dps + 20, 0, -1):
        r = z / (2 * (j + 1) + z * r)
        if j <= n:
            out[j] = r
    assert abs(out[1] - mp.besseli(2, z) / mp.besseli(1, z)) < 100 * mp.eps
    return out


def characters(z, n):
    """Coefficients of exp(z p)/c0(z) in the SU(2) character basis."""
    rs = ratios(z, n)
    prod = mp.mpf(1)
    co = [prod]
    for j in range(1, n + 1):
        prod *= rs[j]
        co.append((j + 1) * prod)
    return co


def opposite_mix(beta, extra):
    # H=(4-3/beta)v. The electric staple is v or -v with weights 2/3, 1/3.
    mp.mp.dps = 50 + ceil(2.3 * beta) + extra
    n = 48 + 12 * beta + extra
    b = mp.mpf(beta)
    z = 4 * b - 3
    w = mp.mpf(2) / 3
    r = 1 - w
    norm = w**2 * c0(z + 2*b) + 2*w*r * c0(z) + r**2 * c0(z - 2*b)
    adj = w**2 * c0_second(z + 2*b) - 2*w*r * c0_second(z)
    adj += r**2 * c0_second(z - 2*b)
    assert 0 < adj < norm
    ds = ratios(b, n+1)
    plus, minus = characters(z+b, n), characters(z-b, n)
    scale = c0(z+b)
    tilt = r * c0(z-b) / scale
    a = [(-1)**j * (j/b + ds[j+1]) * (w*plus[j] + tilt*minus[j])
         for j in range(n+1)]
    # SU(2) product chi_i chi_j = sum_{h=0}^{min(i,j)} chi_{i+j-2h}.
    partial = characters(z, 2*n)
    for j in range(2, 2*n+1):
        partial[j] += partial[j-2]

    def row(i):
        def entry(j):
            s = partial[i+j]
            if i-j >= 2:
                s -= partial[i-j-2]
            return a[j] * s
        return a[i] * (2 * mp.fsum(entry(j) for j in range(i)) + entry(i))

    q = scale**2 * c0(z) * mp.fsum(row(i) for i in range(n+1))
    assert q > adj
    return (q-adj)/norm, adj/norm


def virtual_moment(beta):
    # Contract one edge of K_beta against the positive zonal kernel K_{5 beta-3}.
    mp.mp.dps = 65
    b = mp.mpf(beta)
    a = 5*b-3
    n = 60 + 9*beta
    cb, ca = characters(b, n), characters(a, n)
    ds = ratios(b, n+1)
    factor = c0(b) * c0(a) / c0(a+b)
    mu = [factor * cb[j] * ca[j] for j in range(n+1)]
    assert abs(mp.fsum(mu)-1) < mp.mpf("1e-40")
    spectral = mp.fsum(q * (j*(j+2))**2 for j, q in enumerate(mu))
    virt = mp.fsum(q * (j/b + ds[j+1] - 1)**2 for j, q in enumerate(mu))

    def integrand(t):
        p = mp.cos(t)
        q = 3*b*p - b**2 * (1-p**2)
        qp = 3*b + 2*b**2*p
        qpp = 2*b**2
        value = q**2 + 3*p*qp - (1-p**2)*(qpp + 2*b*qp)
        return mp.sin(t)**2 * mp.exp((a+b)*(p-1)) * value

    direct = mp.quad(integrand, [0, mp.pi/4, mp.pi/2, mp.pi])
    direct *= (2/mp.pi) * mp.exp(a+b) / c0(a+b)
    err = abs(direct/spectral - 1)
    assert err < mp.mpf("1e-36")
    assert spectral <= 87*b**2 and 0 <= virt*b**2 <= 24
    return spectral/b**2, virt*b**2, err


def thermal_pairs():
    for period in (4, 6, 16, 64):
        for x in (Fraction(1, 101), Fraction(1, 2), Fraction(999, 1000)):
            c = lambda j: x**j + x**(period-j)
            w = c(-1)-c(1)
            assert w == (1/x-x) * (1-x**period)
            assert 0 < x*w <= Fraction(period, period-2) * (c(0)-c(2))
            assert c(-2)-c(2) == (x + 1/x)*w


def main():
    thermal_pairs()
    print("Local conditional kernels and a separate positive one-edge contraction")
    print("beta  log(loss)/b   exp(-4b)*loss    adj/D   cutoff error    "
          "E[ell^2]/b^2  b^2*C0*   integral error")
    for beta in (2, 4, 8, 16, 32):
        lo, _ = opposite_mix(beta, 0)
        hi, adj = opposite_mix(beta, 17)
        err = abs(lo/hi - 1)
        assert err < mp.mpf("1e-24"), (beta, err)
        sec, virt, qerr = virtual_moment(beta)
        print(f"{beta:4d}  {float(mp.log(hi)/beta):11.7f}  "
              f"{float(hi*mp.exp(-4*beta)):14.7g}  {float(adj):7.5f}   "
              f"{float(err):10.2g}    {float(sec):11.7f}  "
              f"{float(virt):8.5f}    {float(qerr):11.2g}")


if __name__ == "__main__":
    main()
