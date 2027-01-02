"""ETD52. Integer verification of ST8, sparse spectral grid for MC4.
The floating diagnostics are not interval certificates. Python 3.10+.
"""
from fractions import Fraction as Q
from math import ceil, exp, log, log1p, pi
from random import Random
from bisect import bisect_right


def thin():
    beta = Q(2299188, 1000000)
    term = partial = Q(1)
    for k in range(1, 25):
        term *= beta / k
        partial += term
    assert partial + term * beta / 25 / (1-beta/26) < 10
    num, den = 101**3 - 20**3, 101**3 + 20**3
    assert 99 * den < 101 * num < 101 * den
    for L, t, digits in [(6, 6, 5), (8, 8, 24), (4, 288, 121), (6, 288, 416)]:
        u = (L**3) * t
        assert 2000 * 10**digits * pow(num, u-1) < pow(den, u-1)
        print(f"ST8 | L={L} t={t} u={u} thin residual < 10^-{digits}")


def windows(volume, s0, levels, cap):
    """Exact window spacings. levels=M. cap=K. The caller checks the anchor and K."""
    if any(type(a) is not int or a < 1 for a in (volume, s0, levels, cap)):
        raise ValueError("positive integers required")
    if s0 < 4 or s0 % 2:
        raise ValueError("s0 must be even and >=4")
    for i in range(1, levels+1):
        s = s0 << i
        w = Q(volume, s**3)
        h = max(Q(1), w / (1+levels-i)**2)
        m = ceil(16 * cap * w / h)
        yield s, w, h, m


def scores(row, count):
    """count(E) must include multiplicities and vacuum, with its argument in lattice units."""
    s, w, h, m = row
    best = 0.0
    last = 0
    for k in range(m+1):
        x = k*h
        n = count(x/s)
        if type(n) is not int or n < max(1, last):
            raise ValueError("invalid cumulative count")
        last = n
        best = max(best, log(n)-float(x))
    return best/float(w), (float(h)+log(m+2))/float(w)


def variation(xs):
    return sum(max(y-x, 0.) for x,y in zip(xs,xs[1:]))


def test():
    rng = Random(52)
    ncases, nwindows = 0, 0
    for M in range(1, 8):
        n, K = 4 << M, 24
        assert 1 + 1 + log(16*K + 3) < K/2
        rows = list(windows(n**3, 4, M, K))
        assert len(rows)==M
        for j in range(5):
            e = sorted([Q(0)] + [Q(1,n)]*(j*n) +
                       [Q(rng.randint(1, 5*n), n) for _ in range(140)])
            F = lambda s: log(sum(exp(-float(s*x)) for x in e))
            q = [F(4)/(n/4)**3]
            g, eta = [0.], [q[0]]
            assert q[0] <= K
            for i,row in enumerate(rows, start=1):
                s,w,h,m = row
                assert m <= 1 + 16*K*(1+M-i)**2
                assert 16*K*w <= h*m
                assert F(s//2) <= float(m*h/2)
                score, error = scores(row, lambda x: bisect_right(e,x))
                nwindows += m+1
                q.append(F(s)/float(w))
                g.append(score)
                eta.append(error)
                assert 0 <= g[-1] <= K/2
                assert -1e-12 <= q[-1]-g[-1] <= error+1e-12 <= K/2
            assert abs(variation(g)-variation(q)) <= 2*sum(eta)+1e-12
            ncases += 1
    print(f"MC4 | {ncases} finite spectra, {nwindows} thresholds incl. repeated roots")

    # A fixed physical first excitation does not bound the last window.
    # One vacuum and exp(20) copies at 1/n produce a failed last cap.
    row = rows[-1]
    assert scores(row, lambda E: 1 + (485165195 if E >= Q(1,n) else 0))[0] > K/2
    # No multiplicity, same first gap.
    assert scores(row, lambda E: 1 + int(E >= Q(1,n)))[0] <= K/2
    print("MC4 | multiplicity regression separates same-gap spectra")
    c = pi**2 / 15
    assert abs((2-1/8)*c-pi**2/8)<1e-13
    for s in (8, 12, 32):
        V = 10**9
        E = 3*c*V/s**4
        assert abs(4*c*V/s**3/(4*(c/27)**.25*V**.25*E**.75)-1)<1e-13
    print("MC1/2 | normalization and Legendre coefficients")


if __name__ == "__main__":
    thin()
    test()
