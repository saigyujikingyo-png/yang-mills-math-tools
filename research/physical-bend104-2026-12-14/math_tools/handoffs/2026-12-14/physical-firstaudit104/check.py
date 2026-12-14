#!/usr/bin/env python3
"""物理尺度导数的标准库快核。只读脚本中的有理数及可选的 YM 源树。"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, lcm, prod
from pathlib import Path


def covers():
    T = lcm(2, 33, 64)
    spatial = 8, 16, 64
    q = T*prod(spatial)
    assert T == 2112 and q == 17301504
    times = (2, 64, 33, 2)
    weights = ((1, 0, 0, -1), (F(1, 2), F(1, 2), -1, 0))
    counts = []
    for direction, d in enumerate(times):
        h0, h3 = T//d, 16 if direction == 3 else 0
        assert T//gcd(T, h0) == d
        assert (d*h3) % 64 == (32 if direction == 3 else 0)
        counts.append(gcd(T, h0))
        assert counts[-1]*d*prod(spatial) == q
        for k, z in product(range(-2*d, 2*d+1), range(-64, 65)):
            closes = k*h0 % T == 0 and (k*h3+z) % 64 == 0
            via_periods = k % d == 0 and (z+(k//d)*(d*h3 % 64)) % 64 == 0
            assert closes == via_periods
    for w in weights:
        assert sum(w) == sum(a*b for a, b in zip(w, times)) == 0
        assert sum(F(a, m) for a, m in zip(w, counts)) == 0
        # A nontrivial common density and unrelated component log weights.
        bare = [F(k*k+1, 7) for k in (3, 8, 1, 7)]
        logs = [F(9, 4)+m*x for m, x in zip(counts, bare)]
        assert sum(a*y/m for a, y, m in zip(w, logs, counts)) == sum(
            a*x for a, x in zip(w, bare))
    print("four cover multiplicities", *counts)


def dilation():
    # Coordinates (x, y, z, t) with time period (0, 0, b, d).
    for a, c, r, d, b in ((2, 3, 4, 3, 2), (1, 2, 4, 5, 0), (1, 1, 1, 1, 0)):
        def reduce_periods(x, y, z, t, scale):
            k, t = divmod(t, d*scale)
            return x % (scale*a), y % (scale*c), (z-k*b*scale) % (scale*r), t
        n = a*c*r*d
        image = set()
        domain = set()
        for x, y, z, t in product(*(range(2*w) for w in (a, c, r, d))):
            domain.add(reduce_periods(x, y, z, t, 2))
            v = reduce_periods(2*x, 2*y, 2*z, 2*t, 2)
            assert v == tuple(2*k for k in reduce_periods(x, y, z, t, 1))
            image.add(v)
        assert len(domain) == 16*len(image) == 16*n
    assert sum(F(15, 16**k) for k in range(1, 21)) == 1-F(1, 16**20)
    print("dilation by two, shifted index and telescope verified")


def shear():
    # Frequencies in units of 2*pi, with the actual (unshifted) Fourier phase.
    for i, j, k in product(range(-4, 5), repeat=3):
        phi, psi = F(1, 9), F(-2, 11)
        r0 = j-F(k, 2)
        r1 = -j+k-F(k, 2)
        assert r0*i == r1*(-i)
        assert r0+psi-phi/2 == -(r1+(-psi+phi)-phi/2)
    # Explicit non-symmetric kernel. The two false shortcuts are distinguishable.
    S = 1, 0, 3, 2
    W = ((2, 1, 2, 3), (1, 2, 3, 2), (1, 1, 3, 2), (1, 1, 2, 3))
    for sym in (False, True):
        def segment(i, j):
            return W[i][j] + int(sym)*W[j][i]
        den = num = 0
        for i, j in product(range(4), repeat=2):
            assert segment(i, j) == segment(S[i], S[j])
            f = segment(i, j)*segment(j, S[i])
            b = segment(j, i)*segment(i, S[j])
            num += f*b
            den += f*f
        assert F(num, den) == (1 if sym else F(52, 53))
    print("seam phase, reversal loss 52/53 and symmetric saturation verified")


def cone():
    # Common powers of pi and (2*pi)^(-3/2) removed on both sides.
    for h, lam in product((1, 2, 6), (F(1), F(3, 2), F(2))):
        N = h**4
        # Central sphere area 4*pi^3, normal Gaussian (2*pi)^3,
        # group volume 8*pi^2 h / lam^3.
        cen = F(N, 8*h)*lam**3*4/lam**6
        regular = F(N, 2*2*h)*2/lam**3
        assert cen == regular
        assert 2*F(11, 24)*2*lam**2/lam**2 == F(11, 6)
    # z=0 inner integral in the Mellin transform, t=1+(1+r)v.
    # Compute the rational and log coefficients independently.
    for i in range(1, 100):
        r = F(i, 100)
        x = 2+r
        c = r/(1+r)**2
        p = (1-r)/(1+r)
        rat = p*((2+c)*(1-x**-2)/2-(1+2*c)*(1-x**-1))
        assert rat == (1-r)**2/(2*(1+r)**2*(2+r))
        assert p*c == (1-r)*r/(1+r)**3
        assert (rat-F(1, 4))/r-c/x == -1/(4*x)-1/(1+r)**2
    # Bounds r^(3(d-k)+2(k-z)), k+2z < d after strictness.
    for d in range(4, 180):
        for k in range(d):
            for z in range(min(k, (d-k-1)//2)+1):
                assert 3*(d-k)+2*(k-z) >= 2*d+1
    print("zero modes, Mellin coefficients and strict annular powers verified")


def shape_constants():
    # Endpoints from the full NumPy run. This routine only checks the
    # directed arithmetic downstream of the cubature and Hessian estimates.
    a0, a = F("3.743722540158"), F("3.81495902414872")
    b0, b = F("4.60429440316845"), F("4.68715571302272")
    c0, c = F("4.7198169380253"), F("4.80532961989556")
    d0, d = F("4.71694843620975"), F("4.80248480509448")
    star0, star = d0*F(127, 128), d*F(128, 127)
    err = F(1, 125)
    bl, br = star0-a-err, star-a0+err
    jl, jr = c0-(a+b)/2-err, c-(a0+b0)/2+err
    assert F("0.857") < bl < br < F("1.105")
    assert F("0.460") < jl < jr < F("0.640")
    assert min(a0, b0, c0, star0) - 7*F("0.69315")-err/2 > F("-1.12")
    assert max(a, b, c, star) - 6*F("0.69314")+err/2 < F("0.71")
    print("Delta_b", bl, br)
    print("Delta_J", jl, jr)


def width_and_differences():
    # The two permissible numerical widths. The first is unmodified.
    for nu, upto in [(F(1, 32), 3), (F(3, 256), 8)]:
        assert F(1, 256) - nu <= -F(1, 128)
        if F(1, 256)-nu == -F(1, 128):
            assert 128*F(1, 256) < 1
        margin = F(1, 10)-upto*nu
        assert margin == F(1, 160)
        assert F(1, 10)-(upto+1)*nu < 0
        for j in range(1, upto+1):
            assert F(1, 2)-nu-j*nu > margin
            assert 5*(j+1)-100 <= -50
            assert -1000+100*j <= -50
            assert -120+12*j <= -j-2
            assert -1+F(j, 10) <= -F(1, 10)
            for m in range(j+1):
                delta = sum((-1)**(j-i)*comb(j, i)*i**m for i in range(j+1))
                assert delta == (factorial(j) if m == j else 0)
    print("power budgets and differences to orders 3 and 8 verified")


def derivative_signs():
    # Coefficients of H^j d^j/dH^j applied to log(log H - r)
    # in powers of z=(log H-r)^(-1). At degree j all coefficients
    # have the same alternating sign.
    q = [0, 1]
    for j in range(1, 9):
        assert q[1] == (-1)**(j-1)*factorial(j-1)
        assert all((-1)**(j-1)*a > 0 for a in q[1:])
        new = [0]*(j+2)
        for k, a in enumerate(q):
            new[k] -= j*a
            new[k+1] -= k*a
        q = new
    # Compose with H=-log u. Increasing intervals have no absolute error loss.
    p = [1]
    for j in range(1, 9):
        new = [0]*(j+1)
        for k, a in enumerate(p):
            new[k] += (j-1)*a
            new[k+1] += a
        p = new
        assert p[0] == 0 and p[1] == factorial(j-1)
    print("logarithmic and physical derivative signs verified")


def harmonics():
    # Projection off the constant time mode gives m/4 for one half-circle.
    for m in (2, 8, 32, 64):
        x = [int(2*i < m) for i in range(m)]
        assert sum((F(t)-F(sum(x), m))**2 for t in x) == F(m, 4)
    # A single real pair with correlation shuffling gives the same determinant.
    for q in (F(1, 3), F(2, 7)):
        a, b = (1+q*q)/(1-q*q), 2*q/(1-q*q)
        assert a*a-b*b == 1
        assert F(1, a) == (1-q*q)/(1+q*q)
    assert 3*3 == 9 and 3*2*2 == 12
    print("three-colour harmonic and magnetic counts verified")


def source_anchors(root):
    anchors = {
        "FullVolume/Table/Atlas": ("128*grand x*normedWidth x", "lemma priced"),
        "FullVolume/Table/Mirth": ("Pass.priced", "lemma tours", "lemma switchyard"),
        "FullVolume/Table/Aces": ("lemma espy", "lemma income"),
        "FullVolume/Table/Whiz": ("lemma cycle", "lemma instruct"),
        "FullVolume/Gain/Rate": ("lemma termsN", "lemma incomeP", "lemma ticket"),
        "FullVolume/Gain/Motion": ("lemma bootP", "lemma bootD"),
        "FullVolume/Rise/Lemon": ("lemma plenty", "lemma speaks", "lemma columns"),
        "FullVolume/Sym/Prices": ("def Degree", "V.betaEntry"),
        "FullVolume/Sym/Shorn": ("structure Savvy", "V.betaEntry"),
        "FullVolume/C/Ribbon": ("abbrev Roofing", "lemma acquires"),
        "RG/PathActions": ("def principal", "atomSeries R.loop", "metric_zero"),
    }
    for name, names in anchors.items():
        text = (root/(name+".lean")).read_text(encoding="utf-8")
        for anchor in names:
            assert anchor in text, (name, anchor)
    print("optional textual anchors", len(anchors), "(no Lean type checking)")


def main():
    parser = ArgumentParser()
    parser.add_argument("--ym", type=Path, help="十月快照中的 YM 目录")
    args = parser.parse_args()
    for test in (covers, dilation, shear, cone, shape_constants, width_and_differences,
                 derivative_signs, harmonics):
        test()
    if args.ym:
        source_anchors(args.ym)


if __name__ == "__main__":
    main()
