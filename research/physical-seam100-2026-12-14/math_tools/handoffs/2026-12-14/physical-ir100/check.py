"""Offline checks for physical-ir100. Run python3 -B check.py in this directory."""
from fractions import Fraction as R
from itertools import product
from four import check as check_four
from math import exp, log, log1p, sqrt, pi, cos, fsum
from cmath import exp as cexp

q = 16


def extrapolation():
    weights = {}
    # Pi_{n+1}-Pi_n, holding one of four axes aside for the second difference
    for left in range(4):
        for steps in product((0, 1), repeat=3):
            cells = [s + int(i >= left) for i, s in enumerate(steps)]
            key = tuple(cells.count(i) for i in range(3))
            a = sum(steps)
            weights[key] = weights.get(key, 0) - (-1) ** a * q ** (3-a)
    target = {(2, 0, 1): 256, (1, 1, 1): 480, (0, 2, 1): 737, (0, 0, 3): 1,
              (3, 0, 0): -4096, (2, 1, 0): -3328, (1, 2, 0): -3632,
              (0, 3, 0): -3855, (1, 0, 2): -16, (0, 1, 2): -47}
    assert weights == target
    positive = R(sum(max(0, v) for v in weights.values()), (q - 1) ** 3)
    assert positive == R(1474, 3375)
    assert 1 / (19 * positive) == R(3375, 28006)
    cells = {tuple(k + int(i == j) for i, k in enumerate(key))
             for key in weights for j in range(3)}
    assert len(cells) == 15
    f = R(q+1, q*q-q-1)
    den = 1 - f * (6 - sum(R(1, q**i) for i in (1, 2, 3)))
    slope = f * sum(R(1, q**i) for i in (1, 2, 3)) / den
    assert slope == R(4641, 565793) < R(1, 120)
    ratios = [R(q-1, q**(i + 1)*(q*q-q-1))/den * R(3375, weights[2-i, i, 1])
              for i in range(3)]
    assert max(ratios) == R(50625, 565793) < R(1, 10)
    assert 1 + R(6*q*q, 120) <= 14 and R(6*q*q, 10) <= 154
    assert 14**32 < 16**31
    norm = R(q+1, q-1)
    assert 4*(norm**3/q + R(6, q-1)*norm**2) <= 16

    def tent(L, x):
        return max(R(0), min(R(L*(x-1), L-1), R(L*L-x, L-1)))

    tests = 0
    for base in (16, 32):
        for L in range(base, 257):
            for x in (1, base, base*base, L, L*L):
                assert tent(L, x) >= R(base-1, base)*tent(base, x)
                tests += 1
    print("exact discrete: 15 shapes, 10 coefficients, critical", 1/(19*positive),
          "slope", slope, "tent pairs", tests)


def parity():
    # A finite identity for every subset mass, tested before numerical quadrature.
    values = [R(2, 5), R(1, 8), R(2, 7), R(3, 19), R(5, 11), R(1, 13), R(2, 17)]
    even, odd = R(0), R(0)
    for sel in product((0, 1), repeat=len(values)):
        term = R(1)
        for x, use in zip(values, sel):
            if use:
                term *= x
        if sum(sel) % 2:
            odd += term
        else:
            even += term
    plus, minus = R(1), R(1)
    for v in values:
        plus *= 1+v
        minus *= 1-v
    assert even == (plus+minus)/2 and odd == (plus-minus)/2
    masses = [2**(2**j) for j in range(7)]
    sums = [(sum(row), sum(x*y for x,y in zip(row,masses)))
            for row in product((0,1),repeat=len(masses))]
    for j in range(len(masses)):
        assert sum((-1)**l * s**j for l,s in sums) == 0
    assert sum((-1)**l*s**7 for l,s in sums) != 0
    print("exact parity: 128 subsets, 7 signed moments, even occupation projection")


def twisted_geometry():
    # Spatial boost w=(u,0,0), a lower triangular shear with determinant one.
    # Add k times spatial column 1 to the time column. Check mixed and purely
    # spatial fluxes, the magnetic character and the momentum cone exactly.
    count = 0
    for flux in product((R(-1,2),R(0),R(1,2)), repeat=6):
        alpha, m = flux[:3], flux[3:]
        for u in (R(1,2), R(-2,3), R(4,9)):
            slope = (R(0),m[2],-m[1])
            for k in (-2, 1):
                for i in range(3):
                    assert alpha[i]+k*slope[i]-(u+k)*slope[i] == alpha[i]-u*slope[i]
                count += 1
    lengths = (R(3,2),R(7,5),R(4,3))
    a = lengths[0]*lengths[1]*lengths[2]
    g2 = R(9,16)
    checked = 0
    for e in product(range(-1,2), repeat=3):
        for m in product((R(-1,2),R(0),R(1,2)),repeat=3):
            p = [e[(i+1)%3]*m[(i+2)%3]-e[(i+2)%3]*m[(i+1)%3] for i in range(3)]
            energy = sum(lengths[i]**2*(g2*e[i]**2 + m[i]**2/g2) for i in range(3))/a
            assert 4*sum((p[i]/lengths[i])**2 for i in range(3)) <= energy**2
            checked += 1
    print("exact flux: basis changes", count, "momentum tests", checked)


def gaussian_check():
    # Directly sum (3) and (4) after removing the common oscillator contribution.
    # Separability at w=(u,0,0) keeps each computation to three 1D sums.
    def test(t, A, g, u, xi, zeta, cut=14):
        V = A[0]*A[1]*A[2]
        integ, dual = g**(-3)*sqrt(V/t**3), 1.
        modes = list(range(-cut,cut+1))
        for i in range(3):
            # Organize by electric index i.  Its magnetic partner j is bijective.
            j, twist = ((0, 0.),(2, u),(1,-u))[i]
            x, y = [], []
            for l in modes:
                m = l+zeta[j]
                coeff = exp(-pi*t/V*(A[j]*m/g)**2)
                shift = xi[i] - twist*m
                x.append(coeff*fsum(exp(-pi*V/t*((k+shift)/(g*A[i]))**2) for k in modes))
                y.append(coeff*fsum(exp(-pi*t/V*(g*A[i]*k)**2)*cos(2*pi*k*shift) for k in modes))
            integ *= fsum(x)
            dual *= fsum(y)
        assert min(integ,dual) > 0
        return abs(integ-dual)/max(integ,dual)
    worst = 0.
    for t, g, u in product((1.12,1.5), (.78,1.18), (0.,.5,2/3)):
        for row in product((0.,.5), repeat=6):
            worst = max(worst,test(t,(1.35,.95,1.25),g,u,row[:3],row[3:]))
    assert worst < 2e-10, worst
    print(f"float Poisson: 768 background/shear tests, max relative error {worst:.3g}")


def theta(u):
    return 1.+2*fsum(exp(-pi*u*k*k) for k in range(1,16))


def integrate(fn, start, end, n):
    step = (end-start)/n
    return step/3 * fsum((1 if i in (0,n) else 2 if i%2 == 0 else 4)*fn(start+step*i)
                         for i in range(n+1))


def casimir(A):
    # 3D Epstein sum, splitting the heat integral at 1 and using Poisson below.
    V = A[0]*A[1]*A[2]
    def small(x):
        if not x:
            return 1.
        return theta(1/(x*A[0])**2)*theta(1/(x*A[1])**2)*theta(1/(x*A[2])**2)
    def large(x):
        return x*(theta(x*A[0]**2)*theta(x*A[1]**2)*theta(x*A[2]**2)-1)
    return 2*integrate(small,0,1,512)-V/2+V*integrate(large,1,48,12288)


def modular():
    def osc(t,x,u,cut):
        A = (x,.95,1.25)
        F = -2*fsum(log(abs(1.-cexp(-2*pi*t*sqrt((i/x)**2+(j/.95)**2+(k/1.25)**2)
                                      + 2j*pi*i*u)))
                    for i,j,k in product(range(-cut,cut+1),repeat=3) if i or j or k)
        return .5*log(x*.95*1.25) - 1.5*log(t) + t*casimir(A) + F
    # Z_{1/2}(t;x,...) = Z_{1/2}(x/2;2t,...) and ordinary axis exchange.
    errs = [abs(osc(1.10,1.35,0.,13)-osc(1.35,1.10,0.,13)),
            abs(osc(1.10,1.35,.5,22)-osc(1.35/2,2.2,.5,22))]
    assert max(errs) < 1e-8, errs
    print("float reciprocal cycles: errors", *(f"{e:.3g}" for e in errs))


def uv():
    def W(y):
        return (1+y)**1.5*(1+log1p(y))
    def weight(y,n):
        if n>y+4:
            return 0.
        w = W(n)-W(n-1)
        return w*theta(w**(2/9))**18*exp(-exp(4*(n-y)))
    ratios = [fsum(weight(y,n) for n in range(1,y+5))/W(y) for y in (8,64,512,4096)]
    assert abs(ratios[-1]-1) < .002
    print("float D=3 tower / W at y=8,64,512,4096:", *(f"{r:.7f}" for r in ratios))


if __name__ == "__main__":
    extrapolation()
    check_four()
    parity()
    twisted_geometry()
    gaussian_check()
    modular()
    uv()
