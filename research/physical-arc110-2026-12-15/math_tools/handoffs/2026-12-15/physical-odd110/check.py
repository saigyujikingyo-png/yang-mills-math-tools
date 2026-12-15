"""Finite exact checks for the two-band obstruction. No external dependencies."""
from fractions import Fraction as F
from math import comb, isqrt


def multiply(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x * y
    return c


def convolution_check():
    runs = 0
    for L, J in [(16, 2), (32, 3), (96, 4), (144, 5), (256, 6)]:
        # Coefficients of the kernel, before normalizing its integral.
        coeff = [1]
        expected = 1
        for h in range(1, J+1):
            n = 2**h
            factor = multiply([1]*n, [1]*n)
            for _ in range(L//(J*n)):
                coeff = multiply(coeff, factor)
                expected *= n*n
        assert sum(coeff) == expected
        assert coeff == coeff[::-1] and min(coeff) >= 0
        degree = (len(coeff)-1)//2
        assert degree <= L and coeff[degree]*(2*L+1) >= expected
        runs += 1

    # T_h(2z-1) in the power basis, and the binomial cutoff.
    prev, cur = [1], [-1, 2]
    for h in range(1, 90):
        assert sum(abs(c) for c in cur) <= 7**h
        assert sum(cur) == 1 and cur[0] == (-1)**h
        nxt = multiply([-2, 4], cur)
        for i, v in enumerate(prev):
            nxt[i] -= v
        prev, cur = cur, nxt
        runs += 1
    for L in range(4, 97):
        poly = [0]*(L+1)
        for k in range(isqrt(L)+1):
            for h in range(k+1):
                poly[L-k+h] += comb(L,k)*comb(k,h)*(-1)**h
        assert sum(abs(c) for c in poly) <= 3**L
        assert all(x == 0 for x in poly[:L-isqrt(L)])
        assert 2*(L-isqrt(L)) >= L
        for z in [F(0), F(1, 4), F(3, 4), F(1)]:
            p = sum(c*z**j for j, c in enumerate(poly))
            q = sum(comb(L,k)*z**(L-k)*(1-z)**k for k in range(isqrt(L)+1))
            assert p == q and 0 <= p <= 1
            runs += 1
    return runs


def recurrence_check():
    runs = 0
    for k in range(1, 6):
        # Two Taylor centers and up to three additional, possibly repeated nodes.
        terms = [(F(1), k+1), (F(7, 8), k+1), (F(2,3), 1),
                 (F(1,2), 1), (F(1,2), 1)]
        poly = [1]
        for base, mult in terms:
            for _ in range(mult):
                poly = multiply(poly, [1, -base])
        degree = len(poly)-1
        assert sum(abs(c) for c in poly) <= 2**degree
        for base, mult in terms:
            for d in range(mult):
                a = [F(n**d)*base**n for n in range(2*degree+3)]
                for n in range(degree, len(a)):
                    assert sum(c*a[n-i] for i,c in enumerate(poly)) == 0
                    runs += 1
        inverse = [F(1)]
        for n in range(1, 4*degree):
            inverse.append(-sum(poly[i]*inverse[n-i]
                                for i in range(1, min(n,degree)+1)))
            assert 0 <= inverse[-1] <= comb(n+degree-1, degree-1)
            runs += 1
    return runs


def scale_check():
    runs = 0
    # Remaining margins in the narrow window.
    assert (1-F(5,6))/2-F(1,100) > F(1,20) > F(1,25)
    assert F(1,25) > F(1,30) > F(1,1000)
    assert F(1,3) < F(1,2) < F(2,3)
    assert F(9,10) > F(5,6)
    assert F(5,6)*(1-F(3,8)) > F(1,2)
    assert F(7,8) > F(4,5)
    assert F(1,1)/(1-F(3,8)) == F(8,5)
    assert (1-F(1,4))/(1-F(3,8)) == F(6,5)
    for y in [1, 2]:
        for z in [1, 2]:
            assert F(1,2)*y*z == F(1,2)*1*y*z
            for t, x in [(F(1,2), F(1)), (F(1), F(1,2))]:
                volume = t*x*y*z
                for axis in (x, y, z):
                    t *= axis
                assert t == volume == F(y*z,2)
                runs += 1
    for p in range(1, 101):
        kappa = F(p, 100)
        assert kappa*(1-3*kappa/8) > 0
        if kappa >= F(95,100):
            assert (1-kappa/4)/(1-3*kappa/8) > F(11,10)
        for j in [16, 31, 69, 137, 257]:
            r = kappa*j
            m = -(-(j-r/4)//1)
            assert 0 <= r+4*(m-j) < 4
            for l in range(int(r/8)+1):
                n = m-l
                log2_q, log2_B = r+4*(n-j), kappa*n
                assert log2_q >= -5*log2_B/6
                assert log2_q >= -4*l
                assert n >= j-3*r/8
                assert r+2*log2_q >= r-8*l
                runs += 1
    for r in range(8, 256):
        h_max = r//8
        for h in range(h_max+1):
            s = sum(r-8*l for l in range(h_max+1-h, h_max+1))
            assert s >= 4*h*(h-1)
            runs += 1
    return runs


def contrast_check():
    runs = 0
    # Energy log 2, or two distinct energies log 2 and log 4.
    for k in range(1, 82):
        h = 2**k
        def deficit(extra):
            a, b, c = (1+h*(F(1,2)**j + extra*F(1,4)**j)
                       for j in (1,2,3))
            return a*a*(a*c-b*b)/(b**3)
        assert deficit(0) <= 2 and deficit(1) >= F(h, 20)
        runs += 1
    a = 16
    already = 0
    for _ in range(5):
        already += a*a
        assert F(already,a**3) <= F(2,a)
        a **= 4
        runs += 1
    return runs


def endpoint_check():
    runs = 0
    for k in range(1, 10):
        eps = F(k, 100)
        deg = 1-eps
        width = -F(1,2)+eps
        pressure = -F(5,2)+4*eps
        assert -2*width < deg and deg+(pressure-width)/2 == eps/2
        runs += 1
    for m in range(2, 14):
        # Values in z, the polynomial variable in PRESSURE.md.
        a, u, b = 1-F(1,m), 1+F(1,m**2), 1+F(2,m**2)
        exceptional = [a/2, a/3, a/4]
        def annihilator(z):
            p = F(1)
            for x in exceptional:
                p *= ((z-x)/(b-x))**2
            return p
        def chebyshev(x, n):
            p, q = F(1), x
            for _ in range(n):
                p, q = q, 2*x*q-p
            return p
        assert all(annihilator(x) == 0 for x in exceptional)
        assert annihilator(b) == 1
        for n in (1, 4, 7, 16):
            denominator = chebyshev((2*b-a-u)/(u-a), n)
            assert denominator > 1
            for j in range(17):
                z = a+(u-a)*F(j,16)
                p = annihilator(z)*chebyshev((2*z-a-u)/(u-a), n)**2
                assert 0 <= p <= 1
                runs += 1
    # LOCAL.md, putting W_0=2^s and zeta=2^-h.
    for s in range(12, 241, 12):
        for h in range(1, 9):
            j = F(s, 6) + F(2*h, 5)
            log_w = -h + F(7*s,12) + j/2
            assert log_w == s-2*j == F(2*s,3)-F(4*h,5)
            assert log_w-4*j == -F(12*h,5)
            assert log_w <= 4*j
            runs += 1
    # LOCAL.md (S4). Normalize b_- to 1 and compare the two R2 terms.
    for n in range(1, 257):
        b = F(n,16)
        xi = b/64
        ratio = 1/(1-2*xi)
        assert ratio <= 2 and ratio-1 <= 4*xi
        for v in range(9):
            g_old, g_short = F(1), F(v,8)
            assert g_old - ratio*g_short >= -(ratio-1)
            assert xi == b/64 and (ratio-1) <= b/16
            runs += 1
    return runs


if __name__ == "__main__":
    print("kernel_and_cutoff", convolution_check())
    print("recurrence", recurrence_check())
    print("scale_and_volume", scale_check())
    print("contrasts", contrast_check())
    print("pressure_and_local", endpoint_check())
    print("all exact checks passed")
