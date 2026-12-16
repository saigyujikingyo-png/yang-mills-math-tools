"""Offline checks for MH152. Run with python3 -B check.py."""
from fractions import Fraction as F
from functools import lru_cache
from math import exp, pi, sqrt, isqrt, ceil
import os
from pathlib import Path
import re

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


@lru_cache(maxsize=None)
def exp_bounds(x):
    """Rational enclosure by a positive series and a geometric remainder."""
    x = F(x)
    if x < 0:
        lo, hi = exp_bounds(-x)
        return 1 / hi, 1 / lo
    n = max(48, 4 * ceil(x) + 25)
    term = total = F(1)
    for j in range(1, n + 1):
        term *= x / j
        total += term
    return total, total + term * x / (n + 1) / (1 - x / (n + 2))


def lo(x):
    return exp_bounds(x)[0]


def hi(x):
    return exp_bounds(x)[1]


def document():
    source = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{MH([0-9]+)\}", source)
    assert [int(n) for n in tags] == list(range(1, 51))
    assert source.count(r"\[") == source.count(r"\]")
    assert source.count(r"\(") == source.count(r"\)")
    assert source.count("{") == source.count("}")
    print("MH1–50  document tags and delimiters OK")


def numerical_constants():
    # Rational pi enclosure, Machin's identity with alternating remainder.
    def atan_bounds(z):
        terms = [(-1)**j * z**(2*j + 1) / (2*j + 1) for j in range(10)]
        return sum(terms), sum(terms[:-1])

    a, b = atan_bounds(F(1, 5))
    u, v = atan_bounds(F(1, 239))
    pl, pu = F("3.14159"), F("3.14160")
    assert pl < 16*a - 4*v <= 16*b - 4*u < pu
    log2 = F(".693148")
    assert lo(log2) > 2 and hi(F(".69314")) < 2
    assert 23*log2 < 16 and log2/32 < F(".021661")
    assert 100 * 2*hi(-2*pl*(F(".866")-F(1, 4))) < 5
    assert F(".866")**2 < F(3, 4)
    assert 1 - 2*hi(-3*pl) > F(".999")
    assert 2*pl*(100-F(1, 400)) > 20 and 2*hi(-20) < F(1, 20)
    assert F("3.75") + 2*hi(-2*pl*(F(4, 5)-F(5, 16))) < F("3.9")
    assert F("0.95")*lo(F("5.12")) - F(8, 5) > 40*F("3.9")
    for r in (F(5, 4), F(6, 5), F(2)):
        assert 2 - hi(-2*pl/r) - 2*hi(-2*pl*(r-1/r)) > F("1.5")
        assert F(".95")*r > 2*hi(-F(25, 4)*(r*r-r))
    assert 34 * 25 * F(5, 4)**2 <= 1330
    assert 2**19 * 6**4 * 10**4 < lo(F(36)-F(51, 8))
    assert (2**19 * 5**4 * 16**4)**64 * (2**256*5**32)**5 < lo(51)**64
    for n, f, xmax in [(16, 1, 143), (20, 10**6, 347)]:
        assert 2*1276800*f*F(5, 128)**n*hi(36) < 1
        assert 4*F(5, 4)**n < xmax

    r = F(6, 5)
    c = F(25, 4)
    eps = F(1, 10**6)
    h = r*r * F(10001, 10000)
    assert 12*1330*256**2*10**18*h*h < 3*10**27
    assert 2*c/256**2 < F(1, 5000)
    d = F(1, 20)
    v = F("1.0012492197")
    assert v*v < 1+d*d
    moment = (1-eps-(1+eps)*hi(-c*(v-1)/r)/v)*r*r/(2*c*d*d)
    assert moment > F(".3558")
    e1, e2, e3 = 1/r-1/r**2, r-1/r, r*r-1/r
    g_lo = r**-4*lo(c*e1)-(1+r**-6)+(r+r**-4)*lo(-c*e2)-hi(-c*e3)
    gp_lo = e1*r**-4*lo(c*e1) - e2*(r+r**-4)*hi(-c*e2) + e3*lo(-c*e3)
    gp_hi = e1*r**-4*hi(c*e1) - e2*(r+r**-4)*lo(-c*e2) + e3*hi(-c*e3)
    assert g_lo > F("-.03853")
    assert F(".1108") < gp_lo <= gp_hi < F(".111")
    assert r**-4*e1**2*lo(c*e1) > F(".022") > gp_hi/(2*c)
    assert (r+r**-4)*e2**2*lo(-c*e2) > F(".0228")
    assert e3**2*hi(-c*e3) < F(".0084") and e2 < e3
    assert (1-eps)*(F("-.03853")+F(".1108")*(F(".3558")-F(".0002"))) > F(".00035")
    assert (1-eps)*lo(c*e1)-(1+eps)/r > F("1.5")
    assert 3-h*(r*r+eps) > 0
    assert (h-r*r)*(r*r+eps)/r**4 < F(".000101")
    assert (h*h-r**4)*(1+eps)/r**4 < F(".000201")
    print("MH1–23  rational bounds OK, moment lower %.8f, g(c) > %.8f" %
          (float(moment), float(g_lo)))


def telescoping():
    # Symmetric three-variable table with exponents in half-steps.
    def absolute(exponents):
        a, b, c = sorted(exponents)
        return (a + 2)**4 + 7*b*b + 5*a*c + 2*c**3

    def D(i, j, tilt=0):
        long = 41+tilt
        return absolute([2*i, 2*long, 2*j]) - absolute([i+long, i+long, 2*j])

    def L(j):
        return D(j-2, j)-D(j-1, j, -1)

    def B(j):
        return D(j+1, j, -1)-D(j-1, j, 1)

    def C(j):
        return D(j+1, j, 1)-D(j+2, j)

    h = F(36, 25)*F(10001, 10000)
    for n in range(3, 22):
        for i in range(n-1):
            assert L(i+2) + B(i+1) + C(i) == 0
        total = (n-1)*(C(0)+B(1))+(n-2)*h*C(1)
        for j in range(2, n):
            total += h**(j-2)*(2*L(j)+h*B(j))
            if j < n-1:
                total += h**(j-2)*(n-1-j)*(L(j)+h*B(j)+h*h*C(j))
        assert total+h**(n-2)*L(n) == 0
    # In units of x/2. Both changes of basis are unimodular.
    thin = np.array([[1, 0], [1, 2]])
    a = thin @ np.array([[1, -1], [0, 1]])
    assert np.array_equal(a.T @ a, 2*np.eye(2))
    wide = np.array([[1, 0], [2, 4]])
    b = wide @ np.array([[2, 1], [-1, 0]])
    assert np.array_equal(b, np.array([[2, 1], [0, 2]]))
    print("MH12–23,37  exact triangles, weights, half shifts OK")


def modular():
    # Two eliminations with non-integer scaling exponents. D_v^2 K=(m^2+l^2)K.
    xi, b = F(27, 50), F(11, 10)
    for ell in (F(1), F(11, 8), F(7, 4), F(2)):
        for a in (F(0), ell/3, ell/2):
            for m, q in ((F(21, 5), F(0)), (F("6.28"), F("6.28")),
                         (F("13.7"), F("12.57"))):
                alpha = (ell**2-F(1, 4))/2
                L = m+F(1, 2)+alpha/(m+b)
                Lprime = 1-alpha/(m+b)**2
                residual = L*L-m*m-ell**2-m*Lprime
                assert residual == alpha*((2-2*b)*m+b-2*b*b+alpha)/(m+b)**2 < 0
                for R in (L, L+1, L+100):
                    s, t = a+ell, m*m+ell**2
                    d1 = a-R
                    d2 = a*a-2*a*R+t
                    d3 = a**3-3*a*a*R+3*a*t+2*m*m-t*R
                    P = m*m*(R-2-3*a)-2*a*(ell-a)*(R+ell)
                    A = m*m+(ell-a)*(R+ell)-q*q*(R-a-2)
                    assert -d3+s*s*d1 == P
                    assert d2-s*d1+q*q*(a+2-R) == A
                    assert P+xi*A > 0
    for m, k, bound in [(F(21, 5), 0, F(".17")), (F("6.28"), 1, 2)]:
        L = m+F(1, 2)+F(15, 8)/(m+b)
        factor = L-5+xi-xi*k*(L-3)
        assert factor > 0
        assert m*m*factor+(xi-2)*(L+2) > bound
    assert 2/(F("4.2")+b) - F(3, 2)+xi/2 < 0

    # Check the boost normalization and the Bessel derivative numerically.
    w = np.linspace(-7, 7, 16001)
    cos = np.cosh(w)
    for ell in [1, 1.25, 1.75, 2]:
        for m in [4.2, 2*pi, 13]:
            weight = np.exp(-m*cos+ell*w)
            R = m*np.dot(cos, weight)/weight.sum()
            L = m+.5+(ell*ell-.25)/(2*(m+1.1))
            assert R > L
            assert abs(np.dot((m*cos)**2-m*cos,weight)/weight.sum() -
                       m*m-ell*ell) < 2e-10
            b, d = 1.44, 0.67
            shifted = np.exp(-m/2*(b*np.exp(-w)+d*np.exp(w))+ell*w)
            base = np.exp(-m*sqrt(b*d)*cos+ell*w)
            assert abs(shifted.sum()/base.sum()-(b/d)**(ell/2)) < 1e-12
    print("MH29–36  modular signs, ratio bound, boost normalization OK")


def cold_bounds():
    C = F("9.872")
    assert F("1.41422")**2 > 2
    # 1+2(2-1/sqrt(2))/(1-1/sqrt(2)) = 7+2 sqrt(2).
    assert 7+2*F("1.41422")+hi(-F("3.14159")) < C
    assert 4*lo(-F("2.1"))/C**2 > F(".00502")
    assert 4*lo(-F(25, 8))/C**2 > F(".0018")
    assert 4*lo(-16)/C**2 > F("4.6e-9")
    n = 1200000
    assert n*(F("1e-4")-F("5e-9")) > 119 and 6*10**27*n < lo(78)
    tau = F(".021661")
    for c, length, vmax in [(32, 1, 5500), (F(94, 5), 1, 10),
                             (14, 1, 1), (F(25, 4), 5, F(3, 2)),
                             (F(25, 4), 7, 10), (32, 2, 6*10**9)]:
        assert C*C*vmax <= lo((c-F("4.2"))*length/2-c*tau)
    for c, length, f in [(32, 2, 1), (32, 4, 10**6),
                         (F(25, 4), 15, 1), (F(25, 4), 30, 10**6)]:
        assert 6*C*C*length**2*f <= lo((c-F("4.2"))*length/2-F(c, 2))
    # Rounding up rational square roots at all knots, integral by divided differences.
    assert tau*F(21, 5) < F(".091")
    x = [F(i, 20) for i in (0, 1, 2, 4, 8, 16, 32, 64)]
    y = []
    for t in x:
        n = (t*t+F(".091")**2)*10**12
        assert n.denominator == 1
        y.append(F(isqrt(n.numerator)+1, 10**6))
    integral = lo(-y[-1])
    for i in range(1, len(x)):
        integral += ((x[i]-x[i-1])*(lo(-y[i-1])-hi(-y[i]))/(y[i]-y[i-1]))
    assert integral > F(".98687") > F("14.5")*F("3.1416")*tau
    assert 4*lo(-F("3.1416")) > F(1, 200)
    assert 1/(F("3.1416")*tau) > F("14.5")
    assert (2*F("3.14159"))**2 * 5 > 14**2
    assert 6*F("3.14159") > F(94, 5)
    print("MH37–44  square criterion %.9f, long-axis lower %.9f" %
          (float(4*lo(-F("2.1"))/C**2), float(integral/tau/F("3.1416"))))


def kernel():
    # Real symmetric positive kernel commuting with a free involution.
    rng = np.random.default_rng(152)
    n = 12
    U = np.roll(np.eye(n), n//2, axis=0)
    Im = np.eye(n)
    proj = (Im-U)/2
    T = rng.uniform(.01, 1., (n,n))
    T = T@T.T
    T = (T+U@T@U)/2
    T /= np.linalg.norm(T, 2)
    S = T.copy()
    T2 = S@S
    Z = np.trace(T2)
    H = S/sqrt(Z)
    A = np.trace((H@H)@(H@H))
    D = np.linalg.norm(H@H, 2)/A
    r = np.trace(U@H@H)
    assert D >= 1-1e-12
    for j in range(1, 7):
        p = np.trace(proj@np.linalg.matrix_power(H,2*j))
        rhs = D**j*np.trace(proj@np.linalg.matrix_power(T,2*j))
        assert abs(p/A**j-rhs) < 1e-12
    # TW33 scaling identity. Test by diagonal congruence, without conditioning
    # the inverse moment problem on tiny singular values.
    order = 3
    delta = (2*order+1)**-2
    gamma = delta/(3+4/delta)**(2*(order+1))
    theta = .5-1/(2*order+1)
    p = np.array([np.trace(proj@np.linalg.matrix_power(H,2*j)) for j in range(10)])
    i,j = np.indices((order+1,order+1))
    K = p[i+j+1]/A**(i+j+1)
    K1 = p[i+j+2]/A**(i+j+2)
    reg = gamma*np.eye(order+1)
    test0 = (theta*(K+reg)-K1)*A**(i+j+2)
    test1 = theta*A*p[i+j+1]-p[i+j+2]+theta*reg*A**(2*i+2)
    assert np.max(abs(test1-test0)) < 1e-14
    lam = np.array([1., .5])
    z = lam*lam.sum()/(lam@lam)
    assert np.allclose(z,[1.2,.6])

    law = np.diag(T2)/Z
    u = S / np.sqrt(np.diag(T2))[:,None]
    numerator = .5*law @ np.sum((u-U@u)**2,axis=1)
    denominator = law @ (u@u.T)**2 @ law
    assert abs(denominator-A) < 1e-13
    assert abs(numerator/denominator-(1-r)/A) < 1e-13
    # Equal boxes are invariant under the half shift.
    errors = []
    probs = []
    for i in range(n//2):
        box = [i,i+n//2]
        prob = law[box].sum()
        avg = law[box] @ u[box] / prob
        probs.append(prob)
        errors.append(1-avg@avg)
    assert numerator <= 2*np.dot(errors,probs)+1e-14
    assert denominator+1e-14 >= np.dot(np.square(probs),np.square(1-np.array(errors)))
    print("MH4,24–25,45–46  positive kernels and TW33 normalization OK")


def su2():
    # Haar class-function quadrature. Axis directions have been integrated out.
    N = 160
    angle = (np.arange(N)+.5)*pi/N
    sin, cos = np.sin(angle), np.cos(angle)
    w = (2/N)*sin**2
    data = []
    for s in [3., 7., 13.]:
        a = s*np.outer(sin,sin)
        kernel = np.exp(s*(np.outer(cos, cos)-1))*np.sinh(a)/a
        pure = kernel*np.sqrt(np.outer(w,w))
        M = np.exp(-s*sin**2)
        magnetic = pure*np.outer(M,M)
        ratios = []
        for T in [pure, magnetic]:
            assert np.min(T) > 0 and np.max(abs(T-T[::-1,::-1])) < 1e-15
            even = T[:N//2,:N//2]+T[:N//2,-1:N//2-1:-1]
            odd = T[:N//2,:N//2]-T[:N//2,-1:N//2-1:-1]
            even_top = np.linalg.eigvalsh(even)[-1]
            odd_top = np.linalg.eigvalsh(odd)[-1]
            ratios.append(odd_top/even_top)
            if T is pure:
                direct = w*np.exp(s*(cos-1))
                assert abs(odd_top/even_top-direct@cos/direct.sum()) < 1e-12
            else:
                assert np.max(kernel[:N//2,N//2:]*np.outer(M[:N//2],M[N//2:])) <= exp(-s)
                assert even_top-odd_top <= 2*exp(-s)
        assert ratios[0] < ratios[1] < 1
        data.append(ratios)
    print("MH47–48  s=13, electric and magnetic relative gaps %.6g, %.6g" %
          (1-data[-1][0], 1-data[-1][1]))


def ordinary_boxes():
    for n, m in [(2, 3), (3, 4), (5, 7), (12, 17)]:
        t, x, r = n*n, m*m, n*m
        assert t*x == r*r and 2*t*x == 2*r*r

        def mapped(i, j):
            return ((j//m)*n+i%n, (i//n)*m+j%m)

        image = {mapped(i, j) for i in range(t) for j in range(x)}
        assert len(image) == t*x
        assert all(0 <= i < r and 0 <= j < r for i, j in image)
        changed = 0
        for i in range(t):
            for j in range(x):
                a, b = mapped(i, j)
                along_t = mapped((i+1) % t, j) != ((a+1) % r, b)
                along_x = mapped(i, (j+1) % x) != (a, (b+1) % r)
                assert not along_t or i % n == n-1
                assert not along_x or j % m == m-1
                changed += int(along_x)+int(along_t)
        assert changed <= t*x//n + t*x//m
    # Finite probability space to check the interpolation direction and factors.
    rng = np.random.default_rng(1152)
    nodes, weights = np.polynomial.legendre.leggauss(32)
    l0, l1 = rng.normal(size=(2, 40))
    s = 1.71
    value = 0
    for x, w in zip(nodes, weights):
        u = (1+x)/2
        law = np.exp(s*((1-u)*l0+u*l1))
        value += s*w/2*(law@(l1-l0))/law.sum()
    exact = np.log(np.exp(s*l1).sum()/np.exp(s*l0).sum())
    assert abs(value-exact) < 1e-12
    for h in [1, 100, 10**10]:
        a, b, c = F(h+2), F(h+1), F(h)
        for factor in [F(2, 7), F(37, 3)]:
            z_a, z_b, z_c = factor*a, factor*b, factor**2*c
            assert z_a**2/z_c * (1-z_b/z_a) == a*(a-b)/c >= a-b
    print("MH49–50  equal-volume maps and ordinary interpolation OK")


if __name__ == "__main__":
    document()
    numerical_constants()
    telescoping()
    modular()
    cold_bounds()
    kernel()
    su2()
    ordinary_boxes()
    print("MH152 offline checks passed")

