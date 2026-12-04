"""Exact checks for the buffered Wilson filter, K0 threshold and finite shear rows."""
from fractions import Fraction as F
import json
from itertools import product
from math import comb, factorial
from pathlib import Path
from runpy import run_path


def harmonic(n):
    return sum((F(1, j) for j in range(1, n + 1)), F(0))


def log_small(q):
    """Bound log(q) for 1 <= q <= 2 by the positive atanh series."""
    assert 1 <= q <= 2
    t = (q - 1) / (q + 1)
    lo = 2 * sum(t ** (2*j + 1) / (2*j + 1) for j in range(24))
    return lo, lo + 2*t**49/(49*(1-t*t))


def log_positive(q):
    if q < 1:
        lo, hi = log_positive(1/q)
        return -hi, -lo
    n = 0
    while q > 2:
        q /= 2
        n += 1
    a, b = log_small(q)
    c, d = log_small(F(2))
    return a+n*c, b+n*d


def k0_small(z):
    # Trapezoid vs. tangent for integral_k^{k+1} (1/t - 1/(k+1)) dt
    # gives 1/(2(n+1)) <= H_n-log(n)-gamma <= 1/(2n).
    n = 256
    a, b = log_positive(F(n))
    gl = harmonic(n) - b - F(1, 2*n)
    gu = harmonic(n) - a - F(1, 2*(n+1))
    a, b = log_positive(z/2)
    c, d = -gu-b, -gl-a
    assert 0 < c <= d < 4 and 0 < z < 1
    term, lo, hi = F(1), F(0), F(0)
    for j in range(13):
        lo += (c+harmonic(j))*term
        hi += (d+harmonic(j))*term
        term *= z*z/(4*(j+1)**2)
    return lo, hi + 2*(13+4)*term


def ring_root():
    for x, sign in [(F(1360, 10000), 1), (F(1362, 10000), -1)]:
        l2, u2 = k0_small(2*x)
        l3, u3 = k0_small(3*x)
        if sign > 0:
            assert 4*l3 > 3*u2
        else:
            assert 4*u3 < 3*l2


def det(a):
    if not a:
        return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in a[1:]])
               for i,x in enumerate(a[0]))


def line():
    rows = [(3, False, 716287, 663408), (3, True, 594122, 552093),
            (4, False, 626276, 585299), (4, True, 523404, 496394)]
    c = [1, -44, 256]
    for degree, diff, full, weak in rows:
        def moment(n):
            w = F(1,n**degree)
            return w-2*F(1,(n+1)**degree)+F(1,(n+2)**degree) if diff else w
        def matrix(q):
            return [[q*moment(i+j)-moment(i+j+1) for i in (1,2,3)] for j in (1,2,3)]
        a = matrix(F(full, 10**6))
        assert all(det([row[:j] for row in a[:j]])>0 for j in (1,2,3))
        a = matrix(F(weak, 10**6))
        assert sum(c[i]*a[i][j]*c[j] for i,j in product(range(3),repeat=2))>0


def maxwell():
    # Real Euclidean Maxwell shear. Independent uniform angles on both arms.
    radii, c = [F(1,16), F(1,8)], [F(572,45), -F(527,45)]
    def interval(t):
        total = F(0)
        for p in range(18):
            for q in range(18-p):
                coef = F((factorial(3+p+q)//6)**2,
                         (factorial(p)*factorial(q))**2*t**(8+2*(p+q)))
                prod = lambda n: sum(a*r**(2*n) for a,r in zip(c,radii))
                total += coef*prod(p)*prod(q)
        tail = sum(abs(a) for a in c)**2 / (2**36*(t-4*max(radii))**8)
        return total-tail, total+tail
    a,b = interval(2)
    l,u = interval(3)
    assert F(61714,10**6)*b < l and u < F(61716,10**6)*a
    assert F(2,3)**8 < F(1,17) and l-b/17 > F(4,10**6)
    # 40 actual points per circle suffice even with both signed coefficients.
    delta = F(2, 2**40-1)
    assert (2*delta+delta**2)*sum(map(abs,c))**2 < l-b/17


def fejer(n, x):
    prev, curr, total = F(1), 1-2*x, F(n)
    for j in range(1, n):
        total += 2*(n-j)*curr
        prev, curr = curr, 2*(1-2*x)*curr-prev
    return total/n**2


def buffer():
    n = 28683
    assert n*n >= 3*4*52900*1296 > (n-1)**2
    assert F(3*n,2) <= 43025
    assert 432*4*1296 == 2239488
    for n,k in product(range(2,15), range(1,8)):
        d = 3*k//2
        assert d >= k and F(d,d-k+1) <= 3
        for i in range(1,22):
            x = F(i,21)
            ker = fejer(n,x)
            assert 0 <= ker <= min(1,1/(n*n*x))
            y = 1-(1-x)*ker
            fail = sum(comb(d,j)*y**j*(1-y)**(d-j) for j in range(k))
            assert fail**2 <= 3*(1/x-x)/n**2


def stable():
    # m=n=3 makes the prescribed positive window [1/2,1] at s=1/6.
    for jj in range(1,32):
        x = F(jj,31)
        f = 20*x**3 - 45*x**4 + 36*x**5 - 10*x**6
        assert 0 <= f <= 1 and (1-f)*x**6 <= F(1,16)
    # Verify the two endpoint retention factors on reversible binary channels.
    for j in range(1,20):
        t = F(j,20)
        p = lambda x,z: (1+(1 if x==z else -1)*t)/2
        for q in (F(1,7), F(1,2), F(5,6)):
            prob = [q,1-q]
            def variance(ends):
                ans = 0
                for zs in product((0,1), repeat=ends):
                    a,b = prob
                    for z in zs:
                        a *= p(0,z)
                        b *= p(1,z)
                    ans += a*b/(a+b)
                return ans
            assert variance(2) >= (1-t*t)*variance(1)
            assert variance(2) >= (1-t*t)**2*variance(0)


def actual_strip():
    root = Path(__file__).resolve().parents[1]
    report = json.loads((root/"measure44"/"report.json").read_text())
    response = F("3.7199e-5")
    denom = F("5.516e-6")
    assert F(str(report["original_rows"]["wind_response"]["vacuum_interval"][0])) > response
    assert F(str(report["original_rows"]["source_cost"]["vacuum_upper"])) < denom
    eps = F("8.28e-64")
    assert eps**2 < F("6.8703e-127")
    for ell, requested in [(96, F("7.99e-70")), (88, F("2.40e-70"))]:
        S = F(".420")**(2*ell//8)
        corr = response-16*F(301,16)*12*S
        assert corr > 0 and 2*eps*corr**2/(3*144*denom) > requested


if __name__ == "__main__":
    line()
    ring_root()
    maxwell()
    buffer()
    stable()
    actual_strip()
    prior = Path(__file__).resolve().parents[1] / "spatial-prediction" / "check.py"
    if prior.is_file():
        run_path(str(prior))["affinity_reference"]()
    print("Exact shear line matrices, K0 mass bracket, two Maxwell radii and buffered-filter inequalities passed.")

