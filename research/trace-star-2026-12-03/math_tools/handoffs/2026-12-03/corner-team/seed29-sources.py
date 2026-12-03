"""Round 29. Exact rational bounds. Standard library only and no file writes."""
from fractions import Fraction as F
from math import comb, factorial


def posdef(A):
    for j, row in enumerate(A):
        assert row[j] > 0
        for i in range(j + 1, len(A)):
            c = A[i][j] / row[j]
            for k in range(j, len(A)):
                A[i][k] -= c * row[k]


def jacobi():
    n, N = 8, 256
    posdef([[F(1, i+j+4) - F(1, 14*(i+j+3)) for j in range(n)]
            for i in range(n)])
    P = [(-1)**i * comb(n, i) * comb(n+2+i, n) for i in range(n+1)]
    assert all(sum(F(p, i+j+3) for i, p in enumerate(P)) == 0
               for j in range(n))
    # x(1-x)^k reduced modulo the orthogonal polynomial P.
    a = [F(0), F(1)] + [F(0)]*(n-2)
    S = -F(1, 16)
    for k in range(1, N+1):
        a = [a[0]] + [a[i]-a[i-1] for i in range(1, n)] + [-a[-1]]
        a = [a[i]-a[-1]*P[i]/P[n] for i in range(n)]
        q = sum(v/(i+3) for i, v in enumerate(a))
        assert q > 0
        if k <= 2*n-2:
            assert q == F(6*factorial(k), factorial(k+4))
        S += q/k
    factor = F(14**4, 3072)
    lo = factor*S
    hi = lo + factor*F(13, 14)**(N+1)/(3*(N+1))
    assert F(641, 10**9) < lo < hi < F(643, 10**9)
    return lo, hi


def lower():
    q = F(7954, 100000)
    e21 = sum(F(21, 10)**j / factorial(j) for j in range(18))
    assert q**2 * e21**2 > F(3, 4)**3
    assert F(3, 4)**8 * 89 > 111*q
    d = (F(10, 84)**8 - q*F(10, 63)**8)/(1+q)
    assert d > F(767, 10**11)
    return d


def laguerre():
    n, t, c, L = 138, F(341, 250), F(5, 128), 1024
    for alpha in [5, 6]:
        d0, d1 = 0, 1
        for k in range(n):
            d0, d1 = d1, (2*k+alpha+1-t/10)*d1 - k*(k+alpha)*d0
            assert d1 > 0
    b = F(7, 8)
    u = max(abs((r-t)/(r+t-2*c)) for r in [b, F(137, 64)])
    assert u == F(6213, 27412)
    clip = 2*(2/b)**8 * F(10, 27)**(L*b//2)
    band = 2*c**(-6)*u**(2*n)*b**(-2) + clip
    assert clip < F(1, 10**189) and band < F(9, 10**170)
    mu = F(n, 6)+F(n, 7)
    assert mu*t/10 > 5
    assert sum(F(1, factorial(j)) for j in range(10))+F(11, 10*factorial(10)) < F(2719, 1000)
    peak = F(2719, 1000)**2 * F(3, 5)**3
    assert peak > 1
    bound = peak/(comb(n+6, 6)*mu**2*t**8)+clip
    assert bound < F(656, 10**17)
    return band, bound


if __name__ == "__main__":
    # Decimals only for display. Every acceptance comparison above uses fractions.
    print("two-point lower / a^8", float(lower()))
    print("eight real shells sup / a^8 bracket", *map(float, jacobi()))
    print("joint short and half-line upper (a=0.1)", *map(float, laguerre()))
