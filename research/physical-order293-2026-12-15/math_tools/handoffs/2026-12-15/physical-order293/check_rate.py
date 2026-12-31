"""Exact finite cross-checks for the accompanying order-293 audit."""

from fractions import Fraction as Q


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def midpoint_and_v(a, b, w):
    p, m = mul(a, b), mul(b, a)
    mid = tuple(Q(x+y, 2) for x, y in zip(p, m))
    diff = tuple(Q(x-y, 2) for x, y in zip(p, m))
    return mid, mul(diff, (w[0], -w[1], -w[2], -w[3]))


def check_words():
    one, i, j, k = [tuple(int(a == b) for a in range(4)) for b in range(4)]
    zero = (0, 0, 0, 0)
    assert midpoint_and_v(i, j, k) == (zero, one)
    assert midpoint_and_v(i, j, one) == (zero, k)
    mid, v = midpoint_and_v(i, (Q(3, 5), 0, Q(4, 5), 0), i)
    assert mid == (0, Q(3, 5), 0, 0) and v == (0, 0, Q(-4, 5), 0)
    print("VO1  M=0: v(Y+)=1, v(X2)=k.  Adaptive segment: M=3i/5, v=-4j/5.")


def check_kernel():
    for ell in range(1, 33):
        # Coefficients of the unnormalized square in the SU(2) character basis.
        d = sum(j*j for j in range(1, ell + 2))
        coeff = [0]*(2*ell + 1)
        for i in range(ell + 1):
            for j in range(ell + 1):
                for r in range(abs(i-j), i+j+1, 2):
                    coeff[r] += (i+1)*(j+1)
        assert coeff[0] == d
        assert sum((r+1)*x for r, x in enumerate(coeff)) == d*d
        assert all(0 <= x <= (r+1)*d for r, x in enumerate(coeff))
    ell, d = 0, 1
    for m in range(1, 100001):
        while d < 2*m:
            ell += 1
            d += (ell+1)**2
        assert d - (ell+1)**2 < 2*m <= d
        assert (ell*(ell+1))**3 < (6*m)**2
    print("CB5  Character squares through L=32, cutoff through M=100000.")


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(c, x):
    u, v = c*x[0], c*x[1]
    return min(u, v), max(u, v)


def arctan_inv(q, n):
    s = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))
    r = s + Q((-1)**n, (2*n+1)*q**(2*n+1))
    return min(s, r), max(s, r)


def euler(a, n):
    # a(j) = integral_0^1 x^j dmu(x), mu positive.
    row = [a(j) for j in range(n)]
    total = Q(0)
    for j in range(n):
        assert 0 <= row[0] <= a(0)
        total += row[0] / 2**(j+1)
        row = [x-y for x, y in zip(row, row[1:])]
    return total, total + a(0)/2**n


def check_rate():
    n = 88
    pi = add(scale(16, arctan_inv(5, n)), scale(-4, arctan_inv(239, n)))
    log2_lo = sum(Q(2, (2*j+1)*3**(2*j+1)) for j in range(n))
    log2 = log2_lo, log2_lo + Q(9, 4*(2*n+1)*3**(2*n+1))
    one, half = (Q(1), Q(1)), (Q(1, 2), Q(1, 2))
    # Direct integral via alternating moments, without using the closed forms.
    f = add(add(half, scale(-1, log2)), euler(lambda j: Q(1, (j+1)*(j+2)), n))
    q = add(one, scale(-2, euler(lambda j: Q(1, (j+2)**2), n)))
    rate = add(scale(Q(1, 2), q), scale(-1, f))
    pi2 = pi[0]**2, pi[1]**2
    for label, direct, closed in (
        ("F(1/2)", f, add(log2, scale(-1, half))),
        ("q", q, add(scale(Q(1, 6), pi2), scale(-1, one))),
        ("J(q)", rate, add(scale(Q(1, 12), pi2), scale(-1, log2))),
    ):
        assert max(direct[0], closed[0]) <= min(direct[1], closed[1])
        lo, hi = min(direct[0], closed[0]), max(direct[1], closed[1])
        assert hi - lo < Q(1, 10**25)
        k = (lo * 10**22) // 1
        assert Q(k, 10**22) <= lo and hi < Q(k+1, 10**22)
        print(f"IF6  {label} in [0.{k:022}, 0.{k+1:022})")


if __name__ == "__main__":
    check_words()
    check_kernel()
    check_rate()
