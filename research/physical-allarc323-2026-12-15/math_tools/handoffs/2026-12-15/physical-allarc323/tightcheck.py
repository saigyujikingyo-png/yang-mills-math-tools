"""Finite algebra for Tight.md. Standard library, no file writes."""
from fractions import Fraction as Q
from itertools import product
from math import comb, cos, factorial, pi
from pathlib import Path
import re


def mul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i+j] += u*v
    return out


def monic(roots):
    v = [Q(1)]
    for x in roots:
        v = mul(v, [1, -x])
    return v


def check_confluence():
    # P changes to P + eps Q. Q/P is prescribed by partial fractions.
    # Newton gives the eps coefficient of the k-th root power sum.
    # The other expression uses only (P+eps Q)'/(P+eps Q) at eps=0.
    checks = 0
    for multiplicity in product(range(1, 4), repeat=3):
        roots = [x for x, m in zip((0, -1, -3), multiplicity) for _ in range(m)]
        n = len(roots)
        p, q = monic(roots), [Q(0)] * (n+1)
        poles = []
        for x, m in zip((0, -1, -3), multiplicity):
            for order in range(1, m + 1):
                coeff = Q((-1)**order * (2 - x), 1 + order)
                poles.append((x, order, coeff))
                cut = roots.copy()
                for _ in range(order):
                    cut.remove(x)
                for j, z in enumerate(monic(cut), start=order):
                    q[j] += coeff*z
        base = [sum(x**k for x in roots) for k in range(23)]
        first = [Q(0)]
        for k in range(1, len(base)):
            d = -sum(p[j]*first[k-j] + q[j]*base[k-j]
                     for j in range(1, min(n, k-1)+1))
            if k <= n:
                d -= k*q[k]
            first.append(d)
            alt = -k*sum(c*comb(k-1, order-1)*x**(k-order)
                         for x, order, c in poles if order <= k)
            assert d == alt
            # After dividing the time-dependent trace by t, pole order s
            # contributes -c*t^(s-1)/(s-1)! times the original exponential.
            assert d / factorial(k) == -sum(
                c*x**(k-order) / (factorial(order-1)*factorial(k-order))
                for x, order, c in poles if order <= k)
            checks += 1
    return checks


def check_translation():
    # Ignore the pole at zero only in the repeated part of the top cluster.
    count = 0
    for m, n in product(range(1, 5), repeat=2):
        nodes = [Q(1)] + [Q(1, 2)]*m + [Q(2, 5)]*n
        coeff = monic(nodes)[::-1]

        def f(t):
            return (Q(2, 3) + Q(1, 2)**t*(t-2)**(m-1)
                    - Q(2, 5)**t*(t+1)**(n-1))

        for z in (Q(0), Q(1), Q(37, 3)):
            for t in range(11):
                assert sum(c*(f(t+j)-z) for j, c in enumerate(coeff)) == 0
                count += 1
    return count


def invert(a):
    n = len(a)
    rows = [line[:] + [Q(i == j) for j in range(n)]
            for i, line in enumerate(a)]
    for i in range(n):
        pivot = rows[i][i]
        assert pivot > 0
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(n):
            if i != j:
                c = rows[j][i]
                rows[j] = [x-c*y for x, y in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def trace_moments(t, weighted, v, R):
    # Derivatives of exp(t*ell) by a triangular recurrence for even orders.
    out = [Q(0)]*len(v)
    for w, c in weighted:
        cumulants = [Q(0)] + [t*c*v[k]*R**(k-1)/v[1]
                              for k in range(1, len(v))]
        moments = [Q(1)]
        for p in range(1, len(v)):
            moments.append(sum(comb(2*p-1, 2*k-1)*cumulants[k]*moments[p-k]
                               for k in range(1, p+1)))
        # Cross-check by multiplying ordinary power series.
        ell = [y / factorial(2*i) for i, y in enumerate(cumulants)]
        series = [Q(1)] + [Q(0)]*(len(v)-1)
        power = [Q(1)]
        for i in range(1, len(v)):
            power = mul(power, ell)[:len(v)]
            series = [x + y / factorial(i) for x, y in zip(series, power)]
        assert moments == [x*factorial(2*i) for i, x in enumerate(series)]
        out = [x+w*y for x, y in zip(out, moments)]
    return out


def check_moment_matching():
    # Finite proxy for (13) before Gaussian modulation. Use uniform [-1,1]
    # in both components and dual polynomials against its first N+1 moments.
    # This check does not claim compact Fourier support for the proxy.
    count = 0
    K = 10**16
    R = 10**70
    for N in range(2, 7):
        hilbert = [[Q(1, 1+2*(i+j)) for i in range(N+1)] for j in range(N+1)]
        v = hilbert[0]
        inverse = invert(hilbert)
        C = [sum(map(abs, row)) for row in inverse]
        for p, j in product(range(N+1), repeat=2):
            val = sum(inverse[j][k]*hilbert[p][k] for k in range(N+1))
            assert val == int(p == j)
        for L in (32, 128, 512):
            for t in range(1, 6):
                x = Q(1, 2)**t
                for variant in ("slow", "fast", "early"):
                    if variant == "slow":
                        weighted = [(1, K*(1+L)), (x, -4*K*L), (x*x, 4*K*L)]
                        exact = t*K*(1+L*(1-2*x)**2)
                    elif variant == "fast":
                        weighted = [(1, K), (Q(1, L)**t, K*L)]
                        exact = t*K*(1+Q(L)**(1-t))
                    else:
                        weighted = [(1, K), (Q(1, L)**(8*t), K*L)]
                        exact = t*K*(1+Q(L)**(1-8*t))
                    moments = trace_moments(t, weighted, v, R)
                    assert moments[1] == exact
                    alpha = exact / v[1]
                    b = moments[0] - alpha/R
                    assert b > 0
                    delta = [Q(0)] + [
                        (moments[p]-b*v[p])/R**(p-1)-alpha*v[p]
                        for p in range(1, N+1)]
                    assert sum(abs(x)*y for x, y in zip(delta, C)) < alpha/2
                    coeff = [sum(delta[j]*inverse[j][k] for j in range(N+1))
                             for k in range(N+1)]
                    coeff[0] += alpha
                    for p in range(N+1):
                        jump = sum(c*z for c, z in zip(coeff, hilbert[p]))
                        assert b*v[p]+jump*Q(R)**(p-1) == moments[p]
                        count += 1
    return count


def check_window():
    # Exact s_n+z/g_n readings with g_n=power*log(2).
    count = 0
    for power in range(8, 81, 8):
        for peak in (power, power//2, power//8):
            u = Q(2)**peak
            for shift in range(11):
                t = Q(peak+shift, power)
                exponent = -power*t
                assert exponent.denominator == 1 and t > 0
                assert u*Q(2)**exponent.numerator == Q(2)**(-shift)
                count += 1
    return count


def check_compact_band():
    # The compactly supported cubic spline has second moment 12.
    def spline(u):
        x = 2*abs(u)
        if x >= 2:
            return Q(0)
        if x >= 1:
            return (2-x)**3/4
        return 1 - 3*x*x/2 + 3*x**3/4

    count = 0
    for n in (32, 48, 64, 100, 120):
        for width in (4, 6, 8):
            data = [spline(Q(min(j, n-j), width)) for j in range(n)]
            weights = [sum(float(x)*cos(2*pi*k*j/n) for j, x in enumerate(data))/n
                       for k in range(n)]
            assert min(weights) > -2e-13
            for j, x in enumerate(data):
                inv = sum(w*cos(2*pi*k*j/n) for k, w in enumerate(weights))
                assert abs(inv-float(x)) < 2e-13
                count += 1
    assert 12 > pi**2
    return count


def check_text():
    path = Path(__file__).with_name("Tight.md")
    doc = path.read_text(encoding="utf-8")
    assert doc.count(r"\(") == doc.count(r"\)")
    assert doc.count(r"\[") == doc.count(r"\]")
    links = re.findall(r'\]\(([^)]+\.md)\)', doc)
    assert len(links) >= 6
    for url in links:
        assert (path.parent/url).is_file(), url
    tags = re.findall(r'\\tag\{(\d+)\}', doc)
    assert tags == list(map(str, range(1, 17))), tags
    return len(links)


if __name__ == "__main__":
    print("confluence", check_confluence())
    print("translation", check_translation())
    print("moment matching", check_moment_matching())
    print("fast transition", check_window())
    print("compact band, floating point", check_compact_band())
    print("local links", check_text())
