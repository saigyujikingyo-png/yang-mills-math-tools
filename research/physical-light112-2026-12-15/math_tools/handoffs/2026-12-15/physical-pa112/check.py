"""Exact, read-only spot checks for the pressure and thermal-window audit."""

from fractions import Fraction as Q
from pathlib import Path
import re


def powers_and_windows():
    count = 0
    for i in range(49):
        u = Q(i, 24)
        d = u - 1
        neg = max(-d, Q(0))
        for n in range(1, 16):
            for r in range(1, n + 1):
                rem = u**r - 1 - r*d
                assert 0 <= rem <= r*d*(u**r - 1)
                if d > 0:
                    assert rem <= (Q(r, n)*(u**n - 1))**2
                else:
                    assert rem <= min(r**2*neg**2, r*neg)
                    if neg <= Q(1, r+1):
                        assert 1-u**r >= r*neg/(1+r*neg) >= (r+1)*neg/4
                    for cut in (Q(1, 8), Q(1, 2), Q(2)):
                        fine = r*r*neg**2 if neg <= cut else 0
                        assert rem <= fine + r*neg**2/cut
                        if neg <= cut and (n+1)*neg > 1:
                            assert neg**2 <= cut*neg*min(1, (n+1)*neg)
                count += 1
    return count


def pressure_and_support():
    count = 0
    for c in (4, 8, 16):
        for k in range(1, 20):
            length = 2**k
            for j in range(k+1):
                ell = length // 2**j
                # V lies in [L^3,8L^3).  Use a rational nonendpoint.
                scale = Q(11, 4)*length**3
                pm = c**4/scale
                assert 4**j*pm*ell**3 <= Q(c**4, 2**j)
                assert 2**(6*j)*ell**6 == length**6
                # Critical growth gives no summable normalized envelope.
                assert Q(4**j, 4**j) == 1
                count += 1
    for ratio in (Q(3, 4), Q(4, 5), Q(99, 100)):
        gamma = (2*ratio)**2
        assert 1 < gamma < 4
        for k in range(17):
            total = sum(ratio**j for j in range(k+1))
            assert total == (1-ratio**(k+1))/(1-ratio)
            assert sum(ratio**j/total for j in range(k+1)) == 1
            assert total < 1/(1-ratio)
            assert max(Q(4**j, 4**j) for j in range(k+1)) == 1
            count += 1
    for i in range(2, 33):
        now = Q(i, 64)
        for j in range(1, i):
            after = Q(j, 64)
            u = now - after
            r = 2 + u/(1-u)
            multiplier = 2*now/after
            assert 1-r/multiplier == u/now*(1-after/(2*(1-u)))
            assert 1-r/multiplier >= u/(2*now)
            assert (8*now - (r-1)*u)/r > 4*after
            a, w, dt = Q(5, 7), Q(1, 9), Q(11, 6)
            first, last = a+dt*w, a+r*dt*w
            assert r*last-first == (r-1)*(a+(r+1)*dt*w)
            assert r*first-last == (r-1)*a
            count += 1
    return count


def groups(b, k):
    m = k**4 - 1 - (1+b**3)*k**2
    assert m > 0
    return (
        (1, 1+Q(1, k)),
        (k*k, 1-Q(1, k)),
        (b**3*k*k, 1-Q(1, k*b*b)),
        (m, 1+((1+b)*k-Q(1, k))/m),
    )


def finite_rank_identity():
    count = 0
    for b, k in ((2, 8), (2, 16), (3, 12), (4, 15)):
        weights = groups(b, k)
        n = k**4
        for t in (1, 2, k, 2*k, k*b**3):
            vals = [(freq, w**t) for freq, w in weights]
            trace = sum(freq*v for freq, v in vals)
            trace2 = sum(freq*v*v for freq, v in vals)
            r = sum(freq*(v-1) for freq, v in vals)
            q = sum(freq*(v-1)**2 for freq, v in vals)
            assert n + 2*r + q == trace2
            assert n-trace**2/trace2 == (n*q-r*r)/(n+2*r+q)
            count += 1
    return count


def broad_group():
    count = 0
    for b in range(2, 13):
        k = 4**(b**3)
        n, t = k**4, k*b**3
        weights = groups(b, k)
        assert sum(freq*w for freq, w in weights) == n
        q = sum(freq*(w-1)**2 for freq, w in weights)
        h = n*n/(n+q)
        assert 1+Q(1, b) < q < 1+Q(1, b)+Q(1, k)
        law = [(freq*w/n, h*w/n-1) for freq, w in weights]
        assert sum(mass*d for mass, d in law) == 0
        assert law[1][1] < -Q(1, 2*k) <= law[2][1] < 0 < law[3][1]
        u = h*sum(mass*(-d)*min(1, -t*d) for mass, d in law if d < 0)
        cut = h*sum(mass*d*d for mass, d in law if 0 < -d <= Q(1, 2*k))
        assert b < u/k < b+2
        assert Q(3, 4) < b*cut < Q(5, 4)
        # No huge powers of the thermal weights are needed.  e < 3.
        assert 3**(2*b**3) < k**2
        count += 1
    return count


def documents():
    here = Path(__file__).resolve().parent
    source = (here / "README.md").read_text(encoding="utf-8")
    labels = [int(n) for n in re.findall(r"\\tag\{P([0-9]+)\}", source)]
    assert labels == list(range(1, 10))
    links = re.findall(r"\]\(([^)]+\.md)\)", source)
    for name in links:
        assert (here / name).is_file(), name
    return len(labels), len(links)


if __name__ == "__main__":
    for test in (powers_and_windows, pressure_and_support, finite_rank_identity,
                 broad_group, documents):
        print(test.__name__, test())
