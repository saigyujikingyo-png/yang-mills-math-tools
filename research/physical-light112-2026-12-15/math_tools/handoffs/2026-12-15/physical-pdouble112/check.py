"""Finite exact checks for B1--B18. Run with python3 -B check.py."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import re


def power_remainders():
    count = 0
    for i in range(65):
        u = Q(i, 32)
        d = u - 1
        for n in range(1, 21):
            for r in range(1, n+1):
                rem = u**r - 1 - r*d
                assert 0 <= rem <= r*d*(u**r-1)
                if d <= 0:
                    assert rem <= -r*d*min(1, -(n+1)*d)
                    assert rem <= (r*d)**2
                else:
                    assert rem <= (Q(r, n)*(u**n-1))**2
                count += 1
    return count


def thermal_probabilities():
    count = 0
    for k in range(2, 22):
        # Exact one-box test with one upper weight and one exceptional group.
        n = k**4
        m = n - k*k - 1
        weights = [(1, 1+Q(1,k)), (k*k, 1-Q(1,k)), (m, 1+Q(k*k-1, k*m))]
        def trace(t):
            return sum(freq*w**t for freq,w in weights)
        z = trace(1)
        assert z == n
        h = z*z/trace(2)
        law = [(freq*w/z, h*w/z-1) for freq,w in weights]
        assert sum(prob*d for prob,d in law) == 0
        for t in (2, 3, 4, k+1, 2*k):
            u = h*sum(prob*(-d)*min(1,-t*d) for prob,d in law if d < 0)
            var = h*sum(prob*d*d for prob,d in law)
            neg = h*sum(prob*min(1,(t*d)**2) for prob,d in law if d < 0)
            assert u*u <= var*neg
            drop = h - trace(t)**2/trace(2*t)
            err = h*sum(prob*((1+d)**(t-1)-1)**2 for prob,d in law)
            assert drop >= 0
            assert neg <= 4*err
            assert drop >= min(h,err)/(4*(1+(t-1)**2*var/h))
            for s in (2,t):
                mu = sum(prob*(1+d)**(s-1) for prob,d in law)
                assert trace(s) == h*mu*(z/h)**s
                assert h*(mu-1) <= (s-1)*u + Q(s-1,t-1)**2*err
            count += 1
    return count


def moving_boxes():
    count = 0
    assert 2**6-9+8*Q(1,2**6) == Q(441,8)
    for power in range(1,15):
        length = 2**power
        for j in range(power+1):
            ell = length//2**j
            t = 2**(j+1)
            assert 2**j*2 == t and (2**j*ell)**6 == length**6
            assert 4**j*ell**3 == Q(length**3, 2**j)
            for k in range(power-j+1):
                time = Q(ell, 8**k)
                v = ell//2**k
                assert time*ell**2 == v**3
                assert Q(v**6, length**6) == Q(1,2**(6*j)*8**(2*k))
                a = b = ell
                for _ in range(k):
                    time *= 2
                    a //= 2
                    assert time*a*b == v**3
                    time *= 2
                    b //= 2
                    assert time*a*b == v**3
                assert time == a == b == v
                count += 1
        for t in (1,2,3,5,17):
            for s in (Q(1,17), Q(1,4), Q(1), Q(19,3)):
                time = t*s*length**3
                prod = 1
                for den in (t,length,length):
                    time /= den
                    prod *= den
                    assert time*prod == t*s*length**3
                assert time == s*length
    return count


def support_steps():
    count = 0
    for a in range(2,65):
        A = Q(a,128)
        for b in range(1,a):
            u = Q(b,128)
            B = A-u
            r = 2+u/(1-u)
            M = 2*A/B
            assert 1-r/M == u/A*(1-B/(2*(1-u)))
            assert 1-r/M >= u/(2*A)
            assert r <= 3
            for t in (3, 17, 2**24):
                D = 4*16**2
                K = 8*D*A/t
                Knext = 8*D*B/(2*t)
                assert K/Knext == M
                cost = (r-1)*D*u/t
                assert K*(1-r/M) >= 2*cost
                assert (K-cost)/r > Knext
                count += 1
    # Exact N20 algebra on both directions of the shifted R2 comparison.
    for r in (Q(2),Q(5,2),Q(3)):
        for delta in (Q(1,5),Q(7,3)):
            for a in (Q(0),Q(9,2)):
                for w in (Q(0), Q(5,7)):
                    u = a + delta*w
                    v = a + r*delta*w
                    assert r*v-u == (r-1)*(a+(r+1)*delta*w)
                    assert r*u-v == (r-1)*a
    return count


def pressure_prefixes():
    count = 0
    for k in range(48):
        constant = sum(Q(1,2**j) for j in range(k+1))
        critical = sum(Q(isqrt(4**j),2**j) for j in range(k+1))
        assert constant == 2-Q(1,2**k)
        assert critical == k+1
        for x in (Q(1),Q(5,4),Q(199,100)):
            w = 2**k*x
            assert w*Q(4**k,16**k) <= 4/w
            count += 1
    return count


def window_stops():
    count = 0
    for n in range(1, 47):
        for jmax in range(1, 10):
            # All possible endpoints of jumps that stay inside the interval.
            reachable = {0}
            for start in range(n):
                if start not in reachable:
                    continue
                if start + jmax < n:
                    reachable.update(range(start+1, start+jmax+1))
                else:
                    assert max(0,n-jmax) <= start < n
                    for d in range(7):
                        if n > jmax + d:
                            assert 0 <= start-d < n
                            count += 1
    return count


def documents():
    here = Path(__file__).resolve().parent
    pages = [here / name for name in ("README.md", "MOVING.md", "SUPPORT.md", "WINDOWS.md")]
    labels = []
    links = []
    for page in pages:
        source = page.read_text(encoding="utf-8")
        labels.extend(int(x) for x in re.findall(r"\\tag\{B(\d+)\}", source))
        for path in re.findall(r"\]\(([^)]+\.md)\)", source):
            assert (here/path).is_file(), path
            links.append(path)
    assert sorted(labels) == list(range(1,22)), labels
    return len(labels), len(links)


if __name__ == "__main__":
    for test in (power_remainders, thermal_probabilities, moving_boxes,
                 support_steps, pressure_prefixes, window_stops, documents):
        print(test.__name__, test())
