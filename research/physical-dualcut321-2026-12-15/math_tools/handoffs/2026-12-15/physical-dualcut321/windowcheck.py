"""Offline, finite checks only. Run with python3 -IB windowcheck.py."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re

getcontext().prec = 95


def check_polynomials():
    points = {F(a, b) for a in range(129) for b in range(1, 33)}
    for x in points:
        d = x * x * (x - 1) ** 2
        assert x**8 - 5*x**4 + 4*x**3 == d*x*(x**3+2*x*x+3*x+4)
        assert x*(x**3+2*x*x+3*x+4) <= 10*max(1, x**4)
        assert x**4 - 3*x*x + 2*x == x*(x-1)**2*(x+2)
        q = sum((30-i)*x**i for i in range(30))
        assert x**32 - 31*x*x + 30*x == x*(x-1)**2*q
        assert q <= 465*max(1, x**4)**7*(x+2)
        assert 2*x**3 - 3*x*x + 1 == (x-1)**2*(2*x+1)
    print("exact polynomial points", len(points))


def ising_trace(width, height, weight):
    """Isotropic periodic square lattice. Opposite horizontal edges count separately."""
    n = 1 << width
    rows = range(n)
    def horizontal(x):
        y = ((x << 1) % n) | (x >> (width-1))
        return width-(x ^ y).bit_count()
    mat = [[weight**(horizontal(x)+width-(x^y).bit_count()) for y in rows] for x in rows]
    def mul(a, b):
        cols = list(zip(*b))
        return [[sum(x*y for x, y in zip(r, c)) for c in cols] for r in a]
    out = mat
    for _ in range(height - 1):
        out = mul(out, mat)
    return sum(out[x][x] for x in rows)


def check_ising():
    for w in range(1, 13):
        f1, f2, f4 = (ising_trace(4, t, w) for t in (1, 2, 4))
        g2, g3, g4, g8 = (ising_trace(2, t, w) for t in (2, 3, 4, 8))
        assert g4 == f2
        assert g2 <= f1 and f4 <= g8
        assert g3**2 <= g2*g4 <= f1*f2
        assert f4*f1**2 >= f2**3
        x = D(f1*f1)/D(f2)
        c = (D(f1)/D(f2)).sqrt()
        gap = x-c**3*g3
        r = x-2*c**3*g3+c*c*g2
        assert 0 <= gap and 0 <= r <= 2*gap + D("1e-80")
        top = (4+20*(1+2*(2*gap).sqrt())**2)*gap
        assert c**8*g8-x <= top+D("1e-80")
    print("periodic Ising geometry checks", 12)


def check_trials():
    vals = [D(1)/8, D(1)/2, D("0.9"), D(1), D("1.2"), D(2), D(3)]
    count = 0
    for v in product(vals, repeat=4):
        x = sum(u**4 for u in v)
        if sum(u*u for u in v) > x:
            continue
        d = x-sum(u**3 for u in v)
        r = sum(u*u*(u-1)**2 for u in v)
        assert 0 <= r <= 2*d
        ell = [4*u.ln() for u in v]
        center = [i for i in range(4) if abs(ell[i]) <= 1]
        for h in (x, x+1):
            ratio = (h/x).sqrt()
            b = x-sum(u**3 for u in v)*ratio*ratio.sqrt()+(h-x)
            assert b+D("1e-80") >= d+(h-x)/4
            offset = (h/x).ln()
            for trial in (center, [0, 2], [0, 1, 2, 3], []):
                w = h-len(trial)-D("0.75")*sum(ell[i]+offset for i in trial)
                s = sum(ratio*v[i]**2 for i in trial)
                u = h+D("0.5")*len(trial)-D("1.5")*s
                assert w+D("1e-80") >= b and u+D("1e-80") >= b
                assert abs(4*u-3*(h+len(trial)-2*s)-(h-len(trial))) < D("1e-80")
                count += 1
    print("window and compression bounds", count)


def check_affinity():
    # A positive matrix A is the pointwise square root of a two-slice law.
    count = 0
    for n in range(1, 12):
        labels = [i // 2 for i in range(2*n)]
        for m in range(1, 6):
            a = [D(1)/D(1+m), D(m)/D(1+m)]
            g = [a[i % 2].sqrt() for i in range(2*n)]
            for noise in (D(0), D("0.1"), D(1)):
                kernel = [[g[i]*g[j]*(int(x == y)+noise)
                           for j, y in enumerate(labels)] for i, x in enumerate(labels)]
                scale = sum(w*w for row in kernel for w in row).sqrt()
                aff = D(0)
                trace = D(0)
                compress = D(0)
                for i, row in enumerate(kernel):
                    trace += row[i]/scale
                    for j, w in enumerate(row):
                        if labels[i] == labels[j]:
                            nu = a[i % 2]*a[j % 2]/n
                            aff += w/scale * nu.sqrt()
                            compress += w/scale*g[i]*g[j]
                assert abs(D(n).sqrt()*aff-compress) < D("1e-85")
                assert trace+D("1e-85") >= compress
                assert n-trace**2 <= 2*n*(1-aff)+D("1e-85")
                count += 1
    print("disjoint-label affinity identities", count)


def check_examples():
    for k in (32, 128, 1024, 2**18, 2**26, 2**40):
        a = D(1)/2
        m = D(k)**3
        A, B = 1+1/m, -2+2*k*a/m
        C = (k*a)**2/m - k*(2*a-a*a)
        h = (-B+(B*B-4*A*C).sqrt())/(2*A)
        y = 1-(h+k*a)/m
        assert abs(h+k*a+m*y-m) < D("1e-48")
        assert abs(h*h+k*a*a+m*y*y-m) < D("1e-48")
        assert abs(2*y.ln()) < 1 < min(abs(2*h.ln()), abs(2*a.ln()))
        gap = m - h*h.sqrt() - k*a*a.sqrt() - m*y*y.sqrt()
        assert gap >= k*a*(1-a.sqrt())**2/2
        assert gap <= -D("1.5")*m*y.ln()
    for r in map(D, (4, 16, 256, 2**10, 2**16)):
        m = r**128
        A = ((m+r)/(m+r*r)).sqrt()
        d = A**3*m*r*(r.sqrt()-1)**2/(((m+r)*(m+r*r)).sqrt()+m+r*r.sqrt())
        x = (m+r)**2/(m+r*r)
        # Compute log1p without adding small numbers to 1.
        def scaled_log1p(a):
            return a*(1-(a/m)/2+(a/m)**2/3)
        e = x/(2*m)*(scaled_log1p(r)+scaled_log1p(r**32)-2*scaled_log1p(r**16*r.sqrt()))
        err = x*(r**32/m)**4
        assert abs(e/(r**32/2)-1)+err/(r**32/2) < D("1e-7")
        assert d < r*r/2
    assert abs(e/d**16/2**15-1) < D("0.14")
    print("center-count counterexamples and volume-power checks", 6, 5)


def check_links():
    path = Path(__file__).with_name("Window.md")
    links = re.findall(r'\]\(([^)]+\.md)\)', path.read_text())
    for link in links:
        assert (path.parent / link).is_file(), link
    print("local links", len(links))


if __name__ == "__main__":
    check_polynomials()
    check_ising()
    check_trials()
    check_examples()
    check_affinity()
    check_links()
    print("OK")
