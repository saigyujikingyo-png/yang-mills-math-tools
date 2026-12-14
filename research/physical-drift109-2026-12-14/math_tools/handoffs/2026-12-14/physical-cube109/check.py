"""Offline checks for the cube endpoint paper. No external data or writes."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import exp, expm1, isclose, log, log1p, sqrt
from pathlib import Path
import re


def finite_spectrum(weights):
    """The weights are exp(-tau*w), with exact rational values."""
    a, b, c = (sum(v**p for v in weights) for p in (1, 2, 3))
    k = a / b
    y = [k * v for v in weights]
    x = a**2 / b
    q = x * (a * c / b**2 - 1)
    assert sum(y) == sum(w * w for w in y) == x
    assert sum(w * (1 - w) ** 2 for w in y) == q
    assert k * (k - 1)**2 <= q <= x**2
    r, s = b/a**2, c/a**3
    assert (s - r*r) / r**3 == q
    for slope in (F(1, 5), F(1), F(3), F(55)):
        aa, bb, cc = slope*a, slope**2*b, slope**3*c
        assert x == aa*aa/bb
        assert q == aa**2 * (aa * cc - bb**2)/bb**3
        assert (bb/aa) * k == slope
        assert k * a == k**2 * b
    return q


def check_spectra():
    count = 0
    vals = (F(1), F(255, 256), F(8, 9), F(1, 2), F(1, 97), F(1, 10**12))
    for n in range(1, 7):
        for tail in combinations_with_replacement(vals, n - 1):
            w = (F(1),) + tail
            q = finite_spectrum(w)
            if n == 2:
                p = w[1]
                assert q == p*(1-p*p)**2/(1+p*p)**3
            for tau in (1/128, 1/2, 1, 3, 17, 4096):
                energies = [-log(float(t))/tau for t in w]
                z = min(1, float(q)/tau**2 if tau <= 1 else float(q)**(1/tau))
                v = 1
                for m in range(1, n+1):
                    mean = sum(energies[:m])/m
                    v = min(v, sum((x - mean)**2 for x in energies[:m])
                            + (exp(-energies[m]) if m < n else 0))
                assert v <= 16*z + 1e-13
            count += 1
    # Exact factorization of the two-root quotient above precedes these
    # floating-point checks of the limits. log1p avoids loss on the long arm.
    for w in (0.125, 1, 8):
        tau = 1e-7
        p = exp(-tau*w)
        q = p * expm1(-2*tau*w)**2 / (1 + p*p)**3
        assert isclose(q/tau**2, w*w/2, rel_tol=1e-10)
        tau = 1000
        v = exp(-2*tau*w)
        log_q = -tau*w + 2*log1p(-v) - 3*log1p(v)
        assert isclose(exp(log_q/tau), exp(-w), rel_tol=1e-13)
    return count


def check_arms():
    left = F(1, 16)
    small = (F(11, 10)-left)/(1-left)
    wide = (F(11, 5)-left)/(1-left)
    assert small == F(83, 75) and wide == F(57, 25)
    assert small**3 < F(3, 2)
    assert wide*small**2 < 3
    assert F(1, 3)-F(1, 4) == F(1, 12)
    assert [F(1, 3)*i for i in (1, F(3, 2), 2)] == [F(1, 3), F(1, 2), F(2, 3)]
    assert F(3,2)**2 * 4 * 2**3 == 72
    for v in [F(i, 100) for i in range(100, 111)]:
        for t, x, u, y in [(F(1, 2), v, v/2, 1), (v, 2, 1, 2*v)]:
            assert t*x == u*y and t == y/2 and u == x/2
            for a, b in ((t, x), (u, y)):
                if b <= F(11, 10):
                    assert a/small**3 >= F(1, 3)
                else:
                    assert a/(wide*small**2) >= F(1, 3)
    # A whole old weight p contains the factor exp((b-16c)/4).
    for multiplier in (F(1, 3), F(1), F(11, 5)):
        ps = [multiplier*F(1, 2)**i for i in range(16)]
        a, b, c = [sum(p**i for p in ps) for i in range(1, 4)]
        assert a-2*b+c == sum(p*(1-p)**2 for p in ps)
        assert sum(p for p in ps if p <= F(1, 2)) <= 4*(a-2*b+c)
    # The coefficient of L in (13) is one. These checks concern the
    # small-error ratio bounds used before exponentiating the new centre.
    for e in (F(1, 100), F(1, 4), F(499, 1000)):
        for a, b in product((1-e, 1, 1+e), repeat=2):
            assert abs(a*a/b-1) <= 8*e
            assert abs(b/a-1) <= 4*e
    for c2 in (1, 3, 10**3, 10**12):
        d = 4*16**4*(1+c2)+1
        assert F(16,128)+F(16**4*c2,d) < F(3,8)
    for exponent in (F(1, 512), F(1, 2), F(1), F(2), F(3), F(10**6)):
        for ell in (F(0), F(1, 3), F(5), F(10**7)):
            assert max(0, ell - exponent) + min(ell, exponent) == ell
    # For the start shift, 2**h is at most 4*(1+tau).
    for tau in (F(1, 4096), F(1,2), F(3,4), F(1), F(3), F(101,3), F(10**6)):
        scale = 1
        while scale < 2*tau:
            scale *= 2
        assert scale <= 4*(1+tau) and F(scale, 2) >= tau


def check_intervals():
    # Integer equivalent of the superlevel and enlargement in (6)-(7).
    # Here height is measured in units of the threshold, the allowed
    # influence radius is twice the height. Check each segment as a unit.
    count = 0
    for row in product((0, 1, 2, 4), repeat=7):
        n = len(row)
        positive = row[0]+sum(max(0, y-x) for x, y in zip(row, row[1:]))
        above = sum(v > 1 for v in row)
        covered, distance_test = set(), set()
        i = blocks = maxima = 0
        while i < n:
            if row[i] <= 1:
                i += 1
                continue
            j = i
            while j < n and row[j] > 1:
                j += 1
            height = max(row[i:j])
            covered.update(range(i-2*height, j+2*height))
            maxima += height
            blocks += 1
            i = j
        for i, v in enumerate(row):
            if v > 1:
                distance_test.update(range(i-2*v, i+2*v+1))
        assert distance_test <= covered
        assert maxima <= blocks+positive
        assert len(covered) <= above+4*maxima
        assert max(row) <= positive
        count += 1
    for n in (8, 32, 256):
        row = [0]*(n*n-n) + list(range(n, 0, -1))
        assert sum(row) == n*(n+1)//2
        assert sum(min(1,t) for t in row) == n
        assert sum(max(0,y-x) for x, y in zip(row, row[1:])) == n
    return count



def check_deep_tail():
    spectra = 0
    for scale in (1/64, 1/3, 1, 10, 100):
        for n in (1, 2, 5, 137):
            for high in (0.0, 0.5, 2, 10, 80, 300):
                w = [0, scale] + [high]*n
                a, b, c = [sum(exp(-t*x) for x in w) for t in (1,2,3)]
                alpha = log(a/b)
                p = [exp(-x)/a for x in w]
                q = [exp(-2*x)/b for x in w]
                y = [a/b * exp(-x) for x in w]
                tail = [i for i, v in enumerate(y) if v < 0.5]
                theta = sum(p[i] for i in tail)
                tail_first_moment = sum(p[i]*w[i] for i in tail)
                delta = sum(pi*(1-v)**2 for pi, v in zip(p, y))
                g = min(1, sqrt(delta))
                assert isclose(delta, a*c/b**2-1, abs_tol=1e-12)
                assert theta <= 4*delta+1e-15
                assert sum(abs(pi-qi) for pi, qi in zip(p,q)) <= 2*g+1e-13
                m1 = sum(x*pi for x,pi in zip(w,p))
                m2 = sum(x*qi for x,qi in zip(w,q))
                assert m2 <= alpha+1e-12
                for h in (1/256, 1/8, 1/2):
                    t = sum(exp(-(1-h)*x) for x in w)
                    ell = log(t/a)
                    if tail:
                        rhs = theta/h * (ell-log(theta))
                        assert tail_first_moment <= rhs*(1+1e-10)+1e-14
                    assert m1 <= alpha+12*g*(1+ell)/h+1e-12
                    TV1 = sum(abs(pi-qi)*x for x,pi,qi in zip(w,p,q))
                    assert TV1 <= 16*g*(alpha+(1+ell)/h)+1e-12
                spectra += 1
    # The direct sum in MODEL.md. The three products differ from one
    # by less than double-precision resolution once u is large enough.
    for radius in (16, 24):
        from math import pi
        def product_factor(x):
            return exp(sum(2*log1p(exp(-(2*i+1)*pi*x)) for i in range(24)))
        def kt(t):
            return (3*product_factor(t*radius**2)
                    + exp(-pi/12*(t-1/t)*radius**2)*product_factor(radius**2/t))
        a, b, c = [kt(i) for i in (1,2,3)]
        assert isclose(a*a/b, 16/3, rel_tol=1e-13)
        assert isclose(a*a/b*(a*c/b**2-1), 16/9, rel_tol=1e-13)
    # Nonuniform previous/current lengths in REAL §6.
    assert F(8,9) * F(1,4) + F(1,9) == F(1,3)
    assert F(1,3) - F(1,2*16) >= F(1,12)
    for ratio in (F(2), F(10,3), F(8)):
        assert F(1,3) - 1/(2*ratio) >= F(1,12)
        assert ratio**3 / 2 <= 8**3 / 2
        assert ratio**4 <= 8**4
    assert (F(1)+F(1,100)) * F(4,100)/(1-F(1,100))**2 < F(13,100)
    return spectra


def check_pressure_runs():
    # Verify (36)-(38) by exact rational runs of the scalar recurrence.
    count = 0
    for flags in product((0,1), repeat=10):
        for seed in (F(0), F(1,7), F(100000)):
            b = [seed, 2*seed, 3*seed]
            a = [F(0)]*3
            H = [F(0)]*3
            r = [max(0,x-1) for x in b]
            exceptional = set()
            for i, flag in enumerate(flags, 3):
                if flag:
                    exceptional.add(i)
                a.append(F((i*i+sum(flags)) % 19, 8))
                H.append(a[i]+H[i-3]/2)
                ceiling = 16**3*b[i-3]
                b.append(ceiling if flag else min(ceiling, a[i]+F(1,2)+b[i-3]/2))
                r.append(max(F(0),b[i]-1-H[i]))
                if flag:
                    assert 1+r[i] <= (1+16**3)*(1+r[i-3])*(1+H[i-3])
                else:
                    assert r[i]*2 <= r[i-3]
                    if r[i] > 1:
                        assert (1+r[i-3])/(1+r[i]) >= F(3,2)
            assert sum(H) <= 2*sum(a)
            bad = {0,1,2} | exceptional | {i for i,v in enumerate(r) if v>1}
            row = sorted(bad)
            marked = bad.copy()
            for x, y in zip(row, row[1:]):
                if y-x <= 3:
                    marked.update(range(x,y+1))
            assert len(marked) <= 3*len(bad)
            enlarged = set()
            for i in sorted(marked):
                if i-1 in marked:
                    continue
                if i > 0:
                    assert i >= 6 and i-3 not in bad and i in exceptional
                j = i
                while j+1 in marked:
                    j += 1
                charge = set(range(max(i-2,0),j+1))
                assert not (charge & enlarged)
                enlarged.update(charge)
            assert all(b[i] <= 2+H[i] for i in range(len(b)) if i not in marked)
            count += 1
    return count


def check_document():
    base = Path(__file__).resolve().parent
    doc = (base / "README.md").read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{([^}]+)\}", doc)
    assert tags == [str(i) for i in range(1,6)] + ["5a","5b"] + [
        str(i) for i in range(6,24)]
    real = (base / "REAL.md").read_text(encoding="utf-8")
    assert re.findall(r"\\tag\{([^}]+)\}", real) == [str(i) for i in range(24,42)]
    doc += real + (base / "MODEL.md").read_text(encoding="utf-8")
    links = re.findall(r"\]\(([^()]+\.md|check\.py)\)", doc)
    assert len(links) >= 10
    for link in links:
        assert (base / link).is_file(), link
    assert doc.count(r"\[") == doc.count(r"\]")
    return len(links)


if __name__ == "__main__":
    spectra = check_spectra()
    check_arms()
    rows = check_intervals()
    tail = check_deep_tail()
    runs = check_pressure_runs()
    links = check_document()
    print(f"OK  {tail} floating-point tail tests, {runs} rational pressure runs.")
    print(f"OK  {spectra} rational spectra, {rows} interval profiles, {links} local links.")
    print("OK  two-arm limits (float), transfer ratios, centre changes and absorption coefficients.")

