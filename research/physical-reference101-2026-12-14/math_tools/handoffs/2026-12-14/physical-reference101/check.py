"""Offline verification of finite inequalities and wiring from the reference construction."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import log, sqrt
from pathlib import Path
import sys
import numpy as np


def perms(n):
    p = np.arange(n)
    for i in (0, 1):
        v = p[i: i + 2*((n-i)//2)]
        v.reshape(-1, 2)[:] = v.reshape(-1, 2)[:, ::-1].copy()
    seen = set()
    u = 0
    while u not in seen:
        seen.add(u)
        u = p[u]
    assert len(seen) == n and u == 0


def cuts():
    for n in range(1, 2049):
        perms(n)
    number = 0
    # Two bits per cut represent the two assignments. The frozen-data map
    # is an involution for any region selector that only reads the union.
    for width in range(2, 9):
        full = (1 << width) - 1
        for left, right in product(range(1 << width), repeat=2):
            s = (left | right)
            use = ((s >> 1) | (2*s) | (1 << (width//2))) & full
            change = (left ^ right) & use
            a, b = left ^ change, right ^ change
            assert (a | b) == s and (a ^ b) & use == change
            assert a ^ change == left and b ^ change == right
            if 2*left.bit_count() < width and 2*right.bit_count() < width:
                assert (a | b).bit_count() < width
            number += 1
    # The inverse test still uses the old single-line restriction.
    assert (3 | 12).bit_count() == 4 and 2*(3).bit_count() < 5
    print("single cycles 1..2048, reversible window masks", number)


def arithmetic():
    # Test the mixed difference and theta cuts directly with rational weights.
    cases = 0
    for aa, bb, cc, dd in product(range(1, 6), repeat=4):
        w = ((aa, bb), (cc, dd))
        r = max(F(aa*dd, bb*cc), F(bb*cc, aa*dd))
        for x, y, z, t in product((0, 1), repeat=4):
            v = F(w[x][y]*w[z][t], w[x][t]*w[z][y])
            assert 1/r <= v <= r
            cases += 1
    print("cross-ratio switches", cases)


def powers(a, k):
    # For nonnegative a, the one-way circle is tr(a^(2k)).
    # The two-band test is tr((sqrt(a*a.T))^(2k)).
    z = int(np.trace(a @ a))
    if z == 0:
        return False, False
    l = int(np.trace(np.linalg.matrix_power(a, 2*k)))
    assert l > 0
    # Underlying square entries make the geometric-mean matrix integral.
    u = np.array([[int(round(sqrt(int(a[i, j]*a[j, i]))))
                   for j in range(len(a))] for i in range(len(a))], dtype=object)
    assert np.all(u*u == a*a.T)
    h = int(np.trace(np.linalg.matrix_power(u, 2*k)))
    assert 0 < h <= l and h <= z**k
    z4 = int(np.trace(np.linalg.matrix_power(u, 4)))
    assert h * z**(k-2) >= z4**(k-1)
    # If the vanishing rule is dropped, a strictly one-way block can have
    # nonzero cyclic weight while the corresponding two-cell event is null.
    return True, l != h


def trace_tests():
    count = strict = 0
    for v in product((0, 1, 4), repeat=9):
        m = np.array(v, dtype=object).reshape(3, 3)
        for k in (2, 3):
            ok, neq = powers(m, k)
            count += ok
            strict += neq
    m = np.array([[1, 9, 1], [1, 1, 9], [9, 1, 1]], dtype=object)
    for k in (2, 3, 5, 7, 9, 11, 63):
        assert powers(m, k) == (True, True)
    # Exact diagonal identity in the self-adjoint case. A tilted gradient
    # a_ij -> 4^(i-j) a_ij still telescopes, so equality is preserved.
    b = np.array([[1, 4, 9], [4, 9, 0], [9, 0, 16]], dtype=object)
    c = np.array([[4**(2+i-j)*b[i, j] for j in range(3)] for i in range(3)], dtype=object)
    for k in range(2, 19):
        assert powers(c, k) == (True, False)
    print("two-band integer trace tests", count, "strict", strict)


def paths():
    # An honest finite circle. Flags are a hard local test inside each gap.
    rng = np.random.default_rng(741852)
    worst = 0.
    for d in range(2, 8):
        for _ in range(20):
            g = rng.uniform(.04, .85, size=(d, d))
            kernel = g @ g.T
            kernel /= np.linalg.eigvalsh(kernel)[-1]
            for n in (4, 6, 8):
                t = np.linalg.matrix_power(kernel, n//2)
                z = np.trace(t @ t)
                norm = np.linalg.svd(t/sqrt(z), compute_uv=False)[0]
                assert abs(log(z)+2*log(norm)) < 1e-12
                for k in (2, 3, 5, 11):
                    b = np.linalg.matrix_power(kernel, n*k)
                    log_rec = log(z) - log(np.trace(b))/k
                    assert log_rec >= (1-1/k)*log(z)-2e-12
                    p = (t*t)/z
                    assert abs(log_rec+log(np.trace(np.linalg.matrix_power(np.sqrt(p), 2*k)))/k)<1e-11
                    weights = rng.normal(size=d)
                    weights -= np.max(weights)
                    tilt = np.diag(np.exp(weights))
                    mid = np.linalg.matrix_power(kernel, n//2-1)
                    a = kernel @ tilt @ mid
                    obs = np.trace(a @ a.T)
                    lhs = (np.trace(np.linalg.matrix_power(a.T @ a, k)))**(1/(2*k))
                    sig = np.linalg.svd(a, compute_uv=False)
                    worst = max(worst, abs(lhs-np.linalg.norm(sig, ord=2*k)))
                    assert np.trace(a @ t) <= lhs*np.trace(t)+2e-12 and obs >= 0
    print("normalized finite circles with inserted weights, worst residual", worst)
    assert worst < 5e-12


def exact_area():
    # Check the radial sum and the incidence count for one random shift.
    cnt = 0
    for dim in (3, 4):
        for h in range(4, 66):
            s = sum((q+1)**(dim-1)*F(h**dim,(1+q)**(dim-1))
                    for q in range(h+1))
            assert s/h**dim == h+1
            cnt += 1
    for h in range(4, 36):
        n1 = sum(bin(u).count('1') * 2**bin(u).count('1') *
                 (h-2)**(4-bin(u).count('1')) for u in range(16))
        n2 = sum(2**bin(u).count('1') * (h-2)**(4-bin(u).count('1'))
                 for u in range(16) if bin(u).count('1') >= 2)
        assert n1 == 8*h**3 and n2 <= 24*h*h
        cnt += 1
    print("projection shell factors and shifted skeleton counts", cnt)


def shooting():
    r, maxratio, cnt = F(1,16), F(0), 0
    for s in (F(-1), F(1)):
        for steps in range(1, 120):
            # A simultaneous saturating scalar recurrence with the measured
            # endpoint pinned. The homogeneous slope and forced tail differ.
            a = F(1, 60*steps)
            u = F(0)
            for i in reversed(range(steps)):
                u = (u+s*r**i)/(1-a)
            assert abs(u) <= F(6, 5)
            orig = u
            for i in range(steps):
                u = (1-a)*u - s*r**i
            assert u == 0
            maxratio = max(maxratio, abs(orig))
            cnt += 1
    print("endpoint shooting laws", cnt, "largest input adjustment", float(maxratio))


def source_check(tree, pdf):
    here = Path(__file__).resolve().parent
    n = 0
    for line in (here/"sources.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        data = (Path(tree)/name if name.startswith("YM/") else Path(pdf)).read_bytes()
        assert sha256(data).hexdigest() == digest, name
        n += 1
    print("source byte checks", n)


if __name__ == "__main__":
    if sys.argv[1:]:
        assert len(sys.argv) == 3, "pass the October root containing YM and the O(4) PDF"
        source_check(*sys.argv[1:])
    cuts()
    arithmetic()
    trace_tests()
    paths()
    exact_area()
    shooting()
