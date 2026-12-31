"""Exact finite checks for positive spectral limits and signed loop remainders."""
from fractions import Fraction as F
from itertools import product
from math import comb


def exact_limits():
    even, odd = F(5, 4), F(3, 4)
    z = F(5, 4) * even + F(17, 16) * odd
    assert z == F(151, 64)
    assert F(5, 4) / z == F(80, 151)
    hot = F(1, 6) ** 3 / z
    full = (even - odd / 2) * hot
    assert hot == F(8, 4077) and full - hot == -F(1, 4077)
    q = F(65, 64)
    even2, odd2 = (q + 1 / q) / 2, (q - 1 / q) / 2
    plus, minus = [], []
    for power in (1, 2):
        r, s = F(1, 2)**power, F(3, 4)**power
        plus.append((1 + r*r - 2*r*s) / 4)
        minus.append((s*(1 + r*r) - 2*r) / 4)
    assert plus == [F(1, 8), F(25, 128)]
    assert minus == [-F(1, 64), F(25, 1024)]
    ratio = minus[0]*minus[1] / (plus[0]*plus[1])
    assert ratio == -F(1, 64)
    assert even2 - 1 + ratio*odd2 == -F(1, 8192)
    return full - hot, even2 - 1 + ratio*odd2


def cubic_convolution(f, g, h):
    """Triple return on a binary cube by direct summation over intermediate states."""
    return sum(a*g[x ^ y]*b for x, a in enumerate(f) for y, b in enumerate(h))


def lifted_loops():
    """Rational third-step parameters. Work in the original nonnegative basis."""
    cases = 0
    for n, r, u in product(range(2, 7), (F(2, 3), F(3, 4)), (F(1, 3), F(1, 4))):
        size = 1 << n
        c = [((1 + u)/2)**(n-x.bit_count()) * ((1 - u)/2)**x.bit_count()
             for x in range(size)]

        def lifted(p, m):
            # Even and odd Walsh projections are (I+J)/2 and (I-J)/2.
            return [((p+m)*c[x] + (p-m)*c[size-1-x])/2 for x in range(size)]

        b = (1 - r**3)/3
        d = lifted((1 + 2*r**3)/3, (r**4 + 2*r)/3)
        o = lifted(b, -r*b)
        assert min(d+o) > 0 and sum(d) + 2*sum(o) == 1
        three = size * cubic_convolution(o, o, o)
        total = 3*size*(cubic_convolution(d, d, d)
                        + 6*cubic_convolution(d, o, o)) + 6*three
        q = u**3
        e = ((1+q)**n + (1-q)**n)/2
        a = ((1+q)**n - (1-q)**n)/2
        assert three == b**3 * (e - a*r**3)
        assert total == e*(1 + 2*r**9) + a*(r**12 + 2*r**3)
        assert 0 < three < b**3
        cases += 1
    return cases


def marked_replicas():
    """Compute the marked square-root affinity under the unswitched pair law."""
    count = 0
    h = {}
    for j in range(2, 7):
        raw = sym = second = F()
        for bits in product((0, 1), repeat=2*j):
            x, y = bits[:j], bits[j:]
            a = 3**sum(x[i] == y[i] for i in range(j))
            b = 3**sum(x[i] == y[(i+1) % j] for i in range(j))
            mark = x[0] == y[0] == 0
            u = F(a*a, 20**j)
            raw += u * F(b, a) * mark
            second += u * F(b, a)**2
            sym += u * F(2*a*b, a*a+b*b) * mark
            count += 1
        h[j] = raw
        assert second == 1
        assert raw == F(3, 8)*F(4, 5)**j + F(3, 4)*F(1, 5)**j
        assert raw != sym
    for r in range(1, 6):
        recovered = sum((-1)**(b+1)*comb(r, b)*h[b+1] for b in range(1, r+1))
        err = F(3, 10)*F(1, 5)**r + F(3, 20)*F(4, 5)**r
        assert F(9, 20) - recovered == err
    return count


def mixed_words():
    """Check both summands in PH5 separately by cubing the bounds."""
    checks = 0
    for a in ((9, 8, 4, 2, 1), (12, 3, 1, 1, 1), (7, 7, 7, 7, 7)):
        z = sum(w**3 for w in a)
        n = len(a)
        # Real symmetric insertions of norm at most one by the row sum bound.
        for r in (2, 3, 4):
            for ell in range(1, r + 1):
                for prefix in product((False, True), repeat=3):
                    if all(prefix) or not any(prefix):
                        continue
                    anchor = prefix.index(True)
                    sums = [F(), F()]
                    for indices in product(range(n), repeat=3):
                        if tuple(i < r for i in indices) != prefix:
                            continue
                        i, j, k = indices
                        sign = (-1)**(i*j+j*k+k*i)
                        sums[indices[anchor] >= ell] += F(sign*a[i]*a[j]*a[k], z*n**3)
                    assert abs(sums[0])**3 <= F((ell*a[r])**3, z)
                    assert abs(sums[1])**3 <= F(sum(w**3 for w in a[ell:r]), z)
                    checks += 1
    return checks


if __name__ == "__main__":
    print("three-point excess and relative two-point excess:", *exact_limits())
    print("positive finite lifts with negative excess:", lifted_loops())
    print("marked replica configurations:", marked_replicas())
    print("mixed words:", mixed_words())
