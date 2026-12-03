"""Exact comparisons for the aligned-column vacuum bound. Standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
import json


def window(beta):
    beta = Q(beta)
    if beta < 20000:
        raise ValueError("The explicit aligned-column theorem requires beta >= 20000")
    b, power = 4, Q(1)
    while power < 100000*beta:
        b += 1
        power *= Q(4, 3)
    return b


def aligned(beta, pins, sums):
    """For one column, all 2b-1 axes and sums are in the same parallel frame.

    Caller supplies the fixed unit-triad staple and sum of four spatial staples.
    Use certified inputs when a rigorous decision near a threshold is needed.
    """
    if len(pins) != 2*window(beta)-1 or len(sums) != len(pins):
        raise ValueError("wrong number of interior slices")
    for i, (n, h) in enumerate(zip(pins, sums)):
        if len(n) != 4 or len(h) != 4 or sum(Q(x)**2 for x in n) != 1:
            raise ValueError("need exact unit quaternions in a parallel frame")
        if sum((Q(x)-4*Q(y))**2 for x, y in zip(h, n)) > Q(".006")**2:
            return False
        if i and sum((Q(x)-Q(y))**2 for x, y in zip(n, pins[i-1])) > Q(".003")**2:
            return False
    return True


def cap_checks():
    b = window(20000)
    assert b == 79
    # b <= beta follows at the left endpoint and by the slope of 5+log_{4/3}.
    assert Q(4, 3)**(20000-5) >= 20000*10**5 and Q(4, 20000) < 1
    assert 8*16 > 3*Q(22, 7)**3
    assert 1-(Q("2.006")/4)**2 > Q(".86")**2
    for l, w, axis in [(".747", ".665", ".97"), (".927", ".376", ".991")]:
        l, w, axis = map(Q, (l, w, axis))
        assert l*l+w*w > 1
        length, perp = 4-Q(".006")+2*l, Q(".006")+2*w
        assert length**2 > axis**2*(length**2+perp**2)
    assert Q(".198")**2 < 1-Q(".98")**2
    assert Q(".134")**2 > 1-Q(".991")**2
    assert Q(".198")-Q(".134") > Q(".05")
    for length, chord in [("1.994", ".11"), ("5.488", ".04"), ("5.848", ".05")]:
        assert Q(length)*(Q(chord)**2-Q(".01")**2)/2 > Q(".003")
    u = Q(1, 10**12)
    assert 32*10**6*20000 < u*Q("2.7")**60
    err = 3*(Q(2, 10**6)+u/(1-u))
    assert err < Q(".001")
    assert 2*Q(".75")**2-1-Q(".003") == Q(".122")
    assert 3-Q(".006")+Q(".122")-1 > Q("2.1")
    assert 4*Q(".98")-Q(".006")+2*(2*Q(".98")**2-1-Q(".003")) > Q("5.7")
    assert Q(3, 4)+Q(4, 3) < Q("2.1")
    r = Q(".19")
    assert 1/(Q("5.7")-1/Q("4.7")) < r
    assert 2*r*r/(1-r*r) < Q(".274")**2
    assert Q(10, 10**5)+2*u/(1-u) < Q(".001")
    single = (1-Q(".191")**2)*Q(".998")
    pair = (1-Q(".275")**2)*Q(".998")
    assert single > Q(24, 25) and pair > Q(".91")
    e0 = sum(Q(1, factorial(j)) for j in range(24))
    assert Q(1, 4)-Q(13, 24)/e0 > Q(".05073196")
    for m in range(512):
        assert 1-Q(1, 3)**m <= Q(5**m-1, 5**m+1)
    n = [(1, 0, 0, 0)]*(2*b-1)
    h = [(4, 0, 0, 0)]*len(n)
    assert aligned(20000, n, h)
    h[2] = (Q("3.994"), 0, 0, 0)
    assert aligned(20000, n, h)
    h[2] = (Q("3.9939"), 0, 0, 0)
    assert not aligned(20000, n, h)
    for beta in ("2.299188", "2.510363"):
        try:
            window(beta)
        except ValueError:
            continue
        raise AssertionError("out-of-range coupling was accepted")
    return dict(b_at_20000=b, retained_one=str(single), retained_pair=str(pair),
                good_refresh="2/3", tested_m=512, lower_if_field_only="0.05073196")


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def is_psd(a):
    a = [row[:] for row in a]
    while a:
        p = a[0][0]
        if p < 0 or (not p and any(a[0])):
            return False
        tail = [row[1:] for row in a[1:]]
        if p:
            for i, x in enumerate(a[0][1:]):
                for j, y in enumerate(a[0][1:]):
                    tail[i][j] -= x*y/p
        a = tail
    return True


def varying_gram(m, wrong=False):
    n = len(m)
    a = [[Q(0)]*(2*n) for _ in range(2*n)]
    # Noncommuting rank-two contractions of norm one, with changing amplitudes.
    blocks = [[[Q(3, 5), Q(-2, 5)], [Q(4, 5), Q(3, 10)]],
              [[Q(1, 3), Q(0)], [Q(0), Q(-1)]]]
    for i in range(n):
        b = [[Q(1), Q(0)], [Q(0), Q(1)]]
        for j in range(i, n):
            if j > i:
                r = min(Q(99, 100), Q(1, 5)**max(m[j-1], m[j]))
                b = mm(b, [[r*x for x in row] for row in blocks[j % 2]])
            for u, v in product(range(2), repeat=2):
                a[2*i+u][2*j+v] = a[2*j+v][2*i+u] = b[u][v]
        s = min(Q(99, 100), Q(1, 5)**m[i])
        for k in (2*i, 2*i+1):
            a[k][k] -= Q(2, 3) if wrong else (1-s)/(1+s)
    return is_psd(a)


def controls():
    tests = 0
    for m in product(range(3), repeat=5):
        assert varying_gram(m)
        tests += 1
    assert not varying_gram([0, 0, 1, 0, 0], wrong=True)
    # An unselected central label identifies a failed block of n columns
    # out of n². F is the product of independent signs on this block.
    hidden = {}
    for n in [2, 8, 64, 1024]:
        p_bad = Q(1, n)
        all_score = 1-(1-p_bad)**n
        good_score = Q(0)
        shifted_score = Q(0)
        for label in range(n):
            active = range(label*n, (label+1)*n)
            failed = set(active)
            hits = sum(e not in failed for e in active)
            shifted = sum((e+n) % (n*n) not in failed for e in active)
            good_score += p_bad*(1-Q(1, 3)**hits)
            shifted_score += p_bad*(1-Q(1, 3)**shifted)
        assert all_score > Q(63, 100) and good_score == 0 and shifted_score >= Q(8, 9)
        hidden[str(n)] = dict(fail_each=str(p_bad), active_order=n,
                              uniform_millionths=int(10**6*all_score),
                              aligned_score=str(good_score),
                              shifted_millionths=int(10**6*shifted_score))
    return dict(varying_noncommuting_grams=tests, uniform_overclaim_rejected=True,
                sparse_blind_control=hidden)


def bessel_ratio_low(x, terms=48):
    """Lower A(x)/x, A=I2/I1. Enclose the partition function from above."""
    assert 0 < x <= 16
    z = s = Q(1)
    top = Q(1, 4)
    for j in range(1, terms+1):
        s *= x*x/(4*j*(j+1))
        z += s
        top += s/(2*(j+2))
    r = x*x/(4*(terms+1)*(terms+2))
    assert 0 < r < 1
    return top/(z+s*r/(1-r))


def bare_checks():
    signs = (1, 1, -1, -1, 0, 0)
    assert sum((u-v)**2 for i, u in enumerate(signs) for v in signs[i+1:]) == 24
    # Conditional independent 4D test pins. Recover both first and second
    # order terms of the bivector decomposition from 4^6 assignments.
    axes = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    def wedge(a, b):
        return tuple(a[i]*b[j]-a[j]*b[i] for i in range(4) for j in range(i+1, 4))
    def norm2(a):
        return sum(x*x for x in a)
    def add(xs):
        return tuple(map(sum, zip(*xs)))
    vectors = [[tuple(u*(1 if i % 2 else -1) for u in e) for e in axes] for i in range(6)]
    means = [tuple(Q(x, 4) for x in add(row)) for row in vectors]
    def area(xs):
        g = add([tuple(s*x for x in v) for s, v in zip(signs, xs)])
        return wedge(g, add(xs))
    joint = Q(sum(norm2(area(xs)) for xs in product(*vectors)), 4**6)
    total = norm2(area(means))
    for i, row in enumerate(vectors):
        di = add([tuple((signs[i]-s)*x for x in v) for s, v in zip(signs, means)])
        diffs = [tuple(x-y for x, y in zip(v, means[i])) for v in row]
        total += sum(norm2(wedge(x, di)) for x in diffs)/4
        for j in range(i):
            prev = [tuple(x-y for x, y in zip(v, means[j])) for v in vectors[j]]
            total += (signs[i]-signs[j])**2*sum(norm2(wedge(x, y)) for x, y in product(diffs, prev))/16
    assert joint == total
    res = {}
    for beta in ("2.299188", "2.510363"):
        b = Q(beta)
        a = b*bessel_ratio_low(b)
        c = bessel_ratio_low(6*b)
        lower = 4*c*c*a*a+2*c*c*max(Q(0), 2*a*a-1)**2+2*c**3
        res[beta] = dict(full_color_floor_1e12=int(lower*10**12),
                         nearest_pins=6, unpropagated=True)
    return dict(bivector_states=4096, second_moment=str(joint), bounds=res)


if __name__ == "__main__":
    print(json.dumps(dict(caps=cap_checks(), controls=controls(), bare=bare_checks()),
                     indent=2, sort_keys=True))
