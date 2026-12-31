"""Exact finite checks of the paths and exponents in README.md. Stdlib only."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product


counts = Counter()


def inverse(word):
    return tuple(-i for i in reversed(word))


def path(s):
    return tuple(i if t > 0 else -i for i, t in enumerate(s, 1)
                 for _ in range(abs(t)))


def reduced(edges):
    stack = []
    for p, a in edges:
        if stack and stack[-1] == (p, -a):
            stack.pop()
        else:
            stack.append((p, a))
    return tuple(stack)


def check_paths(periods, root, first, root2, second):
    # Negative lengths denote open axes. The first k axes are long coordinates.
    k = len(first)
    short = periods[k:]
    z = root + (0,) * len(short)
    z2 = root2 + (0,) * len(short)
    assert len(z) == len(z2) == len(periods) == 4

    @lru_cache(None)
    def step(x, a):
        j = abs(a) - 1
        m = periods[j]
        t = x[j] + (1 if a > 0 else -1)
        if m > 0:
            t %= m
        assert 0 <= t < abs(m)
        return x[:j] + (t,) + x[j+1:]

    def walk(x, word):
        edges = []
        for a in word:
            y = step(x, a)
            # The positive edge's origin distinguishes parallel edges at period two.
            edges.append((x if a > 0 else y, a))
            x = y
        return x, tuple(edges)

    @lru_cache(None)
    def swap(x, a, b):
        assert abs(a) != b and b > 0
        bottom = step(x, a) if a < 0 else x
        i, j = sorted((abs(a), b))
        standard = (i, j, -i, -j)
        end, boundary = walk(x, (a, b, -a, -b))
        assert end == x
        for orientation in (standard, inverse(standard)):
            _, edges = walk(bottom, orientation)
            if any(boundary == edges[t:] + edges[:t] for t in range(4)):
                return
        raise AssertionError((x, a, b, boundary))

    def slide(x, word, b, n):
        # word b^n -> b^n word. Each new b crosses the word from right to left.
        for _ in range(n):
            y = x
            sites = []
            for a in word:
                sites.append((y, a))
                y = step(y, a)
            for p, a in reversed(sites):
                swap(p, a, b)
            x = step(x, b)
        counts["face_swaps"] += n * len(word)

    assert walk(z, path(first))[0] == walk(z2, path(second))[0]
    reference = reduced(walk(z, path(first) + inverse(path(second)))[1])
    for t in product(*(range(m+1) for m in short)):
        total = F(0)
        for signs in product((1, -1), repeat=len(short)):
            s = first + tuple(a if sign > 0 else a-m
                              for sign, a, m in zip(signs, t, short))
            w = F(1)
            for sign, a, m in zip(signs, t, short):
                w *= F(m-a if sign > 0 else a, m)
            total += w
            if w:
                assert all(s[k+j] == 0 for j, m in enumerate(short) if t[j] in (0, m))
            word = path(s)
            x, _ = walk(z, word)
            other = path(second + s[k:])
            assert walk(z2, other)[0] == x
            assert reduced(walk(z, word + inverse(other))[1]) == reference
            counts["chart_pairs"] += 1
            for j in range(4):
                a = j+1
                m = periods[j]
                pre = tuple(b for b in word if abs(b) < a)
                post = tuple(b for b in word if abs(b) > a)
                if j >= k and signs[j-k] > 0:
                    minus = path(s[:j] + (s[j]-m,) + s[j+1:])
                    loop = (a,) * m
                    relative = reduced(walk(z, word + inverse(minus))[1])
                    assert relative == walk(z, pre + loop + inverse(pre))[1]
                    slide(z, pre, a, m)
                    assert walk(z, loop)[0] == z
                    assert reduced(walk(z, loop + pre + inverse(pre))[1]) == walk(z, loop)[1]
                    counts["single_flips"] += 1
                if j >= k and t[j-k] == m:
                    continue
                before = path(s[:j+1])
                slide(walk(z, before)[0], post, a, 1)
                y, moved = walk(z, before + (a,) + post)
                target = path(s[:j] + (s[j]+1,) + s[j+1:])
                assert y == step(x, a)
                assert reduced(moved) == walk(z, target)[1]
                counts["edges"] += 1
                if j >= k and t[j-k]+1 == m:
                    counts["seam_edges"] += 1
        assert total == 1


def check_long_axis(r, n, cyclic):
    h = (r+1)//2
    k = n//r
    charts, hats = [], []
    for j in range(k):
        a, b = n*j//k, n*(j+1)//k
        assert r <= b-a < 2*r
        lifts, hat = {}, {}
        for x in range(a-h, b+h):
            if not cyclic and not 0 <= x < n:
                continue
            assert x % n not in lifts
            lifts[x % n] = x
            hat[x % n] = h - max(a-x, x-b+1, 0)
        assert len(lifts) <= 3*r
        charts.append(lifts)
        hats.append(hat)
    for left, right in combinations(charts, 2):
        overlap = left.keys() & right.keys()
        if overlap:
            xs = [left[x] for x in overlap]
            assert max(xs) - min(xs) + 1 == len(xs)
            assert len({left[x]-right[x] for x in overlap}) == 1
            counts["intersections"] += 1
    for x in range(n if cyclic else n-1):
        y = (x+1) % n
        sx, sy = (sum(hat.get(t, 0) for hat in hats) for t in (x, y))
        assert min(sx, sy) >= h
        tv = 0
        for lifts, hat in zip(charts, hats):
            if hat.get(x, 0) or hat.get(y, 0):
                assert lifts[y] == lifts[x]+1
                tv += abs(F(hat[x], sx)-F(hat[y], sy))
        assert tv*r <= 8
        counts["long_edges"] += 1


def exponents():
    b, r = F(1, 1000), F(7, 40)
    e = b - F(1, 2)
    d0 = e + r
    assert (e+2*r, 6*b+r+d0, 3*b+d0+F(11, 50), 3*b+d0+F(141, 1000)+r) == (
        F(-149, 1000), F(-143, 1000), F(-101, 1000), F(-5, 1000))
    assert (2*b+2*e+4*r, 5*b+2*e+5*r) == (F(-296, 1000), F(-118, 1000))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for r, cyclic in product((1, 2, 3, 4, 7, 19), (False, True)):
        for n in sorted({8*r, 8*r+1, 9*r-1, 13*r-1}):
            check_long_axis(r, n, cyclic)
    for m in range(1, 129):
        for t in range(m):
            assert F(m-t, m)-F(m-t-1, m) == F(t+1, m)-F(t, m) == F(1, m)
    check_paths((1, 2, 3, 5), (), (), (), ())
    check_paths((17, 3, 2, 5), (16,), (1,), (1,), (-1,))
    check_paths((17, -7, 1, 3), (15, 4), (1, -3), (0, 2), (-1, -1))
    check_paths((-9, 17, -6, 5), (4, 16, 4), (-1, 1, -2), (2, 1, 1), (1, -1, 1))
    check_paths((17, -9, 17, -5), (16, 4, 0, 3), (1, -1, -1, -2),
                (1, 2, 15, 0), (-1, 1, 1, 1))
    exponents()
    print("OK", dict(sorted(counts.items())))
