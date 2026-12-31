"""Exact finite checks for Array.md. Run python3 -IB arraycheck.py."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod


def sign(x):
    return (x > 0) - (x < 0)


def determinant(a):
    if not a:
        return 1
    if len(a) == 1:
        return a[0][0]
    return sum((-1) ** i * x * determinant([row[:i] + row[i + 1:] for row in a[1:]])
               for i, x in enumerate(a[0]) if x)


def changes(word):
    return sum(x != y for x, y in zip(word, word[1:]))


def cost(word):
    pos = [i for i, x in enumerate(word) if x]
    return word.count(0) + sum(word[i] * word[j] != (-1) ** (j - i - 1)
                               for i, j in zip(pos, pos[1:]))


def roots(word):
    pos = [i for i, x in enumerate(word) if x]
    result = [2 * i + 1 for i, x in enumerate(word) if not x]
    for i, j in zip(pos, pos[1:]):
        if word[i] * word[j] != (-1) ** (j - i - 1):
            result.append(2 * i + 2)
    return sorted(result)


def words():
    count = 0
    for n in range(1, 9):
        for w in product((-1, 0, 1), repeat=n):
            count += 1
            c = cost(w)
            assert len(set(roots(w))) == c
            if any(w):
                best = max(changes(tuple(x or y for x, y in zip(w, fill)))
                           for fill in product(*[((0,) if x else (1, -1)) for x in w]))
                assert c == best
            else:
                assert c == n
            for i, x in enumerate(w):
                if not x:
                    for y in (-1, 1):
                        assert cost(w[:i] + (y,) + w[i + 1:]) <= c
            # (12) at theta=1/2 up to sign. Avoid rational denominators.
            ps = roots(w)
            actual = [sign(prod((1 << (p - 1)) - (1 << (2 * i)) for p in ps))
                      for i in range(n)]
            assert list(w) in (actual, [-x for x in actual])
    return count


@lru_cache(maxsize=None)
def quotient(exps, xs):
    if len(xs) == 1:
        return xs[0] ** exps[0]
    return sum(xs[-1] ** (sum(exps) - sum(a) - len(a)) * quotient(a, xs[:-1])
               for a in product(*(range(i, j) for i, j in zip(exps, exps[1:]))))


def alternants():
    count = 0
    for r in range(1, 5):
        for m in combinations(range(8), r):
            for xs in [tuple(range(1, r + 1)),
                       tuple(F(2 ** 60 + i, 2 ** 60) for i in range(r))]:
                det = determinant([[x ** k for x in xs] for k in m])
                delta = prod(y - x for x, y in combinations(xs, 2))
                assert det == delta * quotient(m, xs) > 0
                count += 1
    return count


def blocks(xs):
    # Store weighted intervals right to left, then reverse block order.
    result = []
    t = sorted({abs(x) for x in xs} | {0}, reverse=True)
    for a, b in zip(t, t[1:]):
        h = sum(sign(x) for x in xs if abs(x) >= a)
        if h:
            if not result or result[-1][0] != sign(h):
                result.append((sign(h), []))
            result[-1][1].append((b, a, abs(h)))
    return result[::-1]


def check_staircases():
    count = nonempty = 0
    for n in range(1, 8):
        for xs in combinations_with_replacement((-4, -3, -2, -1, 1, 2, 3, 4), n):
            count += 1
            bs = blocks(xs)
            r = len(bs)
            assert 2 * r <= n + int(sum(map(sign, xs)) != 0)
            ks = tuple(range(1, 2 * r + 4, 2))
            vals = [sum(x ** k for x in xs) for k in ks]
            if not r:
                assert not any(vals)
                continue
            nonempty += 1
            mat = [[sum(h * (a ** k - b ** k) for b, a, h in ints)
                    for _, ints in bs] for k in ks]
            assert vals == [sum(x * column[0] for x, column in zip(row, bs)) for row in mat]
            assert cost(tuple(map(sign, vals))) <= r - 1
            for rows in combinations(mat, r):
                assert determinant(rows) > 0
            assert sum((-1) ** i * determinant(mat[:i] + mat[i + 1:r + 1])
                       * vals[i] for i in range(r + 1)) == 0
    return count, nonempty


def min_nodes(lines, mu, exceptions, only_nonzero=False):
    # Lines are (h,b), sampling k=1,...,11 for the finite families below.
    groups = range(len(lines))
    active = {g: [] for g in groups}
    rows = []
    for k in range(1, 12, 2):
        values = [h * k + b for h, b in lines]
        if min(values, default=mu) >= mu:
            break
        hit = [g for g, value in enumerate(values) if value == min(values)]
        for g in hit:
            active[g].append(k)
        if len(hit) == 1:
            fills = [(0 if k in exceptions else 1,)]
        else:
            fills = []
            alphabet = (-1, 1) if only_nonzero else (-1, 0, 1)
            for row in product(alphabet, repeat=len(hit)):
                if k in exceptions:
                    ok = not any(row) or (1 in row and -1 in row)
                else:
                    ok = 1 in row
                if ok:
                    fills.append(row)
        rows.append((k, hit, fills))
    assert all(active.values()) and exceptions <= {k for k, _, _ in rows}
    u = int(any(b == 0 for _, b in lines))
    hidden = int(not any(h == 0 for h, _ in lines))
    global_cost = cost(tuple(int(k not in exceptions) for k, _, _ in rows))
    best = None
    for fill in product(*(row[2] for row in rows)):
        sg = [[] for _ in groups]
        for (_, hit, _), values in zip(rows, fill):
            for g, x in zip(hit, values):
                sg[g].append(x)
        local = sum(cost(w) for w in sg)
        if rows:
            assert global_cost <= local + len(lines) - 1
        n = 2 * (len(lines) + local + hidden) - u
        assert global_cost <= (n - 1) // 2
        best = n if best is None else min(best, n)
    return best


def tie_patterns():
    count = 0
    for lines, mu in [((), 2), (((0, 0),), 5), (((0, 1),), 5), (((1, 0),), 8),
                      (((1, 0), (0, 1)), 5),
                      (((1, 0), (0, 3)), 5),
                      (((3, 0), (2, 3), (1, 6), (0, 13)), 14)]:
        allowed = [k for k in range(1, 10, 2)
                   if min((h * k + b for h, b in lines), default=mu) < mu]
        for flags in product((False, True), repeat=len(allowed)):
            exc = {k for k, flag in zip(allowed, flags) if flag}
            assert min_nodes(lines, mu, exc) == min_nodes(lines, mu, exc, True)
            if lines == ((1, 0), (0, 1)):
                word = tuple(int(k not in exc) for k in range(1, 12, 2))
                assert min_nodes(lines, mu, exc) == 2 * cost(word[1:]) + 3
                assert min_nodes(((0, 1),), mu, exc) == 2 * cost(word) + 2
            count += 1
    flat = ((0, 0),)
    assert [min_nodes(flat, 5, set(d)) for d in [(1,), (3,), (3, 5), (3, 7)]] == [3, 5, 5, 9]
    two = ((1, 0), (0, 3))
    assert [min_nodes(two, 5, set(d)) for d in [(), (3,), (1, 3)]] == [3, 5, 5]
    return count


def rational_examples():
    # E=0, one isolated internal deviation. The three-block bound handles k>5.
    xs = (22, 8, 13, -16, -21)
    vals = [sum(x ** k for x in xs) for k in (1, 3, 5)]
    assert vals == [6, 0, 425016] and len(blocks(xs)) == 3
    # E=0, consecutive deviations 3 and 5. Bracket u, set v^3=u^3+1/2.
    def residual(u):
        return (u ** 3 + F(1, 2)) ** 5 - (u ** 5 + F(1, 2)) ** 3
    lo, hi = F(3, 5), F(7, 10)
    assert residual(lo) < 0 < residual(hi)
    assert 0 < lo < hi and hi ** 3 + F(1, 2) < 1
    # Explicit ties with E=min(k,3), mu=5. First three entries are scaled by t.
    for a, c0, expected in [(F(1, 2), F(1, 4), (3, 4, 3)),
                            (F(3, 4), F(5, 96), (1, 4, 3))]:
        rates = []
        for k in (1, 3, 5):
            # S_k = (-1+2a^k)t^k + 1 - (1-c0 t^3 - t^4/8)^k
            coeff = {k: -1 + 2 * a ** k}
            for j in range(1, k + 1):
                for i in range(j + 1):
                    p = 3 * j + i
                    coeff[p] = (coeff.get(p, 0) + (-1) ** (j + 1) * comb(k, j)
                                * comb(j, i) * c0 ** (j - i) / F(8) ** i)
            rate = min(p for p, x in coeff.items() if x)
            assert coeff[rate] > 0
            rates.append(rate)
        assert tuple(rates) == expected
    # F(k) = R^k[-1+(1-u)^k+lambda^k] at u=lambda=1/2, R=1.
    a = F(1, 2)
    jac = [[-k * a ** (k - 1), k * (-1 + 2 * a ** k)] for k in (1, 3)]
    assert determinant(jac) == F(9, 4)
    return vals, (residual(lo), residual(hi)), determinant(jac)


if __name__ == "__main__":
    print("ternary words:", words())
    print("alternants:", alternants())
    print("staircases (all, nonempty):", check_staircases())
    print("envelopes and defect sets:", tie_patterns())
    print("moments, root bracket residuals, tie Jacobian:", rational_examples())
    print("PASS")
