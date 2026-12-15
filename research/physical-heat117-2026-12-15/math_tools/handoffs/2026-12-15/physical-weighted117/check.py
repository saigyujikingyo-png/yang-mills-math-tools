"""Read-only checks for the single-layer certificate and the weighted estimates."""

import argparse
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import log, log1p
from pathlib import Path
import re


def shape(*digits):
    return "".join(str(x) for x in sorted(digits))


def shape_certificate(show=False):
    """WT7 only. The auxiliary midpoint is a consequence of #107 T1."""
    rules = []
    for axes in combinations_with_replacement(range(8), 3):
        for j in range(6):
            a, b, c = (shape(*axes, j + k) for k in range(3))
            rules += [
                ("u" + b, 1, ("u" + a, "u" + c)),
                ("l" + a, 1, ("l" + b, "u" + c)),
                ("l" + c, 1, ("l" + b, "u" + a)),
            ]
            if j < 5:
                d = shape(*axes, j + 3)
                for sign in "ul":
                    rules.append((sign + d, 2, ("u" + a, "u" + c, "l" + b)))
    for axes in combinations_with_replacement(range(8), 2):
        for j in range(6):
            a = shape(*axes, j, j + 2)
            b = shape(*axes, j + 1, j + 1)
            rules += [("u" + b, 1, ("u" + a,)), ("l" + a, 1, ("l" + b,))]

    seeds = {sign + shape(3, 4, 6, j + 1) for sign, j in product("ul", range(6))}
    seeds.update(sign + key for sign, key in product("ul", ("2345", "2355", "235m")))
    # 235m is time 24 in units u_n/2, between times 16 and 32.
    for sign in "ul":
        rules.append((sign + "2356", 2, ("u2345", "l235m", "u2355")))
    proofs = {x: () for x in seeds}
    closures = {x: frozenset((x,)) for x in seeds}
    cost = {x: 1 for x in seeds}
    changed = True
    while changed:
        changed = False
        for x, multiplier, args in rules:
            if any(a not in cost for a in args):
                continue
            p = multiplier * max(cost[a] for a in args)
            if x in cost and p > cost[x]:
                continue
            used = frozenset((x,)).union(*(closures[a] for a in args))
            if x in cost and p == cost[x] and len(used) >= len(closures[x]):
                continue
            cost[x], proofs[x], closures[x] = p, args, used
            changed = True
    target = [shape(4, 5, 7, j + 2) for j in range(6)]
    upper = [cost["u" + x] for x in target]
    lower = [cost["l" + x] for x in target]
    assert upper == [8, 2, 2, 4, 8, 16] and lower == [1, 1, 1, 1, 2, 4]
    assert cost["u2356"] == 2 and cost["u2456"] == 4 and cost["u2457"] == 8
    lookup = {(x, args): multiplier for x, multiplier, args in rules}
    seen, live, extended = set(), set(), set()

    def verify(x):
        if x in seen:
            return
        assert x not in live
        live.add(x)
        parents = proofs[x]
        if parents:
            for a in parents:
                verify(a)
            assert cost[x] == lookup[x, parents] * max(cost[a] for a in parents)
            if lookup[x, parents] == 2:
                axes = "".join(sorted((Counter(x[1:]) & Counter(parents[0][1:])).elements()))
                assert len(axes) == 3 and all(i >= j for i, j in zip(axes, "235"))
                extended.add(axes)
        else:
            assert x in seeds and cost[x] == 1
        if show:
            print(f"{x}  p={cost[x]:2d}  <-  {' '.join(parents) or 'WT7'}")
        live.remove(x)
        seen.add(x)

    for name in target:
        for sign in "ul":
            verify(sign + name)
    assert extended == set("235 246 245 345 346 356 456 457".split())
    return len(rules), len(seen), upper, lower


def polynomial_checks():
    def multiply(p, q):
        r = [0] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                r[i + j] += a * b
        return r

    base = [0, 1, -2, 1]
    assert multiply(base, [2, 1]) == [0, 2, -3, 0, 1]
    assert multiply(base, [6, 5, 4, 3, 2, 1]) == [0, 6, -7, 0, 0, 0, 0, 0, 1]
    assert multiply([0, 0, 1, -2, 1], [5, 4, 3, 2, 1]) == [0, 0, 5, -6, 0, 0, 0, 0, 1]
    assert F(6, 3) * F(64, 47) == F(128, 47)
    ratio = sum(F(4, x)**2 for x in (8, 16, 64))
    assert ratio == F(81, 256)
    assert 16 * (1 - ratio) == F(175, 16)
    assert F(8) + F(21, 32) == F(277, 32)
    dimensions = [2, 4, 8, 32]
    volume = dimensions[0]*dimensions[1]*dimensions[2]*dimensions[3]
    for axis in (1, 2, 3):
        other = sorted(dimensions[:axis] + dimensions[axis+1:])
        assert all(i >= j for i, j in zip(other, (2, 4, 8)))
        dimensions[axis] *= 2
    assert dimensions == [2, 8, 16, 64]
    assert 2*8*16*64 - volume == 14*1024
    assert 2 + 7 - 1 == 8 and -4 - 7 + 32 == 21
    assert (1 - ratio)/ratio == F(175, 81)
    assert 16 * F(16, 175) == F(256, 175)
    assert 6 - F(16, 6) >= 3
    for i in range(1025):
        s = F(i, 32)
        defect = s * (s - 1)**2 * (s + 2)
        assert 0 <= s**8 - 7*s**2 + 6*s <= 21 * (1 + s**4) * defect
        if s >= 2:
            assert s**4 <= 4 * defect
        if s >= 1:
            assert (s**2 - 1)**2 <= 4*s**2*(s-1)**2
    return 1025


def chord_checks():
    """Exponentiate both inequalities in WT4 to use exact rationals."""
    count = 0
    for m, k, l in product((1, 2, 7, 128), range(6), range(5)):
        roots = ((m, F(1)), (k, F(1, 2)), (l, F(3, 4)))
        a, b, mid, c = (sum(n * root**j for n, root in roots)
                         for j in (2, 4, 33, 64))
        ratio = a*c / mid**2
        delta = a**30 * c / b**31
        assert 1 <= ratio <= delta <= ratio**31
        x = a*a / b
        y = [x*root**2/a for _, root in roots]
        assert sum(n*v for (n, _), v in zip(roots, y)) == x
        assert sum(n*v*v for (n, _), v in zip(roots, y)) == x
        assert max(y) - 1 == (a-b)/b
        assert 1 <= a <= x <= a*a
        assert b**16 / c <= x**15
        count += 1
    return count


def compensator_checks():
    count = 0
    for length in range(1, 34):
        h = 10**6 + length**2
        gamma = {length: F(length - 11, 19)}
        for s in reversed(range(-length, length)):
            error = F((7*s + 11) % 17 - 8, h)
            gamma[s] = (gamma[s + 1] + error) / 16
        beta = gamma[length] / 16**length
        for s in range(-length, length + 1):
            assert abs(gamma[s] - F(16)**s * beta) <= F(8, 15*h)
            for v in (F(1, 2), F(3), F(1024)):
                assert F(2)**(4*s)*v*beta == F(16)**s*v*beta
            count += 1
    for j in range(1, 32):
        pressure = sum(F(4, (2**j)*x)**2 for x in (4, 8, 32))
        assert pressure*16**j == F(81, 64)*4**j
        assert 1 + sum(15*16**k for k in range(j)) == 16**j
    assert 2 * F(3, 2)**3 > 1
    return count


def record_checks():
    """Finite combinatorial test of the three assignments in section 4."""
    nmax, r, c0, width = 16000, 6, 4, 9
    x, e = [100], [1]
    for j in range(1, nmax + 1):
        e.append(3 if j % 97 in (0, 1) or j % 127 in (7, 8, 9) else 1)
        x.append(x[-1] + (1 if j % 11 else -3))
    high, hit, occupied = [x[0]], Counter(), {}
    for val in x[1:]:
        high.append(max(val, high[-1]))
    for n in range(1, nmax - r + 1):
        t = high[n]
        if e[n] > 1 or t == high[n - 1] or t <= 170:
            continue
        u = n
        while x[u - 1] >= t - width:
            u -= 1
        assert u > r
        before = [j for j in range(u-r, n + 1) if e[j] > 1]
        after = [j for j in range(n+1, n+r+1) if e[j] > 1]
        if before:
            j = before[-1]
            assert e[j+1] <= 1
            hit[1] += 1
        elif after:
            j = after[0]
            assert e[j-1] <= 1
            hit[2] += 1
        else:
            # In this scalar test a positive step is assigned a pressure witness.
            i = next(i for i in range(u + 1, n + 1) if x[i] > x[i-1])
            j = i - r
            assert e[j] <= 1 and j+5 <= n
            hit[3] += 1
        margin = width + (r+1)*c0
        assert high[j] - x[j] <= margin
        assert x[j] - margin <= high[n-1] < t <= x[j] + margin
        pieces = occupied.setdefault(j, set())
        piece = set(range(high[n-1], t))
        assert not pieces.intersection(piece)
        pieces.update(piece)
        assert len(pieces) <= 2*margin
    assert set(hit) == {1, 2, 3}
    return tuple(hit[k] for k in (1, 2, 3))

def two_level(m, k, t=32):
    """m unit weights and k half weights at time one, m >= 1."""
    a, k, z, t = Decimal(m), Decimal(k), Decimal(2), Decimal(t)
    a1 = a + k/2
    x = a1*a1 / (a + k/4)
    y = x / a1
    kt = a + k * z**(-t)
    km = a + k * z**(-(t+1)/2)
    j2 = (a1*kt / (km*km)).ln()
    v = a*y*(y-1)**2 + k*(y/2)*(y/2-1)**2
    return x, y, j2, kt, v


def circle_checks():
    count = 0
    with localcontext() as ctx:
        ctx.prec = 100
        for b in (3, 5, 10, 20, 40, 80, 120):
            m = 2**b
            for first, second in ((1, m), (m, 1), (m, 2**(b//2))):
                for t in (3, 4, 7, 16, 32, 33, b, 2*b, 4*b, 128, 1024, 8192):
                    x, y, j2, kt, v = two_level(first, second, t)
                    d = y-1
                    assert j2 >= d**2 / (y*y*kt)
                    assert j2 <= (1 + t*t*v*y**t / x).ln()
                    assert j2 <= x.ln()
                    if first == 1:
                        q = min((1 + y**t/x).ln(), x.ln())
                        assert abs(j2-q) < 6
                        assert q/40 < j2 < 5*q
                        assert (x*j2/2) > min(y**t, x)/100
                    count += 1
    return count


def sharp_power_checks():
    """Bound logs by x - x^2/2 and x, retaining only integer products."""
    count = 0
    for k in (2, 3):
        r0 = 1 << (16**(k-1))
        m = r0**2048
        for r in (r0, r0**16):
            # The numerators enclose 2 E_j / r^32, without subtracting close logs.
            mid = 1 << ((r.bit_length()-1)*33//2)
            assert mid*mid == r**33
            middle = 2*m*(r + r**32 - 2*mid)
            lo = (middle - r*r - r**64) * (m+r)**2
            hi = (middle + 2*r**33) * (m+r)**2
            denominator = 2*m*m*(m+r*r)*r**32
            assert (denominator-lo)*2**40 < denominator
            assert (hi-denominator)*2**40 < denominator
            assert lo <= hi
            count += 1
        assert (r0**16)**32 == (r0**32)**16
        assert (r0**16)**(32*4) == m
    return count


def scalar_examples():
    with localcontext() as ctx:
        ctx.prec = 90
        z = Decimal(2)
        kappa = 1/z**2 + z**(-33) - z**(-Decimal(33)/2)
        for b in (4, 10, 18, 32, 48):
            n = 2**b
            x, y, j2, _, _ = two_level(n*n, n)
            assert abs(x*j2/(2*n) - kappa) <= 3/Decimal(n)
            assert y-1 < 1/Decimal(4*n)
            m = n*n
            for k in (1, 2, n//2, n):
                x, y, j2, _, _ = two_level(m-k, k)
                assert abs(x - (Decimal(m) - Decimal(k)/4)) <= 1
                assert abs((y-1)*(4*m-3*k) - k) < Decimal("1e-45")
                assert abs(x*j2/(2*k) - kappa) <= 3/Decimal(n)
    # The rise and fall through an arbitrarily tall excursion has only two
    # visits at any fixed intermediate count and no records inside.
    count = 0
    for b in range(4, 21, 2):
        m = 2**b
        kmax = 2**(b//2)
        ranks = [F((2*m-k)**2, 4*m-3*k) for k in range(1, kmax + 1)]
        assert all(0 < x-y < 1 for x, y in zip(ranks, ranks[1:]))
        prev = F((2*m-3)**2, 4*m-7)
        assert 0 < ranks[0] - prev < 2
        counts = list(range(1, kmax + 1)) + list(range(kmax-1, 0, -1))
        assert all(n <= 2 for n in Counter(counts).values())
        assert all(ranks[k-1] <= ranks[0] for k in counts)
        count += len(counts)
    return count


def dyadic_cost_checks():
    count = 0
    for k in range(6, 66):
        h = 2**k
        for j in range(3, 2*k+6):
            w = 2**j

            def cost(x):
                return x * min(log1p(w/x), log(x))

            values = [cost(2**b) for b in range(1, k+1)]
            assert all(x <= y*(1+1e-14) for x, y in zip(values, values[1:]))
            target = cost(h) + w*max(0, log(h/w))
            assert sum(values[:-1]) >= target/10
            count += 1
    return count


def documentation_checks():
    here = Path(__file__).resolve().parent
    body = (here / "README.md").read_text(encoding="utf-8")
    links = re.findall(r"\]\(([^)]+)\)", body)
    for link in links:
        assert (here / link.split("#")[0]).is_file(), link
    tags = re.findall(r"\\tag\{WT(\d+[abcd]?)\}", body)
    wanted = [str(j) for j in range(1, 8)] + ["7a", "7b", "7c", "7d", "8", "8a", "8b", "8c"]
    wanted += [str(j) for j in range(9, 17)] + ["16a", "16b"]
    assert tags == wanted + [str(j) for j in range(17, 22)], tags
    return len(links), len(tags)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chain", action="store_true", help="show proof in parent-first order")
    args = parser.parse_args()
    print("shape rules, used bounds, upper, lower", shape_certificate(args.chain))
    print("polynomial and exact chord cases", polynomial_checks(), chord_checks())
    print("compensated shifts", compensator_checks())
    print("record assignments by case", record_checks())
    print("sharp power enclosures", sharp_power_checks())
    print("circle, staircase, dyadic cases", circle_checks(), scalar_examples(), dyadic_cost_checks())
    print("local links and tags", documentation_checks())
    print("OK")


if __name__ == "__main__":
    main()
