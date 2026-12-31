"""Finite exact checks for Gap.md and Across.md. No network, no file writes."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from math import prod
import re

counts = {}


def record(name, condition):
    if not condition:
        raise AssertionError(name)
    counts[name] = counts.get(name, 0) + 1


def add(p, q):
    out = [Q(0)] * max(len(p), len(q))
    for poly in (p, q):
        for i, x in enumerate(poly):
            out[i] += x
    return out


def mul(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return out


def polynomial(nodes):
    p = [Q(1)]
    for x in nodes:
        p = mul(p, [-x, Q(1)])
    return p


def rem(p, q):
    p = list(p)
    while len(p) >= len(q):
        c = p[-1]/q[-1]
        for j in range(1, len(q)+1):
            p[-j] -= c*q[-j]
        p.pop()
    return p + [Q(0)]*(len(q)-1-len(p))


def rank(rows):
    rows = [list(row) for row in rows]
    r = 0
    for c in range(len(rows[0])):
        k = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        a = rows[r][c]
        rows[r] = [v/a for v in rows[r]]
        for j in range(r+1, len(rows)):
            x = rows[j][c]
            rows[j] = [a - x*b for a, b in zip(rows[j], rows[r])]
        r += 1
    return r


def newton(nodes):
    powers = [sum(x**j for x in nodes) for j in range(1, len(nodes)+1)]
    e = [Q(1)]
    for k in range(1, len(nodes)+1):
        e.append(sum((-1)**j*e[k-j-1]*powers[j] for j in range(k))/k)
    return e


def check_nodes():
    samples = [Q(1, 64), Q(1, 2), Q(1, 2)+Q(1, 4096), Q(1), Q(5, 4)]
    for n in range(2, 7):
        for row in combinations_with_replacement(samples, n):
            xs = list(reversed(row))
            e = newton(xs)
            record("Newton", all(e[j] == sum(prod(S) for S in combinations(xs, j))
                                 for j in range(n+1)))
            for d in range(1, n):
                record("tail", prod(xs[:d])*sum(xs[d:]) <= e[d+1]
                       <= e[d]*sum(xs[d:]))
    # Interpolate z^(p/q) exactly by taking qth powers of rational inputs.
    # Collision multiplicities enter the sums even if interpolation nodes coincide.
    for d in range(1, 5):
        rows = list(combinations_with_replacement(samples, d))
        for left, right in zip(rows, rows[::-1]):
            for p, q in [(1, 2), (2, 3), (1, 1)]:
                xs = [u**q for u in left]
                ys = [u**q for u in right]
                grid = sorted({u**q: u**p for u in left+right}.items())
                coeff = [Q(0)]
                for x, value in grid:
                    others = [y for y, _ in grid if y != x]
                    norm = prod(x-y for y in others)
                    coeff = add(coeff, [a*value/norm for a in polynomial(others)])
                lhs = sum(u**p for u in left)-sum(u**p for u in right)
                rhs = sum(a*(sum(x**k for x in xs)-sum(y**k for y in ys))
                          for k, a in enumerate(coeff) if k)
                record("fractional powers", len(coeff) <= 2*d and lhs == rhs)


def check_rem():
    # Recovery from three remainders is stable across internal collisions,
    # but fails at coincident factors or if the degree budget increases.
    for d, separation in product(range(1, 6), [Q(1), Q(1, 4096)]):
        roots = [[Q(1)+k*separation + Q((j//2), 128)*separation
                  for j in range(d)] for k in range(3)]
        factors = [polynomial(group) for group in roots]
        whole = polynomial(sum(roots, []))
        for obs in [factors, [factors[0], factors[0], factors[2]]]:
            columns = [sum((rem([Q(0)]*j+[Q(1)], f) for f in obs), [])
                       for j in range(3*d)]
            record("remainder rank", rank(columns) == (3*d if obs == factors else 2*d))
        larger = mul(whole, [Q(-13), Q(1)])
        record("extra root", all(not any(rem(larger, f)) for f in factors))
        for f in factors:
            for k in range(1, d+1):
                p = [Q(13), Q(0), Q(17), Q(-1)]*k
                q = [Q(1), Q(1), Q(2)]*(d-k+1)
                record("remainder product",
                       rem(mul(p, q), f) == rem(mul(rem(p, f), rem(q, f)), f))


def transfer(a, b, p, q):
    return (a+3*(q-1)*b+3*(q-1)**2*p)/q


def check_scale():
    for a, b, p in combinations_with_replacement([Q(j, 8) for j in range(9)], 3):
        a, p = p, a
        for h in [Q(5, 4), Q(2), Q(4)]:
            for j in range(9):
                q = 1 + (h-1)*j/8
                direct = q*q*sum((1/q)**sum(bits)*(1-1/q)**(3-sum(bits))
                                 *[Q(0), p, b, a][sum(bits)]
                                 for bits in product([0, 1], repeat=3))
                record("dyadic endpoints", direct == transfer(a, b, p, q)
                       and direct <= max(a, transfer(a, b, p, h)))
    for r, x, q, lam in product([Q(4, 5), Q(1), Q(7, 6)], range(1, 7),
                                 [Q(1, 4), Q(2, 9)], [Q(-7), Q(2, 13)]):
        record("change of unit", r*(r*r*q*r*x-lam) == r**4*q*x-r*lam)


def check_example():
    # Rational gamma values straddling pi/12 verify the symbolic endpoint formulas.
    for gamma, m in product([Q(1, 4), Q(11, 42), Q(3, 11)], [8, 16, 40, 100]):
        c = Q(1, m)
        for M in [m+1, m+2, 2*m, 5*m, 20*m]:
            U4 = (3*gamma-Q(1, M))/(3*gamma-c)
            A3 = 3*gamma-(3*gamma-c)*U4
            A4 = 4*gamma-(4*gamma-c)*U4
            b = max(Q(0), A4)
            record("second peak", U4 > 1 and A3 == Q(1, M) > A4 and
                   A3-b == min(Q(1, M), gamma*(c-Q(1, M))/(3*gamma-c)) > 0)
            record("order", U4 < (3*gamma-Q(1, M+1))/(3*gamma-c))
            if M == m+1:
                record("adjacent peaks", 0 < U4-1 <= Q(2, m*m))
        for x in [Q(9, 8), Q(5, 4), Q(3, 2), Q(3)]:
            roots = [4*gamma*u-(4*gamma-c) for u in (Q(1), 1/x**2, 1/x**2)]
            roots.append(gamma*(1+2/x**2)-(3*gamma-c))
            record("four to one", roots.count(c) == 1 and max(roots) == c
                   and c-roots[-1] == 2*gamma*(1-1/x**2))


def check_documents():
    root = Path(__file__).resolve().parent
    for file in root.glob("*.md"):
        src = file.read_text()
        for a, b in [(r"\[", r"\]"), (r"\(", r"\)")]:
            record("math delimiters", src.count(a) == src.count(b))
        for link in re.findall(r"\]\(([^)]+\.md)(?:#[^)]*)?\)", src):
            record("local references", (root / link).is_file())


if __name__ == "__main__":
    check_nodes()
    check_rem()
    check_scale()
    check_example()
    check_documents()
    print(counts)
    print("Total", sum(counts.values()))
