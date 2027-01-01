"""Exact finite identities in FLOCK. No Wilson sampling."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod


def geometry(periods):
    sites = list(product(*(range(n) for n in periods)))
    cover = set()
    selected = 0

    def shift(p, i):
        return tuple((q + int(i == j)) % periods[j] for j, q in enumerate(p))

    def rep(edge):
        (x, y, z), a = edge
        return ((y % 2 == z % 2 == 0), (x % 2 == 0 and z % 2 == 1),
                (x % 2 == y % 2 == 1))[a]

    for p in sites:
        x, y, z = (i % 2 for i in p)
        flags = [x == y == 0, x == 1 and z == 0, y == z == 1]
        for (i, j), use in zip(combinations(range(3), 2), flags):
            edges = {(p, i), (p, j), (shift(p, j), i), (shift(p, i), j)}
            assert sum(map(rep, edges)) == 1
            if use:
                selected += 1
                assert edges.isdisjoint(cover)
                cover.update(edges)
    assert 4 * selected == len(cover) == 3 * len(sites)
    return selected


def noisy(beta):
    # Quaternion basis product up to sign is XOR. Squared real part ignores sign.
    price = 0
    for j in range(1, 5):
        counts = [1, 0, 0, 0]
        for _ in range(j):
            counts = [sum(counts[i ^ k] for k in range(4)) for i in range(4)]
        assert counts == [4 ** (j - 1)] * 4
        price += comb(4, j) * counts[0] / beta**j
    assert price == ((1 + 4 / beta)**4 - 1) / 4
    return price


def conditional(B):
    probs = [Q(1, 3), Q(1, 4), Q(2, 5)]
    means = [2*p - 1 for p in probs]
    variances = [1 - u*u for u in means]
    n = len(probs)
    subsets = [frozenset(a) for j in range(n+1) for a in combinations(range(n), j)]
    coeff = {s: Q((-1)**r * (r+1), r+2) for r, s in enumerate(subsets)}
    lhs = 0
    for x in product((-1, 1), repeat=n):
        w = prod(p if t == 1 else 1-p for p, t in zip(probs, x))
        for J in subsets:
            derivative = sum(a * prod(x[i]-means[i] for i in I-J)
                             for I, a in coeff.items() if J <= I)
            lhs += w * B**len(J) * derivative**2
    rhs = sum(a*a * prod(variances[i]+B for i in I) for I, a in coeff.items())
    assert lhs == rhs


def gram(beta):
    # One coordinate: verify creator overlaps term by term, factoring out 1/j!.
    x, y = Q(2, 5), Q(-1, 4)
    for j in range(15):
        overlap = (beta*x*y)**j
        assert (j+1)*overlap/beta == overlap/beta + (
            j*x*y*(beta*x*y)**(j-1) if j else 0)
        assert y*overlap == beta**(j+1) * x**j * y**(j+1) / beta


if __name__ == "__main__":
    print("plaquettes", *(geometry(p) for p in [(4, 4, 4), (6, 4, 8)]))
    for beta in [Q(1, 3), Q(1), Q(10), Q("2.299188")]:
        B = noisy(beta)
        conditional(B)
        gram(beta)
        v = 1/(5 + 6*beta + 88*beta**2)
        rho = v/(v+B)
        assert 0 < v/(1+B) < rho < 1
        m, k = 5, 2
        assert sum(comb(m, d)*rho**(2*k*d) for d in range(m+1)) == (1+rho**(2*k))**m
    print("beta v B rho", *(float(q) for q in (beta, v, B, rho)))
    print("finite algebra OK")
